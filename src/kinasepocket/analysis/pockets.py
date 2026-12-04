"""Binding-pocket detection, consensus and characterisation.

The central design rule, stated as plainly as possible:

    **The top-ranked geometric pocket is not "the binding site".**

So this module never returns a winner.  It returns a *consensus record*: a
ranked list of candidate pockets, each carrying every engine's own rank and
score, its own geometric descriptors, its overlap with any co-crystallised
ligand, its overlap with the KLIFS pocket subregions when the protein is a
kinase, and its confidence context (resolution or pLDDT).  Where engines
disagree, the disagreement is part of the output.

Three detectors can contribute:

* **P2Rank** - machine-learning, trained on ligandable sites (primary);
* **fpocket** - purely geometric alpha spheres (independent method class);
* **kpai-grid** - this platform's own coarse buriedness scan, used for triage
  when neither engine is installed.  It is labelled as such everywhere and is
  never presented as either engine's output.

Orthosteric vs allosteric reasoning is evidence-based: for a kinase, a pocket
overlapping the KLIFS hinge/gatekeeper/DFG region is orthosteric-ATP-site by
annotation; a pocket that does not, but is adjacent to the alphaC helix or the
DFG motif, is reported as an *allosteric candidate* - never as a confirmed
allosteric site.
"""

from __future__ import annotations

import dataclasses
import re
from collections.abc import Iterable, Sequence
from typing import Any

from ..core.provenance import Caveat, Evidence, Method
from ..io.structure import ParsedStructure, Residue
from .kinase import KinaseAnnotation

__all__ = [
    "PocketEngineResult",
    "ConsensusPocket",
    "PocketConsensus",
    "detect_pockets_grid",
    "build_consensus",
    "druggability_descriptors",
]

# KLIFS subregions that define the orthosteric ATP site.
_ORTHOSTERIC_SUBREGIONS = {"g.loop", "beta1", "beta2", "beta3", "hinge", "GK", "linker", "beta5"}
# Subregions whose involvement suggests a back/allosteric pocket.
_ALLOSTERIC_SUBREGIONS = {"alphaC", "DFG", "b.l", "beta4", "alphaE", "catalytic.loop"}

# Kyte-Doolittle hydropathy, used for the hydrophobicity descriptor.  The scale
# and its source are recorded with every descriptor set.
_KD_HYDROPATHY: dict[str, float] = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
    "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
    "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2, "X": 0.0,
}
_CHARGED = {"ARG", "LYS", "ASP", "GLU", "HIS"}
_POLAR = {"SER", "THR", "ASN", "GLN", "TYR", "CYS", "TRP", "HIS"}


@dataclasses.dataclass(frozen=True, slots=True)
class PocketEngineResult:
    """One engine's view of one pocket, kept intact rather than merged away."""

    engine: str
    engine_version: str | None
    rank: int
    score: float | None
    score_name: str
    residue_labels: tuple[str, ...]
    centre: tuple[float, float, float] | None
    descriptors: dict[str, float]

    def to_dict(self) -> dict[str, Any]:
        d = dataclasses.asdict(self)
        d["centre"] = list(self.centre) if self.centre else None
        return d


@dataclasses.dataclass(slots=True)
class ConsensusPocket:
    """A candidate pocket, as seen by every detector that found it."""

    pocket_id: str
    engine_results: list[PocketEngineResult]
    residue_labels: tuple[str, ...]
    centre: tuple[float, float, float] | None
    descriptors: dict[str, Any]
    klifs_subregions: dict[str, list[str]]
    ligand_overlap: dict[str, float]
    confidence_context: dict[str, Any]
    site_assignment: str
    site_assignment_basis: str

    @property
    def engines(self) -> list[str]:
        return [r.engine for r in self.engine_results]

    @property
    def consensus_level(self) -> str:
        independent = {r.engine for r in self.engine_results if r.engine != "kpai-grid"}
        if len(independent) >= 2:
            return "multi_engine"
        if independent:
            return "single_engine"
        return "internal_triage_only"

    def engine_rank(self, engine: str) -> int | None:
        for r in self.engine_results:
            if r.engine == engine:
                return r.rank
        return None

    def to_dict(self) -> dict[str, Any]:
        return {
            "pocket_id": self.pocket_id,
            "consensus_level": self.consensus_level,
            "engines": self.engines,
            "engine_results": [r.to_dict() for r in self.engine_results],
            "residue_count": len(self.residue_labels),
            "residue_labels": list(self.residue_labels),
            "centre": list(self.centre) if self.centre else None,
            "descriptors": self.descriptors,
            "klifs_subregions": self.klifs_subregions,
            "ligand_overlap": self.ligand_overlap,
            "confidence_context": self.confidence_context,
            "site_assignment": self.site_assignment,
            "site_assignment_basis": self.site_assignment_basis,
        }


@dataclasses.dataclass(slots=True)
class PocketConsensus:
    """The full pocket record for a structure."""

    pockets: list[ConsensusPocket]
    engines_used: list[str]
    engines_unavailable: list[str]
    agreement: dict[str, Any]

    def to_dict(self) -> dict[str, Any]:
        return {
            "pocket_count": len(self.pockets),
            "engines_used": self.engines_used,
            "engines_unavailable": self.engines_unavailable,
            "agreement": self.agreement,
            "pockets": [p.to_dict() for p in self.pockets],
            "interpretation_note": (
                "Pockets are ranked candidates from independent detectors. Rank "
                "and score express ligandability as each method models it, not "
                "biological relevance. The highest-ranked pocket is not "
                "necessarily the functional binding site."
            ),
        }


# ------------------------------------------------------- internal grid detector


def detect_pockets_grid(
    parsed: ParsedStructure,
    *,
    chain_id: str | None = None,
    spacing: float = 1.0,
    probe_radius: float = 1.4,
    min_psp: int = 5,
    min_cluster_points: int = 30,
    max_pockets: int = 10,
) -> tuple[tuple[PocketEngineResult, ...], Method]:
    """Buriedness-based cavity scan implemented inside this platform.

    Method: a LIGSITE-style protein-solvent-protein (PSP) scan
    (Hendlich, Rippmann & Barnickel, J Mol Graph Model 1997), reimplemented
    here with NumPy.  A grid is laid over the structure; points inside the van
    der Waals volume plus probe radius are marked as protein, and each free
    point is scored by how many of seven scan axes (three Cartesian and four
    cubic diagonals) cross protein on both sides of it.  Points with a PSP
    count of at least ``min_psp`` are clustered by 26-connectivity and reported
    with their lining residues.

    This is a **triage** detector.  It has no trained ranking, it is less
    accurate than fpocket or P2Rank, and it is labelled ``kpai-grid``
    everywhere so it can never be mistaken for either of them.  It exists so
    that a user without the external engines still gets an honest, clearly
    labelled result instead of silence or a disguised fallback.
    """
    import numpy as np

    residues = [
        r
        for c in parsed.chains
        if chain_id is None or c.chain_id == chain_id
        for r in c.polymer
    ]
    atoms = [(a.coord, a.element) for r in residues for a in r.heavy_atoms]
    method = _grid_method(spacing, probe_radius, min_psp, min_cluster_points)
    if len(atoms) < 50:
        return (), method

    vdw = {"C": 1.7, "N": 1.55, "O": 1.52, "S": 1.8, "P": 1.8, "SE": 1.9}
    coords = np.asarray([a[0] for a in atoms], dtype=float)
    radii = np.asarray([vdw.get(a[1].upper(), 1.7) + probe_radius for a in atoms], dtype=float)

    pad = 4.0
    lo = coords.min(axis=0) - pad
    hi = coords.max(axis=0) + pad
    dims = np.maximum(((hi - lo) / spacing).astype(int) + 1, 3)

    # Keep the grid bounded on very large assemblies by coarsening, and record it.
    while int(dims.prod()) > 12_000_000:
        spacing *= 1.25
        dims = np.maximum(((hi - lo) / spacing).astype(int) + 1, 3)
    method = _grid_method(spacing, probe_radius, min_psp, min_cluster_points)

    occupied = np.zeros(tuple(int(d) for d in dims), dtype=bool)
    max_radius = float(radii.max())
    reach = int(np.ceil(max_radius / spacing))
    # Mark protein volume: for each atom, test only the local cube around it.
    for centre, radius in zip(coords, radii, strict=True):
        base = ((centre - lo) / spacing).astype(int)
        lo_idx = np.maximum(base - reach, 0)
        hi_idx = np.minimum(base + reach + 1, dims)
        if np.any(hi_idx <= lo_idx):
            continue
        gx = (np.arange(lo_idx[0], hi_idx[0]) * spacing + lo[0] - centre[0])[:, None, None]
        gy = (np.arange(lo_idx[1], hi_idx[1]) * spacing + lo[1] - centre[1])[None, :, None]
        gz = (np.arange(lo_idx[2], hi_idx[2]) * spacing + lo[2] - centre[2])[None, None, :]
        inside = (gx * gx + gy * gy + gz * gz) <= radius * radius
        occupied[
            lo_idx[0] : hi_idx[0], lo_idx[1] : hi_idx[1], lo_idx[2] : hi_idx[2]
        ] |= inside

    psp = _psp_counts(occupied)
    candidate = (~occupied) & (psp >= min_psp)
    if not candidate.any():
        return (), method

    clusters = _cluster_mask(candidate)
    clusters.sort(key=lambda c: len(c[0]), reverse=True)

    out: list[PocketEngineResult] = []
    for rank, cluster in enumerate(clusters[:max_pockets], start=1):
        count = len(cluster[0])
        if count < min_cluster_points:
            continue
        points = np.stack(cluster, axis=1) * spacing + lo
        centre_xyz = points.mean(axis=0)
        lining = _lining_residues([tuple(p) for p in points], residues, cutoff=5.0)
        volume = count * spacing**3
        mean_psp = float(psp[cluster].mean())
        out.append(
            PocketEngineResult(
                engine="kpai-grid",
                engine_version="internal",
                rank=rank,
                score=round(volume, 1),
                score_name="cavity_volume_a3_internal_grid",
                residue_labels=tuple(r.label for r in lining),
                centre=(
                    round(float(centre_xyz[0]), 3),
                    round(float(centre_xyz[1]), 3),
                    round(float(centre_xyz[2]), 3),
                ),
                descriptors={
                    "grid_points": float(count),
                    "volume_a3": round(volume, 1),
                    "mean_psp_count": round(mean_psp, 2),
                    "grid_spacing_a": spacing,
                },
            )
        )
    return tuple(out), method


def _psp_counts(occupied: Any) -> Any:
    """LIGSITE PSP count per free grid point, over 7 scan axes."""
    import numpy as np

    directions = (
        (1, 0, 0), (0, 1, 0), (0, 0, 1),
        (1, 1, 1), (1, 1, -1), (1, -1, 1), (1, -1, -1),
    )
    counts = np.zeros(occupied.shape, dtype=np.int8)
    for direction in directions:
        forward = _protein_ahead(occupied, direction)
        backward = _protein_ahead(occupied, tuple(-d for d in direction))
        counts += (forward & backward).astype(np.int8)
    return counts


def _protein_ahead(occupied: Any, direction: tuple[int, int, int]) -> Any:
    """Boolean array: is there protein somewhere along ``direction``?

    Computed by an iterative shift-and-accumulate sweep, which is the
    vectorised equivalent of marching a ray from every grid point.
    """
    import numpy as np

    seen = np.zeros(occupied.shape, dtype=bool)
    shifted = occupied
    steps = max(occupied.shape)
    step = 0
    while step < steps:
        shifted = _shift(shifted, direction)
        if not shifted.any():
            break
        seen |= shifted
        step += 1
    return seen


def _shift(array: Any, direction: tuple[int, int, int]) -> Any:
    import numpy as np

    out = np.zeros_like(array)
    src = [slice(None)] * 3
    dst = [slice(None)] * 3
    for axis, delta in enumerate(direction):
        if delta > 0:
            src[axis] = slice(0, array.shape[axis] - delta)
            dst[axis] = slice(delta, array.shape[axis])
        elif delta < 0:
            src[axis] = slice(-delta, array.shape[axis])
            dst[axis] = slice(0, array.shape[axis] + delta)
    out[tuple(dst)] = array[tuple(src)]
    return out


def _cluster_mask(mask: Any) -> list[tuple[Any, Any, Any]]:
    """Connected components of a boolean grid, as index tuples."""
    import numpy as np

    try:
        from scipy import ndimage
    except ImportError:  # pragma: no cover - scipy is a declared dependency
        return [tuple(np.nonzero(mask))]  # type: ignore[return-value]
    structure = ndimage.generate_binary_structure(3, 3)
    labelled, count = ndimage.label(mask, structure=structure)
    out: list[tuple[Any, Any, Any]] = []
    for index in range(1, count + 1):
        out.append(tuple(np.nonzero(labelled == index)))  # type: ignore[arg-type]
    return out


def _grid_method(spacing: float, probe: float, min_psp: int, min_points: int) -> Method:
    return Method(
        algorithm="kinasepocket.analysis.pockets.detect_pockets_grid (kpai-grid)",
        software_version="internal",
        parameters={
            "spacing_a": spacing,
            "probe_radius_a": probe,
            "min_psp_count": min_psp,
            "min_cluster_points": min_points,
            "scan_axes": 7,
            "reference": "LIGSITE PSP scan, Hendlich et al., J Mol Graph Model 1997",
            "note": "internal triage detector, not a validated pocket predictor",
        },
    )


def _lining_residues(
    points: Sequence[tuple[float, float, float]], residues: Sequence[Residue], *, cutoff: float
) -> list[Residue]:
    out: list[Residue] = []
    for residue in residues:
        for atom in residue.heavy_atoms:
            if any(_dist(atom.coord, p) <= cutoff for p in points):
                out.append(residue)
                break
    return out


# ------------------------------------------------------------------- consensus


def build_consensus(
    parsed: ParsedStructure,
    engine_results: Sequence[PocketEngineResult],
    *,
    kinase: Evidence[KinaseAnnotation] | None = None,
    engines_unavailable: Sequence[str] = (),
    overlap_threshold: float = 0.3,
) -> Evidence[PocketConsensus]:
    """Merge per-engine pockets into a consensus record.

    Pockets from different engines are considered the same site when their
    lining-residue sets overlap by at least ``overlap_threshold`` (Jaccard).
    Nothing is averaged away: each engine's own rank, score and residue list is
    preserved inside the merged record.
    """
    if not engine_results:
        return Evidence.insufficient(
            "no pocket detector produced a result"
            + (f" (unavailable: {', '.join(engines_unavailable)})" if engines_unavailable else ""),
            code="no_pocket_results",
        )

    groups: list[list[PocketEngineResult]] = []
    for result in sorted(engine_results, key=lambda r: (r.engine != "p2rank", r.rank)):
        placed = False
        for group in groups:
            if any(_jaccard(result.residue_labels, other.residue_labels) >= overlap_threshold
                   for other in group):
                group.append(result)
                placed = True
                break
        if not placed:
            groups.append([result])

    annotation = kinase.value if kinase is not None and kinase.is_known else None
    residues_by_key = {_match_key(r.label): r for r in parsed.polymer_residues}
    plddt = parsed.plddt_by_residue()

    pockets: list[ConsensusPocket] = []
    for index, group in enumerate(groups, start=1):
        labels = _union_labels(group)
        centre = _mean_centre([r.centre for r in group if r.centre])
        lining = [
            residues_by_key[key]
            for key in (_match_key(label) for label in labels)
            if key in residues_by_key
        ]
        descriptors = druggability_descriptors(lining)
        for result in group:
            for key, value in result.descriptors.items():
                descriptors.setdefault(f"{result.engine}_{key}", value)

        subregions = _subregion_overlap(labels, annotation)
        ligand_overlap = _ligand_overlap(lining, parsed)
        context = _confidence_context(lining, parsed, plddt)
        assignment, basis = _assign_site(subregions, ligand_overlap, annotation)

        pockets.append(
            ConsensusPocket(
                pocket_id=f"pocket_{index}",
                engine_results=list(group),
                residue_labels=labels,
                centre=centre,
                descriptors=descriptors,
                klifs_subregions=subregions,
                ligand_overlap=ligand_overlap,
                confidence_context=context,
                site_assignment=assignment,
                site_assignment_basis=basis,
            )
        )

    # Rank: multi-engine consensus first, then by the primary engine's rank.
    pockets.sort(
        key=lambda p: (
            0 if p.consensus_level == "multi_engine" else 1 if p.consensus_level == "single_engine" else 2,
            p.engine_rank("p2rank") or p.engine_rank("fpocket") or p.engine_rank("kpai-grid") or 99,
        )
    )
    for index, pocket in enumerate(pockets, start=1):
        pocket.pocket_id = f"pocket_{index}"

    engines_used = sorted({r.engine for r in engine_results})
    agreement = _agreement_summary(pockets, engines_used)

    consensus = PocketConsensus(
        pockets=pockets,
        engines_used=engines_used,
        engines_unavailable=list(engines_unavailable),
        agreement=agreement,
    )

    method = Method(
        algorithm="kinasepocket.analysis.pockets.build_consensus",
        parameters={
            "overlap_threshold_jaccard": overlap_threshold,
            "engines_used": engines_used,
            "engines_unavailable": list(engines_unavailable),
        },
    )
    evidence = Evidence.predicted(consensus, method)

    for caveat in _consensus_caveats(consensus, parsed, annotation):
        evidence = evidence.with_caveat(caveat)
    if kinase is not None:
        for caveat in kinase.caveats:
            evidence = evidence.with_caveat(caveat)
    return evidence


def druggability_descriptors(residues: Sequence[Residue]) -> dict[str, Any]:
    """Pocket descriptors computed locally, with their formulas documented.

    Deliberately *not* a single druggability score: PockDrug and DoGSiteScorer
    were rejected as dependencies because they are web services, and inventing
    a score here would be worse.  These are the raw, inspectable quantities a
    user can reason about.
    """
    if not residues:
        return {"residue_count": 0}
    sequence = [r.one_letter for r in residues]
    hydropathy = [_KD_HYDROPATHY.get(c, 0.0) for c in sequence]
    charged = sum(1 for r in residues if r.name.upper() in _CHARGED)
    polar = sum(1 for r in residues if r.name.upper() in _POLAR)
    aromatic = sum(1 for r in residues if r.name.upper() in {"PHE", "TYR", "TRP", "HIS"})
    glycine = sum(1 for r in residues if r.name.upper() == "GLY")
    atoms = [a for r in residues for a in r.heavy_atoms]
    coords = [a.coord for a in atoms]
    extent = None
    if len(coords) >= 2:
        xs, ys, zs = zip(*coords, strict=True)
        extent = {
            "x_a": round(max(xs) - min(xs), 2),
            "y_a": round(max(ys) - min(ys), 2),
            "z_a": round(max(zs) - min(zs), 2),
        }
    return {
        "residue_count": len(residues),
        "heavy_atom_count": len(atoms),
        "mean_kd_hydropathy": round(sum(hydropathy) / len(hydropathy), 3),
        "charged_residue_fraction": round(charged / len(residues), 3),
        "polar_residue_fraction": round(polar / len(residues), 3),
        "aromatic_residue_fraction": round(aromatic / len(residues), 3),
        "glycine_fraction": round(glycine / len(residues), 3),
        "lining_extent": extent,
        "descriptor_notes": {
            "hydropathy_scale": "Kyte & Doolittle (1982)",
            "charged_set": sorted(_CHARGED),
            "polar_set": sorted(_POLAR),
            "caveat": (
                "These are compositional and geometric descriptors, not a "
                "druggability prediction. No validated local druggability model "
                "is installed."
            ),
        },
    }


# --------------------------------------------------------------------- helpers


def _union_labels(group: Sequence[PocketEngineResult]) -> tuple[str, ...]:
    """Union of the group's residues, preferring labels that name the residue.

    A label from an engine that reports only chain and number (P2Rank) is
    replaced by the fully named label when another engine, or this platform's
    own parse, supplies one for the same position.
    """
    best: dict[str, str] = {}
    order: list[str] = []
    for result in group:
        for label in result.residue_labels:
            key = _match_key(label)
            if key not in best:
                best[key] = label
                order.append(key)
            elif "???" in best[key] and "???" not in label:
                best[key] = label
    return tuple(best[key] for key in order)


def _mean_centre(
    centres: Sequence[tuple[float, float, float]]
) -> tuple[float, float, float] | None:
    if not centres:
        return None
    n = len(centres)
    return (
        round(sum(c[0] for c in centres) / n, 3),
        round(sum(c[1] for c in centres) / n, 3),
        round(sum(c[2] for c in centres) / n, 3),
    )


_LABEL_KEY = re.compile(r"^([^:]+):[A-Za-z?]{0,3}(-?\d+[A-Za-z]?)$")


def _match_key(label: str) -> str:
    """Canonical key for comparing residue labels across engines.

    Engines report residues differently: this platform writes ``A:LYS745``,
    P2Rank writes ``A_745`` (no residue name), fpocket writes the name from the
    PDB it was given.  Matching therefore uses chain plus author number, which
    every engine agrees on, instead of requiring identical label text.
    """
    match = _LABEL_KEY.match(label.strip())
    if match:
        return f"{match.group(1)}:{match.group(2)}"
    return label.strip()


def _jaccard(a: Iterable[str], b: Iterable[str]) -> float:
    sa = {_match_key(x) for x in a}
    sb = {_match_key(x) for x in b}
    if not sa or not sb:
        return 0.0
    return len(sa & sb) / len(sa | sb)


def _subregion_overlap(
    labels: Sequence[str], annotation: KinaseAnnotation | None
) -> dict[str, list[str]]:
    if annotation is None or not annotation.pocket_subregions:
        return {}
    label_keys = {_match_key(label) for label in labels}
    out: dict[str, list[str]] = {}
    for name, members in annotation.pocket_subregions.items():
        shared = [m for m in members if _match_key(m) in label_keys]
        if shared:
            out[name] = shared
    return out


def _ligand_overlap(
    lining: Sequence[Residue], parsed: ParsedStructure, cutoff: float = 4.5
) -> dict[str, float]:
    """Fraction of each co-crystallised ligand's atoms contacting this pocket."""
    out: dict[str, float] = {}
    lining_atoms = [a.coord for r in lining for a in r.heavy_atoms]
    if not lining_atoms:
        return out
    for ligand in parsed.candidate_ligands:
        atoms = ligand.heavy_atoms
        if not atoms:
            continue
        contacting = sum(
            1 for a in atoms if any(_dist(a.coord, p) <= cutoff for p in lining_atoms)
        )
        if contacting:
            out[ligand.label] = round(contacting / len(atoms), 3)
    return out


def _confidence_context(
    lining: Sequence[Residue], parsed: ParsedStructure, plddt: dict[str, float] | None
) -> dict[str, Any]:
    context: dict[str, Any] = {"structure_is_predicted": parsed.b_factor_is_plddt}
    if plddt:
        values = [plddt[r.label] for r in lining if r.label in plddt]
        if values:
            context["mean_plddt"] = round(sum(values) / len(values), 2)
            context["min_plddt"] = round(min(values), 2)
            context["residues_below_70_plddt"] = sum(1 for v in values if v < 70)
    else:
        b = [r.mean_b_factor for r in lining if r.mean_b_factor is not None]
        if b:
            context["mean_b_factor"] = round(sum(b) / len(b), 2)
            context["max_b_factor"] = round(max(b), 2)
    incomplete = [r.label for r in lining if r.has_missing_side_chain]
    if incomplete:
        context["lining_residues_with_missing_side_chains"] = incomplete
    return context


def _assign_site(
    subregions: dict[str, list[str]],
    ligand_overlap: dict[str, float],
    annotation: KinaseAnnotation | None,
) -> tuple[str, str]:
    if ligand_overlap:
        best = max(ligand_overlap.items(), key=lambda kv: kv[1])
        if best[1] >= 0.5:
            return (
                "observed_ligand_site",
                f"{best[0]} occupies this pocket in the deposited model "
                f"({best[1]:.0%} of its heavy atoms in contact), which is "
                "experimental evidence that the site binds a ligand",
            )
    if not subregions:
        if annotation is None:
            return (
                "unassigned",
                "no kinase annotation available, so the pocket cannot be placed "
                "relative to the ATP site",
            )
        return (
            "unassigned",
            "the pocket does not overlap any mapped KLIFS subregion; it may be a "
            "surface cavity, a crystallographic artefact, or a genuine site "
            "outside the kinase pocket definition",
        )
    ortho = sorted(set(subregions) & _ORTHOSTERIC_SUBREGIONS)
    allo = sorted(set(subregions) & _ALLOSTERIC_SUBREGIONS)
    if ortho and len(ortho) >= len(allo):
        return (
            "orthosteric_atp_site",
            "overlaps the KLIFS ATP-site subregions " + ", ".join(ortho)
            + (f" (also touching {', '.join(allo)})" if allo else ""),
        )
    if allo:
        return (
            "allosteric_candidate",
            "overlaps " + ", ".join(allo)
            + " but not the ATP-site subregions. This makes it an allosteric "
            "candidate only: allosteric relevance requires functional evidence "
            "that this platform does not provide",
        )
    return (
        "unassigned",
        "overlaps KLIFS subregions " + ", ".join(sorted(subregions))
        + " which are neither clearly orthosteric nor clearly allosteric",
    )


def _agreement_summary(pockets: Sequence[ConsensusPocket], engines: Sequence[str]) -> dict[str, Any]:
    independent = [e for e in engines if e != "kpai-grid"]
    multi = [p.pocket_id for p in pockets if p.consensus_level == "multi_engine"]
    single = {}
    for engine in engines:
        single[engine] = [
            p.pocket_id
            for p in pockets
            if p.engines == [engine]
        ]
    top_agreement = None
    if len(independent) >= 2 and pockets:
        top = pockets[0]
        top_agreement = top.consensus_level == "multi_engine"
    return {
        "independent_engines": independent,
        "pockets_found_by_multiple_engines": multi,
        "pockets_found_by_one_engine_only": single,
        "top_ranked_pocket_has_multi_engine_support": top_agreement,
    }


def _consensus_caveats(
    consensus: PocketConsensus, parsed: ParsedStructure, annotation: KinaseAnnotation | None
) -> list[Caveat]:
    out: list[Caveat] = []

    out.append(
        Caveat(
            "ranking_is_not_relevance",
            "Pocket rank reflects each detector's ligandability model. It is not "
            "evidence that the top pocket is the biologically relevant site.",
            "info",
        )
    )

    independent = [e for e in consensus.engines_used if e != "kpai-grid"]
    if not independent:
        out.append(
            Caveat(
                "internal_detector_only",
                "No validated pocket engine was available, so only this "
                "platform's coarse internal grid scan (kpai-grid) ran. Treat the "
                "output as triage, not as a pocket prediction. Install P2Rank "
                "and/or fpocket for a defensible result.",
                "critical",
            )
        )
    elif len(independent) == 1:
        out.append(
            Caveat(
                "single_engine_only",
                f"Only {independent[0]} was available, so no cross-method "
                "consensus could be computed. Agreement between an ML predictor "
                "and a geometric detector is the platform's main pocket-level "
                "confidence signal.",
            )
        )

    if consensus.engines_unavailable:
        out.append(
            Caveat(
                "engines_unavailable",
                "Not run because they are not installed: "
                + ", ".join(consensus.engines_unavailable)
                + ". Their results are absent, not approximated.",
                "info",
            )
        )

    if annotation is None:
        out.append(
            Caveat(
                "no_kinase_context",
                "No kinase annotation was supplied, so pockets could not be "
                "classified as orthosteric or allosteric.",
                "info",
            )
        )
    elif not annotation.pocket_subregions:
        out.append(
            Caveat(
                "no_klifs_subregions",
                "KLIFS pocket subregions were unavailable, so orthosteric and "
                "allosteric assignment rests on nothing and is reported as "
                "unassigned.",
            )
        )

    if parsed.b_factor_is_plddt:
        suspect = [
            p.pocket_id
            for p in consensus.pockets
            if (p.confidence_context.get("mean_plddt") or 100) < 70
        ]
        if suspect:
            out.append(
                Caveat(
                    "pockets_in_low_confidence_regions",
                    f"Pocket(s) {', '.join(suspect)} are lined by residues with "
                    "mean pLDDT below 70 in a predicted model. Cavities in "
                    "low-confidence regions are frequently prediction artefacts.",
                    "critical",
                )
            )

    allosteric = [p.pocket_id for p in consensus.pockets if p.site_assignment == "allosteric_candidate"]
    if allosteric:
        out.append(
            Caveat(
                "allosteric_candidates_are_unconfirmed",
                f"Pocket(s) {', '.join(allosteric)} are labelled allosteric "
                "candidates on structural grounds only. Allosteric-site recall is "
                "the weakest part of this layer; absence of a candidate is not "
                "evidence that no allosteric site exists.",
            )
        )
    return out


def _dist(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2) ** 0.5
