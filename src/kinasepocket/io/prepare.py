"""Structure preparation, with a full report of every change made.

Preparation is the one place in the platform that modifies a structure, and it
is therefore the place with the strictest reporting duty.  The rules:

* Nothing biologically important is removed by default.  Catalytic metals,
  known cofactors and candidate ligands are **kept** unless a mode explicitly
  removes them, and water retention is user-controlled.
* Every removed, retained and renamed component is listed in the report.
* Protonation is **not** performed here and is never silently assumed.  When a
  mode requires it, the method is recorded, and if no protonation engine is
  available the output is marked as un-protonated rather than pretending.
* Metal coordination is characterised, not parameterised: identity,
  coordinating residues, distances and an approximate geometry label, with the
  measurement method recorded.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Iterable, Sequence
from enum import Enum
from typing import Any

from ..core.provenance import Caveat, Evidence, Method, utc_now
from .structure import ParsedStructure, Residue

__all__ = [
    "PreparationMode",
    "WaterPolicy",
    "PreparationRequest",
    "MetalSite",
    "PreparationReport",
    "prepare_structure",
    "write_pdb",
]


class PreparationMode(str, Enum):
    """The configurable preparation modes required by the specification."""

    ORIGINAL = "original"
    """Unmodified experimental or predicted coordinates."""

    PROTEIN_ONLY = "protein_only"
    """Polymer chains alone.  Removes every heterogroup - including metals -
    and is therefore wrong for catalytic analysis; flagged as such."""

    PROTEIN_WITH_COFACTORS = "protein_with_cofactors"
    """Polymer plus metals and recognised cofactors.  The default."""

    PROTEIN_WITH_SELECTED_LIGANDS = "protein_with_selected_ligands"
    """Polymer plus explicitly named heterogroups."""

    DOCKING_RECEPTOR = "docking_receptor"
    """Receptor for docking: polymer plus metals and cofactors, candidate
    ligands removed so the site is empty, waters removed unless retained."""

    MD_READY = "md_ready"
    """Polymer plus metals, cofactors and ligands, waters retained by default.
    Force-field parameterisation is out of scope here and is reported as a gap."""


class WaterPolicy(str, Enum):
    REMOVE_ALL = "remove_all"
    KEEP_ALL = "keep_all"
    KEEP_NEAR_SITE = "keep_near_site"
    """Keep waters within a cutoff of a named ligand or site; structural waters
    in a binding site often mediate real interactions."""


@dataclasses.dataclass(slots=True)
class PreparationRequest:
    mode: PreparationMode = PreparationMode.PROTEIN_WITH_COFACTORS
    water_policy: WaterPolicy = WaterPolicy.REMOVE_ALL
    water_cutoff_a: float = 5.0
    keep_chains: tuple[str, ...] | None = None
    keep_heterogroups: tuple[str, ...] = ()
    """Residue names (e.g. ``('03P', 'MG')``) to retain explicitly."""
    remove_heterogroups: tuple[str, ...] = ()
    reference_ligand: str | None = None
    """Residue label or name used as the centre for ``KEEP_NEAR_SITE``."""
    keep_hydrogens: bool = False

    def to_dict(self) -> dict[str, Any]:
        d = dataclasses.asdict(self)
        d["mode"] = self.mode.value
        d["water_policy"] = self.water_policy.value
        return d


@dataclasses.dataclass(frozen=True, slots=True)
class MetalSite:
    """A metal ion and the atoms coordinating it."""

    metal: str
    element: str
    coordinating_atoms: tuple[tuple[str, str, float], ...]
    """(residue label, atom name, distance in angstrom)."""
    coordination_number: int
    geometry: str
    geometry_is_assessed: bool

    def to_dict(self) -> dict[str, Any]:
        return {
            "metal": self.metal,
            "element": self.element,
            "coordination_number": self.coordination_number,
            "geometry": self.geometry,
            "geometry_is_assessed": self.geometry_is_assessed,
            "coordinating_atoms": [
                {"residue": r, "atom": a, "distance_a": d} for r, a, d in self.coordinating_atoms
            ],
        }


@dataclasses.dataclass(slots=True)
class PreparationReport:
    """Everything that happened during preparation."""

    mode: str
    water_policy: str
    prepared_at: str
    original: dict[str, Any]
    prepared: dict[str, Any]
    retained_chains: list[str]
    removed_chains: list[str]
    retained_heterogroups: list[str]
    removed_heterogroups: list[str]
    retained_waters: int
    removed_waters: int
    retained_metals: list[str]
    removed_metals: list[str]
    hydrogens_removed: int
    protonation_method: str
    metal_sites: list[MetalSite]
    disulfides: list[dict[str, Any]]
    warnings: list[Caveat]
    parameters: dict[str, Any]

    def to_dict(self) -> dict[str, Any]:
        return {
            "mode": self.mode,
            "water_policy": self.water_policy,
            "prepared_at": self.prepared_at,
            "original_structure": self.original,
            "prepared_structure": self.prepared,
            "chains": {"retained": self.retained_chains, "removed": self.removed_chains},
            "heterogroups": {
                "retained": self.retained_heterogroups,
                "removed": self.removed_heterogroups,
            },
            "waters": {"retained": self.retained_waters, "removed": self.removed_waters},
            "metals": {"retained": self.retained_metals, "removed": self.removed_metals},
            "hydrogens_removed": self.hydrogens_removed,
            "protonation_method": self.protonation_method,
            "metal_sites": [m.to_dict() for m in self.metal_sites],
            "disulfides": self.disulfides,
            "warnings": [c.to_dict() for c in self.warnings],
            "parameters": self.parameters,
        }


# --------------------------------------------------------------------- the step


def prepare_structure(
    parsed: ParsedStructure, request: PreparationRequest | None = None
) -> tuple[ParsedStructure, Evidence[PreparationReport]]:
    """Apply a preparation mode and return the new structure plus its report."""
    req = request or PreparationRequest()
    warnings_: list[Caveat] = []
    original_summary = parsed.quality_summary()

    keep_chain_ids = set(req.keep_chains) if req.keep_chains else {c.chain_id for c in parsed.chains}
    unknown_chains = keep_chain_ids - {c.chain_id for c in parsed.chains}
    if unknown_chains:
        warnings_.append(
            Caveat(
                "unknown_chain_requested",
                f"Requested chain(s) not present and ignored: {sorted(unknown_chains)}",
            )
        )
        keep_chain_ids &= {c.chain_id for c in parsed.chains}

    # Metal coordination is characterised on the ORIGINAL structure, before
    # anything is removed, so the description is of the deposited state.
    metal_sites = [_describe_metal_site(parsed, metal) for metal in parsed.metals]

    keep_names = {n.upper() for n in req.keep_heterogroups}
    drop_names = {n.upper() for n in req.remove_heterogroups}

    retained_het: list[str] = []
    removed_het: list[str] = []
    retained_metals: list[str] = []
    removed_metals: list[str] = []
    retained_waters = 0
    removed_waters = 0
    hydrogens_removed = 0

    water_centres = _water_centres(parsed, req)

    new_chains = []
    for chain in parsed.chains:
        if chain.chain_id not in keep_chain_ids:
            continue
        dropped_h: list[str] = []
        polymer = [_filter_hydrogens(r, req, dropped_h) for r in chain.polymer]
        hydrogens_removed += len(dropped_h)

        hetero: list[Residue] = []
        for res in chain.heterogroups:
            decision = _keep_heterogroup(res, req.mode, keep_names, drop_names)
            if decision:
                hetero.append(res)
                (retained_metals if res.is_metal else retained_het).append(res.label)
            else:
                (removed_metals if res.is_metal else removed_het).append(res.label)

        waters: list[Residue] = []
        for water in chain.waters:
            if _keep_water(water, req, water_centres):
                waters.append(water)
                retained_waters += 1
            else:
                removed_waters += 1

        new_chains.append(
            dataclasses.replace(chain, polymer=polymer, heterogroups=hetero, waters=waters)
        )

    prepared = dataclasses.replace(
        parsed,
        chains=new_chains,
        caveats=list(parsed.caveats),
    )

    # ------------------------------------------------------- mode-specific warnings
    if req.mode is PreparationMode.PROTEIN_ONLY and (removed_metals or parsed.cofactors):
        warnings_.append(
            Caveat(
                "catalytic_components_removed",
                "protein_only mode removed "
                + ", ".join(
                    sorted({label.split(":")[1][:3] for label in removed_metals})
                    or ["cofactors"]
                )
                + ". Catalytic geometry, metal-dependent binding and ATP-site "
                "analysis are invalid on this structure.",
                "critical",
            )
        )
    if req.mode is PreparationMode.DOCKING_RECEPTOR:
        warnings_.append(
            Caveat(
                "receptor_not_protonated",
                "Docking receptors require protonation and atom typing (e.g. via "
                "Meeko). That step is performed by the docking adapter, not here; "
                "this structure is not yet protonated.",
                "info",
            )
        )
        if removed_het:
            warnings_.append(
                Caveat(
                    "ligands_removed_for_docking",
                    "Candidate ligand(s) removed to free the site: "
                    + ", ".join(removed_het)
                    + ". Re-docking against this receptor is a self-docking "
                    "control, not an independent prediction.",
                    "info",
                )
            )
    if req.mode is PreparationMode.MD_READY:
        warnings_.append(
            Caveat(
                "md_parameters_not_assigned",
                "No force field, protonation state or metal parameters have been "
                "assigned. Metal centres in particular require method-specific "
                "parameterisation that this platform does not perform.",
                "warning",
            )
        )
    if not prepared.polymer_residues:
        warnings_.append(
            Caveat("empty_after_preparation", "No polymer residues remain.", "critical")
        )

    report = PreparationReport(
        mode=req.mode.value,
        water_policy=req.water_policy.value,
        prepared_at=utc_now(),
        original=original_summary,
        prepared=prepared.quality_summary(),
        retained_chains=sorted(keep_chain_ids),
        removed_chains=sorted({c.chain_id for c in parsed.chains} - keep_chain_ids),
        retained_heterogroups=retained_het,
        removed_heterogroups=removed_het,
        retained_waters=retained_waters,
        removed_waters=removed_waters,
        retained_metals=retained_metals,
        removed_metals=removed_metals,
        hydrogens_removed=hydrogens_removed,
        protonation_method="none (not performed at this stage)",
        metal_sites=metal_sites,
        disulfides=[
            {"residue_1": a, "residue_2": b, "distance_a": d} for a, b, d in parsed.disulfides()
        ],
        warnings=warnings_,
        parameters=req.to_dict(),
    )

    # The report describes a transformation this platform performed, so it is a
    # computational product, not an observation - even though the coordinates it
    # describes may be experimental.
    evidence = Evidence.predicted(
        report,
        Method(algorithm="kinasepocket.io.prepare", parameters=req.to_dict()),
    )
    for caveat in warnings_:
        evidence = evidence.with_caveat(caveat)
    return prepared, evidence


# --------------------------------------------------------------------- helpers


def _keep_heterogroup(
    res: Residue, mode: PreparationMode, keep_names: set[str], drop_names: set[str]
) -> bool:
    name = res.name.upper()
    if name in drop_names:
        return False
    if name in keep_names:
        return True
    if mode is PreparationMode.ORIGINAL:
        return True
    if mode is PreparationMode.PROTEIN_ONLY:
        return False
    if mode in (PreparationMode.PROTEIN_WITH_COFACTORS, PreparationMode.DOCKING_RECEPTOR):
        return res.is_metal or res.is_cofactor
    if mode is PreparationMode.PROTEIN_WITH_SELECTED_LIGANDS:
        return res.is_metal or res.is_cofactor
    if mode is PreparationMode.MD_READY:
        return not res.is_likely_additive
    return True


def _keep_water(res: Residue, req: PreparationRequest, centres: Sequence[tuple[float, float, float]]) -> bool:
    if req.water_policy is WaterPolicy.KEEP_ALL:
        return True
    if req.water_policy is WaterPolicy.REMOVE_ALL:
        return False
    if not centres:
        return False
    for atom in res.atoms:
        for centre in centres:
            if _dist(atom.coord, centre) <= req.water_cutoff_a:
                return True
    return False


def _water_centres(
    parsed: ParsedStructure, req: PreparationRequest
) -> list[tuple[float, float, float]]:
    if req.water_policy is not WaterPolicy.KEEP_NEAR_SITE:
        return []
    targets: list[Residue] = []
    ref = (req.reference_ligand or "").upper()
    for res in parsed.heterogroups:
        if not ref:
            if res in parsed.candidate_ligands or res.is_metal:
                targets.append(res)
        elif res.label.upper() == ref or res.name.upper() == ref:
            targets.append(res)
    return [a.coord for res in targets for a in res.heavy_atoms]


def _filter_hydrogens(res: Residue, req: PreparationRequest, removed: list[str]) -> Residue:
    if req.keep_hydrogens:
        return res
    kept = [a for a in res.atoms if not a.is_hydrogen]
    removed.extend(a.name for a in res.atoms if a.is_hydrogen)
    if len(kept) == len(res.atoms):
        return res
    return dataclasses.replace(res, atoms=kept)


def _describe_metal_site(
    parsed: ParsedStructure, metal: Residue, cutoff: float = 2.8
) -> MetalSite:
    """Characterise a metal's coordination sphere by distance.

    Only distances are measured.  Geometry is labelled from the coordination
    number and is explicitly marked as an approximation: proper assignment
    requires angle analysis that depends on coordinate quality.
    """
    metal_atom = metal.heavy_atoms[0] if metal.heavy_atoms else None
    contacts: list[tuple[str, str, float]] = []
    if metal_atom is not None:
        donors = {"O", "N", "S", "SE"}
        for res in (*parsed.polymer_residues, *parsed.heterogroups, *parsed.waters):
            if res is metal:
                continue
            for atom in res.heavy_atoms:
                if atom.element.upper() not in donors:
                    continue
                d = _dist(atom.coord, metal_atom.coord)
                if d <= cutoff:
                    contacts.append((res.label, atom.name, round(d, 2)))
    contacts.sort(key=lambda c: c[2])
    n = len(contacts)
    geometry = {
        0: "no donors within cutoff",
        1: "mono-coordinate (likely incomplete model)",
        2: "linear or incomplete",
        3: "trigonal or incomplete",
        4: "tetrahedral or square-planar",
        5: "trigonal-bipyramidal or square-pyramidal",
        6: "octahedral",
    }.get(n, f"{n}-coordinate")
    return MetalSite(
        metal=metal.label,
        element=metal.name.upper(),
        coordinating_atoms=tuple(contacts),
        coordination_number=n,
        geometry=geometry,
        geometry_is_assessed=False,
    )


def _dist(a: Iterable[float], b: Iterable[float]) -> float:
    ax, ay, az = a
    bx, by, bz = b
    return ((ax - bx) ** 2 + (ay - by) ** 2 + (az - bz) ** 2) ** 0.5


# ------------------------------------------------------------------- PDB output


def write_pdb(parsed: ParsedStructure, *, include_waters: bool = True) -> str:
    """Serialise a structure to PDB format, preserving author numbering.

    Written by hand rather than via Biopython's writer so that insertion codes,
    original residue names and element columns survive exactly; engine adapters
    depend on numbering being unchanged in order to map results back.
    """
    lines: list[str] = ["REMARK   1 WRITTEN BY KinasePocketAI - author numbering preserved"]
    serial = 1
    for chain in parsed.chains:
        groups: list[tuple[list[Residue], bool]] = [(chain.polymer, False), (chain.heterogroups, True)]
        if include_waters:
            groups.append((chain.waters, True))
        for residues, hetero in groups:
            for res in residues:
                for atom in res.atoms:
                    record = "HETATM" if hetero else "ATOM  "
                    name = atom.name
                    atom_name = f" {name:<3}" if len(name) < 4 else name
                    lines.append(
                        f"{record}{serial:>5} {atom_name:<4}{'':1}{res.name:>3} "
                        f"{chain.chain_id:1}{res.seq_id:>4}{res.insertion_code[:1] or ' '}   "
                        f"{atom.coord[0]:>8.3f}{atom.coord[1]:>8.3f}{atom.coord[2]:>8.3f}"
                        f"{atom.occupancy:>6.2f}{atom.b_factor:>6.2f}          "
                        f"{atom.element:>2}"
                    )
                    serial += 1
        if chain.polymer:
            lines.append(f"TER   {serial:>5}")
            serial += 1
    lines.append("END")
    return "\n".join(lines) + "\n"
