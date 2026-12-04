"""Structure parsing, validation and the platform's internal structure model.

Biopython does the file parsing; this module turns the result into a model that
records the things that matter scientifically and are easy to lose:

* author residue numbering, **including insertion codes**;
* alternate locations, and which one was selected;
* residues present in the sequence but **missing from the model**;
* residues with missing side-chain atoms;
* non-standard and modified residues;
* metals, cofactors, candidate ligands and waters, kept separate;
* disulfide bonds;
* per-residue B-factor / pLDDT.

Nothing here silently repairs a structure.  Every problem found becomes a
caveat, and the preparation step in :mod:`kinasepocket.io.prepare` is the only
place where a structure is modified - always with a report.
"""

from __future__ import annotations

import dataclasses
import io
import warnings
from collections.abc import Iterable, Sequence
from typing import Any

from ..core.errors import InputError, StructureQualityError
from ..core.provenance import Caveat
from ..data.rcsb import CATALYTIC_METALS, COMMON_ADDITIVES, COMMON_COFACTORS
from .formats import InputKind, detect_structure_format

__all__ = [
    "Atom",
    "Residue",
    "Chain",
    "ParsedStructure",
    "parse_structure",
    "THREE_TO_ONE",
]

# Standard residues plus the modified residues most often seen in kinase
# structures.  Mapping a modified residue to its parent is annotation, not
# normalisation: the original name is always retained.
THREE_TO_ONE: dict[str, str] = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
    # selenomethionine and common modified residues
    "MSE": "M", "SEP": "S", "TPO": "T", "PTR": "Y", "CSO": "C", "CME": "C",
    "CSD": "C", "OCS": "C", "KCX": "K", "MLY": "K", "M3L": "K", "ALY": "K",
    "HIC": "H", "NEP": "H", "HIP": "H", "PCA": "E", "CGU": "E", "SEC": "U",
    "PYL": "O", "ASX": "B", "GLX": "Z", "UNK": "X",
}

_STANDARD = frozenset(
    ["ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"]
)

# Minimum heavy-atom counts for completeness checks (side chain + backbone).
_EXPECTED_HEAVY_ATOMS: dict[str, int] = {
    "ALA": 5, "ARG": 11, "ASN": 8, "ASP": 8, "CYS": 6, "GLN": 9, "GLU": 9,
    "GLY": 4, "HIS": 10, "ILE": 8, "LEU": 8, "LYS": 9, "MET": 8, "PHE": 11,
    "PRO": 7, "SER": 6, "THR": 7, "TRP": 14, "TYR": 12, "VAL": 7,
}

_WATER = frozenset({"HOH", "DOD", "WAT"})


@dataclasses.dataclass(frozen=True, slots=True)
class Atom:
    name: str
    element: str
    coord: tuple[float, float, float]
    occupancy: float
    b_factor: float
    altloc: str
    is_hydrogen: bool


@dataclasses.dataclass(slots=True)
class Residue:
    """One residue or heterogroup, with its author numbering preserved."""

    name: str
    seq_id: int
    insertion_code: str
    chain_id: str
    atoms: list[Atom]
    is_hetero: bool
    het_flag: str

    @property
    def label(self) -> str:
        """Author numbering as written, e.g. ``A:LYS745`` or ``A:GLY100A``."""
        return f"{self.chain_id}:{self.name}{self.seq_id}{self.insertion_code.strip()}"

    @property
    def one_letter(self) -> str:
        return THREE_TO_ONE.get(self.name.upper(), "X")

    @property
    def is_standard_amino_acid(self) -> bool:
        return self.name.upper() in _STANDARD

    @property
    def is_modified_amino_acid(self) -> bool:
        upper = self.name.upper()
        return upper not in _STANDARD and upper in THREE_TO_ONE and upper != "UNK"

    @property
    def is_water(self) -> bool:
        return self.name.upper() in _WATER

    @property
    def is_metal(self) -> bool:
        return self.name.upper() in CATALYTIC_METALS

    @property
    def is_cofactor(self) -> bool:
        return self.name.upper() in COMMON_COFACTORS

    @property
    def is_likely_additive(self) -> bool:
        return self.name.upper() in COMMON_ADDITIVES and not self.is_metal

    @property
    def heavy_atoms(self) -> list[Atom]:
        return [a for a in self.atoms if not a.is_hydrogen]

    @property
    def altlocs(self) -> set[str]:
        return {a.altloc for a in self.atoms if a.altloc.strip()}

    @property
    def mean_b_factor(self) -> float | None:
        heavy = self.heavy_atoms
        if not heavy:
            return None
        return sum(a.b_factor for a in heavy) / len(heavy)

    @property
    def has_missing_side_chain(self) -> bool:
        expected = _EXPECTED_HEAVY_ATOMS.get(self.name.upper())
        if expected is None:
            return False
        return len(self.heavy_atoms) < expected

    def atom(self, name: str) -> Atom | None:
        for a in self.atoms:
            if a.name.strip().upper() == name.strip().upper():
                return a
        return None

    def to_dict(self) -> dict[str, Any]:
        return {
            "label": self.label,
            "name": self.name,
            "seq_id": self.seq_id,
            "insertion_code": self.insertion_code.strip(),
            "chain_id": self.chain_id,
            "atom_count": len(self.atoms),
            "heavy_atom_count": len(self.heavy_atoms),
            "mean_b_factor": self.mean_b_factor,
            "altlocs": sorted(self.altlocs),
            "is_hetero": self.is_hetero,
        }


@dataclasses.dataclass(slots=True)
class Chain:
    """One polymer chain plus the heterogroups assigned to it."""

    chain_id: str
    polymer: list[Residue]
    heterogroups: list[Residue]
    waters: list[Residue]

    @property
    def sequence(self) -> str:
        return "".join(r.one_letter for r in self.polymer)

    @property
    def length(self) -> int:
        return len(self.polymer)

    @property
    def numbering_gaps(self) -> list[tuple[str, str, int]]:
        """Gaps in author numbering: (before, after, missing_count).

        A gap means residues are absent from the model.  It is *not* proof that
        they are absent from the protein, which is why this is reported rather
        than filled.
        """
        gaps: list[tuple[str, str, int]] = []
        for prev, nxt in zip(self.polymer, self.polymer[1:], strict=False):
            # Residues sharing a number differ only by insertion code (100,
            # 100A, 100B): that is contiguous, not a gap.  A gap between a
            # residue that carries an insertion code and the next number is
            # still a gap, so only the equal-number case is skipped.
            if nxt.seq_id == prev.seq_id:
                continue
            delta = nxt.seq_id - prev.seq_id
            if delta > 1:
                gaps.append((prev.label, nxt.label, delta - 1))
        return gaps

    def residue_by_number(self, seq_id: int, insertion_code: str = "") -> Residue | None:
        for r in self.polymer:
            if r.seq_id == seq_id and r.insertion_code.strip() == insertion_code.strip():
                return r
        return None

    def to_dict(self) -> dict[str, Any]:
        return {
            "chain_id": self.chain_id,
            "length": self.length,
            "sequence": self.sequence,
            "numbering_range": (
                [self.polymer[0].label, self.polymer[-1].label] if self.polymer else None
            ),
            "numbering_gaps": [
                {"after": a, "before": b, "missing": n} for a, b, n in self.numbering_gaps
            ],
            "heterogroups": [r.name for r in self.heterogroups],
            "water_count": len(self.waters),
        }


@dataclasses.dataclass(slots=True)
class ParsedStructure:
    """The platform's internal representation of an input structure."""

    identifier: str
    source_format: InputKind
    chains: list[Chain]
    models_present: int
    model_used: int
    header: dict[str, Any]
    caveats: list[Caveat]
    altloc_policy: str
    b_factor_is_plddt: bool

    # ----------------------------------------------------------------- lookups

    @property
    def polymer_residues(self) -> list[Residue]:
        return [r for c in self.chains for r in c.polymer]

    @property
    def heterogroups(self) -> list[Residue]:
        return [r for c in self.chains for r in c.heterogroups]

    @property
    def waters(self) -> list[Residue]:
        return [r for c in self.chains for r in c.waters]

    @property
    def metals(self) -> list[Residue]:
        return [r for r in self.heterogroups if r.is_metal]

    @property
    def cofactors(self) -> list[Residue]:
        return [r for r in self.heterogroups if r.is_cofactor]

    @property
    def candidate_ligands(self) -> list[Residue]:
        """Heterogroups that are plausibly the ligand of interest.

        Excludes waters, metals, known cofactors and common crystallisation
        additives - and single-atom groups, which are never drug-like.
        """
        out = []
        for r in self.heterogroups:
            if r.is_metal or r.is_cofactor or r.is_likely_additive or r.is_water:
                continue
            if len(r.heavy_atoms) < 6:
                continue
            out.append(r)
        return out

    def chain(self, chain_id: str) -> Chain | None:
        for c in self.chains:
            if c.chain_id == chain_id:
                return c
        return None

    @property
    def total_atoms(self) -> int:
        return sum(
            len(r.atoms)
            for c in self.chains
            for r in (*c.polymer, *c.heterogroups, *c.waters)
        )

    # -------------------------------------------------------------- assessment

    def quality_summary(self) -> dict[str, Any]:
        missing_side_chains = [r.label for r in self.polymer_residues if r.has_missing_side_chain]
        modified = [r.label for r in self.polymer_residues if r.is_modified_amino_acid]
        with_altlocs = [r.label for r in self.polymer_residues if r.altlocs]
        unknown = [r.label for r in self.polymer_residues if r.name.upper() == "UNK"]
        return {
            "chain_count": len(self.chains),
            "residue_count": len(self.polymer_residues),
            "atom_count": self.total_atoms,
            "water_count": len(self.waters),
            "heterogroup_count": len(self.heterogroups),
            "metals": [r.label for r in self.metals],
            "cofactors": [r.label for r in self.cofactors],
            "candidate_ligands": [r.label for r in self.candidate_ligands],
            "numbering_gaps": {c.chain_id: c.numbering_gaps for c in self.chains},
            "residues_with_missing_side_chain_atoms": missing_side_chains,
            "modified_residues": modified,
            "residues_with_alternate_locations": with_altlocs,
            "unknown_residues": unknown,
            "models_present": self.models_present,
            "model_used": self.model_used,
            "altloc_policy": self.altloc_policy,
            "b_factor_is_plddt": self.b_factor_is_plddt,
        }

    def disulfides(self, cutoff: float = 2.5) -> list[tuple[str, str, float]]:
        """Cys SG pairs within ``cutoff`` angstrom, as (res1, res2, distance)."""
        cys = [
            r
            for r in self.polymer_residues
            if r.name.upper() in {"CYS", "CSO", "CME"} and r.atom("SG")
        ]
        out: list[tuple[str, str, float]] = []
        for i, a in enumerate(cys):
            sg_a = a.atom("SG")
            for b in cys[i + 1 :]:
                sg_b = b.atom("SG")
                if sg_a is None or sg_b is None:
                    continue
                d = _distance(sg_a.coord, sg_b.coord)
                if d <= cutoff:
                    out.append((a.label, b.label, round(d, 2)))
        return out

    def plddt_by_residue(self) -> dict[str, float] | None:
        """Per-residue pLDDT, when the B-factor column holds pLDDT values."""
        if not self.b_factor_is_plddt:
            return None
        out: dict[str, float] = {}
        for r in self.polymer_residues:
            mean = r.mean_b_factor
            if mean is not None:
                out[r.label] = round(mean, 2)
        return out

    def to_dict(self) -> dict[str, Any]:
        return {
            "identifier": self.identifier,
            "source_format": self.source_format.value,
            "chains": [c.to_dict() for c in self.chains],
            "header": self.header,
            "quality": self.quality_summary(),
            "disulfides": [
                {"residue_1": a, "residue_2": b, "distance_a": d} for a, b, d in self.disulfides()
            ],
            "caveats": [c.to_dict() for c in self.caveats],
        }


# ---------------------------------------------------------------------- parsing


def parse_structure(
    payload: bytes | str,
    *,
    identifier: str = "input",
    filename: str | None = None,
    model: int | None = None,
    altloc_policy: str = "highest_occupancy",
    source_is_predicted: bool = False,
) -> ParsedStructure:
    """Parse a PDB or mmCIF payload into a :class:`ParsedStructure`.

    ``altloc_policy`` is recorded in the result and may be
    ``highest_occupancy`` (default) or ``first``.  No other policy is accepted,
    because an unrecorded altloc choice makes a structure irreproducible.
    """
    if altloc_policy not in {"highest_occupancy", "first"}:
        raise InputError(f"unknown altloc policy {altloc_policy!r}")

    fmt = detect_structure_format(payload, filename=filename)
    text = payload.decode("utf-8", errors="replace") if isinstance(payload, bytes) else payload

    try:
        from Bio.PDB import MMCIFParser, PDBParser
        from Bio.PDB.MMCIF2Dict import MMCIF2Dict
    except ImportError as exc:  # pragma: no cover - dependency guaranteed by env
        raise InputError(
            "Biopython is required to parse structures but is not installed"
        ) from exc

    caveats: list[Caveat] = []
    header: dict[str, Any] = {}

    with warnings.catch_warnings(record=True) as captured:
        warnings.simplefilter("always")
        if fmt is InputKind.MMCIF_FILE:
            parser = MMCIFParser(QUIET=True)
            structure = parser.get_structure(identifier, io.StringIO(text))
            try:
                cif = MMCIF2Dict(io.StringIO(text))
                header = {
                    "title": _first(cif.get("_struct.title")),
                    "method": _first(cif.get("_exptl.method")),
                    "resolution": _first(cif.get("_refine.ls_d_res_high")),
                    "entry_id": _first(cif.get("_entry.id")),
                }
            except Exception:  # noqa: BLE001 - header is optional metadata
                caveats.append(
                    Caveat("cif_header_unreadable", "mmCIF header could not be parsed.", "info")
                )
        elif fmt is InputKind.PDB_FILE:
            parser = PDBParser(QUIET=True)
            structure = parser.get_structure(identifier, io.StringIO(text))
            header = {
                "title": structure.header.get("name"),
                "method": structure.header.get("structure_method"),
                "resolution": structure.header.get("resolution"),
                "deposition_date": structure.header.get("deposition_date"),
            }
        else:
            raise InputError(
                f"{fmt.value} is not a coordinate format; use the sequence input path"
            )

        # Parser warnings are scientific information (discontinuous chains,
        # negative occupancies, duplicate atoms), so they are surfaced.
        for w in captured:
            message = str(w.message)
            caveats.append(
                Caveat("parser_warning", f"Biopython: {message}", "warning")
            )

    models = list(structure)
    if not models:
        raise StructureQualityError("the structure contains no models")
    model_index = 0 if model is None else model
    if model_index >= len(models):
        raise InputError(f"model {model_index} requested but only {len(models)} present")
    if len(models) > 1 and model is None:
        caveats.append(
            Caveat(
                "multiple_models",
                f"{len(models)} models present (e.g. an NMR ensemble); model 0 was "
                "used. Analyse other models explicitly if needed.",
                "info",
            )
        )
    chosen = models[model_index]

    chains: list[Chain] = []
    for bio_chain in chosen:
        polymer: list[Residue] = []
        hetero: list[Residue] = []
        waters: list[Residue] = []
        for bio_res in bio_chain:
            het_flag, seq_id, icode = bio_res.id
            residue = Residue(
                name=bio_res.get_resname().strip(),
                seq_id=int(seq_id),
                insertion_code=str(icode or " "),
                chain_id=str(bio_chain.id),
                atoms=_collect_atoms(bio_res, altloc_policy),
                is_hetero=bool(het_flag.strip()),
                het_flag=het_flag,
            )
            if residue.is_water:
                waters.append(residue)
            elif residue.is_standard_amino_acid or residue.is_modified_amino_acid:
                polymer.append(residue)
            else:
                hetero.append(residue)
        if polymer or hetero or waters:
            chains.append(
                Chain(chain_id=str(bio_chain.id), polymer=polymer, heterogroups=hetero, waters=waters)
            )

    if not any(c.polymer for c in chains):
        raise StructureQualityError(
            "no amino-acid residues were found; this does not appear to be a protein structure"
        )

    parsed = ParsedStructure(
        identifier=identifier,
        source_format=fmt,
        chains=chains,
        models_present=len(models),
        model_used=model_index,
        header=header,
        caveats=caveats,
        altloc_policy=altloc_policy,
        b_factor_is_plddt=_looks_like_plddt(chains) if source_is_predicted else False,
    )

    parsed.caveats.extend(_structural_caveats(parsed, source_is_predicted))
    return parsed


def _collect_atoms(bio_res: Any, altloc_policy: str) -> list[Atom]:
    """Flatten a residue's atoms, resolving alternate locations by policy."""
    by_name: dict[str, list[Any]] = {}
    for atom in bio_res.get_unpacked_list():
        by_name.setdefault(atom.get_name(), []).append(atom)

    out: list[Atom] = []
    for name, group in by_name.items():
        if len(group) == 1:
            chosen = group[0]
        elif altloc_policy == "highest_occupancy":
            chosen = max(group, key=lambda a: (a.get_occupancy() or 0.0, a.get_altloc()))
        else:
            chosen = group[0]
        element = (chosen.element or "").strip() or _guess_element(name)
        coord = tuple(float(x) for x in chosen.get_coord())
        out.append(
            Atom(
                name=name.strip(),
                element=element,
                coord=(coord[0], coord[1], coord[2]),
                occupancy=float(chosen.get_occupancy() or 0.0),
                b_factor=float(chosen.get_bfactor() or 0.0),
                altloc=str(chosen.get_altloc() or " "),
                is_hydrogen=element.upper() in {"H", "D"},
            )
        )
    return out


def _guess_element(atom_name: str) -> str:
    stripped = atom_name.strip()
    if not stripped:
        return ""
    if stripped[0].isdigit() and len(stripped) > 1:
        return stripped[1].upper()
    return stripped[0].upper()


def _looks_like_plddt(chains: Sequence[Chain]) -> bool:
    """Heuristic: AlphaFold models put pLDDT (0-100) in the B-factor column.

    Crystallographic B-factors routinely exceed 100 and are rarely uniform
    within a residue, so the test requires every value in range and at least
    some near the top of the scale.
    """
    values: list[float] = []
    for c in chains:
        for r in c.polymer:
            mean = r.mean_b_factor
            if mean is not None:
                values.append(mean)
    if len(values) < 10:
        return False
    if any(v < 0 or v > 100 for v in values):
        return False
    return max(values) > 50.0


def _structural_caveats(parsed: ParsedStructure, source_is_predicted: bool) -> list[Caveat]:
    out: list[Caveat] = []

    gaps = {c.chain_id: c.numbering_gaps for c in parsed.chains if c.numbering_gaps}
    if gaps:
        total = sum(n for v in gaps.values() for *_x, n in v)
        out.append(
            Caveat(
                "missing_residues",
                f"{total} residue(s) are absent from the model across "
                f"{len(gaps)} chain(s). Pocket shape and interaction analysis near "
                "a gap may be wrong; gaps are reported, never filled in.",
            )
        )

    incomplete = [r.label for r in parsed.polymer_residues if r.has_missing_side_chain]
    if incomplete:
        out.append(
            Caveat(
                "missing_side_chain_atoms",
                f"{len(incomplete)} residue(s) have incomplete side chains "
                f"(e.g. {', '.join(incomplete[:5])}"
                f"{'...' if len(incomplete) > 5 else ''}).",
            )
        )

    altloc = [r.label for r in parsed.polymer_residues if r.altlocs]
    if altloc:
        out.append(
            Caveat(
                "alternate_locations",
                f"{len(altloc)} residue(s) have alternate conformations; "
                f"selection policy '{parsed.altloc_policy}' was applied and is "
                "recorded with the result.",
                "info",
            )
        )

    modified = [r.label for r in parsed.polymer_residues if r.is_modified_amino_acid]
    if modified:
        out.append(
            Caveat(
                "modified_residues",
                f"{len(modified)} modified residue(s) present "
                f"({', '.join(sorted({r.split(':')[1][:3] for r in modified}))}). "
                "Original residue names are retained; phosphorylation state may "
                "affect conformation and activity.",
                "info",
            )
        )

    icodes = [r.label for r in parsed.polymer_residues if r.insertion_code.strip()]
    if icodes:
        out.append(
            Caveat(
                "insertion_codes",
                f"{len(icodes)} residue(s) use insertion codes; author numbering "
                "is preserved verbatim.",
                "info",
            )
        )

    if parsed.metals:
        out.append(
            Caveat(
                "metals_present",
                "Metal ions present: "
                + ", ".join(sorted({r.name for r in parsed.metals}))
                + ". These may be catalytically essential and are never removed "
                "automatically.",
                "info",
            )
        )

    if source_is_predicted and parsed.b_factor_is_plddt:
        plddt = parsed.plddt_by_residue() or {}
        low = [k for k, v in plddt.items() if v < 70]
        if low:
            out.append(
                Caveat(
                    "low_confidence_regions",
                    f"{len(low)} of {len(plddt)} residues have pLDDT < 70. "
                    "Geometry in those regions is unreliable and pockets found "
                    "there are likely artefacts.",
                    "critical" if len(low) > len(plddt) / 2 else "warning",
                )
            )

    return out


def _distance(a: Iterable[float], b: Iterable[float]) -> float:
    ax, ay, az = a
    bx, by, bz = b
    return ((ax - bx) ** 2 + (ay - by) ** 2 + (az - bz) ** 2) ** 0.5


def _first(value: Any) -> Any:
    if isinstance(value, (list, tuple)):
        return value[0] if value else None
    return value
