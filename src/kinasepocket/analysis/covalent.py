"""Covalent inhibitor analysis - warheads and nucleophilic sites.

**Scope, stated before anything else:** this module performs *covalent site and
warhead analysis*.  It does **not** perform covalent docking.  None of the
docking engines adopted by this platform models covalent bond formation, and
rather than approximate it, the platform says so.  See SCIENTIFIC_TOOLS_AUDIT.md
section 6.5 for the candidate approaches that were deferred.

What this module does do, and all of it is computable and useful:

* recognise electrophilic warheads in a ligand by SMARTS substructure match
  (requires RDKit);
* enumerate the nucleophilic residues of a target - cysteine, lysine, serine,
  threonine, tyrosine - with their solvent accessibility proxy and their
  position relative to the kinase pocket;
* measure the geometry between a bound ligand's warhead and nearby
  nucleophiles: distance, and whether that distance is compatible with a formed
  or forming covalent bond;
* report the resulting classification: an observed covalent bond in the
  deposited structure (experimental), a geometrically plausible target
  (prediction), or no plausible target.

Reactivity is **not** predicted.  Intrinsic cysteine reactivity depends on pKa,
local electrostatics and desolvation, which this platform does not compute; a
geometrically accessible cysteine is reported as accessible, never as reactive.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Sequence
from typing import Any

from ..core.provenance import Caveat, Evidence, Method
from ..io.structure import ParsedStructure, Residue
from .kinase import KinaseAnnotation

__all__ = [
    "WARHEAD_SMARTS",
    "NUCLEOPHILES",
    "WarheadMatch",
    "NucleophileSite",
    "CovalentAssessment",
    "find_warheads",
    "find_nucleophiles",
    "assess_covalent_potential",
]

# Electrophilic warheads used in covalent kinase inhibitors.  Each entry is
# (name, SMARTS, typical target nucleophile, reversibility).
WARHEAD_SMARTS: tuple[tuple[str, str, str, str], ...] = (
    ("acrylamide", "C=CC(=O)N", "cysteine", "irreversible"),
    ("vinyl_sulfone", "C=CS(=O)(=O)", "cysteine", "irreversible"),
    ("vinyl_sulfonamide", "C=CS(=O)(=O)N", "cysteine", "irreversible"),
    ("propiolamide", "C#CC(=O)N", "cysteine", "irreversible"),
    ("chloroacetamide", "ClCC(=O)N", "cysteine", "irreversible"),
    ("fluoroacetamide", "FCC(=O)N", "cysteine", "irreversible"),
    ("bromoacetamide", "BrCC(=O)N", "cysteine", "irreversible"),
    ("alpha_halo_ketone", "[F,Cl,Br,I]CC(=O)[#6]", "cysteine", "irreversible"),
    ("epoxide", "C1OC1", "cysteine", "irreversible"),
    ("aziridine", "C1NC1", "cysteine", "irreversible"),
    ("maleimide", "O=C1C=CC(=O)N1", "cysteine", "irreversible"),
    ("cyanoacrylamide", "N#CC(=C)C(=O)N", "cysteine", "reversible_covalent"),
    ("nitrile", "[#6]C#N", "cysteine", "reversible_covalent"),
    ("aldehyde", "[CX3H1](=O)[#6]", "serine/lysine", "reversible_covalent"),
    ("boronic_acid", "B(O)O", "serine", "reversible_covalent"),
    ("sulfonyl_fluoride", "S(=O)(=O)F", "tyrosine/lysine", "irreversible"),
    ("fluorosulfate", "OS(=O)(=O)F", "tyrosine/lysine", "irreversible"),
    ("activated_ester", "C(=O)Oc1ccccc1", "lysine/serine", "irreversible"),
    ("isothiocyanate", "N=C=S", "cysteine", "irreversible"),
    ("beta_lactam", "O=C1CCN1", "serine", "irreversible"),
)

# Nucleophilic side chains and the atom that attacks.
NUCLEOPHILES: dict[str, tuple[str, str]] = {
    "CYS": ("SG", "thiolate"),
    "LYS": ("NZ", "amine"),
    "SER": ("OG", "hydroxyl"),
    "THR": ("OG1", "hydroxyl"),
    "TYR": ("OH", "phenol"),
    "HIS": ("NE2", "imidazole"),
}

# Covalent C-S bond ~1.8 A, C-N ~1.5 A, C-O ~1.4 A.  Below this a bond is
# effectively modelled as formed in the deposited coordinates.
_BOND_FORMED_A = 2.2
# Within this distance an unbonded warhead and nucleophile are in contact and a
# covalent reaction is geometrically plausible.
_PLAUSIBLE_A = 6.0


@dataclasses.dataclass(frozen=True, slots=True)
class WarheadMatch:
    """One electrophilic group found in a ligand."""

    name: str
    smarts: str
    typical_nucleophile: str
    reversibility: str
    atom_indices: tuple[int, ...]
    electrophilic_atom_index: int | None

    def to_dict(self) -> dict[str, Any]:
        return dataclasses.asdict(self)


@dataclasses.dataclass(frozen=True, slots=True)
class NucleophileSite:
    """A nucleophilic residue in the target."""

    residue_label: str
    residue_type: str
    attacking_atom: str
    chemistry: str
    neighbour_heavy_atom_count: int
    """Heavy atoms within 8 A of the attacking atom: a burial proxy, since no
    SASA engine is required for this module."""
    klifs_subregion: str | None
    in_pocket: bool

    @property
    def burial_proxy(self) -> str:
        if self.neighbour_heavy_atom_count >= 70:
            return "buried"
        if self.neighbour_heavy_atom_count >= 40:
            return "partially_buried"
        return "exposed"

    def to_dict(self) -> dict[str, Any]:
        d = dataclasses.asdict(self)
        d["burial_proxy"] = self.burial_proxy
        return d


@dataclasses.dataclass(slots=True)
class CovalentAssessment:
    """The covalent picture for one structure, and one ligand if present."""

    ligand_label: str | None
    warheads: list[WarheadMatch]
    nucleophiles: list[NucleophileSite]
    contacts: list[dict[str, Any]]
    classification: str
    basis: str
    rdkit_available: bool

    def to_dict(self) -> dict[str, Any]:
        return {
            "ligand_label": self.ligand_label,
            "warheads": [w.to_dict() for w in self.warheads],
            "nucleophile_count": len(self.nucleophiles),
            "nucleophiles": [n.to_dict() for n in self.nucleophiles],
            "warhead_nucleophile_contacts": self.contacts,
            "classification": self.classification,
            "basis": self.basis,
            "rdkit_available": self.rdkit_available,
            "scope_note": (
                "Covalent site and warhead analysis only. This platform does not "
                "perform covalent docking, and does not predict intrinsic "
                "nucleophile reactivity (pKa, electrostatics, desolvation)."
            ),
        }


# ------------------------------------------------------------------- warheads


def find_warheads(smiles: str) -> Evidence[tuple[WarheadMatch, ...]]:
    """Match known warhead SMARTS against a ligand SMILES.

    Requires RDKit.  When RDKit is missing the result is insufficient
    evidence - not an empty list, which would read as "no warheads found".
    """
    try:
        from rdkit import Chem, RDLogger

        RDLogger.DisableLog("rdApp.*")
    except ImportError:
        return Evidence.insufficient(
            "RDKit is not installed, so ligand substructure analysis cannot run",
            code="rdkit_unavailable",
        )

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return Evidence.insufficient(
            f"RDKit could not parse the ligand SMILES {smiles[:60]!r}",
            code="ligand_unparseable",
        )

    matches: list[WarheadMatch] = []
    for name, smarts, nucleophile, reversibility in WARHEAD_SMARTS:
        pattern = Chem.MolFromSmarts(smarts)
        if pattern is None:
            continue
        for hit in mol.GetSubstructMatches(pattern):
            matches.append(
                WarheadMatch(
                    name=name,
                    smarts=smarts,
                    typical_nucleophile=nucleophile,
                    reversibility=reversibility,
                    atom_indices=tuple(int(i) for i in hit),
                    electrophilic_atom_index=int(hit[0]) if hit else None,
                )
            )

    method = Method(
        algorithm="kinasepocket.analysis.covalent.find_warheads",
        parameters={"patterns": {name: smarts for name, smarts, _n, _r in WARHEAD_SMARTS}},
    )
    evidence = Evidence.predicted(tuple(matches), method)
    if not matches:
        evidence = evidence.with_caveat(
            Caveat(
                "no_warhead_matched",
                "No warhead in the platform's pattern set matched this ligand. "
                "The set is not exhaustive, so this is not proof that the "
                "compound is non-covalent.",
                "info",
            )
        )
    else:
        evidence = evidence.with_caveat(
            Caveat(
                "warhead_is_substructure_only",
                "A warhead substructure match indicates electrophilic potential. "
                "It does not establish that the group is reactive in this "
                "molecular context, nor that it will label this target.",
            )
        )
    return evidence


# ---------------------------------------------------------------- nucleophiles


def find_nucleophiles(
    parsed: ParsedStructure,
    *,
    chain_id: str | None = None,
    kinase: Evidence[KinaseAnnotation] | None = None,
    pocket_residue_labels: Sequence[str] = (),
    residue_types: Sequence[str] = ("CYS",),
) -> Evidence[tuple[NucleophileSite, ...]]:
    """Enumerate nucleophilic residues, with burial proxy and pocket context.

    Defaults to cysteine only, which is the residue that matters for the large
    majority of covalent kinase inhibitors; pass more types to widen the scan.
    """
    wanted = {t.upper() for t in residue_types}
    unknown = wanted - set(NUCLEOPHILES)
    if unknown:
        return Evidence.insufficient(
            f"unsupported nucleophile type(s): {sorted(unknown)}",
            code="unsupported_nucleophile",
        )

    annotation = kinase.value if kinase is not None and kinase.is_known else None
    subregion_of: dict[str, str] = {}
    if annotation and annotation.pocket_subregions:
        for name, labels in annotation.pocket_subregions.items():
            for label in labels:
                subregion_of[label] = name

    pocket_set = set(pocket_residue_labels)
    all_heavy = [
        a.coord
        for c in parsed.chains
        for r in (*c.polymer, *c.heterogroups)
        for a in r.heavy_atoms
    ]

    sites: list[NucleophileSite] = []
    for chain in parsed.chains:
        if chain_id is not None and chain.chain_id != chain_id:
            continue
        for residue in chain.polymer:
            name = residue.name.upper()
            if name not in wanted:
                continue
            atom_name, chemistry = NUCLEOPHILES[name]
            atom = residue.atom(atom_name)
            if atom is None:
                continue
            neighbours = sum(1 for coord in all_heavy if _dist(coord, atom.coord) <= 8.0)
            sites.append(
                NucleophileSite(
                    residue_label=residue.label,
                    residue_type=name,
                    attacking_atom=atom_name,
                    chemistry=chemistry,
                    neighbour_heavy_atom_count=neighbours,
                    klifs_subregion=subregion_of.get(residue.label),
                    in_pocket=residue.label in pocket_set,
                )
            )

    method = Method(
        algorithm="kinasepocket.analysis.covalent.find_nucleophiles",
        parameters={
            "residue_types": sorted(wanted),
            "burial_proxy": "heavy atoms within 8 A of the attacking atom",
            "burial_thresholds": {"buried": 70, "partially_buried": 40},
        },
    )
    if not sites:
        return Evidence.insufficient(
            f"no {', '.join(sorted(wanted))} residue with a modelled attacking atom "
            "was found in the selected chain",
            code="no_nucleophile_found",
            method=method,
        )
    evidence = Evidence.experimental(
        tuple(sites),
        source=dataclasses.replace(
            __import__("kinasepocket.core", fromlist=["Source"]).Source(
                name="input structure", identifier=parsed.identifier
            )
        ),
    )
    evidence = dataclasses.replace(evidence, method=method)
    evidence = evidence.with_caveat(
        Caveat(
            "burial_is_a_proxy",
            "Burial is a heavy-atom count, not a solvent-accessible surface "
            "area. Install FreeSASA for a proper accessibility calculation.",
            "info",
        )
    )
    evidence = evidence.with_caveat(
        Caveat(
            "reactivity_not_predicted",
            "Accessibility is reported; intrinsic reactivity (thiol pKa, local "
            "electrostatics, desolvation) is not computed and must not be "
            "inferred from accessibility alone.",
        )
    )
    return evidence


# ------------------------------------------------------------------ assessment


def assess_covalent_potential(
    parsed: ParsedStructure,
    *,
    ligand_label: str | None = None,
    ligand_smiles: str | None = None,
    chain_id: str | None = None,
    kinase: Evidence[KinaseAnnotation] | None = None,
    pocket_residue_labels: Sequence[str] = (),
) -> Evidence[CovalentAssessment]:
    """Combine warhead and nucleophile analysis into one assessment."""
    warhead_evidence = (
        find_warheads(ligand_smiles) if ligand_smiles else None
    )
    nucleophile_evidence = find_nucleophiles(
        parsed,
        chain_id=chain_id,
        kinase=kinase,
        pocket_residue_labels=pocket_residue_labels,
    )

    warheads = list(warhead_evidence.value) if warhead_evidence and warhead_evidence.is_known else []
    nucleophiles = (
        list(nucleophile_evidence.value) if nucleophile_evidence.is_known else []
    )

    ligand: Residue | None = None
    if ligand_label:
        for candidate in parsed.heterogroups:
            if candidate.label == ligand_label or candidate.name.upper() == ligand_label.upper():
                ligand = candidate
                break
    elif parsed.candidate_ligands:
        ligand = parsed.candidate_ligands[0]

    contacts: list[dict[str, Any]] = []
    formed = False
    if ligand is not None:
        for site in nucleophiles:
            residue = _residue_by_label(parsed, site.residue_label)
            if residue is None:
                continue
            atom = residue.atom(site.attacking_atom)
            if atom is None:
                continue
            closest = None
            for ligand_atom in ligand.heavy_atoms:
                d = _dist(atom.coord, ligand_atom.coord)
                if closest is None or d < closest[0]:
                    closest = (d, ligand_atom.name, ligand_atom.element)
            if closest is None or closest[0] > _PLAUSIBLE_A:
                continue
            distance, atom_name, element = closest
            bonded = distance <= _BOND_FORMED_A
            formed = formed or bonded
            contacts.append(
                {
                    "nucleophile": site.residue_label,
                    "attacking_atom": site.attacking_atom,
                    "ligand_atom": atom_name,
                    "ligand_atom_element": element,
                    "distance_a": round(distance, 2),
                    "bond_appears_formed": bonded,
                    "klifs_subregion": site.klifs_subregion,
                    "interpretation": (
                        "distance is consistent with a covalent bond modelled in "
                        "the deposited coordinates"
                        if bonded
                        else "in contact but not bonded in this model; a covalent "
                        "reaction is geometrically plausible"
                    ),
                }
            )

    contacts.sort(key=lambda c: c["distance_a"])

    classification, basis = _classify(
        ligand=ligand,
        warheads=warheads,
        contacts=contacts,
        formed=formed,
        has_nucleophiles=bool(nucleophiles),
        smiles_given=bool(ligand_smiles),
    )

    assessment = CovalentAssessment(
        ligand_label=ligand.label if ligand else None,
        warheads=warheads,
        nucleophiles=nucleophiles,
        contacts=contacts,
        classification=classification,
        basis=basis,
        rdkit_available=not (
            warhead_evidence is not None
            and not warhead_evidence.is_known
            and any(c.code == "rdkit_unavailable" for c in warhead_evidence.caveats)
        ),
    )

    method = Method(
        algorithm="kinasepocket.analysis.covalent.assess_covalent_potential",
        parameters={
            "bond_formed_threshold_a": _BOND_FORMED_A,
            "plausible_contact_threshold_a": _PLAUSIBLE_A,
            "ligand_smiles_supplied": bool(ligand_smiles),
        },
    )
    evidence = Evidence.predicted(assessment, method)
    evidence = evidence.with_caveat(
        Caveat(
            "no_covalent_docking",
            "This platform does not perform covalent docking. Nothing here "
            "predicts a covalent binding pose or a labelling rate.",
            "info",
        )
    )
    for upstream in (warhead_evidence, nucleophile_evidence):
        if upstream is not None:
            for caveat in upstream.caveats:
                evidence = evidence.with_caveat(caveat)
    return evidence


def _classify(
    *,
    ligand: Residue | None,
    warheads: Sequence[WarheadMatch],
    contacts: Sequence[dict[str, Any]],
    formed: bool,
    has_nucleophiles: bool,
    smiles_given: bool,
) -> tuple[str, str]:
    if formed:
        nearest = contacts[0]
        return (
            "covalent_bond_observed_in_model",
            f"{nearest['ligand_atom']} of {ligand.label if ligand else 'the ligand'} is "
            f"{nearest['distance_a']} A from {nearest['nucleophile']}:"
            f"{nearest['attacking_atom']}, which is bond-length distance. This is an "
            "observation of the deposited coordinates, not a prediction. Confirm "
            "against the deposition's own LINK records before publishing.",
        )
    if warheads and contacts:
        nearest = contacts[0]
        names = ", ".join(sorted({w.name for w in warheads}))
        return (
            "covalent_target_geometrically_plausible",
            f"Ligand carries {names}, and {nearest['nucleophile']} lies "
            f"{nearest['distance_a']} A away. The geometry is compatible with "
            "covalent engagement; reactivity was not assessed.",
        )
    if warheads and not contacts:
        return (
            "warhead_present_no_nucleophile_in_range",
            "The ligand carries an electrophilic warhead but no nucleophilic "
            f"residue lies within {_PLAUSIBLE_A} A of it in this structure.",
        )
    if not smiles_given and has_nucleophiles:
        return (
            "nucleophile_sites_enumerated",
            "No ligand SMILES was supplied, so no warhead analysis was possible. "
            "Accessible nucleophilic residues are listed for targeting purposes.",
        )
    if not has_nucleophiles:
        return (
            "no_nucleophile_found",
            "No nucleophilic residue with a modelled attacking atom was found, so "
            "no covalent target could be identified in this structure.",
        )
    return (
        "no_covalent_evidence",
        "Neither a warhead match nor a nucleophile contact was established.",
    )


def _residue_by_label(parsed: ParsedStructure, label: str) -> Residue | None:
    for residue in parsed.polymer_residues:
        if residue.label == label:
            return residue
    return None


def _dist(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2) ** 0.5
