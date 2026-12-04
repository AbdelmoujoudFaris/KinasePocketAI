"""Mutation and resistance analysis.

Resistance to kinase inhibitors is overwhelmingly structural: a substitution at
a position that lines the inhibitor site changes the shape, the sterics or the
hydrogen-bonding of that site.  This module reasons about that structurally, in
the structure's own numbering, and says exactly what kind of evidence each
conclusion rests on.

What it does:

* classify a substitution by **where** it sits - gatekeeper, hinge, DFG,
  glycine-rich loop, alphaC, solvent front, catalytic loop - using the KLIFS
  pocket mapping when available;
* describe the **physicochemical change** (volume, hydrophobicity, charge,
  hydrogen-bonding capacity) from tabulated residue properties;
* report whether the mutated position **contacts a bound ligand** in the
  structure, which is an observation;
* combine those into a mechanistic hypothesis with an explicit confidence
  statement.

What it does not do:

* It does not predict a fold-change in IC50 or a clinical outcome.
* It does not claim a mutation causes resistance.  Position-based reasoning
  explains *how* a substitution could affect binding; whether it does is a
  measurement.
* It carries no hard-coded list of "known resistance mutations" presented as
  predictions.  Where a UniProt variant annotation exists it is reported as the
  database annotation it is.
"""

from __future__ import annotations

import dataclasses
import re
from collections.abc import Sequence
from typing import Any

from ..core.provenance import Caveat, Evidence, Method
from ..data.uniprot import UniProtRecord
from ..io.structure import ParsedStructure, Residue
from .kinase import KinaseAnnotation

__all__ = [
    "RESIDUE_PROPERTIES",
    "Substitution",
    "MutationAssessment",
    "parse_substitution",
    "assess_mutation",
]

# van der Waals volume (A^3), Kyte-Doolittle hydropathy, formal charge at pH 7,
# hydrogen-bond donor count, acceptor count, aromatic flag.
RESIDUE_PROPERTIES: dict[str, dict[str, float | bool]] = {
    "ALA": {"volume": 88.6, "hydropathy": 1.8, "charge": 0, "donors": 0, "acceptors": 0, "aromatic": False},
    "ARG": {"volume": 173.4, "hydropathy": -4.5, "charge": 1, "donors": 5, "acceptors": 0, "aromatic": False},
    "ASN": {"volume": 114.1, "hydropathy": -3.5, "charge": 0, "donors": 2, "acceptors": 2, "aromatic": False},
    "ASP": {"volume": 111.1, "hydropathy": -3.5, "charge": -1, "donors": 0, "acceptors": 4, "aromatic": False},
    "CYS": {"volume": 108.5, "hydropathy": 2.5, "charge": 0, "donors": 1, "acceptors": 0, "aromatic": False},
    "GLN": {"volume": 143.8, "hydropathy": -3.5, "charge": 0, "donors": 2, "acceptors": 2, "aromatic": False},
    "GLU": {"volume": 138.4, "hydropathy": -3.5, "charge": -1, "donors": 0, "acceptors": 4, "aromatic": False},
    "GLY": {"volume": 60.1, "hydropathy": -0.4, "charge": 0, "donors": 0, "acceptors": 0, "aromatic": False},
    "HIS": {"volume": 153.2, "hydropathy": -3.2, "charge": 0.1, "donors": 1, "acceptors": 1, "aromatic": True},
    "ILE": {"volume": 166.7, "hydropathy": 4.5, "charge": 0, "donors": 0, "acceptors": 0, "aromatic": False},
    "LEU": {"volume": 166.7, "hydropathy": 3.8, "charge": 0, "donors": 0, "acceptors": 0, "aromatic": False},
    "LYS": {"volume": 168.6, "hydropathy": -3.9, "charge": 1, "donors": 3, "acceptors": 0, "aromatic": False},
    "MET": {"volume": 162.9, "hydropathy": 1.9, "charge": 0, "donors": 0, "acceptors": 1, "aromatic": False},
    "PHE": {"volume": 189.9, "hydropathy": 2.8, "charge": 0, "donors": 0, "acceptors": 0, "aromatic": True},
    "PRO": {"volume": 112.7, "hydropathy": -1.6, "charge": 0, "donors": 0, "acceptors": 0, "aromatic": False},
    "SER": {"volume": 89.0, "hydropathy": -0.8, "charge": 0, "donors": 1, "acceptors": 2, "aromatic": False},
    "THR": {"volume": 116.1, "hydropathy": -0.7, "charge": 0, "donors": 1, "acceptors": 2, "aromatic": False},
    "TRP": {"volume": 227.8, "hydropathy": -0.9, "charge": 0, "donors": 1, "acceptors": 0, "aromatic": True},
    "TYR": {"volume": 193.6, "hydropathy": -1.3, "charge": 0, "donors": 1, "acceptors": 1, "aromatic": True},
    "VAL": {"volume": 140.0, "hydropathy": 4.2, "charge": 0, "donors": 0, "acceptors": 0, "aromatic": False},
}

_ONE_TO_THREE = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN",
    "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS",
    "M": "MET", "F": "PHE", "P": "PRO", "S": "SER", "T": "THR", "W": "TRP",
    "Y": "TYR", "V": "VAL",
}

# Structural roles, and what a substitution there can mechanistically do.
_ROLE_MECHANISM: dict[str, str] = {
    "GK": (
        "the gatekeeper controls access to the hydrophobic back pocket; a larger "
        "side chain here sterically blocks type-I and type-II inhibitors that "
        "reach past the hinge, while a smaller one opens the back pocket"
    ),
    "hinge": (
        "the hinge forms the hydrogen bonds that most ATP-competitive inhibitors "
        "depend on; a substitution can remove a donor or acceptor the inhibitor "
        "relies on"
    ),
    "DFG": (
        "the DFG motif determines the DFG-in/out equilibrium; a substitution can "
        "shift the conformational preference and so abolish type-II binding, "
        "which requires DFG-out"
    ),
    "g.loop": (
        "the glycine-rich loop closes over the ATP phosphates; substitutions "
        "change its flexibility and the shape of the roof of the site"
    ),
    "alphaC": (
        "the alphaC helix position sets the Lys-Glu ion pair and the size of the "
        "back pocket; a substitution can shift the active/inactive equilibrium"
    ),
    "catalytic.loop": (
        "the catalytic loop carries the catalytic aspartate; substitutions here "
        "affect catalysis directly as well as the floor of the site"
    ),
    "beta3": (
        "beta3 carries the catalytic lysine that positions the ATP phosphates"
    ),
    "linker": (
        "the hinge-to-alphaD linker forms the solvent front; bulky substitutions "
        "here clash with inhibitor substituents that point to solvent"
    ),
    "alphaD": (
        "alphaD lines the front pocket, where many inhibitors place solubilising "
        "groups"
    ),
}


@dataclasses.dataclass(frozen=True, slots=True)
class Substitution:
    """A parsed substitution in author numbering."""

    wild_type: str
    position: int
    mutant: str
    chain_id: str | None = None

    @property
    def label(self) -> str:
        return f"{_three_to_one(self.wild_type)}{self.position}{_three_to_one(self.mutant)}"

    def to_dict(self) -> dict[str, Any]:
        d = dataclasses.asdict(self)
        d["label"] = self.label
        return d


@dataclasses.dataclass(slots=True)
class MutationAssessment:
    """Structural assessment of one substitution."""

    substitution: Substitution
    found_in_structure: bool
    observed_residue: str | None
    wild_type_matches_structure: bool | None
    klifs_subregion: str | None
    structural_role: str | None
    role_mechanism: str | None
    property_changes: dict[str, Any]
    ligand_contacts: list[dict[str, Any]]
    distance_to_nearest_ligand_a: float | None
    uniprot_variant_annotation: str | None
    hypothesis: str
    confidence_statement: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "substitution": self.substitution.to_dict(),
            "found_in_structure": self.found_in_structure,
            "observed_residue": self.observed_residue,
            "wild_type_matches_structure": self.wild_type_matches_structure,
            "klifs_subregion": self.klifs_subregion,
            "structural_role": self.structural_role,
            "role_mechanism": self.role_mechanism,
            "property_changes": self.property_changes,
            "ligand_contacts": self.ligand_contacts,
            "distance_to_nearest_ligand_a": self.distance_to_nearest_ligand_a,
            "uniprot_variant_annotation": self.uniprot_variant_annotation,
            "hypothesis": self.hypothesis,
            "confidence_statement": self.confidence_statement,
        }


def parse_substitution(text: str) -> Substitution:
    """Parse ``T790M``, ``Thr790Met`` or ``A:T790M`` into a :class:`Substitution`."""
    cleaned = text.strip()
    chain = None
    if ":" in cleaned:
        chain, cleaned = cleaned.split(":", 1)
        chain = chain.strip() or None
    match = re.fullmatch(r"([A-Za-z]{1,3})(\d+)([A-Za-z]{1,3})", cleaned.strip())
    if not match:
        raise ValueError(
            f"could not parse {text!r} as a substitution; expected forms are "
            "T790M, Thr790Met or A:T790M"
        )
    wt, position, mut = match.groups()
    return Substitution(
        wild_type=_normalise_residue(wt),
        position=int(position),
        mutant=_normalise_residue(mut),
        chain_id=chain,
    )


def assess_mutation(
    parsed: ParsedStructure,
    substitution: Substitution | str,
    *,
    kinase: Evidence[KinaseAnnotation] | None = None,
    uniprot: Evidence[UniProtRecord] | None = None,
    ligand_label: str | None = None,
    contact_cutoff_a: float = 4.5,
) -> Evidence[MutationAssessment]:
    """Assess one substitution structurally."""
    sub = parse_substitution(substitution) if isinstance(substitution, str) else substitution

    if sub.wild_type not in RESIDUE_PROPERTIES or sub.mutant not in RESIDUE_PROPERTIES:
        return Evidence.insufficient(
            f"substitution {sub.label} involves a residue outside the tabulated "
            "standard set, so no property comparison is possible",
            code="non_standard_residue",
        )

    residue = _find_residue(parsed, sub)
    annotation = kinase.value if kinase is not None and kinase.is_known else None

    subregion = None
    role = None
    mechanism = None
    if residue is not None and annotation and annotation.pocket_subregions:
        for name, labels in annotation.pocket_subregions.items():
            if residue.label in labels:
                subregion = name
                break
        if subregion:
            role = subregion
            mechanism = _ROLE_MECHANISM.get(subregion)
    if residue is not None and annotation and role is None:
        # Named catalytic elements take precedence over subregion when they match.
        for element_name, label in (
            ("gatekeeper", annotation.elements.gatekeeper),
            ("beta3_lysine", annotation.elements.beta3_lysine),
            ("alphaC_glutamate", annotation.elements.alpha_c_glutamate),
            ("HRD_aspartate", annotation.elements.hrd_aspartate),
            ("DFG_aspartate", annotation.elements.dfg_aspartate),
            ("DFG_phenylalanine", annotation.elements.dfg_phenylalanine),
        ):
            if label and residue.label == label:
                role = element_name
                mechanism = _ROLE_MECHANISM.get(
                    "GK" if element_name == "gatekeeper" else
                    "beta3" if element_name == "beta3_lysine" else
                    "alphaC" if element_name == "alphaC_glutamate" else
                    "catalytic.loop" if element_name == "HRD_aspartate" else "DFG"
                )
                break

    changes = _property_changes(sub)
    contacts, nearest = _ligand_contacts(parsed, residue, ligand_label, contact_cutoff_a)
    variant_note = _uniprot_variant(uniprot, sub)

    hypothesis, confidence = _build_hypothesis(
        sub=sub,
        residue=residue,
        role=role,
        mechanism=mechanism,
        changes=changes,
        contacts=contacts,
        nearest=nearest,
        annotation=annotation,
    )

    assessment = MutationAssessment(
        substitution=sub,
        found_in_structure=residue is not None,
        observed_residue=residue.label if residue else None,
        wild_type_matches_structure=(
            None if residue is None else residue.name.upper() == sub.wild_type
        ),
        klifs_subregion=subregion,
        structural_role=role,
        role_mechanism=mechanism,
        property_changes=changes,
        ligand_contacts=contacts,
        distance_to_nearest_ligand_a=nearest,
        uniprot_variant_annotation=variant_note,
        hypothesis=hypothesis,
        confidence_statement=confidence,
    )

    method = Method(
        algorithm="kinasepocket.analysis.mutations.assess_mutation",
        parameters={
            "contact_cutoff_a": contact_cutoff_a,
            "property_table": "van der Waals volumes (Creighton); Kyte-Doolittle hydropathy",
        },
    )
    evidence = Evidence.inferred(assessment, method)

    evidence = evidence.with_caveat(
        Caveat(
            "no_affinity_prediction",
            "This is a structural mechanism analysis. It does not predict a "
            "change in affinity, an IC50 shift, or a clinical resistance "
            "phenotype, all of which require measurement.",
        )
    )
    if residue is None:
        evidence = evidence.with_caveat(
            Caveat(
                "position_not_in_model",
                f"Position {sub.position} is not present in the model (it may be "
                "in a disordered region or outside the construct), so no "
                "structural context could be established.",
                "critical",
            )
        )
    elif assessment.wild_type_matches_structure is False:
        evidence = evidence.with_caveat(
            Caveat(
                "wild_type_mismatch",
                f"The structure has {residue.name} at position {sub.position}, not "
                f"{sub.wild_type} as the substitution states. Numbering may differ "
                "between the construct and the reference sequence; the analysis "
                "below describes the position that was actually found.",
                "critical",
            )
        )
    if annotation is None:
        evidence = evidence.with_caveat(
            Caveat(
                "no_kinase_context",
                "No kinase annotation was supplied, so the structural role of this "
                "position (gatekeeper, hinge, DFG, ...) could not be determined.",
            )
        )
    if kinase is not None:
        for caveat in kinase.caveats:
            evidence = evidence.with_caveat(caveat)
    return evidence


# --------------------------------------------------------------------- helpers


def _find_residue(parsed: ParsedStructure, sub: Substitution) -> Residue | None:
    for chain in parsed.chains:
        if sub.chain_id and chain.chain_id != sub.chain_id:
            continue
        found = chain.residue_by_number(sub.position)
        if found is not None:
            return found
    return None


def _property_changes(sub: Substitution) -> dict[str, Any]:
    wt = RESIDUE_PROPERTIES[sub.wild_type]
    mt = RESIDUE_PROPERTIES[sub.mutant]
    volume_delta = float(mt["volume"]) - float(wt["volume"])
    return {
        "wild_type": {"name": sub.wild_type, **dict(wt)},
        "mutant": {"name": sub.mutant, **dict(mt)},
        "volume_change_a3": round(volume_delta, 1),
        "volume_direction": (
            "larger" if volume_delta > 10 else "smaller" if volume_delta < -10 else "similar"
        ),
        "hydropathy_change": round(float(mt["hydropathy"]) - float(wt["hydropathy"]), 2),
        "charge_change": round(float(mt["charge"]) - float(wt["charge"]), 1),
        "hbond_donor_change": int(mt["donors"]) - int(wt["donors"]),
        "hbond_acceptor_change": int(mt["acceptors"]) - int(wt["acceptors"]),
        "aromaticity_change": (
            "gained" if mt["aromatic"] and not wt["aromatic"]
            else "lost" if wt["aromatic"] and not mt["aromatic"]
            else "unchanged"
        ),
        "introduces_proline": sub.mutant == "PRO",
        "removes_glycine_flexibility": sub.wild_type == "GLY",
    }


def _ligand_contacts(
    parsed: ParsedStructure,
    residue: Residue | None,
    ligand_label: str | None,
    cutoff: float,
) -> tuple[list[dict[str, Any]], float | None]:
    if residue is None:
        return [], None
    ligands = [
        candidate
        for candidate in parsed.candidate_ligands
        if ligand_label is None
        or candidate.label == ligand_label
        or candidate.name.upper() == ligand_label.upper()
    ]
    contacts: list[dict[str, Any]] = []
    nearest: float | None = None
    for ligand in ligands:
        best: tuple[float, str, str] | None = None
        for atom in residue.heavy_atoms:
            for ligand_atom in ligand.heavy_atoms:
                d = _dist(atom.coord, ligand_atom.coord)
                if best is None or d < best[0]:
                    best = (d, atom.name, ligand_atom.name)
        if best is None:
            continue
        nearest = best[0] if nearest is None else min(nearest, best[0])
        if best[0] <= cutoff:
            contacts.append(
                {
                    "ligand": ligand.label,
                    "min_distance_a": round(best[0], 2),
                    "residue_atom": best[1],
                    "ligand_atom": best[2],
                    "note": (
                        "the wild-type residue contacts this ligand in the "
                        "deposited model (an observation)"
                    ),
                }
            )
    return contacts, (round(nearest, 2) if nearest is not None else None)


def _uniprot_variant(uniprot: Evidence[UniProtRecord] | None, sub: Substitution) -> str | None:
    if uniprot is None or not uniprot.is_known:
        return None
    for variant in uniprot.value.variants:
        if variant.start == sub.position:
            return variant.description or "variant annotated at this position"
    return None


def _build_hypothesis(
    *,
    sub: Substitution,
    residue: Residue | None,
    role: str | None,
    mechanism: str | None,
    changes: dict[str, Any],
    contacts: Sequence[dict[str, Any]],
    nearest: float | None,
    annotation: KinaseAnnotation | None,
) -> tuple[str, str]:
    parts: list[str] = []
    volume = changes["volume_change_a3"]
    direction = changes["volume_direction"]

    if role and mechanism:
        parts.append(f"Position {sub.position} is the {role.replace('_', ' ')}, where {mechanism}.")
    elif contacts:
        parts.append(
            f"Position {sub.position} contacts a bound ligand but could not be "
            "assigned to a named kinase subregion."
        )
    elif residue is not None:
        parts.append(
            f"Position {sub.position} ({residue.name}) was located in the structure "
            "but lies outside the mapped inhibitor site."
        )
    else:
        parts.append(f"Position {sub.position} is absent from the model.")

    if direction == "larger":
        parts.append(
            f"{sub.wild_type} to {sub.mutant} adds {volume:+.0f} A3 of side-chain "
            "volume, so steric clash is the first mechanism to consider"
            + (" given the ligand contact above." if contacts else ".")
        )
    elif direction == "smaller":
        parts.append(
            f"{sub.wild_type} to {sub.mutant} removes {abs(volume):.0f} A3, which "
            "enlarges the local cavity and can lose van der Waals contact with an "
            "inhibitor rather than clash with it."
        )
    else:
        parts.append(
            f"{sub.wild_type} to {sub.mutant} is close to isosteric "
            f"({volume:+.0f} A3), so sterics alone are unlikely to explain an effect."
        )

    if changes["hbond_donor_change"] or changes["hbond_acceptor_change"]:
        parts.append(
            f"Hydrogen-bonding capacity changes (donors {changes['hbond_donor_change']:+d}, "
            f"acceptors {changes['hbond_acceptor_change']:+d}), which matters most at "
            "the hinge, where ATP-competitive inhibitors anchor."
        )
    if changes["charge_change"]:
        parts.append(f"Formal charge changes by {changes['charge_change']:+.0f}.")
    if changes["introduces_proline"]:
        parts.append("A proline is introduced, which constrains the backbone and can distort local secondary structure.")
    if changes["removes_glycine_flexibility"]:
        parts.append("A glycine is replaced, removing backbone flexibility that may be functionally required.")

    if nearest is not None and not contacts:
        parts.append(
            f"The nearest ligand atom is {nearest} A away, outside contact range, so "
            "any effect would be indirect."
        )

    if role == "DFG" and annotation is not None:
        parts.append(
            f"The structure is currently {annotation.conformation_summary}; a DFG "
            "substitution is most consequential for inhibitors that require the "
            "opposite state."
        )

    confidence = (
        "Mechanistic hypothesis built from the position's structural role, "
        "tabulated residue properties and observed ligand contacts. Ligand "
        "contacts and the identity of the residue in the model are observations; "
        "the mechanism is an inference, and the magnitude of any effect is not "
        "predicted."
    )
    return " ".join(parts), confidence


def _normalise_residue(token: str) -> str:
    upper = token.upper()
    if len(upper) == 1:
        return _ONE_TO_THREE.get(upper, upper)
    if len(upper) == 3:
        return upper
    return upper


def _three_to_one(three: str) -> str:
    for one, name in _ONE_TO_THREE.items():
        if name == three.upper():
            return one
    return three


def _dist(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2) ** 0.5
