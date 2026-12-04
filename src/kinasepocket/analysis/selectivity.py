"""Kinome-wide selectivity analysis - structural, and labelled as such.

Selectivity is a measured property.  A panel of binding assays tells you
whether a compound is selective; a structure does not.  What a structure can
tell you is *why* selectivity is plausible or difficult: which residues line
the site, which of them differ between kinases, and whether the conformation
the compound requires is accessible to other kinases.

This module therefore produces a **structural selectivity rationale**, never a
selectivity prediction:

* it compares the pocket-lining residues of the query kinase with those of
  other kinases, position by position, using the KLIFS 85-residue alignment,
  which is the only sound way to compare kinase pockets across families;
* it reports which positions are identical, conservatively substituted or
  divergent, with the gatekeeper and hinge weighted as the positions that most
  often drive selectivity;
* it states plainly that a compound-level selectivity claim requires a panel.

The reference pocket sequences come from KLIFS at run time.  There is no
bundled kinome table of predictions: the Manning group/family classification is
used only as context for grouping, and the platform reports "comparison set
unavailable" rather than inventing one when KLIFS cannot be reached.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Sequence
from typing import Any

from ..core.provenance import Caveat, Evidence, Method
from ..data.klifs import POCKET_LENGTH, KlifsStructure, subregion_for_position

__all__ = [
    "MANNING_GROUPS",
    "PocketComparison",
    "SelectivityRationale",
    "compare_pockets",
    "build_selectivity_rationale",
    "SELECTIVITY_CRITICAL_POSITIONS",
]

MANNING_GROUPS: dict[str, str] = {
    "TK": "Tyrosine kinases",
    "TKL": "Tyrosine kinase-like",
    "STE": "STE (MAP kinase cascade) kinases",
    "CK1": "Casein kinase 1 group",
    "AGC": "AGC group (PKA, PKG, PKC)",
    "CAMK": "Calcium/calmodulin-dependent kinases",
    "CMGC": "CMGC group (CDK, MAPK, GSK3, CLK)",
    "RGC": "Receptor guanylate cyclases",
    "Other": "Kinases not assigned to a major group",
    "Atypical": "Atypical protein kinases",
}

# KLIFS pocket positions whose identity most often determines selectivity.
# Weighted because a divergent gatekeeper changes accessibility of the whole
# back pocket, whereas a divergent solvent-front position usually does not.
SELECTIVITY_CRITICAL_POSITIONS: dict[int, tuple[str, float]] = {
    45: ("gatekeeper", 3.0),
    46: ("hinge", 2.0),
    47: ("hinge", 2.0),
    48: ("hinge", 2.0),
    81: ("DFG aspartate", 2.0),
    82: ("DFG phenylalanine", 2.5),
    83: ("DFG glycine", 1.5),
    24: ("alphaC", 1.5),
    28: ("alphaC glutamate region", 1.5),
    17: ("beta3 lysine region", 1.5),
    51: ("solvent front", 1.5),
}

# Conservative substitution groups: a swap within a group changes the pocket
# much less than a swap between groups.
_CONSERVATIVE_GROUPS: tuple[frozenset[str], ...] = (
    frozenset("AVLIM"),      # small/aliphatic hydrophobic
    frozenset("FYW"),        # aromatic
    frozenset("ST"),         # small hydroxyl
    frozenset("NQ"),         # amide
    frozenset("DE"),         # acidic
    frozenset("KRH"),        # basic
    frozenset("GP"),         # backbone-constraining
    frozenset("C"),          # cysteine stands alone: covalent relevance
)


@dataclasses.dataclass(frozen=True, slots=True)
class PocketComparison:
    """Position-by-position comparison of two KLIFS pockets."""

    other_kinase: str
    other_group: str | None
    other_family: str | None
    other_structure_id: int | None
    identical_positions: int
    conservative_positions: int
    divergent_positions: int
    comparable_positions: int
    divergences: list[dict[str, Any]]
    weighted_divergence: float
    critical_divergences: list[dict[str, Any]]

    @property
    def identity_fraction(self) -> float | None:
        if not self.comparable_positions:
            return None
        return round(self.identical_positions / self.comparable_positions, 3)

    @property
    def similarity_label(self) -> str:
        fraction = self.identity_fraction
        if fraction is None:
            return "not comparable"
        if self.critical_divergences:
            return "differs at selectivity-critical positions"
        if fraction >= 0.9:
            return "pocket nearly identical"
        if fraction >= 0.7:
            return "pocket similar"
        return "pocket divergent"

    def to_dict(self) -> dict[str, Any]:
        return {
            "other_kinase": self.other_kinase,
            "other_group": self.other_group,
            "other_family": self.other_family,
            "other_structure_id": self.other_structure_id,
            "comparable_positions": self.comparable_positions,
            "identical_positions": self.identical_positions,
            "conservative_positions": self.conservative_positions,
            "divergent_positions": self.divergent_positions,
            "identity_fraction": self.identity_fraction,
            "weighted_divergence": round(self.weighted_divergence, 3),
            "similarity_label": self.similarity_label,
            "critical_divergences": self.critical_divergences,
            "divergences": self.divergences,
        }


@dataclasses.dataclass(slots=True)
class SelectivityRationale:
    """Structural rationale for selectivity against a comparison set."""

    query_kinase: str
    query_group: str | None
    query_family: str | None
    comparisons: list[PocketComparison]
    nearest_pockets: list[str]
    exploitable_positions: list[dict[str, Any]]
    summary: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "query_kinase": self.query_kinase,
            "query_group": self.query_group,
            "query_group_description": MANNING_GROUPS.get(self.query_group or ""),
            "query_family": self.query_family,
            "comparison_count": len(self.comparisons),
            "nearest_pockets": self.nearest_pockets,
            "exploitable_positions": self.exploitable_positions,
            "comparisons": [c.to_dict() for c in self.comparisons],
            "summary": self.summary,
            "scope_note": (
                "This is a structural rationale derived from pocket sequence "
                "comparison. It is not a selectivity prediction for any compound. "
                "Compound selectivity requires a binding or activity panel."
            ),
        }


# ------------------------------------------------------------------ comparison


def compare_pockets(query_pocket: str, other: KlifsStructure) -> PocketComparison | None:
    """Compare the query's 85-residue pocket with another kinase's.

    Positions missing from either structure (``-`` in the KLIFS string) are
    excluded from the comparison rather than counted as differences.
    """
    other_pocket = other.pocket_sequence
    if not other_pocket or not query_pocket:
        return None
    length = min(len(query_pocket), len(other_pocket), POCKET_LENGTH)
    identical = conservative = divergent = comparable = 0
    divergences: list[dict[str, Any]] = []
    critical: list[dict[str, Any]] = []
    weighted = 0.0

    for index in range(length):
        a, b = query_pocket[index].upper(), other_pocket[index].upper()
        if a in "-_" or b in "-_":
            continue
        comparable += 1
        position = index + 1
        if a == b:
            identical += 1
            continue
        is_conservative = any(a in group and b in group for group in _CONSERVATIVE_GROUPS)
        role, weight = SELECTIVITY_CRITICAL_POSITIONS.get(
            position, (subregion_for_position(position) or "pocket", 1.0)
        )
        record = {
            "klifs_position": position,
            "subregion": subregion_for_position(position),
            "role": role,
            "query_residue": a,
            "other_residue": b,
            "substitution_type": "conservative" if is_conservative else "divergent",
        }
        if is_conservative:
            conservative += 1
            weighted += 0.3 * weight
        else:
            divergent += 1
            weighted += weight
            divergences.append(record)
        if position in SELECTIVITY_CRITICAL_POSITIONS and not is_conservative:
            critical.append(record)

    return PocketComparison(
        other_kinase=other.kinase_name or f"structure {other.structure_id}",
        other_group=other.kinase_group,
        other_family=other.kinase_family,
        other_structure_id=other.structure_id,
        identical_positions=identical,
        conservative_positions=conservative,
        divergent_positions=divergent,
        comparable_positions=comparable,
        divergences=divergences,
        weighted_divergence=weighted,
        critical_divergences=critical,
    )


def build_selectivity_rationale(
    query: KlifsStructure,
    comparison_set: Sequence[KlifsStructure],
    *,
    max_reported: int = 25,
) -> Evidence[SelectivityRationale]:
    """Build a structural selectivity rationale for one kinase."""
    if not query.pocket_sequence:
        return Evidence.insufficient(
            "the query structure has no KLIFS pocket sequence, so no pocket "
            "comparison is possible",
            code="no_query_pocket",
        )
    if not comparison_set:
        return Evidence.insufficient(
            "no comparison kinases were supplied; a selectivity rationale needs a "
            "comparison set from KLIFS",
            code="no_comparison_set",
        )

    comparisons: list[PocketComparison] = []
    for other in comparison_set:
        if other.structure_id == query.structure_id:
            continue
        comparison = compare_pockets(query.pocket_sequence, other)
        if comparison is not None and comparison.comparable_positions >= 40:
            comparisons.append(comparison)

    if not comparisons:
        return Evidence.insufficient(
            "no comparison kinase had enough overlapping pocket positions "
            "(at least 40 of 85) for a meaningful comparison",
            code="insufficient_overlap",
        )

    comparisons.sort(key=lambda c: c.weighted_divergence)
    nearest = [
        f"{c.other_kinase} ({c.similarity_label}, "
        f"{c.identity_fraction:.0%} identical)" if c.identity_fraction is not None
        else c.other_kinase
        for c in comparisons[:5]
    ]

    exploitable = _exploitable_positions(comparisons)
    summary = _summarise(query, comparisons, exploitable)

    rationale = SelectivityRationale(
        query_kinase=query.kinase_name or f"structure {query.structure_id}",
        query_group=query.kinase_group,
        query_family=query.kinase_family,
        comparisons=comparisons[:max_reported],
        nearest_pockets=nearest,
        exploitable_positions=exploitable,
        summary=summary,
    )

    method = Method(
        algorithm="kinasepocket.analysis.selectivity.build_selectivity_rationale",
        parameters={
            "critical_positions": {
                str(k): v[0] for k, v in SELECTIVITY_CRITICAL_POSITIONS.items()
            },
            "conservative_groups": ["".join(sorted(g)) for g in _CONSERVATIVE_GROUPS],
            "min_comparable_positions": 40,
            "comparison_set_size": len(comparison_set),
        },
    )
    evidence = Evidence.inferred(rationale, method)
    evidence = evidence.with_caveat(
        Caveat(
            "not_a_selectivity_prediction",
            "Pocket divergence explains where selectivity could come from. It "
            "does not predict that any compound is selective: that requires a "
            "measured panel.",
        )
    )
    evidence = evidence.with_caveat(
        Caveat(
            "comparison_set_is_not_the_kinome",
            f"The comparison covers {len(comparisons)} kinase structure(s) from "
            "KLIFS, not the whole kinome. Kinases without solved structures are "
            "absent from this analysis entirely.",
        )
    )
    evidence = evidence.with_caveat(
        Caveat(
            "sequence_level_comparison",
            "Comparison is at the level of pocket residue identity. It does not "
            "account for conformational accessibility, which often dominates "
            "real selectivity, especially for type-II inhibitors.",
            "info",
        )
    )
    return evidence


def _exploitable_positions(comparisons: Sequence[PocketComparison]) -> list[dict[str, Any]]:
    """Positions that differ from most of the comparison set.

    A position where the query differs from nearly every other kinase is where a
    selective compound has something structural to work with.
    """
    total = len(comparisons)
    tally: dict[int, dict[str, Any]] = {}
    for comparison in comparisons:
        for divergence in comparison.divergences:
            position = divergence["klifs_position"]
            entry = tally.setdefault(
                position,
                {
                    "klifs_position": position,
                    "subregion": divergence["subregion"],
                    "role": divergence["role"],
                    "query_residue": divergence["query_residue"],
                    "differs_from_count": 0,
                    "other_residues": {},
                },
            )
            entry["differs_from_count"] += 1
            entry["other_residues"][divergence["other_residue"]] = (
                entry["other_residues"].get(divergence["other_residue"], 0) + 1
            )

    out: list[dict[str, Any]] = []
    for entry in tally.values():
        fraction = entry["differs_from_count"] / total
        if fraction < 0.5:
            continue
        entry["differs_from_fraction"] = round(fraction, 3)
        entry["weight"] = SELECTIVITY_CRITICAL_POSITIONS.get(
            entry["klifs_position"], ("pocket", 1.0)
        )[1]
        entry["note"] = (
            f"the query carries {entry['query_residue']} here while "
            f"{entry['differs_from_count']} of {total} compared kinases carry "
            "something else, so a substituent directed at this position is a "
            "structural selectivity handle"
        )
        out.append(entry)
    out.sort(key=lambda e: (-e["weight"], -e["differs_from_fraction"]))
    return out


def _summarise(
    query: KlifsStructure,
    comparisons: Sequence[PocketComparison],
    exploitable: Sequence[dict[str, Any]],
) -> str:
    nearest = comparisons[0]
    parts = [
        f"{query.kinase_name or 'the query kinase'} was compared with "
        f"{len(comparisons)} KLIFS-annotated kinase structure(s)."
    ]
    if nearest.identity_fraction is not None:
        parts.append(
            f"The most similar pocket is {nearest.other_kinase} at "
            f"{nearest.identity_fraction:.0%} identity over "
            f"{nearest.comparable_positions} comparable positions"
            + (
                f", differing at {len(nearest.critical_divergences)} "
                "selectivity-critical position(s)."
                if nearest.critical_divergences
                else ", with no divergence at the selectivity-critical positions, "
                "which makes structural discrimination between them difficult."
            )
        )
    if exploitable:
        top = exploitable[0]
        parts.append(
            f"The strongest structural handle is KLIFS position "
            f"{top['klifs_position']} ({top['role']}), where the query carries "
            f"{top['query_residue']} and {top['differs_from_count']} of the "
            f"{len(comparisons)} compared kinases differ."
        )
    else:
        parts.append(
            "No pocket position differs from a majority of the comparison set, so "
            "this analysis offers no obvious structural selectivity handle."
        )
    parts.append(
        "All of the above is structural reasoning; measured selectivity data is "
        "required for any claim about a compound."
    )
    return " ".join(parts)
