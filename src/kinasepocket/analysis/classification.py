"""Protein classification: general class, kinase identity, pseudokinase status.

This module is the clearest expression of the project's integrity rules, because
classification is where overconfident software does the most damage.

Design:

* Classification is **evidence aggregation**, not a black-box score.  Each
  input (UniProt family, InterPro signature, catalytic motifs, KLIFS curation)
  contributes a weighted, individually inspectable item, and the output lists
  every item that was used.
* ``ABSTAIN`` is a first-class outcome and is reached whenever the evidence is
  thin or contradictory - not only when nothing at all was found.
* Pseudokinase assignment requires **positive evidence of catalytic
  impairment**, never merely the absence of a motif match.  Three specific
  substitutions are recognised as impairing (beta3 lysine, HRD aspartate, DFG
  aspartate); anything weaker yields ``KINASE_CATALYTIC_STATUS_UNKNOWN``.
* The explanation is built from the same items the decision used, so it is an
  audit trail rather than a post-hoc rationalisation.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Sequence
from enum import Enum
from typing import Any

from ..core.provenance import Caveat, Evidence, Method, Provenance
from ..data.interpro import DomainMatch
from ..data.klifs import KlifsStructure
from ..data.uniprot import UniProtRecord
from .motifs import MotifProfile

__all__ = [
    "ProteinClass",
    "KinaseVerdict",
    "EvidenceItem",
    "Classification",
    "classify_protein",
]


class ProteinClass(str, Enum):
    """Coarse functional class.  ``UNKNOWN`` is always available."""

    PROTEIN_KINASE = "protein_kinase"
    PSEUDOKINASE = "pseudokinase"
    OTHER_ENZYME = "other_enzyme"
    RECEPTOR = "receptor"
    TRANSPORTER = "transporter"
    REGULATORY = "regulatory"
    STRUCTURAL = "structural"
    OTHER = "other"
    UNKNOWN = "unknown"


class KinaseVerdict(str, Enum):
    KINASE_CATALYTICALLY_COMPETENT = "kinase_catalytically_competent"
    """Kinase fold present and all three catalytic residues found."""

    KINASE_CATALYTIC_STATUS_UNKNOWN = "kinase_catalytic_status_unknown"
    """Kinase fold present; catalytic competence could not be established."""

    PSEUDOKINASE_LIKELY = "pseudokinase_likely"
    """Kinase fold present with positive evidence of catalytic impairment."""

    NOT_A_KINASE = "not_a_kinase"
    """Positive evidence against a kinase domain."""

    ABSTAIN = "abstain"
    """Evidence is insufficient or contradictory."""


@dataclasses.dataclass(frozen=True, slots=True)
class EvidenceItem:
    """One inspectable contribution to a classification."""

    key: str
    statement: str
    supports: str
    """``kinase``, ``not_kinase``, ``impairment`` or ``context``."""
    weight: float
    provenance: Provenance
    source: str | None = None

    def to_dict(self) -> dict[str, Any]:
        d = dataclasses.asdict(self)
        d["provenance"] = self.provenance.name
        return d


@dataclasses.dataclass(slots=True)
class Classification:
    """The classification result, with its full reasoning."""

    protein_class: ProteinClass
    kinase_verdict: KinaseVerdict
    kinase_group: str | None
    kinase_family: str | None
    kinase_domain_range: tuple[int, int] | None
    items: list[EvidenceItem]
    kinase_support: float
    impairment_support: float
    against_support: float
    explanation: list[str]

    def to_dict(self) -> dict[str, Any]:
        return {
            "protein_class": self.protein_class.value,
            "kinase_verdict": self.kinase_verdict.value,
            "kinase_group": self.kinase_group,
            "kinase_family": self.kinase_family,
            "kinase_domain_range": list(self.kinase_domain_range)
            if self.kinase_domain_range
            else None,
            "evidence_items": [i.to_dict() for i in self.items],
            "support": {
                "kinase": round(self.kinase_support, 3),
                "catalytic_impairment": round(self.impairment_support, 3),
                "against_kinase": round(self.against_support, 3),
            },
            "explanation": self.explanation,
        }


# Weights are explicit and documented rather than tuned: curation outranks
# signature matching, which outranks pattern matching.
_W_KLIFS = 1.0
_W_UNIPROT_DOMAIN = 0.8
_W_UNIPROT_FAMILY = 0.5
_W_INTERPRO = 0.7
_W_MOTIFS_FULL = 0.6
_W_MOTIFS_PARTIAL = 0.3

_KINASE_SUPPORT_THRESHOLD = 1.0
"""Minimum aggregate support before a kinase call is made at all.  One curated
source, or one signature plus motifs, clears it; motifs alone do not."""


def classify_protein(
    *,
    uniprot: Evidence[UniProtRecord] | None = None,
    interpro: Evidence[tuple[DomainMatch, ...]] | None = None,
    motifs: Evidence[MotifProfile] | None = None,
    klifs: Evidence[tuple[KlifsStructure, ...]] | None = None,
    sequence_length: int | None = None,
) -> Evidence[Classification]:
    """Aggregate all available evidence into a classification.

    Every argument is optional; the function reports what it could establish
    from what it was given, and abstains rather than extrapolating.
    """
    items: list[EvidenceItem] = []
    group: str | None = None
    family: str | None = None
    domain_range: tuple[int, int] | None = None

    # ------------------------------------------------------------------ KLIFS
    if klifs is not None and klifs.is_known and klifs.value:
        first = klifs.value[0]
        group = first.kinase_group or group
        family = first.kinase_family or family
        items.append(
            EvidenceItem(
                key="klifs_curated",
                statement=(
                    f"KLIFS curates this structure as kinase "
                    f"{first.kinase_name or 'unnamed'}"
                    + (f", group {first.kinase_group}" if first.kinase_group else "")
                    + (f", family {first.kinase_family}" if first.kinase_family else "")
                ),
                supports="kinase",
                weight=_W_KLIFS,
                provenance=Provenance.DATABASE_ANNOTATED,
                source="KLIFS",
            )
        )

    # ---------------------------------------------------------------- UniProt
    if uniprot is not None and uniprot.is_known:
        record = uniprot.value
        pk_domains = record.protein_kinase_domains
        if pk_domains:
            domain = pk_domains[0]
            if domain.start and domain.end:
                domain_range = (domain.start, domain.end)
            items.append(
                EvidenceItem(
                    key="uniprot_domain",
                    statement=(
                        "UniProt annotates a protein kinase domain"
                        + (f" at {domain.start}-{domain.end}" if domain.start else "")
                        + (
                            " with experimental support"
                            if domain.has_experimental_support
                            else " (inferred annotation)"
                        )
                    ),
                    supports="kinase",
                    weight=_W_UNIPROT_DOMAIN
                    * (1.0 if domain.has_experimental_support else 0.85),
                    provenance=Provenance.DATABASE_ANNOTATED,
                    source=f"UniProt:{record.accession}",
                )
            )
        if record.family_suggests_kinase:
            items.append(
                EvidenceItem(
                    key="uniprot_family",
                    statement="UniProt family text names a protein kinase family: "
                    + "; ".join(record.families)[:300],
                    supports="kinase",
                    weight=_W_UNIPROT_FAMILY,
                    provenance=Provenance.DATABASE_ANNOTATED,
                    source=f"UniProt:{record.accession}",
                )
            )
            family = family or _family_from_text(record.families)
        if not pk_domains and not record.family_suggests_kinase and record.is_reviewed:
            items.append(
                EvidenceItem(
                    key="uniprot_no_kinase_annotation",
                    statement=(
                        "Reviewed UniProt entry annotates no protein kinase domain "
                        "and no kinase family"
                    ),
                    supports="not_kinase",
                    weight=0.6,
                    provenance=Provenance.DATABASE_ANNOTATED,
                    source=f"UniProt:{record.accession}",
                )
            )
        for keyword, cls in (
            ("Receptor", "receptor"),
            ("Transport", "transporter"),
            ("Transcription", "regulatory"),
        ):
            if any(keyword.lower() in k.lower() for k in record.keywords):
                items.append(
                    EvidenceItem(
                        key=f"uniprot_keyword_{cls}",
                        statement=f"UniProt keywords include {keyword!r}",
                        supports="context",
                        weight=0.0,
                        provenance=Provenance.DATABASE_ANNOTATED,
                        source=f"UniProt:{record.accession}",
                    )
                )

    # --------------------------------------------------------------- InterPro
    if interpro is not None and interpro.is_known:
        kinase_sigs = [m for m in interpro.value if m.is_kinase_signature]
        if kinase_sigs:
            best = max(kinase_sigs, key=lambda m: (m.length or 0))
            if domain_range is None and best.start and best.end:
                domain_range = (best.start, best.end)
            names = sorted({f"{m.accession} ({m.source_database})" for m in kinase_sigs})
            items.append(
                EvidenceItem(
                    key="interpro_kinase_signature",
                    statement=f"{len(kinase_sigs)} kinase-fold signature match(es): "
                    + ", ".join(names[:6]),
                    supports="kinase",
                    weight=_W_INTERPRO,
                    provenance=Provenance.DATABASE_ANNOTATED,
                    source="InterPro",
                )
            )
        elif interpro.value:
            items.append(
                EvidenceItem(
                    key="interpro_no_kinase_signature",
                    statement=(
                        f"{len(interpro.value)} InterPro signature match(es), none of "
                        "them a kinase-fold signature"
                    ),
                    supports="not_kinase",
                    weight=0.5,
                    provenance=Provenance.DATABASE_ANNOTATED,
                    source="InterPro",
                )
            )

    # ----------------------------------------------------------------- motifs
    impairments: list[str] = []
    if motifs is not None and motifs.is_known:
        profile = motifs.value
        catalytic = profile.catalytic_residues_present
        found_all = all(catalytic.values())
        if profile.order_is_canonical and len(profile.found) >= 4:
            items.append(
                EvidenceItem(
                    key="motifs_architecture",
                    statement=(
                        f"{len(profile.found)} of 5 kinase catalytic motifs found in "
                        f"canonical order ({', '.join(profile.found)})"
                    ),
                    supports="kinase",
                    weight=_W_MOTIFS_FULL,
                    provenance=Provenance.STRUCTURALLY_INFERRED,
                    source="motif pattern scan",
                )
            )
        elif len(profile.found) >= 2 and profile.order_is_canonical:
            items.append(
                EvidenceItem(
                    key="motifs_partial",
                    statement=(
                        f"only {len(profile.found)} of 5 kinase motifs found "
                        f"({', '.join(profile.found) or 'none'})"
                    ),
                    supports="kinase",
                    weight=_W_MOTIFS_PARTIAL,
                    provenance=Provenance.STRUCTURALLY_INFERRED,
                    source="motif pattern scan",
                )
            )

        for caveat in motifs.caveats:
            if caveat.code == "catalytic_residue_substituted":
                impairments.append(caveat.message)

        if not found_all:
            absent = [k for k, v in catalytic.items() if not v]
            items.append(
                EvidenceItem(
                    key="catalytic_residues_not_found",
                    statement=(
                        "Catalytic element(s) not matched by the pattern scan: "
                        + ", ".join(absent)
                        + " - absence of a match is not evidence of absence in the protein"
                    ),
                    supports="context",
                    weight=0.0,
                    provenance=Provenance.STRUCTURALLY_INFERRED,
                    source="motif pattern scan",
                )
            )

        for message in impairments:
            items.append(
                EvidenceItem(
                    key="catalytic_substitution",
                    statement=message,
                    supports="impairment",
                    weight=0.7,
                    provenance=Provenance.STRUCTURALLY_INFERRED,
                    source="motif pattern scan",
                )
            )

    # ------------------------------------------------------------- aggregation
    kinase_support = sum(i.weight for i in items if i.supports == "kinase")
    against_support = sum(i.weight for i in items if i.supports == "not_kinase")
    impairment_support = sum(i.weight for i in items if i.supports == "impairment")

    verdict, protein_class, explanation, caveats = _decide(
        items=items,
        kinase_support=kinase_support,
        against_support=against_support,
        impairment_support=impairment_support,
        motifs=motifs,
    )

    classification = Classification(
        protein_class=protein_class,
        kinase_verdict=verdict,
        kinase_group=group,
        kinase_family=family,
        kinase_domain_range=domain_range,
        items=items,
        kinase_support=kinase_support,
        impairment_support=impairment_support,
        against_support=against_support,
        explanation=explanation,
    )

    provenance = _weakest_used(items)
    if provenance is Provenance.INSUFFICIENT_EVIDENCE:
        # Either nothing was supplied at all, or every item collected is context
        # that carries no weight (for example "this catalytic residue was not
        # matched by the pattern scan").  Returning a Classification object here
        # would present a conclusion the evidence does not support, and
        # INSUFFICIENT_EVIDENCE must carry no value.
        if items:
            reason = (
                "no classification evidence carried weight; only context was "
                "collected: " + "; ".join(i.statement for i in items)
            )
        else:
            reason = (
                "no classification evidence was available (no UniProt, InterPro, "
                "KLIFS or motif input)"
            )
        return Evidence.insufficient(reason, code="no_classification_evidence")

    method = Method(
        algorithm="kinasepocket.analysis.classification.classify_protein",
        parameters={
            "weights": {
                "klifs": _W_KLIFS,
                "uniprot_domain": _W_UNIPROT_DOMAIN,
                "uniprot_family": _W_UNIPROT_FAMILY,
                "interpro": _W_INTERPRO,
                "motifs_full": _W_MOTIFS_FULL,
                "motifs_partial": _W_MOTIFS_PARTIAL,
            },
            "kinase_support_threshold": _KINASE_SUPPORT_THRESHOLD,
            "sequence_length": sequence_length,
        },
    )
    evidence: Evidence[Classification] = Evidence(
        value=classification,
        provenance=provenance,
        method=method,
        confidence=_confidence(verdict, kinase_support, against_support),
    )
    for caveat in caveats:
        evidence = evidence.with_caveat(caveat)
    # Caveats from the inputs travel with the conclusion.
    for upstream in (uniprot, interpro, motifs, klifs):
        if upstream is not None:
            for caveat in upstream.caveats:
                evidence = evidence.with_caveat(caveat)
    return evidence


# --------------------------------------------------------------------- deciding


def _decide(
    *,
    items: Sequence[EvidenceItem],
    kinase_support: float,
    against_support: float,
    impairment_support: float,
    motifs: Evidence[MotifProfile] | None,
) -> tuple[KinaseVerdict, ProteinClass, list[str], list[Caveat]]:
    explanation: list[str] = []
    caveats: list[Caveat] = []

    if not items:
        return (
            KinaseVerdict.ABSTAIN,
            ProteinClass.UNKNOWN,
            ["No evidence was supplied, so no classification was made."],
            [
                Caveat(
                    "abstained",
                    "Classification abstained: no evidence available.",
                    "info",
                )
            ],
        )

    explanation.append(
        f"Aggregate support: kinase {kinase_support:.2f}, against {against_support:.2f}, "
        f"catalytic impairment {impairment_support:.2f} "
        f"(kinase call requires >= {_KINASE_SUPPORT_THRESHOLD:.2f})."
    )

    # Contradiction: both directions have real support.
    if kinase_support >= _KINASE_SUPPORT_THRESHOLD and against_support >= 0.5:
        explanation.append(
            "Evidence is contradictory: curated or signature sources disagree about "
            "the presence of a kinase domain."
        )
        caveats.append(
            Caveat(
                "contradictory_evidence",
                "Sources disagree about kinase identity; the platform abstains "
                "rather than choosing a side.",
                "critical",
            )
        )
        return KinaseVerdict.ABSTAIN, ProteinClass.UNKNOWN, explanation, caveats

    if kinase_support < _KINASE_SUPPORT_THRESHOLD:
        if against_support >= 0.5:
            explanation.append(
                "Positive evidence that this is not a protein kinase; no kinase "
                "domain was annotated by a curated source."
            )
            return (
                KinaseVerdict.NOT_A_KINASE,
                _non_kinase_class(items),
                explanation,
                caveats,
            )
        explanation.append(
            "Kinase support is below the threshold and there is no positive "
            "evidence against a kinase domain, so the question is left open."
        )
        caveats.append(
            Caveat(
                "abstained",
                "Insufficient evidence to classify kinase identity. Supply a "
                "UniProt accession or a KLIFS-annotated structure for a "
                "defensible call.",
                "info",
            )
        )
        return KinaseVerdict.ABSTAIN, ProteinClass.UNKNOWN, explanation, caveats

    # Kinase fold established.  Now, and only now, consider catalytic status.
    profile = motifs.value if motifs is not None and motifs.is_known else None

    if impairment_support >= 0.7:
        explanation.append(
            "A catalytically required residue is substituted, which is positive "
            "evidence of impaired phosphotransfer. This supports a pseudokinase "
            "assignment but does not prove catalytic death: some pseudokinases "
            "retain activity and some active kinases tolerate substitutions."
        )
        caveats.append(
            Caveat(
                "pseudokinase_is_a_prediction",
                "Pseudokinase assignment here rests on sequence evidence. "
                "Confirm with activity data before treating it as established.",
            )
        )
        return (
            KinaseVerdict.PSEUDOKINASE_LIKELY,
            ProteinClass.PSEUDOKINASE,
            explanation,
            caveats,
        )

    if profile is not None and all(profile.catalytic_residues_present.values()):
        explanation.append(
            "Kinase fold established and all three catalytic elements (beta3 "
            "lysine, HRD aspartate, DFG aspartate) were matched, so the protein "
            "is predicted to be catalytically competent."
        )
        return (
            KinaseVerdict.KINASE_CATALYTICALLY_COMPETENT,
            ProteinClass.PROTEIN_KINASE,
            explanation,
            caveats,
        )

    explanation.append(
        "Kinase fold established, but catalytic competence could not be "
        "determined: the motif scan did not match every catalytic element and no "
        "positive evidence of impairment was found. This is reported as unknown, "
        "not as pseudokinase."
    )
    caveats.append(
        Caveat(
            "catalytic_status_unknown",
            "Catalytic competence undetermined. A missing motif match is not "
            "evidence of a missing residue; supply the kinase domain range or a "
            "KLIFS-annotated structure.",
            "info",
        )
    )
    return (
        KinaseVerdict.KINASE_CATALYTIC_STATUS_UNKNOWN,
        ProteinClass.PROTEIN_KINASE,
        explanation,
        caveats,
    )


def _non_kinase_class(items: Sequence[EvidenceItem]) -> ProteinClass:
    keys = {i.key for i in items}
    if "uniprot_keyword_receptor" in keys:
        return ProteinClass.RECEPTOR
    if "uniprot_keyword_transporter" in keys:
        return ProteinClass.TRANSPORTER
    if "uniprot_keyword_regulatory" in keys:
        return ProteinClass.REGULATORY
    return ProteinClass.OTHER


def _weakest_used(items: Sequence[EvidenceItem]) -> Provenance:
    contributing = [i for i in items if i.weight > 0]
    if not contributing:
        return Provenance.INSUFFICIENT_EVIDENCE
    return Provenance(max(int(i.provenance) for i in contributing))


def _confidence(verdict: KinaseVerdict, kinase_support: float, against: float) -> float | None:
    if verdict is KinaseVerdict.ABSTAIN:
        return None
    total = kinase_support + against
    if total <= 0:
        return None
    dominant = max(kinase_support, against)
    # Bounded at 0.95: this is an evidence-coverage figure, and no aggregation of
    # annotation and pattern matching justifies claiming near-certainty.
    return round(min(0.95, 0.5 + 0.45 * (dominant / (total + 0.5))), 3)


def _family_from_text(families: Sequence[str]) -> str | None:
    for text in families:
        lowered = text.lower()
        if "family" in lowered:
            return text.strip().rstrip(".")
    return None
