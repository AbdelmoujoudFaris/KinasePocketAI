"""Kinase catalytic-motif detection on a protein sequence.

The protein-kinase fold has a small set of near-invariant motifs whose presence,
absence and spatial order carry most of the information needed to tell a
catalytically competent kinase from a pseudokinase:

===========  ==============================  ==========================================
Motif        Canonical form                  Role
===========  ==============================  ==========================================
G-loop       ``G x G x x G``                 glycine-rich loop, wraps ATP phosphates
VAIK         ``[VIL] A [VIL] K``             beta3 lysine, positions ATP alpha/beta phosphates
HRD          ``H R D``                       catalytic loop aspartate, the catalytic base
DFG          ``D F G``                       binds Mg2+; its conformation defines DFG-in/out
APE          ``A P E``                       end of the activation segment
===========  ==============================  ==========================================

**The rule this module exists to enforce:** a missing motif does *not* establish
pseudokinase identity.  Each motif is reported as an independent evidence item
with its own confidence and its own caveats.  Degenerate variants are matched
and labelled as variants rather than silently accepted or silently rejected,
because real catalytically active kinases carry some of them (for example
HRD -> HCD in several families), and some pseudokinases retain intact motifs.

Detection is pattern-based within an optional domain window, with an ordering
constraint along the sequence.  It is not an alignment to a kinase profile, and
the result is therefore ``STRUCTURALLY_INFERRED`` at best.  Where a KLIFS
annotation is available it should always be preferred: see
:mod:`kinasepocket.analysis.kinase`.
"""

from __future__ import annotations

import dataclasses
import re
from collections.abc import Iterable
from typing import Any

from ..core.provenance import Caveat, Evidence, Method

__all__ = ["MotifHit", "MotifProfile", "find_motifs", "MOTIF_ORDER"]

MOTIF_ORDER: tuple[str, ...] = ("G-loop", "VAIK", "HRD", "DFG", "APE")


@dataclasses.dataclass(frozen=True, slots=True)
class MotifHit:
    """One matched motif."""

    motif: str
    matched_sequence: str
    start: int
    """1-based position in the sequence that was scanned."""
    end: int
    is_canonical: bool
    variant_note: str | None
    key_residue_position: int | None = None
    """Position of the functionally critical residue (e.g. the VAIK lysine)."""
    key_residue: str | None = None

    def to_dict(self) -> dict[str, Any]:
        return dataclasses.asdict(self)


@dataclasses.dataclass(slots=True)
class MotifProfile:
    """The full motif picture for one sequence."""

    hits: dict[str, MotifHit]
    missing: tuple[str, ...]
    order_is_canonical: bool
    window: tuple[int, int] | None
    sequence_length: int

    @property
    def found(self) -> tuple[str, ...]:
        return tuple(m for m in MOTIF_ORDER if m in self.hits)

    @property
    def canonical_count(self) -> int:
        return sum(1 for h in self.hits.values() if h.is_canonical)

    @property
    def catalytic_residues_present(self) -> dict[str, bool]:
        """Presence of the three residues required for phosphotransfer."""
        return {
            "beta3_lysine": "VAIK" in self.hits,
            "catalytic_aspartate_HRD": "HRD" in self.hits,
            "magnesium_binding_aspartate_DFG": "DFG" in self.hits,
        }

    def to_dict(self) -> dict[str, Any]:
        return {
            "hits": {k: v.to_dict() for k, v in self.hits.items()},
            "found": list(self.found),
            "missing": list(self.missing),
            "canonical_count": self.canonical_count,
            "order_is_canonical": self.order_is_canonical,
            "window": list(self.window) if self.window else None,
            "sequence_length": self.sequence_length,
            "catalytic_residues_present": self.catalytic_residues_present,
        }


# Patterns are ordered from canonical to degenerate.  Each entry is
# (regex, is_canonical, variant note, index of the key residue within the match).
_PATTERNS: dict[str, tuple[tuple[str, bool, str | None, int | None], ...]] = {
    "G-loop": (
        (r"G.G..G", True, None, None),
        (r"G.G..[AS]", False, "final glycine replaced (GxGxxA/S)", None),
        (r"[AS].G..G", False, "first glycine replaced", None),
        (r"G.{1,2}G.{1,3}G", False, "spacing deviates from GxGxxG", None),
    ),
    "VAIK": (
        (r"[VIL]A[VIL]K", True, None, 3),
        (r"[VILMA][AGS][VILMF]K", False, "degenerate beta3 motif, lysine present", 3),
        (r"[VIL]A[VIL][RQNME]", False, "beta3 lysine substituted - catalysis impaired", 3),
    ),
    "HRD": (
        (r"HRD", True, None, 2),
        (r"H[RKQ]D", False, "arginine position substituted", 2),
        (r"[HY][RKCNS]D", False, "histidine position substituted", 2),
        (r"HRD|HCD|HGD|YRD", False, "known degenerate catalytic-loop variant", 2),
        (r"H[RKC][NEAG]", False, "catalytic aspartate substituted - catalysis impaired", 2),
    ),
    "DFG": (
        (r"DFG", True, None, 0),
        (r"D[FLWYMIV]G", False, "DFG+1 position substituted (e.g. DLG, DWG)", 0),
        (r"D[FLWYMIV][GASN]", False, "DFG+2 position substituted", 0),
        (r"[NGAES][FLWY]G", False, "magnesium-binding aspartate substituted - catalysis impaired", 0),
    ),
    "APE": (
        (r"APE", True, None, None),
        (r"[AS]P[ED]", False, "degenerate APE variant", None),
        (r"[AGSP]P[ED]", False, "weakly degenerate APE variant", None),
    ),
}

# Motifs whose loss directly removes a catalytic requirement.
_CATALYTIC_LOSS_NOTES = {
    "beta3 lysine substituted - catalysis impaired",
    "catalytic aspartate substituted - catalysis impaired",
    "magnesium-binding aspartate substituted - catalysis impaired",
}


def find_motifs(
    sequence: str,
    *,
    window: tuple[int, int] | None = None,
    require_order: bool = True,
) -> Evidence[MotifProfile]:
    """Scan ``sequence`` for kinase catalytic motifs.

    ``window`` restricts the scan to a 1-based inclusive residue range, which
    should be the annotated kinase domain when one is known; scanning a
    multi-domain protein without a window produces spurious matches.

    With ``require_order``, each motif is searched only downstream of the
    previous one, which is how the kinase fold is actually arranged and which
    removes most false positives.
    """
    seq = "".join(sequence.split()).upper()
    if not seq:
        return Evidence.insufficient("empty sequence", code="empty_sequence")

    offset = 0
    scan = seq
    if window is not None:
        lo, hi = window
        lo = max(1, lo)
        hi = min(len(seq), hi)
        if hi <= lo:
            return Evidence.insufficient(
                f"invalid motif scan window {window!r}", code="bad_window"
            )
        scan = seq[lo - 1 : hi]
        offset = lo - 1

    hits: dict[str, MotifHit] = {}
    cursor = 0
    for motif in MOTIF_ORDER:
        hit = _search(motif, scan, start=cursor if require_order else 0, offset=offset)
        if hit is not None:
            hits[motif] = hit
            if require_order:
                # Continue after this match, so motifs cannot overlap.
                cursor = hit.end - offset
        # A missing motif does not stop the scan: later motifs are still sought.

    missing = tuple(m for m in MOTIF_ORDER if m not in hits)
    positions = [hits[m].start for m in MOTIF_ORDER if m in hits]
    order_ok = positions == sorted(positions)

    profile = MotifProfile(
        hits=hits,
        missing=missing,
        order_is_canonical=order_ok,
        window=window,
        sequence_length=len(seq),
    )

    method = Method(
        algorithm="kinasepocket.analysis.motifs.find_motifs",
        parameters={
            "require_order": require_order,
            "window": list(window) if window else None,
            "patterns": {k: [p[0] for p in v] for k, v in _PATTERNS.items()},
        },
    )

    evidence = Evidence.inferred(profile, method)

    # Confidence reflects how much of the canonical architecture is present and
    # in order.  It is a coverage figure, deliberately not dressed up as a
    # probability of being a kinase.
    coverage = len(hits) / len(MOTIF_ORDER)
    canonical_fraction = profile.canonical_count / len(MOTIF_ORDER)
    score = 0.6 * coverage + 0.4 * canonical_fraction
    if not order_ok:
        score *= 0.5
    evidence = dataclasses.replace(evidence, confidence=round(min(1.0, score), 3))

    for caveat in _profile_caveats(profile, window):
        evidence = evidence.with_caveat(caveat)
    return evidence


def _search(motif: str, scan: str, *, start: int, offset: int) -> MotifHit | None:
    for pattern, canonical, note, key_index in _PATTERNS[motif]:
        match = re.compile(pattern).search(scan, start)
        if match is None:
            continue
        key_pos = None
        key_res = None
        if key_index is not None and key_index < len(match.group(0)):
            key_pos = offset + match.start() + key_index + 1
            key_res = match.group(0)[key_index]
        return MotifHit(
            motif=motif,
            matched_sequence=match.group(0),
            start=offset + match.start() + 1,
            end=offset + match.end(),
            is_canonical=canonical,
            variant_note=note,
            key_residue_position=key_pos,
            key_residue=key_res,
        )
    return None


def _profile_caveats(profile: MotifProfile, window: tuple[int, int] | None) -> Iterable[Caveat]:
    out: list[Caveat] = []

    if window is None and profile.sequence_length > 600:
        out.append(
            Caveat(
                "no_domain_window",
                "Motifs were scanned across the whole sequence without a kinase "
                "domain window; in a multi-domain protein some matches may be "
                "coincidental. Supply a domain range for a reliable scan.",
            )
        )

    if profile.missing:
        out.append(
            Caveat(
                "motifs_not_found",
                "Not found: " + ", ".join(profile.missing)
                + ". Absence of a motif is evidence about this pattern search "
                "only; it does not by itself establish that the protein is a "
                "pseudokinase or catalytically dead.",
            )
        )

    if not profile.order_is_canonical and len(profile.hits) > 1:
        out.append(
            Caveat(
                "non_canonical_motif_order",
                "Matched motifs are not in the canonical N-to-C order, which "
                "suggests spurious matches rather than a genuine kinase fold.",
                "critical",
            )
        )

    for hit in profile.hits.values():
        if hit.variant_note in _CATALYTIC_LOSS_NOTES:
            out.append(
                Caveat(
                    "catalytic_residue_substituted",
                    f"{hit.motif}: {hit.variant_note} (matched {hit.matched_sequence!r} "
                    f"at position {hit.start}). This is one line of evidence toward "
                    "catalytic incompetence and must be combined with structural "
                    "and annotation evidence before any conclusion.",
                )
            )
        elif hit.variant_note:
            out.append(
                Caveat(
                    "motif_variant",
                    f"{hit.motif}: {hit.variant_note} (matched {hit.matched_sequence!r}).",
                    "info",
                )
            )

    out.append(
        Caveat(
            "pattern_based_method",
            "Motif assignment is regular-expression pattern matching, not "
            "profile alignment. Prefer KLIFS annotation where available.",
            "info",
        )
    )
    return out
