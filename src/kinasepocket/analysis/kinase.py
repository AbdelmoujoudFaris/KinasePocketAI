"""Kinase-specific structural annotation.

What this module does:

* locates the kinase catalytic machinery in a **structure** (not just a
  sequence): the glycine-rich loop, the beta3 lysine, the alphaC glutamate, the
  HRD catalytic aspartate, the DFG motif and the gatekeeper;
* measures the geometry that defines the conformational state - the
  Lys-Glu salt bridge, and the two DFG-Phe distances used by the standard
  structural nomenclature;
* assigns DFG-in / DFG-out / DFG-intermediate and alphaC-in / alphaC-out from
  those measurements;
* maps the KLIFS 85-residue pocket onto the structure's own numbering when a
  KLIFS annotation is available.

What it deliberately does **not** do:

* It does not present a computed conformational state as curated truth.  The
  distance measurements are coordinate observations, but the *state labels* are
  threshold-based predictions, and the thresholds are provisional until the
  Phase 4 benchmark against KLIFS is run.  Every assignment therefore carries a
  caveat saying so, and KLIFS's own annotation always takes precedence when it
  exists.
* It does not transfer KLIFS numbering onto a structure KLIFS has not curated
  and call it annotation.  That transfer is ``STRUCTURALLY_INFERRED``.

Method reference: the two-distance scheme for DFG state (distance from the
alphaC-Glu(+4) CA and from the beta3-Lys CA to the DFG-Phe ring) follows the
structural nomenclature of Modi & Dunbrack (PNAS 2019); the salt-bridge
criterion for alphaC-in/out is the long-standing Lys-Glu ion-pair distance.
Thresholds are parameters of this module, recorded with every result.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Sequence
from typing import Any

from ..core.provenance import Caveat, Evidence, Method
from ..data.klifs import POCKET_LENGTH, KlifsStructure, subregion_for_position
from ..io.structure import Chain, ParsedStructure, Residue
from .motifs import MotifProfile, find_motifs

__all__ = [
    "CatalyticElements",
    "ConformationMeasurements",
    "KinaseAnnotation",
    "annotate_kinase_structure",
    "DEFAULT_THRESHOLDS",
]

DEFAULT_THRESHOLDS: dict[str, float] = {
    # Lys(beta3) NZ to Glu(alphaC) carboxylate: formed ion pair.
    "salt_bridge_formed_a": 4.0,
    "salt_bridge_broken_a": 6.0,
    # Two-distance DFG scheme (see module docstring).
    "dfg_d1_in_min_a": 11.0,
    "dfg_d2_in_max_a": 11.0,
    "dfg_d1_out_max_a": 11.0,
    "dfg_d2_out_min_a": 14.0,
}


@dataclasses.dataclass(frozen=True, slots=True)
class CatalyticElements:
    """The located catalytic machinery, in the structure's own numbering."""

    chain_id: str
    g_loop: tuple[str, ...]
    beta3_lysine: str | None
    alpha_c_glutamate: str | None
    hrd_aspartate: str | None
    dfg_aspartate: str | None
    dfg_phenylalanine: str | None
    dfg_glycine: str | None
    gatekeeper: str | None
    hinge: tuple[str, ...]

    def to_dict(self) -> dict[str, Any]:
        return dataclasses.asdict(self)


@dataclasses.dataclass(frozen=True, slots=True)
class ConformationMeasurements:
    """Distances measured on the coordinates, before any interpretation."""

    salt_bridge_a: float | None
    dfg_d1_a: float | None
    """alphaC-Glu(+4) CA to DFG-Phe ring centroid."""
    dfg_d2_a: float | None
    """beta3-Lys CA to DFG-Phe ring centroid."""
    atoms_used: dict[str, str]

    def to_dict(self) -> dict[str, Any]:
        return {
            "salt_bridge_a": self.salt_bridge_a,
            "dfg_d1_a": self.dfg_d1_a,
            "dfg_d2_a": self.dfg_d2_a,
            "atoms_used": self.atoms_used,
        }


@dataclasses.dataclass(slots=True)
class KinaseAnnotation:
    """Complete kinase-specific annotation of one chain."""

    chain_id: str
    elements: CatalyticElements
    measurements: ConformationMeasurements
    dfg_state: str
    dfg_state_basis: str
    alpha_c_state: str
    alpha_c_state_basis: str
    klifs_pocket: dict[int, str] | None
    klifs_source_structure: str | None
    pocket_subregions: dict[str, list[str]] | None
    thresholds: dict[str, float]
    motif_profile: dict[str, Any] | None

    @property
    def conformation_summary(self) -> str:
        return f"DFG-{self.dfg_state} / alphaC-{self.alpha_c_state}"

    @property
    def inhibitor_type_compatibility(self) -> dict[str, str]:
        """Which inhibitor types the observed conformation is compatible with.

        Compatibility is a structural statement about the conformation, not a
        prediction that any particular compound will bind.
        """
        dfg = self.dfg_state
        ac = self.alpha_c_state
        out: dict[str, str] = {}
        if dfg == "in" and ac == "in":
            out["type_I"] = "compatible (active-like, ATP site available)"
            out["type_II"] = "incompatible (back pocket closed by DFG-in)"
        elif dfg == "out":
            out["type_I"] = "ATP site present but conformation is inactive-like"
            out["type_II"] = "compatible (DFG-out opens the allosteric back pocket)"
        else:
            out["type_I"] = "undetermined"
            out["type_II"] = "undetermined"
        if ac == "out":
            out["type_III"] = "possible (alphaC-out can open an allosteric site)"
        else:
            out["type_III"] = "unlikely from this conformation alone"
        out["note"] = (
            "Compatibility follows from the measured conformation only. It is not "
            "a binding prediction and not a selectivity claim."
        )
        return out

    def to_dict(self) -> dict[str, Any]:
        return {
            "chain_id": self.chain_id,
            "catalytic_elements": self.elements.to_dict(),
            "measurements": self.measurements.to_dict(),
            "dfg_state": self.dfg_state,
            "dfg_state_basis": self.dfg_state_basis,
            "alpha_c_state": self.alpha_c_state,
            "alpha_c_state_basis": self.alpha_c_state_basis,
            "conformation_summary": self.conformation_summary,
            "klifs_pocket": (
                {str(k): v for k, v in self.klifs_pocket.items()} if self.klifs_pocket else None
            ),
            "klifs_source_structure": self.klifs_source_structure,
            "pocket_subregions": self.pocket_subregions,
            "inhibitor_type_compatibility": self.inhibitor_type_compatibility,
            "thresholds": self.thresholds,
            "motif_profile": self.motif_profile,
        }


# --------------------------------------------------------------------- entry point


def annotate_kinase_structure(
    parsed: ParsedStructure,
    *,
    chain_id: str | None = None,
    klifs: Evidence[tuple[KlifsStructure, ...]] | None = None,
    domain_range: tuple[int, int] | None = None,
    thresholds: dict[str, float] | None = None,
) -> Evidence[KinaseAnnotation]:
    """Annotate the kinase machinery and conformational state of one chain."""
    thr = {**DEFAULT_THRESHOLDS, **(thresholds or {})}

    chain = _pick_chain(parsed, chain_id)
    if chain is None:
        return Evidence.insufficient(
            f"chain {chain_id!r} not found in the structure" if chain_id else "no polymer chain",
            code="chain_not_found",
        )

    sequence = chain.sequence
    if len(sequence) < 150:
        return Evidence.insufficient(
            f"chain {chain.chain_id} has only {len(sequence)} modelled residues, "
            "too few to contain a complete kinase domain",
            code="chain_too_short",
        )

    motif_evidence = find_motifs(sequence, window=_window_in_chain(chain, domain_range))
    if not motif_evidence.is_known:
        return Evidence.insufficient(
            "catalytic motifs could not be located in this chain",
            code="motifs_not_located",
        )
    profile: MotifProfile = motif_evidence.value

    elements = _locate_elements(chain, profile)
    measurements = _measure(chain, elements)

    dfg_state, dfg_basis = _assign_dfg(measurements, thr)
    ac_state, ac_basis = _assign_alpha_c(measurements, thr)

    klifs_pocket: dict[int, str] | None = None
    klifs_structure_id: str | None = None
    subregions: dict[str, list[str]] | None = None
    klifs_entry: KlifsStructure | None = None

    if klifs is not None and klifs.is_known and klifs.value:
        klifs_entry = _match_klifs_entry(klifs.value, chain.chain_id)
        if klifs_entry is not None and klifs_entry.pocket_sequence:
            klifs_pocket = _map_klifs_pocket(chain, klifs_entry.pocket_sequence)
            klifs_structure_id = f"KLIFS:{klifs_entry.structure_id}"
            if klifs_pocket:
                subregions = _group_subregions(klifs_pocket)
                # The gatekeeper and the hinge are defined by their KLIFS pocket
                # positions, so they can only be named when the pocket is mapped.
                # Without KLIFS they stay unknown rather than being guessed.
                elements = dataclasses.replace(
                    elements,
                    gatekeeper=klifs_pocket.get(45),
                    hinge=tuple(
                        label
                        for position in (46, 47, 48)
                        if (label := klifs_pocket.get(position)) is not None
                    ),
                )

    annotation = KinaseAnnotation(
        chain_id=chain.chain_id,
        elements=elements,
        measurements=measurements,
        dfg_state=dfg_state,
        dfg_state_basis=dfg_basis,
        alpha_c_state=ac_state,
        alpha_c_state_basis=ac_basis,
        klifs_pocket=klifs_pocket,
        klifs_source_structure=klifs_structure_id,
        pocket_subregions=subregions,
        thresholds=thr,
        motif_profile=profile.to_dict(),
    )

    # Provenance: the measurements are observations of the coordinates, but the
    # state labels are threshold predictions, so the record as a whole is a
    # prediction.  When KLIFS has curated this exact structure, its own
    # conformation call is reported and preferred.
    method = Method(
        algorithm="kinasepocket.analysis.kinase.annotate_kinase_structure",
        parameters={
            "thresholds": thr,
            "chain_id": chain.chain_id,
            "domain_range": list(domain_range) if domain_range else None,
            "dfg_method": "two-distance scheme (Modi & Dunbrack, PNAS 2019)",
            "alpha_c_method": "beta3-Lys / alphaC-Glu salt-bridge distance",
        },
    )
    evidence = Evidence.predicted(annotation, method)

    for caveat in _annotation_caveats(annotation, parsed, klifs_entry, klifs):
        evidence = evidence.with_caveat(caveat)
    for caveat in motif_evidence.caveats:
        evidence = evidence.with_caveat(caveat)

    return evidence


# ------------------------------------------------------------------- location


def _pick_chain(parsed: ParsedStructure, chain_id: str | None) -> Chain | None:
    if chain_id:
        return parsed.chain(chain_id)
    polymer_chains = [c for c in parsed.chains if c.polymer]
    if not polymer_chains:
        return None
    # Longest chain is the best default guess for the kinase domain chain.
    return max(polymer_chains, key=lambda c: c.length)


def _window_in_chain(chain: Chain, domain_range: tuple[int, int] | None) -> tuple[int, int] | None:
    """Translate an author-numbering domain range into sequence indices."""
    if domain_range is None:
        return None
    lo_label, hi_label = domain_range
    lo_idx = hi_idx = None
    for index, residue in enumerate(chain.polymer, start=1):
        if lo_idx is None and residue.seq_id >= lo_label:
            lo_idx = index
        if residue.seq_id <= hi_label:
            hi_idx = index
    if lo_idx is None or hi_idx is None or hi_idx <= lo_idx:
        return None
    return (lo_idx, hi_idx)


def _locate_elements(chain: Chain, profile: MotifProfile) -> CatalyticElements:
    """Map motif positions (sequence indices) onto residue labels."""
    polymer = chain.polymer

    def label_at(index_1based: int | None) -> str | None:
        if index_1based is None or not 1 <= index_1based <= len(polymer):
            return None
        return polymer[index_1based - 1].label

    g_loop_hit = profile.hits.get("G-loop")
    vaik = profile.hits.get("VAIK")
    hrd = profile.hits.get("HRD")
    dfg = profile.hits.get("DFG")

    g_loop = ()
    if g_loop_hit is not None:
        g_loop = tuple(
            label
            for label in (
                label_at(i) for i in range(g_loop_hit.start, g_loop_hit.end + 1)
            )
            if label
        )

    beta3_lys = label_at(vaik.key_residue_position) if vaik else None

    # The alphaC glutamate pairs with the beta3 lysine.  It is found as the
    # glutamate whose carboxylate is closest to the lysine NZ among glutamates
    # downstream of the beta3 lysine and upstream of the HRD - a geometric
    # identification rather than a sequence guess, which is more robust across
    # families.
    alpha_c_glu = _find_alpha_c_glutamate(chain, beta3_lys, hrd.start if hrd else None)

    hrd_asp = label_at(hrd.key_residue_position) if hrd else None

    dfg_asp = dfg_phe = dfg_gly = None
    if dfg is not None:
        dfg_asp = label_at(dfg.start)
        dfg_phe = label_at(dfg.start + 1)
        dfg_gly = label_at(dfg.start + 2)

    # Gatekeeper: the residue immediately preceding the hinge, conventionally
    # three residues before the start of the alphaD helix.  Located here
    # relative to the beta5 strand by its position between alphaC and the
    # catalytic loop: taken as the residue 45 positions into the KLIFS pocket
    # when available, otherwise left unknown rather than guessed.
    gatekeeper = None
    hinge: tuple[str, ...] = ()

    return CatalyticElements(
        chain_id=chain.chain_id,
        g_loop=g_loop,
        beta3_lysine=beta3_lys,
        alpha_c_glutamate=alpha_c_glu,
        hrd_aspartate=hrd_asp,
        dfg_aspartate=dfg_asp,
        dfg_phenylalanine=dfg_phe,
        dfg_glycine=dfg_gly,
        gatekeeper=gatekeeper,
        hinge=hinge,
    )


def _find_alpha_c_glutamate(
    chain: Chain, beta3_lysine_label: str | None, hrd_index: int | None
) -> str | None:
    """Identify the alphaC glutamate by proximity to the beta3 lysine NZ."""
    if beta3_lysine_label is None:
        return None
    lys = _residue_by_label(chain, beta3_lysine_label)
    if lys is None:
        return None
    nz = lys.atom("NZ") or lys.atom("CA")
    if nz is None:
        return None

    lys_index = None
    for index, residue in enumerate(chain.polymer, start=1):
        if residue.label == beta3_lysine_label:
            lys_index = index
            break
    if lys_index is None:
        return None

    upper = hrd_index if hrd_index else len(chain.polymer)
    best: tuple[float, str] | None = None
    for index in range(lys_index + 1, min(upper, len(chain.polymer)) + 1):
        residue = chain.polymer[index - 1]
        if residue.name.upper() not in {"GLU", "ASP", "CGU"}:
            continue
        carboxylate = (
            residue.atom("OE1")
            or residue.atom("OE2")
            or residue.atom("OD1")
            or residue.atom("CD")
        )
        if carboxylate is None:
            continue
        d = _dist(nz.coord, carboxylate.coord)
        # Only consider residues plausibly in the alphaC ion pair; beyond 15 A
        # the identification is meaningless.
        if d <= 15.0 and (best is None or d < best[0]):
            best = (d, residue.label)
    return best[1] if best else None


# ----------------------------------------------------------------- measurement


def _measure(chain: Chain, elements: CatalyticElements) -> ConformationMeasurements:
    atoms_used: dict[str, str] = {}

    salt_bridge = None
    lys = _residue_by_label(chain, elements.beta3_lysine)
    glu = _residue_by_label(chain, elements.alpha_c_glutamate)
    if lys is not None and glu is not None:
        nz = lys.atom("NZ")
        oe = glu.atom("OE1") or glu.atom("OE2") or glu.atom("OD1")
        if nz is not None and oe is not None:
            salt_bridge = round(_dist(nz.coord, oe.coord), 2)
            atoms_used["salt_bridge"] = f"{lys.label}:NZ - {glu.label}:{oe.name}"

    d1 = d2 = None
    phe = _residue_by_label(chain, elements.dfg_phenylalanine)
    ring = _ring_centroid(phe) if phe is not None else None
    if ring is not None:
        atoms_used["dfg_phe_ring"] = f"{phe.label}: ring centroid"
        # D1: CA of the residue four positions after the alphaC glutamate.
        glu_plus4 = _offset_residue(chain, elements.alpha_c_glutamate, 4)
        if glu_plus4 is not None:
            ca = glu_plus4.atom("CA")
            if ca is not None:
                d1 = round(_dist(ca.coord, ring), 2)
                atoms_used["dfg_d1"] = f"{glu_plus4.label}:CA - {phe.label}:ring"
        if lys is not None:
            ca = lys.atom("CA")
            if ca is not None:
                d2 = round(_dist(ca.coord, ring), 2)
                atoms_used["dfg_d2"] = f"{lys.label}:CA - {phe.label}:ring"

    return ConformationMeasurements(
        salt_bridge_a=salt_bridge, dfg_d1_a=d1, dfg_d2_a=d2, atoms_used=atoms_used
    )


def _assign_dfg(m: ConformationMeasurements, thr: dict[str, float]) -> tuple[str, str]:
    if m.dfg_d1_a is None or m.dfg_d2_a is None:
        return (
            "unknown",
            "the DFG-Phe ring and/or the alphaC reference residue could not be "
            "located in the model, so no distance could be measured",
        )
    d1, d2 = m.dfg_d1_a, m.dfg_d2_a
    if d1 >= thr["dfg_d1_in_min_a"] and d2 <= thr["dfg_d2_in_max_a"]:
        return (
            "in",
            f"D1 = {d1} A (>= {thr['dfg_d1_in_min_a']}) and D2 = {d2} A "
            f"(<= {thr['dfg_d2_in_max_a']}): the DFG phenylalanine occupies the "
            "back pocket, so the ATP site is open and the back pocket closed",
        )
    if d1 <= thr["dfg_d1_out_max_a"] and d2 >= thr["dfg_d2_out_min_a"]:
        return (
            "out",
            f"D1 = {d1} A (<= {thr['dfg_d1_out_max_a']}) and D2 = {d2} A "
            f"(>= {thr['dfg_d2_out_min_a']}): the DFG phenylalanine has moved into "
            "the ATP site, opening the allosteric back pocket",
        )
    return (
        "intermediate",
        f"D1 = {d1} A and D2 = {d2} A match neither the DFG-in nor the DFG-out "
        "criterion; the conformation is intermediate or the thresholds do not "
        "apply to this family",
    )


def _assign_alpha_c(m: ConformationMeasurements, thr: dict[str, float]) -> tuple[str, str]:
    if m.salt_bridge_a is None:
        return (
            "unknown",
            "the beta3 lysine and/or alphaC glutamate side chain is missing from "
            "the model, so the ion pair could not be measured",
        )
    d = m.salt_bridge_a
    if d <= thr["salt_bridge_formed_a"]:
        return (
            "in",
            f"Lys-Glu ion pair at {d} A (<= {thr['salt_bridge_formed_a']}): the "
            "salt bridge is formed, which is the active-like alphaC-in arrangement",
        )
    if d >= thr["salt_bridge_broken_a"]:
        return (
            "out",
            f"Lys-Glu distance {d} A (>= {thr['salt_bridge_broken_a']}): the ion "
            "pair is broken, the inactive-like alphaC-out arrangement",
        )
    return (
        "intermediate",
        f"Lys-Glu distance {d} A falls between the formed and broken thresholds; "
        "the state is ambiguous and is not forced into a category",
    )


# ----------------------------------------------------------------- KLIFS mapping


def _match_klifs_entry(
    entries: Sequence[KlifsStructure], chain_id: str
) -> KlifsStructure | None:
    for entry in entries:
        if (entry.chain or "").upper() == chain_id.upper():
            return entry
    return entries[0] if entries else None


def _map_klifs_pocket(chain: Chain, pocket_sequence: str) -> dict[int, str]:
    """Map KLIFS pocket positions onto this chain's residue labels.

    The KLIFS pocket sequence is an 85-character string with ``-`` for
    positions missing from the model.  The mapping is established by locating
    the pocket's contiguous segments in the chain sequence; positions that
    cannot be placed unambiguously are left out rather than approximated.
    """
    mapping: dict[int, str] = {}
    sequence = chain.sequence
    if not pocket_sequence or not sequence:
        return mapping

    # Walk the pocket string, splitting it into gap-free segments and locating
    # each segment in the chain sequence.
    position = 1
    index = 0
    search_from = 0
    while index < len(pocket_sequence) and position <= POCKET_LENGTH:
        char = pocket_sequence[index]
        if char == "-":
            index += 1
            position += 1
            continue
        # Collect the maximal gap-free run.
        start_pos = position
        run_chars: list[str] = []
        while index < len(pocket_sequence) and pocket_sequence[index] != "-":
            run_chars.append(pocket_sequence[index])
            index += 1
            position += 1
        run = "".join(run_chars)
        if len(run) < 3:
            continue  # too short to place unambiguously
        found = sequence.find(run, search_from)
        if found == -1:
            found = sequence.find(run)
        if found == -1:
            continue
        if sequence.find(run, found + 1) != -1 and len(run) < 5:
            continue  # ambiguous placement; skip rather than guess
        for offset, _char in enumerate(run):
            residue = chain.polymer[found + offset]
            mapping[start_pos + offset] = residue.label
        search_from = found + len(run)
    return mapping


def _group_subregions(pocket: dict[int, str]) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    for position, label in sorted(pocket.items()):
        name = subregion_for_position(position)
        if name is None:
            continue
        out.setdefault(name, []).append(label)
    return out


# --------------------------------------------------------------------- caveats


def _annotation_caveats(
    annotation: KinaseAnnotation,
    parsed: ParsedStructure,
    klifs_entry: KlifsStructure | None,
    klifs: Evidence[tuple[KlifsStructure, ...]] | None,
) -> list[Caveat]:
    out: list[Caveat] = []

    out.append(
        Caveat(
            "conformation_thresholds_provisional",
            "DFG and alphaC state labels come from distance thresholds that have "
            "not yet been benchmarked against KLIFS in this installation. The "
            "distances themselves are measurements; the labels are provisional "
            "predictions.",
        )
    )

    missing = [
        name
        for name, value in (
            ("beta3 lysine", annotation.elements.beta3_lysine),
            ("alphaC glutamate", annotation.elements.alpha_c_glutamate),
            ("HRD aspartate", annotation.elements.hrd_aspartate),
            ("DFG aspartate", annotation.elements.dfg_aspartate),
            ("DFG phenylalanine", annotation.elements.dfg_phenylalanine),
        )
        if value is None
    ]
    if missing:
        out.append(
            Caveat(
                "catalytic_elements_not_located",
                "Not located in this structure: " + ", ".join(missing)
                + ". This may be a modelling gap rather than a biological absence.",
            )
        )

    if annotation.dfg_state == "unknown" or annotation.alpha_c_state == "unknown":
        out.append(
            Caveat(
                "conformation_undetermined",
                "At least one conformational state could not be determined and is "
                "reported as unknown rather than assumed to be the active state.",
            )
        )

    if klifs_entry is not None:
        klifs_dfg = (klifs_entry.dfg or "unknown").lower()
        out.append(
            Caveat(
                "klifs_conformation_available",
                f"KLIFS curates this structure as {klifs_entry.conformation_summary}. "
                "Where KLIFS and the computed assignment differ, prefer KLIFS.",
                "info",
            )
        )
        computed_dfg = annotation.dfg_state
        if klifs_dfg in {"in", "out"} and computed_dfg in {"in", "out"} and klifs_dfg != computed_dfg:
            out.append(
                Caveat(
                    "conformation_disagreement",
                    f"Computed DFG-{computed_dfg} disagrees with KLIFS DFG-{klifs_dfg}. "
                    "The disagreement is reported, not resolved silently; treat the "
                    "computed label as unreliable for this structure.",
                    "critical",
                )
            )
        if annotation.klifs_pocket is not None:
            placed = len(annotation.klifs_pocket)
            if placed < POCKET_LENGTH:
                out.append(
                    Caveat(
                        "klifs_pocket_partially_mapped",
                        f"{placed} of {POCKET_LENGTH} KLIFS pocket positions were "
                        "mapped onto this chain; unmappable positions were omitted "
                        "rather than approximated.",
                        "info" if placed > 70 else "warning",
                    )
                )
    elif klifs is not None and not klifs.is_known:
        out.append(
            Caveat(
                "klifs_numbering_unavailable",
                "No KLIFS annotation for this structure, so the 85-residue pocket "
                "numbering and curated conformational state are unavailable. "
                "Subregion analysis is limited to what geometry alone supports.",
            )
        )

    if parsed.b_factor_is_plddt:
        plddt = parsed.plddt_by_residue() or {}
        relevant = [
            plddt.get(label)
            for label in (
                annotation.elements.beta3_lysine,
                annotation.elements.alpha_c_glutamate,
                annotation.elements.dfg_aspartate,
                annotation.elements.dfg_phenylalanine,
            )
            if label and label in plddt
        ]
        low = [v for v in relevant if v is not None and v < 70]
        if low:
            out.append(
                Caveat(
                    "catalytic_region_low_confidence",
                    f"{len(low)} catalytic element(s) lie in regions with pLDDT < 70 "
                    "in this predicted model. Conformational state assignment from "
                    "a predicted structure is unreliable: AlphaFold models are "
                    "biased toward the active-like conformation.",
                    "critical",
                )
            )
        else:
            out.append(
                Caveat(
                    "predicted_structure_conformation",
                    "Conformational state was measured on a predicted model. "
                    "Predicted kinase models are biased toward active-like "
                    "conformations and should not be used to claim DFG-out.",
                )
            )

    return out


# --------------------------------------------------------------------- geometry


def _residue_by_label(chain: Chain, label: str | None) -> Residue | None:
    if label is None:
        return None
    for residue in chain.polymer:
        if residue.label == label:
            return residue
    return None


def _offset_residue(chain: Chain, label: str | None, offset: int) -> Residue | None:
    if label is None:
        return None
    for index, residue in enumerate(chain.polymer):
        if residue.label == label:
            target = index + offset
            if 0 <= target < len(chain.polymer):
                return chain.polymer[target]
            return None
    return None


def _ring_centroid(residue: Residue) -> tuple[float, float, float] | None:
    """Centroid of an aromatic side-chain ring, or None when unavailable."""
    names = ("CG", "CD1", "CD2", "CE1", "CE2", "CZ")
    atoms = [residue.atom(n) for n in names]
    present = [a for a in atoms if a is not None]
    if len(present) < 4:
        cz = residue.atom("CZ")
        return cz.coord if cz is not None else None
    n = len(present)
    return (
        sum(a.coord[0] for a in present) / n,
        sum(a.coord[1] for a in present) / n,
        sum(a.coord[2] for a in present) / n,
    )


def _dist(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2) ** 0.5
