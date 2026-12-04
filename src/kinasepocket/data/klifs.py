"""KLIFS client.

KLIFS is the scientific backbone of the kinase-specific engine: it supplies the
85-residue binding-site numbering, the pocket subregion definitions, and the
conformational-state annotations (DFG-in/out, alphaC-in/out) for kinases with
solved structures.

Two deliberate design decisions, both from the Phase 0 audit:

* This is a **thin, direct REST client** rather than a wrapper around
  OpenCADD's generated client, so the platform is not blocked by that
  dependency's maintenance status.  OpenCADD remains the reference for what the
  endpoints mean.
* KLIFS annotations are ``DATABASE_ANNOTATED`` **only for the structure they
  were derived from**.  Transferring KLIFS numbering onto a different or
  predicted structure is ``STRUCTURALLY_INFERRED`` and must be degraded
  explicitly by the caller.

The 85-position pocket definition and its subregions are reproduced here as
data, so that a KLIFS outage degrades gracefully into "numbering unavailable"
rather than into a wrong answer.
"""

from __future__ import annotations

import dataclasses
from typing import Any

from ..core.errors import DataSourceError
from ..core.provenance import Caveat, Evidence
from .fetch import Fetcher

__all__ = [
    "KlifsStructure",
    "KlifsClient",
    "POCKET_LENGTH",
    "POCKET_SUBREGIONS",
    "subregion_for_position",
]

_BASE = "https://klifs.net/api"

POCKET_LENGTH = 85
"""The KLIFS binding-site definition is a fixed 85-residue alignment."""

# Subregions of the 85-residue KLIFS pocket, as 1-based inclusive ranges over
# the alignment positions.  Source: the KLIFS binding-site definition
# (van Linden et al. 2014; Kooistra et al. 2016).
POCKET_SUBREGIONS: dict[str, tuple[int, int]] = {
    "beta1": (1, 3),
    "g.loop": (4, 9),
    "beta2": (10, 13),
    "beta3": (14, 19),
    "alphaC": (20, 30),
    "b.l": (31, 37),
    "beta4": (38, 41),
    "beta5": (42, 46),
    "GK": (45, 45),
    "hinge": (46, 48),
    "linker": (49, 52),
    "alphaD": (53, 59),
    "alphaE": (60, 64),
    "beta6": (65, 67),
    "catalytic.loop": (68, 75),
    "beta7": (76, 78),
    "beta8": (79, 80),
    "DFG": (81, 83),
    "alpha1": (84, 85),
}


def subregion_for_position(position: int) -> str | None:
    """Name the KLIFS subregion containing a 1-based pocket position."""
    if not 1 <= position <= POCKET_LENGTH:
        return None
    # GK (gatekeeper) is a single position nested inside beta5; report it first.
    if POCKET_SUBREGIONS["GK"][0] == position:
        return "GK"
    for name, (lo, hi) in POCKET_SUBREGIONS.items():
        if name == "GK":
            continue
        if lo <= position <= hi:
            return name
    return None


@dataclasses.dataclass(frozen=True, slots=True)
class KlifsStructure:
    """One KLIFS-annotated kinase structure."""

    structure_id: int
    pdb_id: str
    chain: str | None
    alt_model: str | None
    kinase_name: str | None
    kinase_family: str | None
    kinase_group: str | None
    species: str | None
    dfg: str | None
    alpha_c: str | None
    resolution_a: float | None
    quality_score: float | None
    pocket_sequence: str | None
    ligand_code: str | None
    allosteric_ligand_code: str | None
    missing_residues: int | None

    @property
    def conformation_summary(self) -> str:
        dfg = self.dfg or "unknown"
        ac = self.alpha_c or "unknown"
        return f"DFG-{dfg} / alphaC-{ac}"

    @property
    def pocket_is_complete(self) -> bool:
        return bool(self.pocket_sequence) and len(self.pocket_sequence or "") == POCKET_LENGTH

    def to_dict(self) -> dict[str, Any]:
        d = dataclasses.asdict(self)
        d["conformation_summary"] = self.conformation_summary
        d["pocket_is_complete"] = self.pocket_is_complete
        return d


class KlifsClient:
    """Cache-first access to the KLIFS REST API."""

    name = "KLIFS"

    def __init__(self, fetcher: Fetcher) -> None:
        self.fetcher = fetcher

    # ------------------------------------------------------------- structures

    def structures_for_pdb(
        self, pdb_id: str, *, force_refresh: bool = False
    ) -> Evidence[tuple[KlifsStructure, ...]]:
        """KLIFS annotations for every chain/model of a PDB entry."""
        pid = pdb_id.strip().lower()
        url = f"{_BASE}/structures_pdb_list?pdb-codes={pid}"
        try:
            result = self.fetcher.fetch(
                url,
                namespace="klifs-structures",
                key_parts=(pid,),
                ext="json",
                accept="application/json",
                force_refresh=force_refresh,
                max_age_days=90.0,
            )
        except DataSourceError as exc:
            return Evidence.insufficient(
                f"KLIFS could not be reached for {pid.upper()} ({exc}); "
                "kinase-specific pocket numbering is unavailable",
                code="klifs_unavailable",
            )

        payload = result.json()
        if not isinstance(payload, list) or not payload:
            return Evidence.insufficient(
                f"{pid.upper()} has no KLIFS annotation (it may not be a kinase, "
                "or it may not yet be curated)",
                code="klifs_not_annotated",
            )

        structures = tuple(self._parse_structure(item) for item in payload if isinstance(item, dict))
        if not structures:
            return Evidence.insufficient(
                f"KLIFS returned an unrecognised payload for {pid.upper()}",
                code="klifs_unparsed",
            )

        evidence = Evidence.annotated(structures, result.source(self.name, identifier=pid.upper()))
        incomplete = [s for s in structures if not s.pocket_is_complete]
        if incomplete:
            evidence = evidence.with_caveat(
                Caveat(
                    "klifs_incomplete_pocket",
                    f"{len(incomplete)} of {len(structures)} KLIFS entries have an "
                    "incomplete 85-residue pocket (missing residues in the model); "
                    "subregion analysis for those is partial.",
                )
            )
        if any(s.dfg is None or s.alpha_c is None for s in structures):
            evidence = evidence.with_caveat(
                Caveat(
                    "klifs_conformation_unassigned",
                    "KLIFS did not assign DFG and/or alphaC conformation for at "
                    "least one entry; that state is reported as unknown, not guessed.",
                    "info",
                )
            )
        return evidence

    # ----------------------------------------------------------------- kinases

    def kinase_information(
        self, kinase_name: str, *, species: str = "HUMAN", force_refresh: bool = False
    ) -> Evidence[dict[str, Any]]:
        """Family/group classification for a named kinase."""
        name = kinase_name.strip()
        url = f"{_BASE}/kinase_ID?kinase_name={name}&species={species.upper()}"
        try:
            result = self.fetcher.fetch(
                url,
                namespace="klifs-kinase",
                key_parts=(name.upper(), species.upper()),
                ext="json",
                accept="application/json",
                force_refresh=force_refresh,
                max_age_days=180.0,
            )
        except DataSourceError as exc:
            return Evidence.insufficient(
                f"KLIFS kinase lookup failed for {name} ({exc})",
                code="klifs_unavailable",
            )
        payload = result.json()
        if not isinstance(payload, list) or not payload:
            return Evidence.insufficient(
                f"KLIFS has no record for kinase {name!r} in {species}",
                code="klifs_kinase_unknown",
            )
        return Evidence.annotated(
            dict(payload[0]), result.source(self.name, identifier=f"{name}/{species}")
        )

    # ---------------------------------------------------------------- parsing

    @staticmethod
    def _parse_structure(item: dict[str, Any]) -> KlifsStructure:
        return KlifsStructure(
            structure_id=_as_int(item.get("structure_ID")) or -1,
            pdb_id=str(item.get("pdb") or "").upper(),
            chain=_str_or_none(item.get("chain")),
            alt_model=_str_or_none(item.get("alt")),
            kinase_name=_str_or_none(item.get("kinase")),
            kinase_family=_str_or_none(item.get("family")),
            kinase_group=_str_or_none(item.get("group")),
            species=_str_or_none(item.get("species")),
            dfg=_normalise_state(item.get("DFG")),
            alpha_c=_normalise_state(item.get("aC_helix") or item.get("ac_helix")),
            resolution_a=_as_float(item.get("resolution")),
            quality_score=_as_float(item.get("quality_score")),
            pocket_sequence=_str_or_none(item.get("pocket")),
            ligand_code=_str_or_none(item.get("ligand")) or None,
            allosteric_ligand_code=_str_or_none(item.get("allosteric_ligand")) or None,
            missing_residues=_as_int(item.get("missing_residues")),
        )


def _normalise_state(value: Any) -> str | None:
    """Normalise KLIFS conformation strings, preserving 'unknown' as unknown."""
    if value is None:
        return None
    text = str(value).strip().lower()
    if not text or text in {"na", "n/a", "none", "unknown", "out-like", "-"} and text != "out-like":
        return None
    return text


def _str_or_none(value: Any) -> str | None:
    if value is None:
        return None
    text = str(value).strip()
    return text or None


def _as_int(value: Any) -> int | None:
    try:
        return int(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None


def _as_float(value: Any) -> float | None:
    try:
        return float(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None
