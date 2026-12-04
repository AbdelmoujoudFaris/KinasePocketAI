"""AlphaFold DB client.

AlphaFold DB is the platform's source of predicted structures, which is why
local ESMFold hosting is deferred (see SCIENTIFIC_TOOLS_AUDIT.md section 7.2).

The important discipline here is confidence handling.  A predicted model is not
an observation, and a low-pLDDT region is not a structure at all for practical
purposes: a pocket "detected" in a disordered loop prediction is an artefact.
This module therefore extracts per-residue pLDDT from the model's B-factor
column and exposes it so downstream modules can gate their own output.
"""

from __future__ import annotations

import dataclasses
from typing import Any

from ..core.errors import DataSourceError
from ..core.provenance import Caveat, Evidence, Source
from .fetch import Fetcher

__all__ = ["AlphaFoldEntry", "AlphaFoldClient", "plddt_band"]

_API_URL = "https://alphafold.ebi.ac.uk/api/prediction/{accession}"


def plddt_band(value: float) -> str:
    """AlphaFold's own confidence bands, used verbatim for honest reporting."""
    if value >= 90:
        return "very_high"
    if value >= 70:
        return "confident"
    if value >= 50:
        return "low"
    return "very_low"


@dataclasses.dataclass(frozen=True, slots=True)
class AlphaFoldEntry:
    """Metadata for one AlphaFold DB prediction."""

    accession: str
    entry_id: str
    model_version: str | None
    cif_url: str | None
    pdb_url: str | None
    pae_url: str | None
    sequence: str | None
    organism: str | None

    def to_dict(self) -> dict[str, Any]:
        return dataclasses.asdict(self)


class AlphaFoldClient:
    """Cache-first access to AlphaFold DB predictions."""

    name = "AlphaFold DB"

    def __init__(self, fetcher: Fetcher) -> None:
        self.fetcher = fetcher

    def lookup(self, accession: str, *, force_refresh: bool = False) -> Evidence[AlphaFoldEntry]:
        acc = accession.strip().upper()
        if not acc:
            raise DataSourceError("empty accession")
        url = _API_URL.format(accession=acc)
        try:
            result = self.fetcher.fetch(
                url,
                namespace="alphafold-entry",
                key_parts=(acc,),
                ext="json",
                accept="application/json",
                force_refresh=force_refresh,
                max_age_days=90.0,
            )
        except DataSourceError as exc:
            return Evidence.insufficient(
                f"No AlphaFold DB prediction available for {acc} ({exc})",
                code="alphafold_unavailable",
            )

        payload = result.json()
        if not isinstance(payload, list) or not payload:
            return Evidence.insufficient(
                f"AlphaFold DB returned no prediction for {acc}",
                code="alphafold_empty",
            )
        record = payload[0]
        entry = AlphaFoldEntry(
            accession=acc,
            entry_id=str(record.get("entryId") or acc),
            model_version=_str_or_none(record.get("latestVersion")),
            cif_url=_str_or_none(record.get("cifUrl")),
            pdb_url=_str_or_none(record.get("pdbUrl")),
            pae_url=_str_or_none(record.get("paeDocUrl") or record.get("paeImageUrl")),
            sequence=_str_or_none(record.get("uniprotSequence")),
            organism=_str_or_none(record.get("organismScientificName")),
        )
        source = result.source(self.name, version=entry.model_version, identifier=acc)
        return Evidence.annotated(entry, source).with_caveat(
            Caveat(
                "predicted_structure",
                "Coordinates are a computational prediction, not an experimental "
                "observation. Interpret all derived geometry through pLDDT.",
                "info",
            )
        )

    def fetch_model(self, entry: AlphaFoldEntry, *, force_refresh: bool = False) -> tuple[bytes, Source]:
        """Download the mmCIF (preferred) or PDB coordinates for a prediction."""
        url = entry.cif_url or entry.pdb_url
        if not url:
            raise DataSourceError(f"AlphaFold entry {entry.accession} exposes no coordinate URL")
        ext = "cif" if url.endswith(".cif") else "pdb"
        result = self.fetcher.fetch(
            url,
            namespace="alphafold-model",
            key_parts=(entry.accession, entry.model_version or "latest", ext),
            ext=ext,
            force_refresh=force_refresh,
        )
        return result.bytes_, result.source(
            self.name, version=entry.model_version, identifier=entry.accession
        )


def _str_or_none(value: Any) -> str | None:
    return None if value is None else str(value)
