"""InterPro / Pfam client (remote lookup by UniProt accession).

Scope limit, stated plainly: this client resolves domain annotation **by
accession**.  Local HMMER scanning of Pfam is not part of the platform (see
SCIENTIFIC_TOOLS_AUDIT.md section 3.3), so a novel sequence with no UniProt
accession receives ``INSUFFICIENT_EVIDENCE`` for its domain layer rather than a
guess.  That is a documented limitation, not a silent gap.
"""

from __future__ import annotations

import dataclasses
from typing import Any

from ..core.errors import DataSourceError
from ..core.provenance import Caveat, Evidence
from .fetch import Fetcher

__all__ = ["DomainMatch", "InterProClient", "KINASE_SIGNATURES"]

_API_URL = (
    "https://www.ebi.ac.uk/interpro/api/entry/all/protein/uniprot/{accession}"
    "/?page_size=200&format=json"
)

# InterPro / Pfam signatures that denote a protein-kinase-like fold.  Presence
# is evidence; absence is not proof of the opposite.
KINASE_SIGNATURES: dict[str, str] = {
    "PF00069": "Protein kinase domain (Pkinase)",
    "PF07714": "Protein tyrosine kinase domain (PK_Tyr_Ser-Thr)",
    "PF14531": "Kinase-like domain (Kinase-like)",
    "IPR000719": "Protein kinase domain",
    "IPR011009": "Protein kinase-like domain superfamily",
    "IPR008271": "Serine/threonine-protein kinase, active site",
    "IPR020635": "Tyrosine-protein kinase, catalytic domain",
    "IPR017441": "Protein kinase, ATP binding site",
    "SM00220": "S_TKc",
    "SM00219": "TyrKc",
    "PS00107": "PROTEIN_KINASE_ATP",
    "PS00108": "PROTEIN_KINASE_ST",
    "PS50011": "PROTEIN_KINASE_DOM",
}


@dataclasses.dataclass(frozen=True, slots=True)
class DomainMatch:
    """One signature match on a protein sequence."""

    accession: str
    name: str | None
    source_database: str
    entry_type: str | None
    start: int | None
    end: int | None
    integrated_into: str | None = None

    @property
    def length(self) -> int | None:
        if self.start is None or self.end is None:
            return None
        return self.end - self.start + 1

    @property
    def is_kinase_signature(self) -> bool:
        keys = {self.accession.upper()}
        if self.integrated_into:
            keys.add(self.integrated_into.upper())
        return bool(keys & {k.upper() for k in KINASE_SIGNATURES})

    def to_dict(self) -> dict[str, Any]:
        d = dataclasses.asdict(self)
        d["length"] = self.length
        d["is_kinase_signature"] = self.is_kinase_signature
        return d


class InterProClient:
    """Cache-first InterPro lookups."""

    name = "InterPro"

    def __init__(self, fetcher: Fetcher) -> None:
        self.fetcher = fetcher

    def domains_for_accession(
        self, accession: str, *, force_refresh: bool = False
    ) -> Evidence[tuple[DomainMatch, ...]]:
        acc = accession.strip().upper()
        url = _API_URL.format(accession=acc)
        try:
            result = self.fetcher.fetch(
                url,
                namespace="interpro",
                key_parts=(acc,),
                ext="json",
                accept="application/json",
                force_refresh=force_refresh,
                max_age_days=60.0,
            )
        except DataSourceError as exc:
            return Evidence.insufficient(
                f"InterPro annotation for {acc} could not be retrieved ({exc})",
                code="interpro_unavailable",
            )

        payload = result.json()
        matches = self._parse(payload)
        if not matches:
            return Evidence.insufficient(
                f"InterPro returned no signature matches for {acc}",
                code="interpro_no_matches",
            )
        evidence = Evidence.annotated(matches, result.source(self.name, identifier=acc))
        if result.from_cache and result.entry.age_days > 60:
            evidence = evidence.with_caveat(
                Caveat(
                    "stale_cache",
                    f"Served from cache retrieved {result.entry.age_days:.0f} days ago.",
                    "info",
                )
            )
        return evidence

    @staticmethod
    def _parse(payload: Any) -> tuple[DomainMatch, ...]:
        if not isinstance(payload, dict):
            return ()
        out: list[DomainMatch] = []
        for item in payload.get("results") or []:
            meta = item.get("metadata") or {}
            acc = meta.get("accession")
            if not acc:
                continue
            database = str(meta.get("source_database") or "unknown")
            entry_type = _str_or_none(meta.get("type"))
            integrated = _str_or_none(meta.get("integrated"))
            locations: list[tuple[int | None, int | None]] = []
            for protein in item.get("proteins") or []:
                for loc in protein.get("entry_protein_locations") or []:
                    for frag in loc.get("fragments") or []:
                        locations.append((_as_int(frag.get("start")), _as_int(frag.get("end"))))
            if not locations:
                locations = [(None, None)]
            for start, end in locations:
                out.append(
                    DomainMatch(
                        accession=str(acc),
                        name=_str_or_none(meta.get("name")),
                        source_database=database,
                        entry_type=entry_type,
                        start=start,
                        end=end,
                        integrated_into=integrated,
                    )
                )
        return tuple(out)


def _str_or_none(value: Any) -> str | None:
    return None if value is None else str(value)


def _as_int(value: Any) -> int | None:
    try:
        return int(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None
