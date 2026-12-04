"""UniProt client.

UniProt is the platform's primary source of curated annotation: sequence,
protein family, domain ranges, active and binding sites, and sequence variants.
Everything taken from here is ``DATABASE_ANNOTATED``.

Evidence codes are deliberately preserved.  A UniProt feature supported only by
sequence similarity is weaker than one with experimental support, and flattening
that distinction would inflate the confidence of every downstream conclusion.
"""

from __future__ import annotations

import dataclasses
import re
from typing import Any

from ..core.errors import DataSourceError, SchemaDriftError
from ..core.provenance import Caveat, Evidence
from .fetch import Fetcher

__all__ = ["UniProtFeature", "UniProtRecord", "UniProtClient", "ACCESSION_RE"]

_API_URL = "https://rest.uniprot.org/uniprotkb/{accession}.json"

ACCESSION_RE = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?$"
)

# UniProt evidence codes that indicate experimental support.
_EXPERIMENTAL_ECO = {"ECO:0000269", "ECO:0000305", "ECO:0007744"}

# Protein-family keywords that indicate a protein kinase annotation.
_KINASE_FAMILY_HINTS = (
    "protein kinase superfamily",
    "tyr protein kinase family",
    "ser/thr protein kinase family",
    "protein kinase family",
)


@dataclasses.dataclass(frozen=True, slots=True)
class UniProtFeature:
    """One annotated feature, with its position range and evidence support."""

    type: str
    description: str | None
    start: int | None
    end: int | None
    evidence_codes: tuple[str, ...] = ()

    @property
    def has_experimental_support(self) -> bool:
        return any(code in _EXPERIMENTAL_ECO for code in self.evidence_codes)

    def to_dict(self) -> dict[str, Any]:
        return dataclasses.asdict(self)


@dataclasses.dataclass(frozen=True, slots=True)
class UniProtRecord:
    """The subset of a UniProtKB entry this platform uses."""

    accession: str
    entry_name: str | None
    protein_name: str | None
    gene_names: tuple[str, ...]
    organism: str | None
    sequence: str
    sequence_length: int
    families: tuple[str, ...]
    keywords: tuple[str, ...]
    features: tuple[UniProtFeature, ...]
    ec_numbers: tuple[str, ...]
    pdb_ids: tuple[str, ...]
    is_reviewed: bool

    def features_of_type(self, *types: str) -> tuple[UniProtFeature, ...]:
        wanted = {t.lower() for t in types}
        return tuple(f for f in self.features if f.type.lower() in wanted)

    @property
    def domains(self) -> tuple[UniProtFeature, ...]:
        return self.features_of_type("domain")

    @property
    def active_sites(self) -> tuple[UniProtFeature, ...]:
        return self.features_of_type("active site")

    @property
    def binding_sites(self) -> tuple[UniProtFeature, ...]:
        return self.features_of_type("binding site")

    @property
    def variants(self) -> tuple[UniProtFeature, ...]:
        return self.features_of_type("natural variant")

    @property
    def family_suggests_kinase(self) -> bool:
        """Whether UniProt's own family text names a protein kinase family.

        This is one evidence item among several, never a verdict on its own.
        """
        blob = " ".join(self.families).lower()
        return any(hint in blob for hint in _KINASE_FAMILY_HINTS)

    @property
    def protein_kinase_domains(self) -> tuple[UniProtFeature, ...]:
        return tuple(
            f
            for f in self.domains
            if f.description and "protein kinase" in f.description.lower()
        )

    def to_dict(self) -> dict[str, Any]:
        d = dataclasses.asdict(self)
        d["features"] = [f.to_dict() for f in self.features]
        return d


class UniProtClient:
    """Cache-first access to UniProtKB."""

    name = "UniProt"

    def __init__(self, fetcher: Fetcher) -> None:
        self.fetcher = fetcher

    @staticmethod
    def looks_like_accession(text: str) -> bool:
        return bool(ACCESSION_RE.match(text.strip().upper()))

    def fetch(self, accession: str, *, force_refresh: bool = False) -> Evidence[UniProtRecord]:
        acc = accession.strip().upper()
        if not self.looks_like_accession(acc):
            raise DataSourceError(f"{accession!r} is not a valid UniProt accession")
        url = _API_URL.format(accession=acc)
        try:
            result = self.fetcher.fetch(
                url,
                namespace="uniprot",
                key_parts=(acc,),
                ext="json",
                accept="application/json",
                force_refresh=force_refresh,
                max_age_days=30.0,
            )
        except DataSourceError as exc:
            return Evidence.insufficient(
                f"UniProt entry {acc} could not be retrieved ({exc})",
                code="uniprot_unavailable",
            )

        record = self._parse(acc, result.json())
        evidence = Evidence.annotated(
            record, result.source(self.name, identifier=acc)
        )
        if not record.is_reviewed:
            evidence = evidence.with_caveat(
                Caveat(
                    "unreviewed_entry",
                    "UniProt entry is unreviewed (TrEMBL): annotations are "
                    "automatic and have not been curated.",
                )
            )
        if result.from_cache and result.entry.age_days > 30:
            evidence = evidence.with_caveat(
                Caveat(
                    "stale_cache",
                    f"Served from cache retrieved {result.entry.age_days:.0f} days ago.",
                    "info",
                )
            )
        return evidence

    # ---------------------------------------------------------------- parsing

    @staticmethod
    def _parse(accession: str, payload: Any) -> UniProtRecord:
        if not isinstance(payload, dict):
            raise SchemaDriftError(f"UniProt payload for {accession} is not an object")
        try:
            sequence = (payload.get("sequence") or {}).get("value")
            if not sequence:
                raise SchemaDriftError(f"UniProt entry {accession} carries no sequence")

            desc = payload.get("proteinDescription") or {}
            recommended = (desc.get("recommendedName") or {}).get("fullName") or {}
            protein_name = recommended.get("value")

            genes = tuple(
                str((g.get("geneName") or {}).get("value"))
                for g in (payload.get("genes") or [])
                if (g.get("geneName") or {}).get("value")
            )

            families: list[str] = []
            for comment in payload.get("comments") or []:
                if comment.get("commentType") == "SIMILARITY":
                    for text in comment.get("texts") or []:
                        if text.get("value"):
                            families.append(str(text["value"]))

            features: list[UniProtFeature] = []
            for feat in payload.get("features") or []:
                location = feat.get("location") or {}
                start = ((location.get("start") or {}).get("value"))
                end = ((location.get("end") or {}).get("value"))
                codes = tuple(
                    str(ev.get("evidenceCode"))
                    for ev in (feat.get("evidences") or [])
                    if ev.get("evidenceCode")
                )
                features.append(
                    UniProtFeature(
                        type=str(feat.get("type") or "unknown"),
                        description=_str_or_none(feat.get("description")),
                        start=_as_int(start),
                        end=_as_int(end),
                        evidence_codes=codes,
                    )
                )

            ec_numbers = tuple(
                str(ec.get("value"))
                for ec in (recommended.get("ecNumbers") or [])
                if ec.get("value")
            )

            pdb_ids = tuple(
                str(xref.get("id"))
                for xref in (payload.get("uniProtKBCrossReferences") or [])
                if xref.get("database") == "PDB" and xref.get("id")
            )

            keywords = tuple(
                str(kw.get("name"))
                for kw in (payload.get("keywords") or [])
                if kw.get("name")
            )

            organism = (payload.get("organism") or {}).get("scientificName")

            return UniProtRecord(
                accession=accession,
                entry_name=_str_or_none(payload.get("uniProtkbId")),
                protein_name=_str_or_none(protein_name),
                gene_names=genes,
                organism=_str_or_none(organism),
                sequence=str(sequence),
                sequence_length=len(str(sequence)),
                families=tuple(families),
                keywords=keywords,
                features=tuple(features),
                ec_numbers=ec_numbers,
                pdb_ids=pdb_ids,
                is_reviewed=str(payload.get("entryType", "")).lower().startswith("uniprotkb reviewed"),
            )
        except SchemaDriftError:
            raise
        except (AttributeError, TypeError, KeyError) as exc:
            raise SchemaDriftError(
                f"UniProt payload for {accession} did not match the expected schema: {exc}"
            ) from exc


def _str_or_none(value: Any) -> str | None:
    return None if value is None else str(value)


def _as_int(value: Any) -> int | None:
    try:
        return int(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None
