"""RCSB PDB client.

Provides experimental coordinates and the structure-quality metadata that
conditions every downstream claim: resolution, R-free, experimental method and
the deposited ligand inventory.

Data from the PDB is the one source in this platform that legitimately carries
``Provenance.EXPERIMENTAL`` - and only for what was actually observed.  A
modelled-but-unobserved region is not experimental evidence, which is why
missing residues are captured and propagated as caveats.
"""

from __future__ import annotations

import dataclasses
from typing import Any

from ..core.errors import DataSourceError, SchemaDriftError
from ..core.provenance import Caveat, Evidence, Source
from .fetch import Fetcher

__all__ = ["StructureMetadata", "RcsbClient"]

_COORD_URL = "https://files.rcsb.org/download/{pdb_id}.cif"
_ENTRY_URL = "https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"

# Solvent, cryoprotectants and buffer components that are almost never the
# biological ligand of interest.  Used only to *annotate*, never to delete:
# removal is always an explicit, reported preparation step.
COMMON_ADDITIVES: frozenset[str] = frozenset(
    {
        "HOH", "DOD", "SO4", "PO4", "GOL", "EDO", "PEG", "PGE", "MPD", "DMS",
        "ACT", "ACY", "FMT", "CL", "NA", "K", "BR", "IOD", "NO3", "TRS", "EPE",
        "IMD", "MES", "CIT", "TAR", "BME", "DTT", "AZI", "CO3", "FLC", "SCN",
    }
)

# Metals and cofactors that are frequently catalytically essential in kinases.
CATALYTIC_METALS: frozenset[str] = frozenset({"MG", "MN", "ZN", "CA", "FE", "FE2", "NI", "CU"})
COMMON_COFACTORS: frozenset[str] = frozenset(
    {"ATP", "ADP", "AMP", "ANP", "ACP", "AGS", "ADN", "GTP", "GDP", "GNP", "SAM", "NAD", "FAD"}
)


@dataclasses.dataclass(frozen=True, slots=True)
class StructureMetadata:
    """Quality and provenance metadata for a deposited structure."""

    pdb_id: str
    title: str | None
    experimental_methods: tuple[str, ...]
    resolution_a: float | None
    r_free: float | None
    r_work: float | None
    deposition_date: str | None
    polymer_entity_count: int | None
    nonpolymer_ids: tuple[str, ...]

    @property
    def is_crystallographic(self) -> bool:
        return any("DIFFRACTION" in m.upper() for m in self.experimental_methods)

    def quality_caveats(self) -> tuple[Caveat, ...]:
        """Structure-quality warnings that must travel with any derived result."""
        out: list[Caveat] = []
        if self.resolution_a is None:
            if self.is_crystallographic:
                out.append(
                    Caveat(
                        "resolution_unknown",
                        "No resolution reported for a diffraction structure; "
                        "coordinate reliability cannot be assessed.",
                    )
                )
        elif self.resolution_a > 3.0:
            out.append(
                Caveat(
                    "low_resolution",
                    f"Resolution {self.resolution_a:.2f} A: side-chain positions, "
                    "and therefore pocket shape and interaction geometry, are "
                    "poorly determined.",
                    "critical" if self.resolution_a > 3.5 else "warning",
                )
            )
        elif self.resolution_a > 2.5:
            out.append(
                Caveat(
                    "moderate_resolution",
                    f"Resolution {self.resolution_a:.2f} A: interaction distances "
                    "should be treated as approximate.",
                    "info",
                )
            )
        if self.r_free is not None and self.r_free > 0.30:
            out.append(
                Caveat(
                    "high_r_free",
                    f"R-free {self.r_free:.3f} indicates a poorly refined model.",
                )
            )
        if not self.is_crystallographic and self.experimental_methods:
            out.append(
                Caveat(
                    "non_crystallographic",
                    "Method: " + ", ".join(self.experimental_methods)
                    + ". Interpret coordinate precision accordingly.",
                    "info",
                )
            )
        return tuple(out)

    def classify_heteroatoms(self) -> dict[str, tuple[str, ...]]:
        """Split the non-polymer inventory into interpretable groups."""
        metals, cofactors, additives, other = [], [], [], []
        for comp in self.nonpolymer_ids:
            upper = comp.upper()
            if upper in CATALYTIC_METALS:
                metals.append(comp)
            elif upper in COMMON_COFACTORS:
                cofactors.append(comp)
            elif upper in COMMON_ADDITIVES:
                additives.append(comp)
            else:
                other.append(comp)
        return {
            "metals": tuple(metals),
            "cofactors": tuple(cofactors),
            "likely_additives": tuple(additives),
            "candidate_ligands": tuple(other),
        }

    def to_dict(self) -> dict[str, Any]:
        d = dataclasses.asdict(self)
        d["heteroatom_groups"] = {k: list(v) for k, v in self.classify_heteroatoms().items()}
        return d


class RcsbClient:
    """Cache-first access to RCSB PDB coordinates and metadata."""

    name = "RCSB PDB"

    def __init__(self, fetcher: Fetcher) -> None:
        self.fetcher = fetcher

    @staticmethod
    def normalise_id(pdb_id: str) -> str:
        pid = pdb_id.strip().upper()
        if len(pid) != 4 or not pid[0].isdigit() or not pid.isalnum():
            raise DataSourceError(
                f"{pdb_id!r} is not a valid 4-character PDB ID"
            )
        return pid

    def fetch_structure(self, pdb_id: str, *, force_refresh: bool = False) -> tuple[bytes, Source]:
        """Download the mmCIF coordinates for ``pdb_id``."""
        pid = self.normalise_id(pdb_id)
        url = _COORD_URL.format(pdb_id=pid)
        result = self.fetcher.fetch(
            url,
            namespace="rcsb-structure",
            key_parts=(pid, "cif"),
            ext="cif",
            force_refresh=force_refresh,
        )
        return result.bytes_, result.source(self.name, identifier=pid)

    def fetch_metadata(self, pdb_id: str, *, force_refresh: bool = False) -> Evidence[StructureMetadata]:
        """Retrieve entry metadata as database-annotated evidence."""
        pid = self.normalise_id(pdb_id)
        url = _ENTRY_URL.format(pdb_id=pid)
        result = self.fetcher.fetch(
            url,
            namespace="rcsb-entry",
            key_parts=(pid, "entry"),
            ext="json",
            accept="application/json",
            force_refresh=force_refresh,
            max_age_days=30.0,
        )
        payload = result.json()
        if not isinstance(payload, dict):
            raise SchemaDriftError(f"unexpected RCSB entry payload for {pid}: not an object")

        meta = self._parse_entry(pid, payload)
        source = result.source(self.name, identifier=pid)
        evidence = Evidence.annotated(meta, source)
        for caveat in meta.quality_caveats():
            evidence = evidence.with_caveat(caveat)
        if result.from_cache and result.entry.age_days > 30:
            evidence = evidence.with_caveat(
                Caveat(
                    "stale_cache",
                    f"Metadata served from cache retrieved {result.entry.age_days:.0f} days ago.",
                    "info",
                )
            )
        return evidence

    # ---------------------------------------------------------------- parsing

    @staticmethod
    def _parse_entry(pdb_id: str, payload: dict[str, Any]) -> StructureMetadata:
        try:
            methods = tuple(
                str(m.get("method"))
                for m in (payload.get("exptl") or [])
                if isinstance(m, dict) and m.get("method")
            )
            refine = payload.get("refine") or []
            resolution = None
            r_free = None
            r_work = None
            if isinstance(refine, list) and refine and isinstance(refine[0], dict):
                resolution = _as_float(refine[0].get("ls_d_res_high"))
                r_free = _as_float(refine[0].get("ls_r_factor_r_free"))
                r_work = _as_float(refine[0].get("ls_r_factor_r_work"))
            if resolution is None:
                entry_info = payload.get("rcsb_entry_info") or {}
                res_list = entry_info.get("resolution_combined")
                if isinstance(res_list, list) and res_list:
                    resolution = _as_float(res_list[0])
            entry_info = payload.get("rcsb_entry_info") or {}
            struct = payload.get("struct") or {}
            accession = payload.get("rcsb_accession_info") or {}
            nonpolymer = entry_info.get("nonpolymer_bound_components") or []
            return StructureMetadata(
                pdb_id=pdb_id,
                title=struct.get("title"),
                experimental_methods=methods,
                resolution_a=resolution,
                r_free=r_free,
                r_work=r_work,
                deposition_date=accession.get("deposit_date"),
                polymer_entity_count=_as_int(entry_info.get("polymer_entity_count")),
                nonpolymer_ids=tuple(str(c) for c in nonpolymer),
            )
        except (AttributeError, TypeError) as exc:
            raise SchemaDriftError(
                f"RCSB entry payload for {pdb_id} did not match the expected schema: {exc}"
            ) from exc


def _as_float(value: Any) -> float | None:
    try:
        return float(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None


def _as_int(value: Any) -> int | None:
    try:
        return int(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None
