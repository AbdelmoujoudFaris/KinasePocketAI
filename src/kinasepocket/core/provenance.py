"""Provenance and evidence types.

This module is the mechanism behind the project's scientific-integrity rules.
Every scientific value produced anywhere in KinasePocket AI is wrapped in
:class:`Evidence`, which carries where the value came from, how it was produced
and how much confidence is justified.

Design rules enforced here:

* Provenance can only **degrade** along a pipeline, never improve.  A computed
  value derived from a prediction cannot become experimental evidence.
* ``INSUFFICIENT_EVIDENCE`` is absorbing: combining it with anything yields
  insufficient evidence.
* ``confidence`` may be ``None``.  ``None`` means "no calibrated confidence is
  available", which is an honest answer; inventing a number is not.
* Serialising a scientific value without its provenance is impossible through
  the public API: :meth:`Evidence.to_dict` always emits the full record.
"""

from __future__ import annotations

import dataclasses
import datetime as _dt
from collections.abc import Iterable, Sequence
from enum import IntEnum
from typing import Any, Generic, TypeVar

T = TypeVar("T")
U = TypeVar("U")

__all__ = [
    "Provenance",
    "Source",
    "Method",
    "Caveat",
    "Evidence",
    "weakest",
    "utc_now",
]


def utc_now() -> str:
    """Current UTC time as an ISO-8601 string with explicit offset."""
    return _dt.datetime.now(_dt.UTC).isoformat(timespec="seconds")


class Provenance(IntEnum):
    """Origin of a scientific value, ordered from strongest to weakest.

    The integer ordering is load-bearing: :func:`weakest` relies on it, and
    higher values are *less* authoritative.
    """

    EXPERIMENTAL = 0
    """Measured or observed experimentally (e.g. a coordinate in a solved
    crystal structure, a ligand present in the deposited model)."""

    DATABASE_ANNOTATED = 1
    """Curated annotation retrieved from a reference database (e.g. a UniProt
    family assignment, a KLIFS pocket numbering for a solved structure)."""

    COMPUTATIONALLY_PREDICTED = 2
    """Produced by running an algorithm or model (e.g. a P2Rank pocket score, a
    docking pose, an ESM-2 derived classification)."""

    STRUCTURALLY_INFERRED = 3
    """Deduced from structural evidence by reasoning rather than by a validated
    predictor (e.g. transferring KLIFS numbering onto a predicted model by
    alignment)."""

    INSUFFICIENT_EVIDENCE = 4
    """No defensible value could be established.  Absorbing."""

    @property
    def label(self) -> str:
        return {
            Provenance.EXPERIMENTAL: "experimentally observed",
            Provenance.DATABASE_ANNOTATED: "database annotated",
            Provenance.COMPUTATIONALLY_PREDICTED: "computationally predicted",
            Provenance.STRUCTURALLY_INFERRED: "inferred from structural evidence",
            Provenance.INSUFFICIENT_EVIDENCE: "insufficient evidence",
        }[self]

    @property
    def is_prediction(self) -> bool:
        """True when the value must never be presented as measured data."""
        return self in (
            Provenance.COMPUTATIONALLY_PREDICTED,
            Provenance.STRUCTURALLY_INFERRED,
        )


def weakest(provenances: Iterable[Provenance]) -> Provenance:
    """Return the weakest provenance in ``provenances``.

    Used whenever evidence is combined: a conclusion is never stronger than its
    weakest input.  An empty input means nothing was established.
    """
    items = list(provenances)
    if not items:
        return Provenance.INSUFFICIENT_EVIDENCE
    return Provenance(max(int(p) for p in items))


@dataclasses.dataclass(frozen=True, slots=True)
class Source:
    """Where a value came from.

    ``retrieved_at`` is mandatory for anything fetched over the network, so that
    a cached annotation can always be reported with its age.
    """

    name: str
    version: str | None = None
    url: str | None = None
    identifier: str | None = None
    retrieved_at: str | None = None

    def to_dict(self) -> dict[str, Any]:
        return dataclasses.asdict(self)

    def describe(self) -> str:
        bits = [self.name]
        if self.version:
            bits.append(f"v{self.version}")
        if self.identifier:
            bits.append(f"({self.identifier})")
        return " ".join(bits)


@dataclasses.dataclass(frozen=True, slots=True)
class Method:
    """How a value was produced.

    ``parameters`` must contain everything needed to re-run the computation,
    including random seeds.  Engine adapters populate ``software_version`` and
    ``command`` from the tool itself, never from a hard-coded constant.
    """

    algorithm: str
    software_version: str | None = None
    parameters: dict[str, Any] = dataclasses.field(default_factory=dict)
    seed: int | None = None
    command: str | None = None

    def to_dict(self) -> dict[str, Any]:
        return dataclasses.asdict(self)


@dataclasses.dataclass(frozen=True, slots=True)
class Caveat:
    """A structured warning attached to a value.

    Caveats are part of the result, not log noise: the GUI renders them beside
    the number they qualify.
    """

    code: str
    message: str
    severity: str = "warning"  # info | warning | critical

    def to_dict(self) -> dict[str, Any]:
        return dataclasses.asdict(self)


@dataclasses.dataclass(frozen=True, slots=True)
class Evidence(Generic[T]):
    """A scientific value together with its full provenance record."""

    value: T
    provenance: Provenance
    source: Source | None = None
    method: Method | None = None
    confidence: float | None = None
    caveats: tuple[Caveat, ...] = ()

    def __post_init__(self) -> None:
        if self.confidence is not None and not 0.0 <= float(self.confidence) <= 1.0:
            raise ValueError(f"confidence must lie in [0, 1], got {self.confidence!r}")
        if self.provenance is Provenance.INSUFFICIENT_EVIDENCE and self.value is not None:
            raise ValueError(
                "INSUFFICIENT_EVIDENCE must carry value None; "
                f"got {self.value!r}. Use Evidence.insufficient()."
            )

    # ---------------------------------------------------------------- builders

    @classmethod
    def insufficient(
        cls,
        reason: str,
        *,
        code: str = "insufficient_evidence",
        source: Source | None = None,
        method: Method | None = None,
    ) -> Evidence[None]:
        """The honest answer when no value can be defended."""
        return Evidence(
            value=None,
            provenance=Provenance.INSUFFICIENT_EVIDENCE,
            source=source,
            method=method,
            confidence=None,
            caveats=(Caveat(code, reason, "info"),),
        )

    @classmethod
    def experimental(cls, value: T, source: Source, **kw: Any) -> Evidence[T]:
        return cls(value=value, provenance=Provenance.EXPERIMENTAL, source=source, **kw)

    @classmethod
    def annotated(cls, value: T, source: Source, **kw: Any) -> Evidence[T]:
        return cls(value=value, provenance=Provenance.DATABASE_ANNOTATED, source=source, **kw)

    @classmethod
    def predicted(cls, value: T, method: Method, **kw: Any) -> Evidence[T]:
        return cls(
            value=value, provenance=Provenance.COMPUTATIONALLY_PREDICTED, method=method, **kw
        )

    @classmethod
    def inferred(cls, value: T, method: Method, **kw: Any) -> Evidence[T]:
        return cls(value=value, provenance=Provenance.STRUCTURALLY_INFERRED, method=method, **kw)

    # ----------------------------------------------------------- transformation

    @property
    def is_known(self) -> bool:
        return self.provenance is not Provenance.INSUFFICIENT_EVIDENCE

    def with_caveat(self, caveat: Caveat) -> Evidence[T]:
        return dataclasses.replace(self, caveats=self.caveats + (caveat,))

    def degrade(self, provenance: Provenance, reason: str | None = None) -> Evidence[T]:
        """Weaken the provenance of this value.

        Raises if ``provenance`` is *stronger* than the current one: provenance
        may never be upgraded, because that would launder a prediction into
        evidence.
        """
        if int(provenance) < int(self.provenance):
            raise ValueError(
                f"cannot upgrade provenance {self.provenance.name} -> {provenance.name}"
            )
        out = dataclasses.replace(self, provenance=provenance)
        if reason:
            out = out.with_caveat(Caveat("provenance_degraded", reason, "info"))
        return out

    def map(self, fn, *, method: Method | None = None) -> Evidence[Any]:
        """Apply ``fn`` to the value, preserving provenance and caveats.

        Insufficient evidence propagates untouched: ``fn`` is not called.
        """
        if not self.is_known:
            return self  # type: ignore[return-value]
        return dataclasses.replace(self, value=fn(self.value), method=method or self.method)

    # --------------------------------------------------------------- combining

    @staticmethod
    def combine(
        parts: Sequence[Evidence[Any]],
        value: U,
        *,
        method: Method | None = None,
        confidence: float | None = None,
        require_all: bool = False,
    ) -> Evidence[U]:
        """Build a conclusion from several evidence items.

        The result takes the weakest provenance of its inputs and inherits all
        of their caveats.  With ``require_all``, any insufficient input makes the
        conclusion insufficient; otherwise insufficient inputs are tolerated but
        still weaken the result.
        """
        if require_all and any(not p.is_known for p in parts):
            missing = [p.caveats[0].message for p in parts if not p.is_known and p.caveats]
            return Evidence.insufficient(
                "a required input could not be established: " + "; ".join(missing or ["unknown"])
            )
        prov = weakest(p.provenance for p in parts)
        if prov is Provenance.INSUFFICIENT_EVIDENCE:
            return Evidence.insufficient("no input evidence was available")
        caveats: tuple[Caveat, ...] = tuple(c for p in parts for c in p.caveats)
        return Evidence(
            value=value,
            provenance=prov,
            method=method,
            confidence=confidence,
            caveats=caveats,
        )

    # ------------------------------------------------------------ serialisation

    def to_dict(self) -> dict[str, Any]:
        """Full record, always including provenance.  Never emit ``value`` alone."""
        return {
            "value": _plain(self.value),
            "provenance": self.provenance.name,
            "provenance_label": self.provenance.label,
            "is_prediction": self.provenance.is_prediction,
            "source": self.source.to_dict() if self.source else None,
            "method": self.method.to_dict() if self.method else None,
            "confidence": self.confidence,
            "caveats": [c.to_dict() for c in self.caveats],
        }


def _plain(value: Any) -> Any:
    """Recursively convert dataclasses and evidence into plain JSON types."""
    if isinstance(value, Evidence):
        return value.to_dict()
    if dataclasses.is_dataclass(value) and not isinstance(value, type):
        # A value that knows how to describe itself must be allowed to.  Those
        # custom ``to_dict`` methods carry the units, the interpretation notes
        # and the warnings that make a number safe to read - for example the
        # line stating that a docking score is not a binding affinity.
        # ``dataclasses.asdict`` silently drops all of it.
        own = getattr(value, "to_dict", None)
        if callable(own):
            return _plain(own())
        return {k: _plain(v) for k, v in dataclasses.asdict(value).items()}
    if isinstance(value, dict):
        return {str(k): _plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [_plain(v) for v in value]
    if isinstance(value, IntEnum):
        return value.name
    return value
