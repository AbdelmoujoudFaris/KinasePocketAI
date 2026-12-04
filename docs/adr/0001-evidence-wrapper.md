# ADR 0001 — Wrap every scientific value in `Evidence[T]`

**Status:** accepted · **Date:** 2026-12-03

## Context

The specification's integrity rules (no invented results, no prediction
presented as evidence, no docking score presented as affinity, provenance
preserved) are the kind of rule that review and good intentions do not enforce.
In a pipeline of a dozen modules, a raw `float` moving between them loses the
fact that it came from a threshold rather than a measurement.

## Decision

Every scientific value is wrapped in `Evidence[T]`, carrying provenance, source,
method (including software version, parameters and seed), calibrated confidence
or `None`, and structured caveats. Provenance can only degrade; `to_dict()`
always emits the full record.

## Consequences

* The rules are structural: upgrading provenance raises, and there is no public
  way to serialise a value without its provenance.
* Conclusions are automatically no stronger than their weakest input, because
  `combine()` takes the weakest provenance and inherits every caveat.
* Cost: more ceremony in analysis code, and the GUI must render provenance —
  which is the point, not a side effect.
* Retrofitting this later would not have worked, which is why Phases 1–2 build
  it before any science is visible.
