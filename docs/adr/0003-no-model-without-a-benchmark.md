# ADR 0003 — No trained predictive model ships before a benchmark exists

**Status:** accepted · **Date:** 2026-12-03

## Context

The specification asks for GNNs and explainable AI. It also forbids
unjustified confidence. A model trained before a held-out benchmark, a defined
negative set and calibration exist would produce exactly the failure the
specification prohibits — plausible numbers with no way to know they are wrong.

## Decision

No trained predictive model is released until there is a held-out benchmark, a
defined negative set, calibration, and a documented train/test split.
Classification in the first release is **interpretable evidence aggregation**:
weighted, individually inspectable items with their own provenance, and an
explicit abstain outcome.

## Consequences

* Explainability is an audit trail of the evidence actually used, not post-hoc
  attribution on an unvalidated network.
* The classifier is conservative: motif evidence alone never reaches the kinase
  threshold, so a sequence-only offline analysis usually abstains. This is the
  honest answer and it is explained in the output.
* ESM-2 embeddings are adopted for features, but no classifier trained on them
  ships yet.
* Cost: less headline capability in v0.1. The alternative was a model nobody
  could defend.
