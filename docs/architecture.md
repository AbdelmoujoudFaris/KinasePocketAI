# Architecture

## Shape: a layered monolith with process-isolated engines

One researcher, one laptop, one repository. The complexity that matters here is
scientific, not operational, so there are no microservices and no message bus.

```
┌─────────────────────────────────────────────────────────────┐
│ web/index.html - browser GUI                                │
│   provenance badge on every value · 3Dmol.js viewer          │
└───────────────────────────┬─────────────────────────────────┘
                            │ REST (JSON carrying full Evidence records)
┌───────────────────────────▼─────────────────────────────────┐
│ api/app.py - FastAPI                                        │
│   adds no science; never flattens away provenance            │
├─────────────────────────────────────────────────────────────┤
│ analysis/pipeline.py - orchestration                        │
│   resolve → parse → prepare → annotate → analyse → record    │
│   every stage records completed / skipped: why / failed: why  │
├─────────────────────────────────────────────────────────────┤
│ analysis/*.py - the science (pure functions)                │
│   motifs · classification · kinase · pockets                 │
│   covalent · mutations · selectivity                         │
│   no network, no subprocesses, Evidence[T] in and out         │
├─────────────────────────────────────────────────────────────┤
│ engines/base.py - the engine boundary                       │
│   the ONLY place that runs external software                 │
│   version capture · path translation · full audit record     │
└──┬──────────┬──────────┬──────────┬──────────┬──────────────┘
   │ p2rank   │ fpocket  │ vina     │ plip     │ gnina
   │ JVM,     │ WSL2     │ WSL2     │ WSL2     │ disabled
   │ native   │          │          │          │ (CUDA ≥ 12)
┌──▼──────────▼──────────▼──────────▼──────────▼──────────────┐
│ data/ - cache-first reference databases                     │
│   fetch.py is the only code that touches the network         │
│   rcsb · alphafold · uniprot · interpro · klifs · cache      │
├─────────────────────────────────────────────────────────────┤
│ runs/store.py - the run record                              │
│   a directory that is reproducible and readable without us    │
├─────────────────────────────────────────────────────────────┤
│ core/ - provenance, config, errors, environment capture     │
└─────────────────────────────────────────────────────────────┘
```

## The one type everything turns on

`core/provenance.py` defines `Evidence[T]`: a value plus where it came from, how
it was produced, how much confidence is justified, and what qualifies it.

```python
Evidence(
    value=...,                       # the number, label or record
    provenance=Provenance...,        # EXPERIMENTAL → INSUFFICIENT_EVIDENCE
    source=Source(...),              # name, version, url, identifier, retrieved_at
    method=Method(...),              # algorithm, software_version, parameters, seed, command
    confidence=0.78 | None,          # None is honest; a made-up number is not
    caveats=(Caveat(...), ...),      # structured, rendered beside the value
)
```

Three invariants, all enforced in code:

* `degrade()` can only weaken provenance. Upgrading raises. A prediction can
  never become experimental evidence.
* `INSUFFICIENT_EVIDENCE` must carry `value=None`, and is absorbing through
  `combine()`.
* `to_dict()` always emits the whole record. There is no public way to serialise
  a bare value, so the GUI can always show where a number came from.

`combine()` takes the **weakest** provenance of its inputs and inherits all
their caveats, so a conclusion is never stronger or cleaner than its evidence.

## Why the engine boundary exists

Two independent reasons that happen to demand the same design:

1. **Platform reality.** AutoDock Vina ships Linux-only wheels, GNINA has no
   Windows build, fpocket and DSSP are Linux-first. P2Rank is the exception
   because it runs on the JVM. So on Windows the compiled engines live in WSL2,
   and `to_posix_path()` translates `C:\…` → `/mnt/c/…` in exactly one place.
2. **Licensing.** PLIP and Open Babel are GPL-2.0-only, Foldseek is GPL-3.0,
   GNINA is effectively GPL through Open Babel. Invoking them as separate
   processes over files and CLI arguments keeps the licence boundary at the
   process edge, which keeps the question answerable.

Every invocation records the resolved command line, the engine's **self-reported**
version, exit code, duration and the stderr tail into the run manifest. A
missing engine raises `EngineNotAvailableError`; there is no code path that
substitutes an approximation for an engine's output.

## Data flow for one analysis

1. **Resolve.** `io/formats.py` classifies the input conservatively — ambiguity
   raises rather than guessing. A PDB ID goes to RCSB (experimental); a UniProt
   accession goes to AlphaFold DB (predicted, and labelled so).
2. **Parse.** `io/structure.py` builds the internal model, preserving author
   numbering with insertion codes, resolving altlocs by a recorded policy, and
   turning every anomaly into a caveat.
3. **Prepare.** `io/prepare.py` is the only code that modifies a structure, and
   it returns a full report of everything retained and removed. Metals and
   cofactors survive by default.
4. **Annotate.** UniProt, InterPro and KLIFS are consulted; each failure becomes
   a recorded stage outcome, not a gap.
5. **Analyse.** Motifs, classification, kinase annotation, pockets, covalent,
   mutations, selectivity — each a pure function over typed inputs.
6. **Record.** Everything lands in the run directory.

## Caching and offline mode

`data/cache.py` is content-addressed: payloads are stored with their URL, their
retrieval timestamp and a SHA-256 digest, and an entry whose digest no longer
matches is treated as absent rather than trusted. Nothing expires on its own —
callers decide what age is acceptable and attach a staleness caveat.

In offline mode no request is attempted: cached data is used and labelled with
its age, and anything uncached becomes insufficient evidence with the URL that
would have been fetched. The whole test suite runs this way.

## Extension points

* **A new engine**: subclass `engines.base.Engine`, set `name`, `version_args`,
  `licence`, `citation`; add a default entry in `core/config.py`. Availability,
  path translation, audit recording and failure handling come for free.
* **A new pocket detector**: emit `PocketEngineResult` records and pass them to
  `build_consensus`. Cross-engine residue matching is by chain and author
  number, so an engine that omits residue names still merges correctly.
* **A new reference database**: write a cache-first client in `data/`, return
  `Evidence`, and raise `SchemaDriftError` on an unexpected payload rather than
  mis-parsing it.
* **A new analysis**: a pure function taking parsed structures and `Evidence`
  inputs and returning `Evidence`. Add it to the pipeline with its own stage
  outcome string.

## Testing strategy

* `tests/synthetic.py` builds structures with **known, exact geometry** — a
  hollow shell with one cavity, and a kinase-like chain whose catalytic
  distances are set by the caller. Conformational-state tests therefore check
  numbers that were designed, not numbers that were observed once and frozen.
* Motif and classification behaviour is checked against the **real EGFR kinase
  domain** and against albumin as a negative control.
* Engine tests use a stand-in executable (`echo`, `sh`) to exercise the adapter
  itself, and assert that missing engines raise before touching any file.
* The whole suite runs **offline** and needs no external engine.
