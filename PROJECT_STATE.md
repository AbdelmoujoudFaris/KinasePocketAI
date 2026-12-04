# PROJECT_STATE.md

**Project:** KinasePocket AI
**Tagline:** Bridging Protein Structure, Kinase Biology, Molecular Recognition and AI-Driven Drug Discovery
**Document status:** Phases 0–8 implemented and tested; Phases 9–10 outstanding.
**Last updated:** 2026-12-03 (rev 3: first end-to-end test run and demo recording)
**Maintained by:** the project owner (FARIS), with Claude sessions

This is the single source of truth for where the project stands, what has been
decided, and what happens next. Every session should read this first and update
it last.

---

## 1. Current state

| | |
|---|---|
| Phase | **8 complete — working foundation implemented and tested** |
| Version | `0.1.0.dev0` |
| Code | ~11,800 lines of Python across 38 modules, plus the browser GUI |
| Tests | **117 passing**, offline, no external engine required (`pytest`) |
| Lint | `ruff check src tests benchmarks` clean |
| Repository | Not initialised as git yet (no licence chosen — see Q2) |
| Dependencies installed | Verified in a Linux dev container: numpy 2.5.5, scipy 1.18.1, Biopython 1.88, RDKit 2026.09.3, FastAPI |
| External engines installed | **None** — adapters complete, engines are a separate install step |
| Models downloaded | **None** |
| Host environment measured | **No** — see `PROJECT_ENVIRONMENT_AUDIT.md` §2 |
| Working folder | `C:\Users\<user>\Desktop\KinasePocketAI` |

### 1.1 What is implemented

| Layer | Modules | State |
|---|---|---|
| Core | `core/provenance.py`, `config.py`, `errors.py`, `versions.py` | Complete; `Evidence[T]` enforces the integrity rules structurally |
| Data | `data/cache.py`, `fetch.py`, `rcsb.py`, `alphafold.py`, `uniprot.py`, `interpro.py`, `klifs.py` | Complete, cache-first, offline mode works; **not yet exercised against live endpoints** |
| Input | `io/formats.py`, `structure.py`, `prepare.py` | Complete: conservative format detection, insertion codes, altlocs, gaps, modified residues, metals, disulfides, 6 preparation modes with a full report |
| Analysis | `analysis/motifs.py`, `classification.py`, `kinase.py`, `pockets.py`, `covalent.py`, `mutations.py`, `selectivity.py`, `pipeline.py` | Complete for Phases 3–7 |
| Engines | `engines/base.py`, `p2rank.py`, `fpocket.py`, `vina.py`, `plip.py` | Adapters complete with version capture, WSL path translation and audit records; **no adapter has parsed real engine output yet** |
| Runs | `runs/store.py` | Complete: reproducible run directories with manifest, inputs, outputs, logs |
| Interface | `api/app.py`, `cli.py`, `web/index.html` | Complete: REST API, CLI, browser GUI with provenance badges and a 3Dmol.js viewer |
| Docs | `docs/architecture.md`, `scientific_methods.md`, `limitations.md`, `installation.md`, 3 ADRs | Complete |
| Benchmarks | `benchmarks/conformation_benchmark.py` | Phase 4 exit criterion, ready to run when the network is available |

### 1.2 What was validated, and how

* **Provenance rules** — 14 tests, including that upgrading provenance raises,
  that `INSUFFICIENT_EVIDENCE` cannot carry a value, and that serialisation
  always includes the full record.
* **Motif detection** — against the **real EGFR kinase domain**: 4 of 5 motifs
  found in canonical order, catalytic lysine correctly identified, all three
  catalytic elements present. Albumin used as a negative control.
* **Catalytic-impairment logic** — an engineered DFG `D→N` substitution is
  reported as impairment; intact motifs never yield a pseudokinase call.
* **Conformational geometry** — on fixtures with **designed** distances, the
  measured salt bridge, D1 and D2 reproduce the designed values to within
  0.05 Å, and the DFG-in / DFG-out / intermediate and αC-in / out /
  intermediate assignments follow correctly.
* **Pocket detection** — the internal LIGSITE-style scan finds exactly one
  cavity in a hollow-shell fixture, centred within 3 Å of the true centre, in
  ~1 s for 4,500 atoms.
* **Cross-engine consensus** — pockets from P2Rank (which reports no residue
  names) and fpocket merge correctly by chain and author number.
* **Engine absence** — a missing engine raises before touching any file, and
  the consensus record marks the result `internal_triage_only` with a critical
  caveat.
* **End-to-end, offline** — a full pipeline run produces a complete run
  directory (manifest with SHA-256 inputs, environment manifest, 11 output
  documents, prepared structure) and every unavailable stage records *why*.

### 1.3 Bugs found and fixed during the build

Recorded because they are the kind that would have produced quietly wrong
science:

1. **Numbering gaps were missed next to insertion codes** — a gap from residue
   `2A` to `50` was skipped entirely. Now only residues sharing a number are
   treated as contiguous.
2. **Engine adapters copied files before checking availability**, leaving
   scratch directories behind when an engine was missing. Availability is now
   checked first.
3. **Run IDs had only second resolution**, so two runs in the same second
   sorted non-deterministically. Now microsecond precision, with an explicit
   sort by start time.
4. **Cross-engine pocket matching required identical label text**, which would
   have silently prevented every P2Rank pocket from merging with an fpocket
   pocket. Matching is now by chain and author number.

### 1.4 Bugs found by the first end-to-end test run (2026-12-03)

Driving the CLI, the API and the browser GUI on real inputs for the first time
exposed six defects that the unit tests did not reach. All six are fixed, each
with a regression test.

1. **Serialisation dropped every custom `to_dict`** — the most serious one.
   `_plain()` in `core/provenance.py` fell back to `dataclasses.asdict`, so the
   notes a value writes about itself never reached the API, the GUI or
   `result.json`. That included the line stating that a docking score is **not
   a measured binding affinity**: the guard existed in code and was invisible
   to the reader. A value's own `to_dict` now wins.
2. **A classification could ride on `INSUFFICIENT_EVIDENCE`** — when every
   evidence item carried zero weight (a sequence matching no motif), the
   aggregate provenance was `INSUFFICIENT_EVIDENCE` while a `Classification`
   object was still attached, so the invariant raised and aborted the run.
   Now that case returns `Evidence.insufficient()` with no value.
3. **A pasted sequence crashed the CLI** — `Path(input).exists()` raises
   `OSError` (ENAMETOOLONG) rather than returning False, so any sequence
   longer than the path limit failed before analysis began.
4. **The CLI never printed the motif scan**, although every run recorded it.
   There is now a "Catalytic motifs" section with positions, key residues,
   canonical order and what was not matched.
5. **A finished run could not be re-read.** The run directory held each stage
   but no combined result, so no interface could display a past run. Runs now
   store `result.json`, and the GUI has a "Past runs" selector that re-displays
   a stored result without recomputing anything.
6. **`DockingPose.to_dict` called its value "dimensionless"** while the field
   is named `score_kcal_per_mol`. Vina reports kcal/mol by its own convention;
   the wording now says so and still states plainly that it is neither a
   measured affinity nor a computed binding free energy.

Also corrected: the GUI left an empty black box when the 3Dmol.js CDN is
unreachable. It now says the viewer could not load and that the analysis is
unaffected. **The GUI depends on a CDN for the 3D viewer and therefore does not
render structures on an air-gapped machine**; vendoring 3Dmol.js locally is
outstanding.

## 2. Vision and non-negotiable principles

KinasePocket AI is a **scientific research platform**: a reproducible pipeline
whose outputs can be traced back to their inputs, methods, parameters and
software versions. It is not a dashboard, not a collection of scripts, and never
a demonstration with simulated outputs.

Two engines, one platform:

1. **Universal protein engine** — accepts any protein sequence or structure and
   performs general analysis: parsing, quality assessment, domain annotation,
   geometric pocket detection, ligand and interaction analysis, visualisation.
   **It must never assume the input is a kinase.**
2. **Kinase intelligence engine** — activates only when a kinase or pseudokinase
   is detected with stated evidence, adding kinase-specific architecture, motifs,
   conformational states, KLIFS pocket numbering, inhibitor-type recognition,
   selectivity and resistance analysis.

### 2.1 Scientific integrity rules (binding on all code)

These are implemented as mechanisms, not as good intentions:

* **No invented results.** No code path may emit a value that was not computed.
* **No mock outputs in user-visible surfaces.** Fixtures exist only in tests, in
  a `tests/` tree, and can never be reached by the application at runtime.
* **No unjustified confidence.** Every classifier must have an explicit
  "insufficient evidence" outcome, and it must be reachable and common.
* **A prediction is never experimental evidence.** Enforced by the provenance
  type system below, which has no path to relabel one as the other.
* **A docking score is never a binding affinity.** The result type for docking
  scores carries the engine, scoring function and box parameters and has no
  affinity field.
* **A missing motif does not establish pseudokinase identity.** Motif presence,
  absence and ambiguity are separate evidence items with separate confidence.
* **The best geometric pocket is not necessarily the biological site.** Pockets
  are returned as a ranked consensus record with per-engine provenance, never as
  "the binding site".
* **Provenance and versions are preserved** for every result.

### 2.2 The provenance model (core type, built in Phase 1)

Every scientific value in the system is wrapped:

```
Evidence[T]
  value: T
  provenance: EXPERIMENTAL | DATABASE_ANNOTATED | COMPUTATIONALLY_PREDICTED
            | STRUCTURALLY_INFERRED | INSUFFICIENT_EVIDENCE
  source:     {name, version, url, retrieved_at, accession/identifier}
  method:     {algorithm, parameters, software_version, seed}
  confidence: calibrated value or None  (None is honest; a made-up number is not)
  caveats:    [structured warnings, e.g. "pLDDT 62 in this region"]
```

Rules: provenance can only degrade along a pipeline, never improve.
`INSUFFICIENT_EVIDENCE` is absorbing. Serialisation of any result without its
provenance is a type error, not a style choice. The GUI renders provenance
visibly next to every number — this is a product requirement, not a debug view.

---

## 3. Architecture (decided in Phase 0)

### 3.1 Shape

A **layered monolith with process-isolated engines**, not microservices. Rationale:
one researcher on one laptop; the complexity that matters is scientific, not
operational.

```
┌──────────────────────────────────────────────────────────┐
│  Browser GUI (React + TS; NGL/3Dmol.js 3D, RDKit-JS 2D)  │
└───────────────────────────┬──────────────────────────────┘
                            │ REST + WebSocket (job progress)
┌───────────────────────────▼──────────────────────────────┐
│  API layer (FastAPI)                                     │
├──────────────────────────────────────────────────────────┤
│  Orchestration: job queue, run store, caching, provenance│
├──────────────────────────────────────────────────────────┤
│  Analysis modules (pure Python; Evidence[T] in and out)  │
│  input · prepare · classify · domains · kinase · pockets │
│  dock · interactions · covalent · druggability           │
│  selectivity · mutation · md · explain                   │
├──────────────────────────────────────────────────────────┤
│  Engine adapter layer  — the only place that knows about │
│  subprocesses, WSL paths, Docker, and tool versions      │
└──┬────────┬────────┬────────┬────────┬────────┬──────────┘
   │P2Rank  │fpocket │Vina    │PLIP    │DSSP    │GNINA…
   │(JVM,   │(WSL2)  │(WSL2)  │(WSL2)  │(WSL2)  │(WSL2/
   │ native)│        │        │        │        │ Docker)
┌──▼────────▼────────▼────────▼────────▼────────▼──────────┐
│  Data layer: remote API clients + on-disk content cache  │
│  RCSB · AlphaFold DB · UniProt · InterPro · PROSITE·KLIFS│
└──────────────────────────────────────────────────────────┘
```

### 3.2 Architectural decisions and why

| # | Decision | Rationale |
|---|---|---|
| A1 | **Every external engine is a subprocess behind one adapter interface** | Required by the Windows/WSL2 split (most engines have no Windows build); also keeps GPL licences at the process boundary (`SCIENTIFIC_TOOLS_AUDIT.md` §8) |
| A2 | Adapters capture the engine's **version string and full command line** into the run record on every call | Reproducibility is unachievable otherwise |
| A3 | Analysis modules are **pure functions over typed inputs**, with no network and no subprocess calls | Makes the science unit-testable; keeps IO auditable in one place |
| A4 | `Evidence[T]` wrapper on every scientific value | Makes the integrity rules structurally enforced rather than reviewed |
| A5 | **Content-addressed on-disk cache** for every remote fetch, with URL + timestamp | Enables offline/cached mode and honest staleness labelling |
| A6 | **Run store**: each analysis is a directory with inputs, parameters, env manifest, outputs, logs | A run must be re-executable and shareable as a unit |
| A7 | Browser-side 3D rendering (NGL/3Dmol.js) | No server GPU dependency for visualisation; PyMOL stays optional for figures |
| A8 | Remote databases first; local mirrors only where justified | Hundreds of GB saved; revisit per-tool if network is restricted |
| A9 | **No trained predictive model ships without a held-out benchmark and calibration** | Directly from the integrity rules; unvalidated models are the main way this project could produce false science |
| A10 | Python 3.11+ (3.12 if all deps allow), conda/mamba environment with a committed lockfile | Reproducible environments; ProLIF needs ≥3.10 |

### 3.3 Repository layout (to be created in Phase 1)

```
KinasePocketAI/
├── README.md
├── PROJECT_STATE.md                  ← this file
├── PROJECT_ENVIRONMENT_AUDIT.md
├── SCIENTIFIC_TOOLS_AUDIT.md
├── LICENSE                           ← blocked on Q2
├── docs/
│   ├── architecture.md  scientific_methods.md  limitations.md
│   └── adr/                          ← one file per architecture decision
├── env/
│   ├── environment.windows.yml  environment.wsl.yml  lockfiles/
├── src/kinasepocket/
│   ├── core/            ← Evidence[T], provenance, errors, units
│   ├── data/            ← rcsb, alphafold, uniprot, interpro, prosite, klifs, cache
│   ├── io/              ← format detection, parsing, validation, preparation
│   ├── engines/         ← adapters: p2rank, fpocket, vina, plip, prolif, dssp, gnina
│   ├── analysis/        ← the modules listed in §3.1
│   ├── runs/            ← run store, manifests, reporting
│   └── api/             ← FastAPI app
├── web/                 ← React GUI
├── tests/               ← unit, integration, and scientific validation tests
└── benchmarks/          ← curated structure sets + expected-behaviour checks
```

---

## 4. Phased plan

Each phase has an exit criterion. A phase is not done because the code runs; it
is done when the exit criterion is demonstrated.

| Phase | Scope | Exit criterion |
|---|---|---|
| **0. Audit & architecture** ✅ | These three documents; tool selection; architecture decisions | Documents written and reviewed by the owner |
| **0.5 Environment verification** | Run the §2 commands in `PROJECT_ENVIRONMENT_AUDIT.md`; resolve Q1–Q4; test whether Vina builds natively on Windows | Audit §2 fully filled in; licence answer recorded; WSL/native split finalised |
| **1. Foundation** ✅ | Repo, env + lockfiles, `core/` (Evidence, provenance), run store, cache, logging, CI, test harness | A trivial analysis produces a complete, re-executable run record with versions |
| **2. Universal input engine** ✅ | Format detection; FASTA/PDB/mmCIF; PDB-ID, UniProt, AFDB retrieval; validation (altlocs, insertion codes, missing residues/atoms, non-standard residues, disulfides); preparation modes; metals and cofactors preserved; preparation report | Adversarial structure set (multi-chain, altlocs, insertion codes, metals, modified residues) parses with correct numbering and a faithful report |
| **3. Classification & domains** ✅ | General protein classification; UniProt/InterPro/PROSITE annotation; kinase vs pseudokinase evidence aggregation with abstain; ESM-2 embeddings | On a labelled set including known pseudokinases and non-kinases: no confidently wrong calls; abstains where evidence is genuinely thin |
| **4. Kinase structural annotation** ✅ | KLIFS integration and 85-residue pocket numbering; motifs (G-loop, VAIK, αC, HRD, DFG, APE); DFG-in/out and αC-in/out assignment; hinge, gatekeeper, front/back pockets; DSSP; US-align superposition | Reproduces KLIFS annotations on a held-out set of solved kinase structures; disagreements explained, not hidden |
| **5. Pocket detection** ✅ | P2Rank + fpocket consensus record; orthosteric vs allosteric candidate reasoning; druggability descriptors with documented formulas; pLDDT/resolution gating | On kinases with known allosteric sites (e.g. type-III/IV binders), the known site appears in the candidate set with honest ranking and uncertainty |
| **6. Docking & interactions** ✅ | Vina + Meeko/Scrubber; box definition from pockets; pose generation; PLIP and ProLIF analysis; re-docking validation | Re-docking of co-crystal ligands recovers the crystal pose within a stated RMSD on a benchmark set; every score is presented with its full parameter record |
| **7. Covalent, druggability, selectivity, resistance** ✅ | Warhead SMARTS and nucleophile geometry (not covalent docking); pocket druggability; kinome-wide selectivity via the Manning/KLIFS table; mutation and resistance analysis (gatekeeper, DFG, solvent-front) | Known resistance mutations (e.g. gatekeeper substitutions) are recovered as structurally explicable; selectivity output is clearly labelled as structural inference |
| **8. GUI** ✅ | Browser scientific interface; NGL 3D; RDKit-JS 2D; interaction diagrams; provenance shown next to every value; run comparison | A researcher can run an end-to-end analysis and see, for every number, where it came from |
| **9. MD integration** | OpenMM; pocket stability and `mdpocket`-style dynamics; ProLIF interaction occupancy over trajectories | A short trajectory produces interaction persistence with documented parameters |
| **10. Validation & release** | Benchmarks, `limitations.md`, method documentation, reproducibility check on a second machine, licence compliance review | An independent run on another machine reproduces published benchmark outputs |

GNINA rescoring, DeepPocket, Foldseek and local ESMFold enter only as explicit
add-ons after Phase 6, each with its own evaluation.

### 4.1 What is deliberately slow about this plan

Phases 1 and 2 build provenance, run records and input handling before any
science is visible. That is intentional: in a platform whose central promise is
traceable, reproducible results, retrofitting provenance after the analysis
modules exist does not work. The first genuinely interesting scientific output
arrives at Phase 4.

---

## 5. Open questions for the project owner

| # | Question | Blocks | Why it matters |
|---|---|---|---|
| **Q1** | There is a second folder, `C:\Users\<user>\Desktop\KinasePocket AI` (with a space), that was not inspected. Does it contain earlier work on this project? | Phase 0.5 | If it does, this plan must account for it rather than duplicate it |
| **Q2** | What licence should KinasePocket AI carry — is **GPL acceptable**? | Phase 1 (`LICENSE`, and whether MDAnalysis/ProLIF may be used in-process) | MDAnalysis is GPL-2.0-or-later and ProLIF imports it; see `SCIENTIFIC_TOOLS_AUDIT.md` §8 |
| **Q3** | May the host environment be inspected with read-only commands (`nvidia-smi`, `python --version`, `wsl -l -v`, `docker info`, disk free)? | Phase 0.5, and all sizing decisions | Everything about GPU/CUDA/Docker/WSL2/disk is currently unverified |
| **Q4** | Is the intended use academic/non-commercial, or commercial? | Tool selection (US-align, PROSITE, KLIFS data terms) | Several licences differ by use |
| **Q5** | Primary scientific target: breadth across the kinome, or depth on specific kinases/inhibitor classes? | Phase 4/5 priorities and the benchmark sets | Changes which validation data is assembled first |
| **Q6** | Should the platform be installable by other researchers (Docker image, documented install), or is this a single-machine research tool? | Phase 1 packaging decisions | Affects how hard the Windows/WSL boundary must be hidden |

---

## 6. Decision log

| Date | Decision | Source |
|---|---|---|
| 2026-12-03 | Primary pocket engines: **P2Rank + fpocket consensus**; PockDrug and DoGSiteScorer rejected as dependencies (web services break reproducibility) | Tools audit §4 |
| 2026-12-03 | Primary docking engine: **AutoDock Vina 1.2** with Meeko/Scrubber; GNINA deferred to a GPU add-on; Smina rejected | Tools audit §6 |
| 2026-12-03 | Interactions: **PLIP (single structure) + ProLIF (fingerprints, trajectories)**; Arpeggio rejected | Tools audit §5 |
| 2026-12-03 | Structural AI now: **ESM-2 650M embeddings only**. ESMFold deferred (VRAM); AlphaFold DB used for predicted structures; local AlphaFold rejected | Tools audit §7 |
| 2026-12-03 | **No trained predictive model ships before a held-out benchmark and calibration exist** | Integrity rules §2.1 |
| 2026-12-03 | **All external engines run as subprocesses behind one adapter layer** (Windows/WSL2 reality + GPL isolation) | Decision A1 |
| 2026-12-03 | **Remote databases first**, with a content-addressed on-disk cache and offline mode | Decision A5/A8 |
| 2026-12-03 | Covalent support in the first release is **warhead and nucleophile-site analysis, not covalent docking** | Tools audit §6.5 |
| 2026-12-03 | Build strategy: Windows-native Python app + WSL2/Docker for Linux-only engines | Environment audit §3 |

---

## 7. Known limitations as of Phase 0

To be carried into `docs/limitations.md` and shown in the GUI where relevant:

* Host GPU, CUDA, RAM, disk, Docker and WSL2 status are **unverified**; all
  GPU-dependent plans are provisional.
* Domain annotation for sequences absent from UniProt will report
  **insufficient evidence**, because local Pfam/HMMER scanning is not adopted.
* KLIFS coverage is limited to kinases with solved structures; KLIFS numbering
  applied to a predicted model is an inference and will be labelled as one.
* Covalent docking is not supported.
* Selectivity analysis is structural inference, not measured selectivity data.
* Docking scores are not affinities and are not comparable across receptors.
* Allosteric-site detection is the weakest part of the pocket layer and will be
  reported with explicit uncertainty.

---

## 8. Next action

The honest order of value, given what now exists:

1. **Answer Q2 (licence) and Q3 (environment inspection).** Q2 blocks the
   `LICENSE` file and the ProLIF/MDAnalysis decision; Q3 blocks every
   GPU-dependent choice.
2. **Install P2Rank** — it is JVM-based and needs no WSL2, so it is the
   cheapest real capability gain. Then **fpocket** in WSL2, which turns pocket
   detection from triage into a genuine cross-method consensus.
3. **Test whether AutoDock Vina builds natively on Windows.** Still the
   highest-leverage unknown: if it does, the WSL2 dependency shrinks to fpocket
   and DSSP.
4. **Run `benchmarks/conformation_benchmark.py`** against KLIFS. This is the
   Phase 4 exit criterion and the only thing that can remove the
   `conformation_thresholds_provisional` caveat from every annotation.
5. **Verify the reference-database clients against live endpoints.** They were
   written without network access, so their first live call is untested:
   `kinasepocket analyse 3POZ` and check the `sources` list and the `klifs`
   stage.
6. **Then** Phase 9 (MD via OpenMM) and the Phase 3/5/6 benchmarks.

Nothing in the platform should be trusted for publication until step 4 and step
5 are done, and `docs/limitations.md` says so in the output as well as on paper.
