# KinasePocket AI

<p align="left">
  <a href="img/omg.jpg" target="_blank">
    <img src="img/omg.jpg" alt="EnhancoAI graphical abstract" width="600">
  </a>
</p>
---
**Bridging protein structure, kinase biology, molecular recognition and AI-driven
drug discovery.**

A reproducible research platform for universal protein structural analysis and
kinase-specific drug-discovery work: input handling, structure preparation,
domain and kinase classification, KLIFS-based pocket annotation, conformational
state assignment, binding-pocket consensus detection, docking and interaction
adapters, covalent-site analysis, selectivity rationale and resistance-mutation
analysis — with a browser GUI.

> **Status: working foundation (v0.1.0.dev0).** Phases 0–8 of the plan in
> `PROJECT_STATE.md` are implemented and tested. External engines (P2Rank,
> fpocket, AutoDock Vina, PLIP) have complete adapters but are **not installed
> by this repository**; until they are installed the platform says so and omits
> their analyses rather than substituting anything. See
> [Current limitations](#current-limitations).

---

## The rules this platform runs on

Everything below is enforced in code, not just documented:

| Rule | How it is enforced |
|---|---|
| No value is emitted that was not computed | No analysis path can return a literal result; engine absence raises |
| Every scientific value carries its provenance | `Evidence[T]` wraps every value; `to_dict()` always emits the full record |
| A prediction is never experimental evidence | Provenance can only *degrade*; upgrading raises `ValueError` |
| A docking score is never a binding affinity | `DockingPose` has no affinity field; every score carries its box, seed and scoring function |
| "Insufficient evidence" is always reachable | `Evidence.insufficient()`, and classification has an explicit `ABSTAIN` verdict |
| A missing motif does not make a pseudokinase | Pseudokinase calls require *positive* evidence of catalytic-residue substitution |
| The top pocket is not "the binding site" | Pockets are returned as a ranked consensus record with per-engine provenance |
| A missing engine is never faked | `EngineNotAvailableError`; the internal triage detector is always labelled `kpai-grid` |

Provenance classes: `EXPERIMENTAL`, `DATABASE_ANNOTATED`,
`COMPUTATIONALLY_PREDICTED`, `STRUCTURALLY_INFERRED`, `INSUFFICIENT_EVIDENCE`.

---

## Quick start

```bash
# 1. Create the environment (Windows-native is fine for everything in step 3)
mamba env create -f env/environment.yml      # or: conda env create -f env/environment.yml
conda activate kinasepocket

# 2. Install the package in editable mode
pip install -e .

# 3. Run the tests - they need no network and no external engines
pytest

# 4. Start the GUI
kinasepocket-serve          # then open http://127.0.0.1:8010
```

Analyse something from Python:

```python
from kinasepocket.analysis.pipeline import Pipeline, AnalysisRequest

pipeline = Pipeline()
result = pipeline.analyse(AnalysisRequest(
    input="3POZ",                      # PDB ID, UniProt accession, AlphaFold id, or a sequence
    ligand_smiles="C=CC(=O)Nc1ccccc1", # optional, enables warhead analysis
    mutations=("T790M",),              # optional
))

print(result.stages)                               # what ran, what was skipped and why
print(result.classification.value.kinase_verdict)  # with provenance and an audit trail
print(result.run_dir)                              # the reproducible run record
```

Or from the command line:

```bash
kinasepocket analyse 3POZ --mutations T790M --smiles "C=CC(=O)Nc1ccccc1"
kinasepocket engines          # what is installed, with versions
kinasepocket runs             # past runs
```

---

## What a run produces

Every analysis writes a self-describing directory — this is the deliverable,
not the console output:

```
<runs_dir>/<run_id>/
  manifest.json      inputs with SHA-256, parameters, full environment manifest,
                     every engine command line, timings, status
  inputs/            byte-for-byte copies of what went in
  outputs/           one JSON document per module, every value with provenance
                     prepared.pdb - the prepared structure, author numbering intact
  logs/              engine stdout/stderr, verbatim
```

A run is shareable by copying the folder, and readable without this software.

---

## Architecture

```
Browser GUI (provenance badges on every value, 3Dmol.js viewer)
        │ REST
FastAPI  (adds no science; exposes the full evidence record)
        │
Pipeline (orchestration: resolve → parse → prepare → annotate → analyse)
        │
Analysis modules (pure functions; Evidence[T] in, Evidence[T] out)
  motifs · classification · kinase · pockets · covalent · mutations · selectivity
        │
Engine adapter layer  ← the ONLY place that runs external software
  p2rank (JVM, native)   fpocket (WSL2)   vina (WSL2)   plip (WSL2)   gnina (disabled)
        │
Data layer: cache-first clients + content-addressed on-disk cache
  RCSB PDB · AlphaFold DB · UniProt · InterPro · KLIFS
```

Two decisions shape everything:

1. **Every external engine is a subprocess.** Most of the field's engines have
   no native Windows build, so on Windows they run through WSL2 — and PLIP,
   Open Babel and GNINA are GPL, so keeping them at the process edge keeps the
   licensing question answerable. Path translation (`C:\…` → `/mnt/c/…`) lives
   in one place.
2. **The network is one module.** `data/fetch.py` is the only code that makes a
   request. Everything is cached with its URL and retrieval timestamp, so the
   platform runs offline with honest staleness labelling.

---

## Scientific methods, and their honest status

| Capability | Method | Status |
|---|---|---|
| Format detection | content-first, filename as tiebreak; ambiguity refused | solid |
| Structure parsing | Biopython, with insertion codes, altlocs, gaps, modified residues and metals preserved | solid, tested against an adversarial fixture |
| Preparation | 6 modes; metals and cofactors never removed by default; full report | solid |
| Metal coordination | distances to O/N/S donors; geometry labelled from coordination number only | descriptive, `geometry_is_assessed = False` |
| Catalytic motifs | regex patterns for G-loop, VAIK, HRD, DFG, APE with an ordering constraint | works on real kinases; **pattern matching, not profile alignment** |
| Classification | weighted evidence aggregation with an explicit abstain | conservative by design: motifs alone never clear the threshold |
| KLIFS pocket mapping | 85-position alignment mapped onto author numbering by segment matching | unmappable positions omitted, never approximated |
| DFG / αC state | Lys–Glu salt bridge; two-distance DFG scheme (Modi & Dunbrack, PNAS 2019) | **measurements are exact; thresholds are provisional pending the KLIFS benchmark** |
| Pocket detection | P2Rank + fpocket consensus; `kpai-grid` LIGSITE-style PSP scan as triage | adapters complete; engines not installed here |
| Pocket descriptors | volume, extent, Kyte–Doolittle hydropathy, polarity, charge, aromaticity | raw descriptors only — **no druggability score is invented** |
| Docking | AutoDock Vina 1.2 + box construction from pockets | adapter complete, engine not installed here |
| Interactions | PLIP (single structure) adapter | adapter complete, engine not installed here |
| Covalent | warhead SMARTS (20 classes) + nucleophile enumeration + contact geometry | **site and warhead analysis only — no covalent docking** |
| Selectivity | KLIFS pocket comparison, position-weighted, with exploitable positions | structural rationale only — **not a selectivity prediction** |
| Resistance | structural role + residue property deltas + observed ligand contacts | mechanism hypothesis — **no affinity or phenotype prediction** |

---

## Current limitations

Carried from the Phase 0 audit and from building the thing:

* **External engines are not installed.** P2Rank, fpocket, Vina and PLIP have
  complete adapters and are exercised by tests, but installing them is a
  separate step (`docs/installation.md`). Until then pocket detection falls
  back to the clearly-labelled `kpai-grid` triage scan, and docking and
  interaction profiling are unavailable.
* **GNINA is disabled by default** — it needs CUDA ≥ 12 with `nvcc` and has no
  Windows build.
* **Conformational-state thresholds are provisional.** The distances are
  measurements; the DFG-in/out and αC-in/out *labels* need the Phase 4 benchmark
  against KLIFS before they should be trusted. KLIFS's own call always wins, and
  disagreement is reported as a critical caveat.
* **Motif detection is pattern-based.** It needs a domain window to be reliable
  on multi-domain proteins, and it will match degenerate patterns in non-kinases
  (which is why classification abstains rather than trusting it).
* **No local Pfam/HMMER scan.** A sequence absent from UniProt gets
  `INSUFFICIENT_EVIDENCE` for its domain layer, by design.
* **Classification needs curated annotation.** Motif evidence alone never
  reaches the kinase-call threshold; supply a PDB ID or UniProt accession.
* **No covalent docking**, and no reactivity prediction (no pKa, electrostatics
  or desolvation).
* **Selectivity covers only KLIFS-annotated structures**, which is not the kinome.
* **No MD yet** (Phase 9) and **no trained predictive model** — by the project's
  own rule, none ships before a held-out benchmark and calibration exist.
* **Network access was unavailable while this was built**, so the RCSB,
  AlphaFold, UniProt, InterPro and KLIFS clients are tested against recorded
  fixtures and offline-mode behaviour, not against live endpoints. Their first
  live call should be checked.

---

## Licensing

The adopted stack mixes licences, and the choice is not yet made — see
`SCIENTIFIC_TOOLS_AUDIT.md` §8. In short: MDAnalysis is GPL-2.0-or-later and
ProLIF imports it, so the realistic licence for a distributed build is **GPL**
unless those are moved behind a process boundary too. PLIP and Open Babel
(GPL-2.0-only) and GNINA are already isolated as subprocesses for exactly this
reason. **No `LICENSE` file is included until that decision is made.**

Engine licences and citations travel with every run in the environment manifest.

---

## Citing the tools

If results from this platform are published, cite the tools that produced them.
`GET /api/engines` and every run manifest list the citation and licence for each
engine that ran. Key references: Biopython (Cock et al. 2009), RDKit, P2Rank
(Krivák & Hoksza 2018), fpocket (Le Guilloux et al. 2009), AutoDock Vina
(Eberhardt et al. 2021), PLIP (Adasme et al. 2021), ProLIF (Bouysset & Fiorucci
2021), KLIFS (Kooistra et al. 2016; Kanev et al. 2021), LIGSITE (Hendlich et al.
1997), ESM-2 (Lin et al. 2023), kinase structural nomenclature (Modi & Dunbrack
2019).

---

## Documentation

| File | What it covers |
|---|---|
| `PROJECT_STATE.md` | Where the project stands, decisions, the phased plan, open questions |
| `PROJECT_ENVIRONMENT_AUDIT.md` | Host environment, install strategy, GPU/CPU split, storage, network |
| `SCIENTIFIC_TOOLS_AUDIT.md` | Every candidate tool: version, licence, verdict and why |
| `docs/architecture.md` | Layers, data flow, the engine boundary, extension points |
| `docs/scientific_methods.md` | Every method, its parameters, its provenance class and its caveats |
| `docs/limitations.md` | The full list, in one place |
| `docs/installation.md` | Windows + WSL2 setup, engine by engine |
