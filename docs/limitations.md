# Limitations

This document is deliberately blunt. A platform whose central promise is
traceable, honest results has to be explicit about what it cannot do, and a
limitation that is only discovered in use is a defect.

Everything here is also surfaced at run time as a structured caveat, with the
code given in brackets, so the same information reaches the user who never
reads this file.

---

## 1. Hard limits — things the platform does not do at all

| Limitation | Why | What to do instead |
|---|---|---|
| **No covalent docking** | None of the adopted docking engines models covalent bond formation, and approximating it would produce numbers that look like poses but are not | Use the warhead and nucleophile-geometry analysis that is provided, and a dedicated covalent-docking protocol elsewhere `[no_covalent_docking]` |
| **No binding-affinity prediction** | A docking score is a scoring-function output. There is no calibrated mapping to ΔG or Kd for a general target | Treat scores as rank-ordering within one receptor and one box only |
| **No reactivity prediction** | Intrinsic cysteine reactivity needs pKa, local electrostatics and desolvation, none of which is computed | Accessibility is reported; reactivity must be measured `[reactivity_not_predicted]` |
| **No selectivity prediction** | Selectivity is measured with a panel. A structure explains *why* selectivity is plausible, not *whether* a compound has it | Use the structural rationale to design a panel, not to replace one `[not_a_selectivity_prediction]` |
| **No resistance-phenotype prediction** | Fold-change in IC50 and clinical resistance are measurements | Use the mechanistic hypothesis to prioritise experiments `[no_affinity_prediction]` |
| **No trained predictive model ships** | By the project's own rule, no model is released before a held-out benchmark, a defined negative set, calibration and a documented split exist | Classification uses interpretable evidence aggregation instead |
| **No molecular dynamics yet** | Phase 9, not implemented | — |
| **No local Pfam/HMMER scanning** | Large data files for a narrow gap | A sequence absent from UniProt gets `INSUFFICIENT_EVIDENCE` for its domain layer, by design |

---

## 2. Engine-dependent capabilities

These work only when the corresponding engine is installed. When it is not, the
platform **says so and omits the analysis**. It never substitutes an
approximation and presents it as the engine's output.

| Capability | Engine | Platform note |
|---|---|---|
| ML pocket prediction | P2Rank | JVM, works natively on Windows, needs JRE 17–24 |
| Geometric pocket detection | fpocket | Linux-first; WSL2 on Windows |
| Docking | AutoDock Vina 1.2 | Linux-only wheels; WSL2 on Windows `[engines_unavailable]` |
| Interaction profiling | PLIP | GPL-2.0-only, subprocess only; needs Open Babel |
| Secondary structure | DSSP | Adopted for a later phase |
| CNN pose rescoring | GNINA | **Disabled by default**: needs CUDA ≥ 12 with `nvcc`, no Windows build |

Without P2Rank and fpocket, pocket detection falls back to `kpai-grid`, this
platform's own LIGSITE-style buriedness scan. It is labelled `kpai-grid`
everywhere, it has no trained ranking, and the consensus record marks the result
`internal_triage_only` with a **critical** caveat `[internal_detector_only]`.

---

## 3. Method-level caveats

### Conformational state (DFG-in/out, αC-in/out)

* The **distances are measurements** on the coordinates: the β3-Lys–αC-Glu ion
  pair, and the two DFG-Phe distances of the standard structural nomenclature.
* The **state labels are threshold predictions**, and the thresholds have not
  yet been benchmarked against KLIFS in this installation
  `[conformation_thresholds_provisional]`.
* KLIFS's own annotation always takes precedence. Disagreement between KLIFS and
  the computed label is reported as a **critical** caveat
  `[conformation_disagreement]` and is never resolved silently.
* On a **predicted model** the assignment is unreliable in a specific direction:
  AlphaFold models are biased toward active-like conformations, so a DFG-out
  call from a prediction should not be trusted `[predicted_structure_conformation]`.

### Catalytic motifs

* Detection is **regular-expression pattern matching with an ordering
  constraint**, not profile alignment `[pattern_based_method]`.
* Without a domain window, a multi-domain protein will produce coincidental
  matches `[no_domain_window]`. Degenerate patterns match in non-kinases too —
  which is exactly why classification does not trust motifs alone.
* **A missing motif match is not a missing residue.** It is a statement about
  this pattern search `[motifs_not_found]`.

### Classification

* Motif evidence alone never reaches the kinase-call threshold (1.0), so a
  sequence-only, offline analysis will usually **abstain** `[abstained]`. This is
  intentional. Supply a PDB ID or UniProt accession for a defensible call.
* Contradictory sources produce an abstain, not a majority vote
  `[contradictory_evidence]`.
* Confidence is capped at 0.95: no aggregation of annotation and pattern
  matching justifies claiming near-certainty.
* **Pseudokinase** requires positive evidence of catalytic-residue substitution
  (β3 lysine, HRD aspartate or DFG aspartate). Weaker evidence yields
  `kinase_catalytic_status_unknown` `[catalytic_status_unknown]`.

### Pockets

* **Rank is not relevance** `[ranking_is_not_relevance]`. Rank reflects each
  detector's ligandability model.
* **Allosteric-site recall is the weakest part of the platform.** A pocket
  labelled `allosteric_candidate` is a structural candidate only, and the
  *absence* of a candidate is not evidence that no allosteric site exists
  `[allosteric_candidates_are_unconfirmed]`.
* Without KLIFS subregions, orthosteric/allosteric assignment is `unassigned`
  rather than guessed `[no_klifs_subregions]`.
* On predicted models, cavities in regions with mean pLDDT < 70 are flagged as
  likely artefacts `[pockets_in_low_confidence_regions]`.
* Pocket descriptors are **compositional and geometric only**. No druggability
  score is invented, because the validated scorers (PockDrug, DoGSiteScorer) are
  web services and were rejected as dependencies.

### KLIFS pocket mapping

* The 85-position pocket is mapped onto author numbering by locating gap-free
  segments. Positions that cannot be placed unambiguously are **omitted**, not
  approximated `[klifs_pocket_partially_mapped]`.
* KLIFS annotation is `DATABASE_ANNOTATED` only for the structure it was derived
  from. Transferring it elsewhere is `STRUCTURALLY_INFERRED`.
* KLIFS covers only kinases with solved structures, and is a single point of
  failure for the whole kinase-specific layer `[klifs_unavailable]`.

### Structures

* Missing residues are **reported, never filled in** `[missing_residues]`.
  Pocket shape and interaction geometry near a gap may be wrong.
* Alternate locations are resolved by a recorded policy (default: highest
  occupancy) `[alternate_locations]`.
* Metal **coordination geometry** is labelled from the coordination number
  alone; `geometry_is_assessed` is `False` because proper assignment needs angle
  analysis that depends on coordinate quality.
* Protonation is **not performed**, and is never silently assumed. A docking
  receptor produced here is explicitly not yet protonated
  `[receptor_not_protonated]`.
* `protein_only` preparation removes catalytic metals and is flagged
  **critical**, because ATP-site and catalytic analysis on such a structure is
  invalid `[catalytic_components_removed]`.
* MD-ready preparation assigns no force field, protonation states or metal
  parameters `[md_parameters_not_assigned]`.

### Selectivity

* The comparison set is the KLIFS structures actually retrieved — **not the
  kinome** `[comparison_set_is_not_the_kinome]`. Kinases without solved
  structures are absent entirely.
* Comparison is at the level of pocket residue identity. It does not account for
  conformational accessibility, which often dominates real selectivity,
  especially for type-II inhibitors `[sequence_level_comparison]`.

### Mutations

* Reported in the **structure's own numbering**. A mismatch between the stated
  wild-type residue and the structure is flagged **critical**
  `[wild_type_mismatch]` — construct numbering often differs from the reference
  sequence.
* A position absent from the model yields no structural context
  `[position_not_in_model]`.

---

## 4. Environment and build limitations

* **The host environment was never measured.** GPU, CUDA, VRAM, RAM, disk,
  Docker and WSL2 status are all unverified; see `PROJECT_ENVIRONMENT_AUDIT.md`
  §2 for the exact commands. Every GPU-dependent plan is provisional.
* **The reference-database clients have not been exercised against live
  endpoints.** Network access was unavailable during development, so RCSB,
  AlphaFold, UniProt, InterPro and KLIFS are covered by fixture and
  offline-behaviour tests only. Their first live call should be verified.
* **The engine adapters have not been run against the real engines.** Command
  construction, availability detection, failure handling and output parsing are
  unit-tested, including against a stand-in executable, but no adapter has yet
  parsed genuine P2Rank, fpocket, Vina or PLIP output.
* **No licence has been chosen**, so the project carries no `LICENSE` file. The
  dependency set makes GPL the likely answer; see `SCIENTIFIC_TOOLS_AUDIT.md` §8.
* **ESM-2 embeddings are planned but not implemented.** The audit adopts the
  650M model; no weights are downloaded by this repository.

---

## 5. What would most improve the platform next

In the order that would add the most scientific value:

1. **Install P2Rank and fpocket**, then run the Phase 5 exit criterion: do the
   known allosteric sites of type-III/IV binders appear in the candidate set?
2. **Benchmark the conformational thresholds against KLIFS** (Phase 4 exit
   criterion) and replace the provisional caveat with a measured agreement rate.
3. **Test whether Vina builds natively on Windows.** If it does, the WSL2
   dependency shrinks to fpocket and DSSP and the architecture simplifies
   considerably.
4. **Re-docking validation** on co-crystal ligands, so docking output has a
   stated RMSD recovery rate rather than only a score.
5. **A curated benchmark set** of kinases, pseudokinases and non-kinases, so the
   classifier's abstain rate and error rate are numbers rather than claims.

## Interface limitations

* **The browser GUI loads 3Dmol.js from a CDN.** On a machine with no outbound
  network the analysis still runs and every card still renders, but no
  structure is drawn and the viewer says so. Vendoring the library locally is
  outstanding.
* **The HTTP API cannot analyse a local file.** `POST /api/analyse` takes an
  identifier or a sequence; a path is a CLI-only input, deliberately, because
  accepting a filesystem path over HTTP would let any page open on the machine
  read files through the server. Use the CLI for local structures.
* **Past runs are re-displayed, not re-executed.** The "Past runs" selector
  reads `result.json` from the run directory. A run recorded before that
  document existed cannot be displayed, and nothing is reconstructed from the
  individual stage outputs.
