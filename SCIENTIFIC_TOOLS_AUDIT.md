# SCIENTIFIC_TOOLS_AUDIT.md

**Project:** KinasePocket AI
**Document status:** Phase 0 audit, first pass
**Date of version checks:** 2026-12-03
**Author:** Claude (Phase 0 audit session)

> **How to read this document.**
> `Verdict` is one of:
> **ADOPT** (core, install in Phase 1) · **ADOPT-LATER** (committed, but a later
> phase) · **EVALUATE** (needs a bake-off before committing) · **DEFER** (real
> value, but cost/benefit is wrong for now) · **REJECT** (do not integrate).
>
> Version numbers were read from the upstream release/package pages on the date
> above. They were **not** installed or executed on the target machine, so
> "works on Windows" claims are upstream claims, not local test results.
> Anything described as a platform limitation is flagged as such and is the main
> driver of the build strategy in PROJECT_ENVIRONMENT_AUDIT.md §3.
>
> Principle applied throughout: **do not install every available tool.** Each
> entry had to justify itself on scientific validity, reproducibility,
> licensing, maintenance and integration cost. Fifteen candidate tools from the
> specification are deliberately not adopted now; the reasons are in §9.

---

## 1. Summary of decisions

| Layer | Adopted now | Deferred / evaluated |
|---|---|---|
| Structure & sequence IO | Biopython, MDAnalysis, ProDy, FreeSASA, Open Babel | DSSP (adopt-later), PyMOL (optional viz) |
| Cheminformatics | RDKit | — |
| Kinase annotation | KLIFS (via OpenCADD), UniProt, InterPro/Pfam, PROSITE, RCSB PDB, AlphaFold DB | KinBase/Manning (static table, adopt-later) |
| Pocket detection | P2Rank, fpocket | DeepPocket (evaluate), PockDrug / DoGSiteScorer (reject as dependencies) |
| Interactions | PLIP, ProLIF | Arpeggio (reject) |
| Docking | AutoDock Vina 1.2 + Meeko/Scrubber | GNINA (adopt-later, GPU), Smina (reject) |
| Structural AI | ESM-2 650M embeddings | ESMFold (defer), AlphaFold local (reject), GNN models (later research phase) |
| Structural comparison | — | US-align (adopt-later), TM-align (reject, superseded), Foldseek (defer) |
| MD | — | OpenMM (adopt-later) |
| Visualisation | NGL / 3Dmol.js (browser), RDKit 2D | PyMOL (server-side figures, optional) |

---

## 2. Protein structure and bioinformatics

### 2.1 Biopython — **ADOPT**
| | |
|---|---|
| Version checked | **1.88** (6 Aug 2026) |
| Repository | `github.com/biopython/biopython` |
| Licence | Biopython License Agreement (BSD-like) / dual with BSD-3 — permissive |
| Publication | Cock et al., *Bioinformatics* 2009 |
| Install | conda-forge / pip; pure-Python + small C ext; Windows wheels available |
| IO formats | FASTA, PDB, mmCIF, PDBx, many sequence formats |
| Python API | Native |
| Device | CPU |
| Maintenance | Active, regular releases |
| Known limitations | `Bio.PDB` is tolerant but its parser warnings must be surfaced, not swallowed; insertion codes and altlocs need explicit handling in our code, not defaults |
| Integration cost | Low |
| Role | Canonical parser for sequence/structure input, chain and residue extraction, numbering preservation |

### 2.2 MDAnalysis — **ADOPT**
| | |
|---|---|
| Version checked | **2.11.0** (21 Oct 2026) |
| Licence | GPL-2.0-or-later (core) — **note: copyleft, see §8** |
| Publication | Michaud-Agrawal et al. 2011; Gowers et al. 2016 |
| Install | conda-forge / pip; Windows supported |
| Device | CPU |
| Maintenance | Very active |
| Role | Trajectory and selection engine; required by ProLIF; the MD-facing IO layer |
| Limitation | GPL licence propagates to anything that imports it in the same process — relevant to §8 |

### 2.3 ProDy — **ADOPT**
| | |
|---|---|
| Version checked | 2.x series (verify exact patch at install) |
| Licence | MIT |
| Publication | Bakan et al., *Bioinformatics* 2011/2014 |
| Device | CPU |
| Role | Structure fetching/parsing, alignment, ENM/normal-mode analysis for conformational questions (DFG-in/out plasticity, allosteric coupling candidates) |
| Limitation | Some network fetch helpers are stale; use our own fetch layer and feed ProDy local files |

### 2.4 FreeSASA — **ADOPT**
| | |
|---|---|
| Licence | MIT |
| Publication | Mitternacht, *F1000Research* 2016 |
| Install | pip (`freesasa`); Windows wheels historically available, **verify at install** |
| Role | Solvent accessibility for pocket characterisation and burial metrics |

### 2.5 DSSP / mkdssp — **ADOPT-LATER**
| | |
|---|---|
| Licence | Boost Software License (dssp 4.x) |
| Platform | Linux-first; on Windows run via WSL2 |
| Role | Secondary-structure assignment (activation loop, αC helix, catalytic spine description) |
| Why later | Adds a cross-boundary binary dependency for a feature only needed once kinase structural annotation lands (Phase 4). Phase 1–3 can use P-SEA-style assignment from Biopython/ProDy, clearly labelled as approximate |

### 2.6 Open Babel — **ADOPT** (as an isolated CLI, not a linked library)
| | |
|---|---|
| Version | 3.1.x |
| Licence | **GPL-2.0** |
| Role | Format conversion for ligands, protonation at pH, required by PLIP |
| Decision | Invoke as a **subprocess** only. Do not link or import `openbabel` Python bindings into the core package, to keep the GPL boundary at the process edge (§8) |
| Limitation | Protonation and tautomer handling is heuristic; the chosen pH and method must be recorded in the preparation report and never presented as experimentally determined |

### 2.7 PyMOL — **OPTIONAL / ADOPT-LATER**
| | |
|---|---|
| Licence | Open-source PyMOL: Python-style / BSD-like for the OSS build; Schrödinger's build is commercial |
| Role | Server-side publication figures and PLIP's visualisation output |
| Decision | Not a dependency of any analysis path. Keep as an optional figure-renderer; the interactive GUI uses browser-side rendering instead |
| Note | `.pymol` exists in the user's home directory, so a build may already be present (unverified) |

### 2.8 TM-align / US-align — **TM-align REJECT, US-align ADOPT-LATER**
US-align supersedes TM-align and covers the same TM-score alignment plus
multimeric and nucleic-acid cases, so adopting both duplicates functionality.
US-align is needed when kinase-domain superposition and conformational-state
comparison arrive (Phase 4/5), not before. Licence is academic-use-oriented —
**check the exact terms before distribution** (§8).

### 2.9 Foldseek — **DEFER**
| | |
|---|---|
| Version checked | Release **10-941cd33** (19 Jan, year not shown on the releases page) |
| Licence | GPL-3.0 |
| Platform | Linux/macOS binaries; Windows via WSL2 |
| Why defer | Extremely useful for remote-homology and fold-level classification, but its value depends on hosting large databases (10 GB to >1 TB). Disk space on the target machine is unverified (E4). Revisit once §5 of the environment audit is confirmed; the hosted Foldseek web service can cover occasional needs in the meantime |

---

## 3. Kinase annotation and databases

### 3.1 KLIFS — **ADOPT** (remote API, via OpenCADD-KLIFS)
| | |
|---|---|
| Access | REST API; OpenAPI spec at `dev.klifs.net/swagger_v2/`, official service at `klifs.net/swagger` |
| Client | `opencadd.databases.klifs` (Volkamer Lab) — identical API for remote and local modes, returns pandas DataFrames |
| Publication | Kooistra et al., *NAR* 2016; van Linden et al. 2014; Kanev et al., *NAR* 2021 |
| Role | **The scientific backbone of the kinase-specific engine**: the 85-residue binding-site numbering, pocket subregion definitions (hinge, gatekeeper, DFG, αC, front/back pockets), conformational-state annotation (DFG-in/out, αC-in/out), ligand and interaction-fingerprint data |
| Licence | Database terms are not stated on the client docs page — **must be read on the KLIFS site and recorded before redistribution of any derived data** (§8) |
| Limitations | Coverage is limited to kinases with solved structures; a KLIFS pocket mapping for a model structure is an inference, and must be labelled as such. Single point of failure — cache everything |
| Integration cost | Medium. OpenCADD's remote client has historically depended on `bravado`, which is a maintenance concern; **evaluate a thin direct REST client as a fallback** so the project is not blocked by that dependency |

### 3.2 UniProt — **ADOPT**
`rest.uniprot.org`. Permissive (CC-BY 4.0 for data). Provides sequence,
isoforms, families, domain ranges, active-site and binding-site annotations,
variants, PTMs, and cross-references. Primary source for the "database
annotated" provenance class. Needs response-schema validation; annotation
evidence codes must be carried through, not flattened.

### 3.3 InterPro / Pfam — **ADOPT** (remote API)
`www.ebi.ac.uk/interpro/api`. Remote lookup by UniProt accession is adopted.
**Local HMMER scanning of Pfam is explicitly not adopted now** — it requires
large data files and a non-trivial toolchain for a benefit only needed when the
input sequence is not in UniProt. That gap is a documented limitation: for a
novel sequence with no accession, domain annotation will be marked
"insufficient evidence" rather than guessed.

### 3.4 PROSITE — **ADOPT** (motif patterns)
Motif patterns for kinase catalytic motifs (VAIK, HRD, DFG, APE, glycine-rich
loop). Licence for the data requires checking for commercial use. Motif
matching is pattern evidence only. **Specification requirement honoured
explicitly: a missing motif does not establish pseudokinase identity** — the
classifier must report motif presence/absence as independent evidence items with
their own confidence, never collapse them into a single label.

### 3.5 RCSB PDB — **ADOPT**
`files.rcsb.org` (coordinates), `data.rcsb.org` (metadata), `search.rcsb.org`
(search). CC0 data. Primary source for the "experimentally observed" provenance
class, including resolution, R-free, ligand identity, and modelled-vs-missing
residues — all of which must be captured, since structure quality conditions
every downstream claim.

### 3.6 AlphaFold DB — **ADOPT**
`alphafold.ebi.ac.uk`. CC-BY 4.0. Source of predicted structures, and the
reason local ESMFold hosting can be deferred. **pLDDT and PAE must be ingested
and carried into every downstream result**; a pocket detected in a pLDDT < 70
region is not a finding, and the platform must say so rather than scoring it.

### 3.7 KinBase / Manning kinome classification — **ADOPT-LATER** (static table)
Needed for kinome-wide group/family assignment (TK, TKL, STE, CK1, AGC, CAMK,
CMGC, RGC, atypical) and for selectivity analysis. KinBase itself is a legacy
web resource with no modern API. Plan: build a **versioned, checked-in
classification table** assembled from the Manning 2002 classification plus
UniProt family annotations, with per-row provenance, rather than scraping at
runtime. Needed in the selectivity phase, not Phase 1.

---

## 4. Pocket detection

### 4.1 P2Rank — **ADOPT** (primary)
| | |
|---|---|
| Version checked | **2.5.1** (latest stable, 7 Aug). A 2.6-alpha pre-release exists — **use 2.5.1** |
| Requirement | **Java 17–24** for 2.5.1 (the alpha is tested to Java 26). Adds a JRE to the dependency set |
| Licence | Check the repository's licence file before distribution (not stated on the releases page) |
| Publication | Krivák & Hoksza, *J Cheminform* 2018; Jakubec et al., *NAR* 2022 (PrankWeb) |
| Platform | JVM — **runs natively on Windows**, which makes it the lowest-friction engine in the stack |
| Device | CPU, seconds per structure |
| Role | Primary ML-based ligand-binding-site prediction with ranked, scored pockets |
| Limitations | Trained predominantly on orthosteric, ligandable sites; **a high P2Rank score is not evidence of biological relevance**, and the platform must present rank and score as prediction only. Allosteric-site recall is a known weakness — hence the consensus approach below |

### 4.2 fpocket — **ADOPT** (secondary, geometric)
| | |
|---|---|
| Licence | MIT |
| Publication | Le Guilloux et al., *BMC Bioinformatics* 2009 |
| Platform | **Linux/macOS; build required. On Windows, run via WSL2** |
| Device | CPU, very fast |
| Role | Independent, purely geometric detection (alpha spheres) plus druggability descriptors; also `mdpocket` for pocket dynamics later |
| Why adopt alongside P2Rank | Different method class. Agreement between an ML predictor and a geometric detector is a meaningful, reportable consensus signal; disagreement is exactly the uncertainty the spec demands be surfaced rather than hidden |

### 4.3 Consensus policy (design decision)
Pocket output is a **consensus record**, not a winner. Each candidate pocket
carries: per-engine rank and score, geometric descriptors, residue list,
KLIFS-subregion overlap where the protein is a kinase, overlap with any
co-crystallised ligand, and conservation/pLDDT context. The platform must
**never** label the top geometric pocket as "the binding site". This is the
single most important guardrail in the pocket layer.

### 4.4 DeepPocket — **EVALUATE**
CNN-based rescoring of fpocket candidates; good reported performance, but it adds
a PyTorch model, a fpocket dependency and GPU memory, and is less actively
maintained than the alternatives. Decide after Phase 3 against a small
kinase-structure benchmark. Do not install speculatively.

### 4.5 PockDrug — **REJECT as a dependency** · 4.6 DoGSiteScorer — **REJECT as a dependency**
Both are valuable, but they are **web services without robust, redistributable
local implementations**. Making a core analysis path depend on an external
server undermines reproducibility and provenance, which the specification treats
as mandatory. Druggability will instead be computed from local, documented
descriptors (volume, enclosure, hydrophobicity, polarity, depth) with their
formulas recorded, and these services can be offered as optional, clearly
labelled external cross-checks.

---

## 5. Molecular interactions

### 5.1 PLIP — **ADOPT**
| | |
|---|---|
| Version checked | **3.0.1** (31 Jul 2026) |
| Licence | **GPL-2.0-only** |
| Publication | Adasme et al., *NAR* 2021; Schake, Bolz et al., *NAR* 2025 |
| Dependencies | **Open Babel ≥ 3.0 with Python bindings**; PyMOL and ImageMagick optional for visualisation |
| Device | CPU |
| Role | Non-covalent interaction profiling of protein–ligand complexes: H-bonds, hydrophobic contacts, π-stacking, salt bridges, water bridges, halogen bonds, metal coordination |
| Decision | Run as an **isolated subprocess/CLI**, parse its XML/report output. This keeps the GPL boundary at the process edge (§8) and avoids pulling Open Babel's Python bindings into the core environment |
| Limitation | Geometric criteria are threshold-based; thresholds must be recorded with every result |

### 5.2 ProLIF — **ADOPT**
| | |
|---|---|
| Version checked | **2.2.3** (9 Oct 2026) |
| Licence | **Apache-2.0** — permissive, notable given the neighbours |
| Python | ≥ 3.10 |
| Built on | MDAnalysis + RDKit |
| Publication | Bouysset & Fiorucci, *J Cheminform* 2021 |
| Role | Interaction fingerprints, and the only adopted path to **interactions over a trajectory** (occupancy/persistence), which is what makes MD integration scientifically meaningful later |
| Why both PLIP and ProLIF | PLIP for single-structure, publication-style interaction reports with a long validation history; ProLIF for fingerprints, comparability across ligands/kinases, and time-resolved analysis. Their outputs are also a useful cross-check on each other |

### 5.3 Arpeggio — **REJECT**
Scientifically well regarded, but overlaps PLIP almost entirely and its
maintenance and packaging story is the weakest of the three. A third interaction
engine adds reconciliation burden with no new capability.

---

## 6. Molecular docking

### 6.1 AutoDock Vina 1.2 — **ADOPT** (primary engine)
| | |
|---|---|
| Version checked | Python package **1.2.7** (26 Feb 2025) |
| Licence | Apache-2.0 |
| Publication | Eberhard et al., *JCIM* 2021 (1.2.0); Trott & Olson 2010 |
| **Platform constraint** | **PyPI wheels are Linux x86-64 only (manylinux + musl). No Windows wheels; only a source distribution.** This is the main reason the build strategy needs WSL2 |
| Device | **CPU only**; parallelise across ligands |
| Capabilities relevant here | Flexible side chains, multi-ligand docking, Vina/Vinardo/AD4 scoring, Python API |
| Limitations to enforce in the UI and reports | A Vina score is **not** a binding affinity, is **not** comparable across different receptors, and is **not** experimental data. The platform must display it as a dimensionless docking score with its engine, scoring function, box definition, exhaustiveness and seed recorded. Vina also does not model covalent binding natively |

### 6.2 Meeko + Scrubber (forlilab) — **ADOPT** (required companions)
Receptor and ligand preparation for AutoDock (`mk_prepare_ligand`,
`mk_prepare_receptor`), PDBQT handling, tethered docking support. Permissive
licence. Without these, ligand/receptor preparation becomes hand-rolled and
unreproducible, which is unacceptable under the spec's provenance rules.

### 6.3 GNINA — **ADOPT-LATER** (GPU rescoring, Phase 6+)
| | |
|---|---|
| Version | **1.3** (2025 citation); build notes reference PyTorch 2.7.0 and CUDA 12.9 |
| Licence | **Dual Apache-2.0 / GPL-2.0** — the GPL applies because of Open Babel; Apache-only use requires removing all Open Babel references |
| Platform | **Ubuntu 22.04 / WSL2 Ubuntu 22.04. No native Windows build.** Official Docker images exist on Docker Hub |
| Requirements | **CUDA ≥ 12.0 with `nvcc` on PATH**; recommend `-DCMAKE_CUDA_ARCHITECTURES=all` on mixed-GPU laptops |
| Role | CNN-based pose scoring and rescoring, usually better pose selection than Vina scoring alone |
| Why later | Highest integration cost in the stack (CUDA in WSL2, or Docker with GPU passthrough) and it is a quality improvement on a pipeline that must exist first. Use the **official Docker image** rather than building, when it arrives |

### 6.4 Smina — **REJECT**
Superseded in practice by Vina 1.2 (which absorbed much of its functionality,
including Vinardo) and by GNINA (which is built on it). Adopting it adds a third
docking engine with no distinct capability.

### 6.5 Covalent inhibitor analysis — **NO SUITABLE OFF-THE-SHELF TOOL ADOPTED**
The specification requires covalent inhibitor analysis. None of the adopted
docking engines model covalent binding natively. The honest Phase-0 position:
cysteine/lysine reactivity context, warhead recognition (RDKit SMARTS),
nucleophile geometry and accessibility, and distance-to-warhead analysis can all
be computed locally and are genuinely useful. **Covalent docking itself is
deferred**, and until a validated approach is integrated the platform must state
that it performs covalent *site and warhead analysis*, not covalent docking.
Candidate approaches to evaluate later: AutoDock4 covalent-docking protocol
(two-point attractor), or a constrained-geometry workflow — each requiring its
own validation before it may produce user-facing numbers.

---

## 7. Structural AI

### 7.1 ESM-2 (650M) embeddings — **ADOPT**
| | |
|---|---|
| Weights | `facebook/esm2_t33_650M_UR50D` on Hugging Face (an NVIDIA-published mirror also exists) |
| Code | `facebookresearch/esm`, or `transformers` (`EsmModel`) — **prefer `transformers`**, which is the better-maintained path |
| Licence | MIT for the ESM code/weights — **re-read the model card's licence field at download time and record it**, as mirrors differ |
| Publication | Lin et al., *Science* 2023 |
| Device | GPU preferred (~1.3 GB fp16); CPU viable for single sequences |
| Role | Sequence representations for kinase/pseudokinase classification, family assignment where annotation is missing, variant-effect scoring (pseudo-likelihood), and per-residue features for pocket and resistance models |
| Limitations | Embeddings are not structures and not evidence of function. Any classifier trained on them must report calibrated confidence and an explicit abstain class — the spec forbids confident classification of uncertain cases |
| Larger variants (3B, 15B) | **Rejected** for the stated 8 GB-class GPU |

### 7.2 ESMFold — **DEFER**
Memory on consumer GPUs is the binding constraint, and it scales with sequence
length, which is precisely wrong for multi-domain kinases. **Plan of record:
retrieve predicted structures from AlphaFold DB instead.** Revisit only if VRAM
(E5) turns out to be large, and even then as an opt-in feature with explicit
length limits. Hosted ESMFold/NIM endpoints are a possible alternative but
introduce an external dependency on a core path.

### 7.3 AlphaFold (local inference) — **REJECT**
MSA generation plus genetic databases is a multi-hundred-GB, multi-hour
proposition. AlphaFold DB covers the realistic need. (AlphaFold 3 additionally
carries weight-access terms restricting use — not a basis to build on here.)

### 7.4 Graph neural networks / structure-based predictors — **RESEARCH PHASE, NOT NOW**
The spec asks for GNNs and explainable AI. Phase 0 position: **the platform must
not ship a trained predictive model until there is a held-out benchmark, a
defined negative set, calibration, and a documented train/test split.** Building
a GNN before the data layer and the benchmark exist would produce exactly the
unjustified-confidence failure the spec prohibits. Explainability for the
initial release comes from **interpretable, auditable evidence aggregation**
(which motif, which annotation, which structural measurement, each with its
source) rather than post-hoc attribution on an unvalidated network.

---

## 8. Licensing analysis — a decision is needed before Phase 1

The adopted set mixes licences in a way that constrains how the platform can be
distributed:

| Tool | Licence | Implication |
|---|---|---|
| RDKit | BSD-3 | Permissive |
| Biopython | BSD-like | Permissive |
| ProDy, FreeSASA | MIT | Permissive |
| fpocket | MIT | Permissive |
| AutoDock Vina, Meeko | Apache-2.0 | Permissive |
| ProLIF | Apache-2.0 | Permissive |
| **MDAnalysis** | **GPL-2.0-or-later** | **Copyleft, and ProLIF imports it in-process** |
| **PLIP** | **GPL-2.0-only** | Copyleft — isolate as subprocess |
| **Open Babel** | **GPL-2.0** | Copyleft — isolate as subprocess |
| **Foldseek** | GPL-3.0 | Deferred anyway |
| **GNINA** | Apache-2.0 / GPL-2.0 dual | GPL in practice via Open Babel |
| P2Rank | to be confirmed | Must read before distribution |
| US-align | academic-use terms | Must read before distribution |
| KLIFS data, PROSITE data | to be confirmed | Affects redistribution of derived datasets |

**Consequence:** because MDAnalysis is GPL-2.0-or-later and is imported in-process
by ProLIF, the realistic licence for the distributed platform is **GPL** unless
ProLIF/MDAnalysis are themselves moved behind a process boundary. GPL-2.0-only
(PLIP, Open Babel) and GPL-3.0 (Foldseek) are mutually incompatible if ever
linked, which is a second reason to keep every compiled engine at the subprocess
edge.

**Architectural rule adopted from this analysis:** all GPL-licensed engines are
invoked as **separate processes over files and CLI arguments** — never imported
into the core package. This keeps the licensing question answerable and has the
independent engineering benefit of letting each engine live in its own
environment (which the Windows/WSL split requires anyway).

**Open question Q2 for the project owner:** what licence should KinasePocket AI
itself carry, and is GPL acceptable? The answer changes whether MDAnalysis and
ProLIF can be used in-process. Nothing in Phase 1 should be written in a way
that assumes the permissive answer.

---

## 9. Candidate tools deliberately not adopted

| Tool | Decision | One-line reason |
|---|---|---|
| TM-align | Reject | Superseded by US-align |
| Smina | Reject | Superseded by Vina 1.2 / GNINA |
| Arpeggio | Reject | Overlaps PLIP; weakest packaging |
| PockDrug | Reject as dependency | Web service; breaks reproducibility |
| DoGSiteScorer | Reject as dependency | Web service; breaks reproducibility |
| AlphaFold local | Reject | Hundreds of GB; AlphaFold DB suffices |
| ESM-2 3B / 15B | Reject | Does not fit the target GPU |
| DeepPocket | Evaluate later | Needs a benchmark before it earns its cost |
| ESMFold local | Defer | VRAM-bound; AFDB covers the need |
| Foldseek | Defer | Database storage unverified |
| DSSP | Adopt later | Needed only from the kinase-annotation phase |
| US-align | Adopt later | Needed only from the superposition phase |
| GNINA | Adopt later | CUDA-in-WSL2 integration cost |
| OpenMM / MD | Adopt later | Whole phase of its own |
| PyMOL (server-side) | Optional | Browser rendering covers the GUI |
| Local Pfam/HMMER scan | Not now | Large data for a narrow gap; limitation documented instead |
| KinBase scraping | Not now | Static versioned table instead |

---

## 10. Verification still required before Phase 1

1. P2Rank licence text, and JRE 17–24 availability on the host (E16).
2. KLIFS data-usage terms, and whether a thin REST client should replace
   OpenCADD's `bravado`-based client.
3. PROSITE data terms for the intended use.
4. US-align licence terms.
5. ESM-2 weight licence as stated on the exact mirror used.
6. FreeSASA Windows wheel availability.
7. Whether Vina's source distribution builds on Windows — if it does, the WSL
   dependency for docking shrinks considerably. **Test this early; it is the
   highest-leverage unknown in the whole stack.**
8. Exact version pins for every adopted package, captured in a lockfile.

---

## 11. Sources

- [P2Rank releases](https://github.com/rdk/p2rank/releases) · [P2Rank repository](https://github.com/rdk/p2rank) · [P2Rank user guide](https://github.com/rdk/p2rank/blob/develop/documentation/user-guide.md)
- [GNINA repository](https://github.com/gnina/gnina)
- [AutoDock Vina on PyPI](https://pypi.org/project/vina/) · [Vina installation docs](https://autodock-vina.readthedocs.io/en/latest/installation.html) · [Vina docking requirements](https://autodock-vina.readthedocs.io/en/latest/docking_requirements.html)
- [Meeko](https://github.com/forlilab/Meeko) · [Meeko docs](https://meeko.readthedocs.io/en/develop/tutorial1.html)
- [PLIP on PyPI](https://pypi.org/project/plip/) · [PLIP repository](https://github.com/pharmai/plip) · [PLIP installation](https://plip.readthedocs.io/en/latest/source/Installation.html)
- [ProLIF on PyPI](https://pypi.org/project/prolif/) · [ProLIF changelog](https://prolif.readthedocs.io/en/latest/source/changelog.html)
- [RDKit releases](https://github.com/rdkit/rdkit/releases)
- [Biopython download page](https://biopython.org/wiki/Download.html)
- [MDAnalysis 2.11.0 release](https://www.mdanalysis.org/2026/10/21/release-2.11.0/) · [MDAnalysis releases](https://github.com/MDAnalysis/mdanalysis/releases)
- [Foldseek releases](https://github.com/steineggerlab/foldseek/releases)
- [OpenCADD KLIFS module](https://opencadd.readthedocs.io/en/latest/databases_klifs.html) · [TeachOpenCADD T012: KLIFS](https://projects.volkamerlab.org/teachopencadd/talktorials/T012_query_klifs.html) · [KLIFS paper (PMC)](https://pmc.ncbi.nlm.nih.gov/articles/PMC7778968)
- [ESM repository](https://github.com/facebookresearch/esm) · [ESM-2 650M model card](https://huggingface.co/facebook/esm2_t33_650M_UR50D) · [ESMFold NIM docs](https://docs.nvidia.com/ai-enterprise/nim-biology/latest/esmfold.html)
