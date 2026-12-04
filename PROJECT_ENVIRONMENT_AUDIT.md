# PROJECT_ENVIRONMENT_AUDIT.md

**Project:** KinasePocket AI
**Document status:** Phase 0 audit, first pass
**Date:** 2026-12-03
**Author:** Claude (Phase 0 audit session)

> **Scope note.** This document records only what was actually observed, plus the
> items that could not be observed and the exact command to observe them. No
> hardware or software capability below is assumed. Items marked
> `UNVERIFIED` were **not** measured on this machine, because running commands
> on the host was not authorised in this session. They must be filled in before
> any dependency is installed.

---

## 1. Verified environment facts

| Property | Value | How observed |
|---|---|---|
| Operating system | Windows (`win32`), x64 | Device info reported by the Claude desktop bridge |
| Host name | `desktop-rv3eudm` | Device info |
| Claude desktop app | 18.19841.1 (Electron 45.4.1, Node 24.22.3) | Device info |
| Project folder | `C:\Users\<user>\Desktop\KinasePocketAI` | Directory listing |
| Project folder contents | **Empty** — no files, no `.git`, no sources | Recursive directory listing returned zero entries |
| Local MCP servers | None registered for this session | Device info |

### 1.1 Observations about the workspace

* The connected project folder is **empty**. KinasePocket AI is therefore a
  greenfield build, not a refactor. There is no existing code, no git history
  and no environment files to preserve in this folder.
* A **second, similarly named folder exists on the Desktop**:
  `C:\Users\<user>\Desktop\KinasePocket AI` (with a space). It was **not
  inspected** — it is not connected to this session and access was not granted.
  If it holds earlier work, it must be audited before Phase 1, otherwise this
  build will duplicate or contradict it. **Open question Q1 (see
  PROJECT_STATE.md).**
* The user home directory shows prior scientific tooling that is likely relevant:
  `.pymol`, `.cupy`, `.anaconda`, `.mamba`, `.ipython`, `.jupyter`, `.streamlit`,
  `.venv`, `.ollama`, `.lmstudio`, `MolecularNodesCache`, `PLIP_Test`, `Zotero`.
  This suggests Conda/Mamba, PyMOL, Jupyter, Streamlit and PLIP have been used
  on this machine before. **None of these were version-checked.** Their presence
  is a hint, not a dependency guarantee.

---

## 2. Unverified environment items (must be measured before install)

Run each command and paste the output into §2.x. Everything in this table is
currently unknown.

| # | Item | Status | Command to verify (PowerShell) |
|---|---|---|---|
| E1 | Windows edition and build | UNVERIFIED | `systeminfo \| Select-String "OS Name","OS Version"` |
| E2 | CPU model, cores, threads | UNVERIFIED | `Get-CimInstance Win32_Processor \| fl Name,NumberOfCores,NumberOfLogicalProcessors` |
| E3 | Installed RAM | UNVERIFIED | `Get-CimInstance Win32_ComputerSystem \| fl TotalPhysicalMemory` |
| E4 | Free disk space per volume | UNVERIFIED | `Get-PSDrive -PSProvider FileSystem` |
| E5 | NVIDIA GPU present, model, VRAM | UNVERIFIED | `nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv` |
| E6 | NVIDIA driver version | UNVERIFIED | `nvidia-smi` (header line) |
| E7 | CUDA toolkit version (if any) | UNVERIFIED | `nvcc --version` |
| E8 | Python interpreters on PATH | UNVERIFIED | `where python; python --version; py -0p` |
| E9 | Conda / Mamba present and version | UNVERIFIED | `conda --version; mamba --version; conda env list` |
| E10 | PyTorch present, CUDA build | UNVERIFIED | `python -c "import torch;print(torch.__version__, torch.version.cuda, torch.cuda.is_available())"` |
| E11 | Docker Desktop present and running | UNVERIFIED | `docker version; docker info` |
| E12 | WSL2 present, distros, kernel | UNVERIFIED | `wsl --status; wsl -l -v; wsl --version` |
| E13 | Git version | UNVERIFIED | `git --version` |
| E14 | GitHub auth available | UNVERIFIED | `gh auth status` |
| E15 | Visual C++ Build Tools (needed for some source builds) | UNVERIFIED | check "Visual Studio Build Tools" in installed apps |
| E16 | Java runtime (P2Rank needs JRE 17–24) | UNVERIFIED | `java -version` |
| E17 | Outbound network to the data sources in §6 | UNVERIFIED | see §6 |
| E18 | Contents of `C:\Users\<user>\Desktop\KinasePocket AI` | UNVERIFIED | needs folder access |

The spec names an **NVIDIA RTX 4060 Laptop GPU** as the target. On that part the
usual configuration is 8 GB VRAM, which is the figure the plan in
PROJECT_STATE.md is sized against — but **the VRAM on this machine has not been
read** (E5), and the planning consequences in §4 change materially between 8 GB
and 16 GB. Treat 8 GB as a planning assumption to be confirmed, not a fact.

---

## 3. Recommended installation strategy

The decisive constraint is that **several core tools in this field do not run
natively on Windows** (AutoDock Vina Python wheels, GNINA, fpocket, DSSP and
Foldseek are Linux-first; see SCIENTIFIC_TOOLS_AUDIT.md). The strategy therefore
splits the stack by execution environment rather than installing everything in
one place.

### Strategy A (recommended): Windows-native Python for the app, WSL2/Docker for Linux-only engines

1. **Windows-native `conda`/`mamba` environment** (`kinasepocket`) for everything
   that has reliable Windows builds: Python, RDKit, Biopython, MDAnalysis, ProDy,
   NumPy/SciPy/pandas, PyTorch (CUDA build), FastAPI/Uvicorn, the web GUI, and
   the orchestration layer. This is where the application itself runs, so the GUI
   and the files the user sees stay on Windows.
2. **WSL2 Ubuntu distro** for the Linux-only compiled engines (Vina, GNINA,
   fpocket, DSSP, Foldseek, Open Babel CLI). WSL2 supports CUDA passthrough to
   the NVIDIA GPU, which GNINA needs.
3. **A thin, versioned adapter layer** in the Python app that invokes those
   engines over the WSL boundary (`wsl -d <distro> -- <tool>`) or over HTTP if a
   container is used, translating `C:\...` paths to `/mnt/c/...`. Every adapter
   records the tool's version string and the full command line in the run
   provenance record.
4. **Docker Desktop (WSL2 backend)** as the alternative to step 2 for engines
   with maintained official images (GNINA publishes images). Prefer Docker where
   an official image exists, because it pins the whole dependency closure.

**Why not Strategy B (all-in-WSL2):** cleaner dependency story, but the GUI,
file dialogs and the user's own data then live behind the WSL filesystem
boundary, and cross-boundary file IO is slow for large trajectory files. Keep it
as a fallback if Windows-native builds cause trouble.

**Why not Strategy C (all-native-Windows):** not achievable. Vina has no Windows
wheel, GNINA has no Windows build, and reimplementing them is out of scope.

### Installation ordering

```
0. Verify §2 items E1–E17.                      (no installs)
1. git + GitHub auth, repo skeleton.             (tiny)
2. Miniforge/mamba, create `kinasepocket` env.   (~500 MB)
3. Core cheminformatics/bioinformatics stack.    (~2 GB)
4. PyTorch CUDA build, verify torch.cuda.        (~3 GB)
5. WSL2 Ubuntu + CUDA toolkit in WSL.            (~5-8 GB)
6. Linux engines: Open Babel, fpocket, DSSP.     (~1 GB)
7. Vina (pip in WSL) + Meeko/Scrubber.           (~200 MB)
8. P2Rank (JRE 17-24 + the release zip).         (~300 MB)
9. Optional/deferred: GNINA, Foldseek, ESM-2.    (see §4, §5)
```

Nothing in steps 2–9 should be run until §2 is filled in. **No destructive system
change, driver change or global PATH/registry change is to be made at any
point without explicit permission.**

---

## 4. GPU-capable vs CPU-only components

| Component | Device | Notes |
|---|---|---|
| ESM-2 embeddings (650M) | **GPU preferred**, CPU possible | 650M in fp16 ≈ 1.3 GB weights; fits 8 GB comfortably. CPU inference is workable for single sequences, slow in batch. |
| ESM-2 3B / 15B | **Not viable** on 8 GB | Excluded from the plan unless E5 shows ≥24 GB. |
| ESMFold | **Borderline / likely not viable** on 8 GB | Memory scales with sequence length and is the usual failure point on consumer GPUs. **Plan of record: do not self-host; fetch predicted structures from AlphaFold DB instead, and treat local folding as a deferred, opt-in feature.** |
| GNINA (CNN rescoring) | **GPU required in practice** | Needs CUDA ≥ 12 and `nvcc`; WSL2 only. |
| AutoDock Vina 1.2 | **CPU only** | Scales with cores; parallelise across ligands, not within. |
| P2Rank | **CPU only** (JVM) | Fast; seconds per structure. |
| fpocket | **CPU only** | Very fast. |
| PLIP / ProLIF | **CPU only** | ProLIF over long trajectories is the slow case; parallelise by frame. |
| RDKit, Biopython, MDAnalysis, ProDy, FreeSASA | **CPU only** | — |
| Foldseek | **CPU only** | Memory-hungry on large databases. |
| MD (OpenMM) | **GPU (CUDA)** | Deferred to a later phase; see PROJECT_STATE.md. |
| 3D/2D visualisation | Client GPU via WebGL | Browser-side. |

**Mixed-graphics caveat:** on a laptop with both Intel integrated graphics and
the RTX 4060, CUDA must be confirmed to bind to the NVIDIA device (E10), and the
browser GUI must be confirmed not to fall back to software rendering for WebGL.

---

## 5. Estimated model and data storage

These are planning figures for sizing the disk, not measured downloads.

| Item | Estimated size | Required? |
|---|---|---|
| Conda env, core scientific stack | 3–5 GB | Yes |
| PyTorch + CUDA runtime libs | 3–4 GB | Yes (if GPU used) |
| WSL2 Ubuntu + CUDA toolkit in WSL | 8–12 GB | Yes, under Strategy A |
| ESM-2 650M weights | ~2.5 GB | Yes (embeddings) |
| ESM-2 3B weights | ~11 GB | No — excluded |
| ESMFold weights | ~5 GB | No — deferred |
| P2Rank + bundled models | ~300 MB | Yes |
| KLIFS local mirror (optional) | 5–20 GB depending on selection | No — remote API first |
| Pfam/InterPro local scan data (if ever local) | 10–50 GB | No — remote API first |
| Foldseek PDB/AFDB databases | 10 GB – >1 TB depending on DB | No — deferred |
| Cached structures, docking outputs, run artifacts | grows without bound; needs a quota | Yes, plan for it |

**Working figure: budget ≥ 150 GB free for the GPU-enabled configuration with
remote databases.** Confirm against E4 before step 2 of the install order. If
free space is tight, the first things to drop are Foldseek databases and any
local KLIFS mirror.

---

## 6. Network requirements

The platform is designed around **remote APIs first, local mirrors only where
justified**. These hosts must be reachable, and each one is a runtime dependency
to be health-checked at startup and recorded in provenance:

| Host | Purpose | Failure mode if blocked |
|---|---|---|
| `files.rcsb.org`, `data.rcsb.org`, `search.rcsb.org` | PDB structures and metadata | No PDB-ID input |
| `alphafold.ebi.ac.uk` | AlphaFold DB models | No predicted-structure input |
| `rest.uniprot.org` | Sequences, annotations, kinase family | Degraded classification |
| `www.ebi.ac.uk/interpro` | Domain annotation | No domain layer |
| `klifs.net` / `dev.klifs.net` | Kinase pocket numbering, conformations, ligands | **Kinase-specific modules unavailable** |
| `prosite.expasy.org` | Motif scan | Degraded motif layer |
| `huggingface.co` | ESM-2 weights (one-time) | No embeddings |
| `conda.anaconda.org`, `pypi.org`, `github.com` | Install-time | Cannot install |
| Docker Hub (`registry-1.docker.io`) | Engine images, if Docker route | Fall back to WSL build |

Policy to implement in Phase 1: **every remote call is cached on disk with its
retrieval timestamp and source URL**, and the platform must run in an
offline/cached mode that clearly labels which annotations came from cache and
when. Network failure must never silently degrade a result into an unlabelled
guess.

---

## 7. Risks identified at audit time

| # | Risk | Severity | Mitigation |
|---|---|---|---|
| R1 | VRAM unknown; ESMFold and GNINA plans hinge on it | High | Verify E5 before Phase 1; ESMFold already deferred |
| R2 | Windows/Linux split adds a fragile boundary for every compiled engine | High | Single adapter layer with explicit path translation and version capture; integration tests per engine |
| R3 | GPL-2.0 tools (PLIP, Open Babel, GNINA's GPL side) constrain the licence of the distributed platform | High | Legal/licensing decision required before Phase 1 — see PROJECT_STATE.md Q2; prefer subprocess isolation over linking |
| R4 | Earlier work may exist in the sibling `KinasePocket AI` folder | Medium | Resolve Q1 before writing code |
| R5 | KLIFS is a single point of failure for the kinase-specific value of the platform | Medium | Cache aggressively; design modules to degrade to "insufficient evidence" rather than guess |
| R6 | Remote-API schema drift breaks annotation silently | Medium | Pin API versions, validate responses against schemas, fail loudly |
| R7 | Unbounded disk growth from docking/MD artifacts | Low | Run-artifact store with quotas and retention from the start |

---

## 8. Implementation note (rev 2, 2026-12-03)

The platform itself has since been built and tested (see `PROJECT_STATE.md` §1).
Relevant to this document:

* The dependency stack was verified to install and work together in a Linux
  development container: **numpy 2.5.5, scipy 1.18.1, Biopython 1.88, RDKit
  2026.09.3, FastAPI**, Python 3.13. The Windows-native equivalents are pinned
  in `env/environment.yml`.
* **scipy was added** to the core dependency set: the internal LIGSITE-style
  pocket scan uses `scipy.ndimage.label` for connected-component clustering.
* The engine configuration defaults now encode the Windows/WSL split directly:
  `p2rank` native, `fpocket`/`vina`/`plip`/`dssp` via `wsl` on Windows, `gnina`
  disabled. See `core/config.py` and `kinasepocket.toml.example`.
* **Network access was unavailable during the build**, so the host items in §2
  remain unverified *and* the reference-database clients (§6) have not been
  exercised against live endpoints. Their first live call should be checked.

## 9. What was explicitly *not* done in this session

* No commands were run on the host machine (the §2 table is still unfilled).
* No software was installed, updated or removed.
* No models or databases were downloaded.
* No existing code was modified (there is none in the connected folder).
* No system settings, drivers, PATH or registry entries were touched.
* No repository was created, pushed or published.

---

## 10. Sources consulted

- [P2Rank releases](https://github.com/rdk/p2rank/releases)
- [GNINA repository](https://github.com/gnina/gnina)
- [AutoDock Vina on PyPI](https://pypi.org/project/vina/)
- [Meeko](https://github.com/forlilab/Meeko)
- [PLIP on PyPI](https://pypi.org/project/plip/)
- [ProLIF on PyPI](https://pypi.org/project/prolif/)
- [RDKit releases](https://github.com/rdkit/rdkit/releases)
- [Biopython download page](https://biopython.org/wiki/Download.html)
- [MDAnalysis 2.11.0 release note](https://www.mdanalysis.org/2026/10/21/release-2.11.0/)
- [Foldseek releases](https://github.com/steineggerlab/foldseek/releases)
- [OpenCADD KLIFS module](https://opencadd.readthedocs.io/en/latest/databases_klifs.html)
- [ESMFold NIM documentation](https://docs.nvidia.com/ai-enterprise/nim-biology/latest/esmfold.html)
