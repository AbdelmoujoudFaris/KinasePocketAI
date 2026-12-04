# Installation

Two environments, because most of the field's engines have no native Windows
build: a Windows-native Python environment for the platform, and WSL2 for the
compiled engines. See `PROJECT_ENVIRONMENT_AUDIT.md` §3 for why.

**Verify the host first.** `PROJECT_ENVIRONMENT_AUDIT.md` §2 lists the exact
read-only commands for GPU, CUDA, RAM, disk, Python, Docker and WSL2. Nothing
below should be installed before that table is filled in — the GPU-dependent
choices hinge on it.

---

## 1. The platform (Windows-native)

```powershell
# Miniforge gives you mamba; conda works too, just slower.
mamba env create -f env\environment.yml
conda activate kinasepocket
pip install -e .
pytest                      # 110 tests, no network, no engines needed
kinasepocket-serve          # http://127.0.0.1:8010
```

This gives you: input handling, structure parsing and preparation, motifs,
classification, kinase annotation, the `kpai-grid` triage pocket scan, covalent
analysis, mutation analysis, selectivity comparison, the API and the GUI.

The environment includes **OpenJDK 21**, which P2Rank needs.

---

## 2. P2Rank (native Windows — no WSL2 required)

P2Rank runs on the JVM, so it is the one pocket engine that works natively.
Version 2.5.1 supports Java 17–24; the alpha 2.6 release is not recommended.

1. Download the 2.5.1 release from the P2Rank GitHub releases page and unzip it,
   e.g. to `C:\tools\p2rank-2.5.1`.
2. Either add that folder to `PATH`, or point the platform at it:

```toml
# kinasepocket.toml
[engines.p2rank]
runner = "native"
executable = "C:/tools/p2rank-2.5.1/prank.bat"
```

3. Check it: `kinasepocket engines` should show `p2rank  native  yes`.

**Check the licence** in the release before redistributing anything built on it.

---

## 3. WSL2 and the Linux-only engines

```powershell
wsl --install -d Ubuntu     # if WSL2 is not already present
wsl --status                # confirm WSL2, note the distro name
```

Inside the distro:

```bash
# Miniforge inside WSL
curl -L -O https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh

# The engine environment
mamba env create -f /mnt/c/Users/<you>/Desktop/KinasePocketAI/env/environment.wsl.yml
conda activate kinasepocket-wsl

# AutoDock Vina 1.2 (Linux wheels only) and its preparation tools
pip install vina meeko

# fpocket (MIT) and DSSP
mamba install -c conda-forge fpocket dssp

# PLIP (GPL-2.0-only) - needs Open Babel with Python bindings
mamba install -c conda-forge openbabel
pip install plip

# Verify each one reports a version
prank 2>/dev/null | head -1 ; fpocket --version ; vina --version ; plip --version
```

Then tell the platform which distro to use:

```toml
# kinasepocket.toml
wsl_distro = "Ubuntu"

[engines.fpocket]
runner = "wsl"
executable = "fpocket"

[engines.vina]
runner = "wsl"
executable = "vina"

[engines.plip]
runner = "wsl"
executable = "plip"
```

Path translation (`C:\…` → `/mnt/c/…`) is automatic for every path the adapters
pass to a WSL engine.

**Worth testing early:** whether Vina's source distribution builds natively on
Windows. If it does, the WSL dependency shrinks to fpocket and DSSP and the
whole setup simplifies. This is the highest-leverage open question in the stack.

---

## 4. GNINA (optional, GPU)

Disabled by default: it needs CUDA ≥ 12 with `nvcc` on `PATH` and has no native
Windows build. The official Docker images are easier than building.

```bash
nvidia-smi                  # confirm the GPU and driver first
docker pull gnina/gnina:latest
```

```toml
[engines.gnina]
runner = "docker"
image = "gnina/gnina:latest"
```

GNINA is dual Apache-2.0 / GPL-2.0, and GPL applies in practice because of Open
Babel.

---

## 5. Optional Python extras

```bash
pip install -e ".[surface]"        # FreeSASA, ProDy
pip install -e ".[ml]"             # PyTorch, transformers (for ESM-2, later)
pip install -e ".[interactions]"   # ProLIF + MDAnalysis - see the GPL note below
pip install -e ".[dev]"            # pytest, ruff, mypy
```

> **Licence warning.** MDAnalysis is GPL-2.0-or-later and ProLIF imports it
> in-process. Installing `interactions` makes the realistic licence of a
> distributed build GPL. See `SCIENTIFIC_TOOLS_AUDIT.md` §8 and decide the
> project licence first.

---

## 6. Configuration

Copy `kinasepocket.toml.example` to `kinasepocket.toml` and edit. Environment
variables override the file:

| Variable | Effect |
|---|---|
| `KPAI_HOME` | base directory for cache and runs |
| `KPAI_CACHE_DIR`, `KPAI_RUNS_DIR` | override individually |
| `KPAI_OFFLINE=1` | never touch the network; use cache only |
| `KPAI_WSL_DISTRO` | which WSL distribution hosts the engines |
| `KPAI_ENGINE_<NAME>_RUNNER` | `native`, `wsl`, `docker` or `disabled` |
| `KPAI_ENGINE_<NAME>_EXE` | path to a specific executable |

---

## 7. Verifying the installation

```bash
pytest                                   # must be green before anything else
kinasepocket engines                     # which engines are live, with versions
kinasepocket --offline analyse <file.pdb> --file   # offline end-to-end
kinasepocket analyse 3POZ                # first live network call
```

The last command is the first real test of the RCSB, UniProt, InterPro and KLIFS
clients, which were built without network access available — check its output
carefully, especially the `sources` list and the `klifs` stage.
