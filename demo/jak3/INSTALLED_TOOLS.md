# Installed tools and versions

Every version below was read from the tool itself on the machine that produced
this demonstration, on 2026-12-03. Nothing is quoted from documentation.

Host: Windows 11 Enterprise LTSC 2024 (10.0.26100), WSL2 running Ubuntu 26.04 LTS.

## Constraint this installation was done under

> Keep everything project-local whenever possible. Do not modify global system
> settings.

No system-wide installation was performed and no global setting was changed:

- No `PATH`, `JAVA_HOME` or other environment variable was modified.
- No Windows service, driver or registry key was touched.
- No `sudo`/administrator installation was run on Windows.
- P2Rank lives in `tools/` inside the project.
- The Linux-side engines live in a **per-user** conda environment inside the
  WSL user's home directory (`~/miniforge3/envs/kpai-wsl`), not in `/usr`.
  Miniforge itself was installed into that home directory, also without `sudo`.
- All engine paths are pinned in `kinasepocket.toml` at the project root, so
  the platform resolves them explicitly rather than by searching `PATH`.

## Analysis engines the platform drives

Read back with `python -m kinasepocket.cli engines`:

| Engine  | Version | Runner | Where it lives | Licence |
|---------|---------|--------|----------------|---------|
| P2Rank  | 2.5.1   | native (Windows + JVM) | `tools/p2rank_2.5.1/` | MIT |
| fpocket | 4.0     | wsl    | `~/miniforge3/envs/kpai-wsl/bin/fpocket` | MIT |
| AutoDock Vina | 1.2.7 | wsl | `~/miniforge3/envs/kpai-wsl/bin/vina` | Apache-2.0 |
| PLIP    | 3.0.1   | wsl    | `~/miniforge3/envs/kpai-wsl/bin/plip` | GPL-2.0-only (invoked as a subprocess; not linked) |

### P2Rank install record

- Source: `https://github.com/rdk/p2rank/releases/download/2.5.1/p2rank_2.5.1.tar.gz`
  (official GitHub release, 2.5.1, not a prerelease)
- Size: 275,625,956 bytes
- sha256: `d243f2d9036ac053fefb9407b5fe1c85f4fe077c519fd975ac585e995feab274`
- Unpacked to `tools/p2rank_2.5.1/` (project-local)
- JVM: the JDK already present on this host and already pointed at by
  `JAVA_HOME` — Eclipse Adoptium `jdk-21.0.12.101-hotspot`, reporting
  `openjdk version "21.0.12.1" 2026-08-18 LTS`. No Java was installed and no
  Java-related setting was changed.
- Version as self-reported through the platform's adapter: `2.5.1`

### AutoDock Vina note

conda-forge has no `autodock-vina` package. Vina 1.1.2 was first installed from
bioconda, then replaced with the official static release binary
`vina_1.2.7_linux_x86_64` from the AutoDock Vina GitHub releases, so the
version on disk is the current upstream one rather than the older packaged
build.

## Supporting tools present in the same WSL environment

Installed alongside the engines; see LIMITATIONS.md for which of these the
platform actually calls.

| Tool | Version |
|------|---------|
| DSSP (`mkdssp`) | 4.4.11 |
| Open Babel | 3.2.1 |

## Python environment

Project virtual environment at `.venv/`, Python **3.12.7**.

| Package | Version | Used for |
|---------|---------|----------|
| pydantic | 2.14.4 | request/response models |
| fastapi | 0.165.1 | HTTP API |
| uvicorn | 0.55.0 | API server |
| httpx | 0.29.0 | RCSB / UniProt / KLIFS / AlphaFold clients |
| biopython | 1.88 | structure parsing |
| numpy | 2.5.5 | geometry |
| scipy | 1.18.1 | geometry |
| rdkit | 2026.9.3 | 2D ligand depiction in the interaction map |
| pytest | 9.2.0 | test suite |

## Tools used to produce the demonstration itself (not part of the platform)

These rendered the figures and the video. They are listed for completeness so
that nothing on screen is unaccounted for.

| Tool | Version | Used for |
|------|---------|----------|
| Playwright | 1.65.3 (Chromium) | rendering 3Dmol.js scenes and recording the live GUI session |
| 3Dmol.js | loaded from `tools/render/scene.html` | all 3D molecular rendering |
| ffmpeg / ffprobe | 9.0.2 | video assembly, subtitle burn-in |
| edge-tts | 7.4.2 | narration audio (voice `en-GB-RyanNeural`) |

## External data sources queried live

| Source | Used for |
|--------|----------|
| RCSB PDB (Search + Data GraphQL APIs) | experimental structures 3LXK, 5TOZ; the 43-entry P52333 entry list; ligand SMILES |
| UniProt | P52333 sequence and curated domain boundaries |
| InterPro | domain cross-annotation |
| AlphaFold DB | the predicted full-length P52333 model and its per-residue pLDDT |
| KLIFS | kinase pocket numbering (see LIMITATIONS.md — it returned no usable mapping for these chains) |
