# KinasePocket AI — JAK3 case study and demonstration

A complete, reproducible analysis of human **Janus kinase 3** (UniProt
**P52333**) run through KinasePocket AI, together with the figures and the
demonstration video built from those runs.

Produced on 2026-12-03 on Windows 11 + WSL2 (Ubuntu 26.04).

> **Nothing in this directory is illustrative.** Every structure is a real
> deposited or predicted model, every interaction was measured by a named tool
> from real coordinates, every screenshot is of the running application, and
> every engine version was read from the engine itself. Where something could
> not be computed, it is recorded in [LIMITATIONS.md](LIMITATIONS.md) instead
> of being filled in.

---

## Start here

> **A note on paths in this directory.** The run transcripts below record the
> absolute paths each analysis wrote to on the machine that produced them. The
> account name in those paths has been replaced with `<user>`; nothing else in
> the transcripts was altered.

| | |
|---|---|
| **The film** | **5:11**, 1920x1080 at 30 fps, 18 scenes, including a tour of all four domains. No speech: a music bed under the picture, with the commentary carried by burned-in English subtitles. The `.mp4` is a build product of several hundred megabytes and is **not in this repository** - rebuild it with `tools/render/build_video.py`, or ask for a copy. The subtitle track is here as `.srt`, and the full script is in [NARRATION_SCRIPT.md](NARRATION_SCRIPT.md). |
| **Read what it claims** | [NARRATION_SCRIPT.md](NARRATION_SCRIPT.md) |
| **Post it** | [LINKEDIN_POST.md](LINKEDIN_POST.md) — draft copy and upload notes |
| **Read what it cannot claim** | [LIMITATIONS.md](LIMITATIONS.md) |
| **Check the toolchain** | [INSTALLED_TOOLS.md](INSTALLED_TOOLS.md) |

---

## The protein

JAK3 is a 1124-residue non-receptor tyrosine kinase, and the only JAK family
member whose expression is largely restricted to haematopoietic cells — which
is why it is a selectivity target in autoimmune disease. It has four domains,
and the analysis treats each separately.

| Domain | Residues | Function | Mean pLDDT | Source of boundaries |
|---|---|---|---|---|
| FERM | 24–356 | Receptor (γc chain) binding; membrane association | 88.41 | UniProt, ECO:0000255 |
| SH2-like (atypical) | 375–475 | Structural; does not bind phosphotyrosine canonically | 91.55 | UniProt |
| **JH2 pseudokinase** | 521–781 | Autoinhibition of JH1; regulatory | 92.16 | UniProt, ECO:0000255 |
| **JH1 catalytic kinase** | 822–1111 | ATP binding and phosphotransfer — the drug target | 89.84 | UniProt, ECO:0000255 |

Boundaries are **database annotation**, not a prediction made by this
platform. pLDDT is from the AlphaFold model and describes model confidence,
not accuracy.

Per-domain coordinates and analyses are in [`domains/`](domains/).

---

## What was found

### JH2 is a pseudokinase, and the platform can show why

Running the motif scan independently on each kinase fold:

| Motif | JH1 (822–1111) | JH2 (521–781) |
|---|---|---|
| G-loop | `GKGNFG` at 8–13 | not found |
| VAIK | `VAVK` at 31–34, key residue K34 | not found |
| HRD | `HRD` at 126–128, key residue **D128** | **`HKN`** at 42–44 — catalytic aspartate substituted |
| DFG | `DFG` at 146–148, key residue **D146** | **`DLN`** at 256–258 — DFG+2 substituted |
| APE | `APE` at 174–176 | not found |
| Canonical order | **yes, 5/5** | — |

JH1 has all five motifs in canonical order, at 100% pattern confidence. In JH2
the two catalytic motifs are **substituted**, and the platform flags
`catalytic_residue_substituted` for the HRD aspartate.

Two distinctions the platform insists on, and this README keeps:

- A **substitution** (HRD→HKN) is positive evidence of impaired
  phosphotransfer. A motif **not found** is not. The platform states
  `motifs_not_found` explicitly: *"Absence of a motif is evidence about this
  pattern search only; it does not by itself establish that the protein is a
  pseudokinase or catalytically dead."*
- Motif assignment here is **regular-expression pattern matching**, not
  profile alignment (`pattern_based_method`), and the isolated-domain runs
  carry `no_accession`. Confidence on the JH2 scan is reported as 24%, not
  100%. The HRD→HKN substitution in JAK3 JH2 is well established
  independently; what is shown here is this platform detecting it, with its
  own stated confidence.

### No experimental JH2 structure exists

All **43** PDB entries for P52333 were enumerated through the RCSB search API.
The lowest residue number in any of them is **806** — already inside JH1. The
JH2 domain (521–781) has never been crystallised.

The platform reports this as `no_structure_available` and uses the AlphaFold
model, labelled as predicted, rather than substituting something. See
[`04_JH2_no_structure_exists.txt`](04_JH2_no_structure_exists.txt).

### The JH1 ATP pocket, found by three detectors independently

Structure **3LXK** — human JAK3 kinase domain, 2.0 Å, with tofacitinib
(ligand **MI1**, CP-690550) bound.

- **pocket_1** is detected by all three detectors (P2Rank, fpocket, kpai-grid)
  and classified `observed_ligand_site [multi_engine]`.
- **96%** of the deposited ligand's heavy atoms are in contact with it.
- 72 residues line it.

The confidence signal is the agreement between independent methods plus the
deposited ligand's own position — **not** the pocket rank. The platform states
this itself (`ranking_is_not_relevance`).

### Tofacitinib's contacts, measured by PLIP 3.0.1

Six non-covalent interactions, from the prepared 3LXK coordinates:

| Type | Residue | Distance | Angle |
|---|---|---|---|
| Hydrogen bond | **LEU905** | **2.20 Å** | 173.15° |
| Hydrogen bond | VAL836 | 3.12 Å | 121.3° |
| Hydrophobic | VAL836 | 3.93 Å | — |
| Hydrophobic | LEU956 | 3.74 Å | — |
| Hydrophobic | ALA966 | 3.99 Å | — |
| Hydrophobic | ASP967 (DFG) | 3.85 Å | — |

**LEU905 is the JAK3 hinge residue.** A 2.20 Å donor–acceptor distance at
173° is close to ideal linear geometry — this is the canonical hinge hydrogen
bond that ATP-competitive kinase inhibitors are designed to form, and here it
is measured rather than asserted.

Note the two distinct classes on screen: the heavy-atom positions are
**experimental**; the hydrogen positions PLIP used are **inferred**, because
X-ray models at this resolution do not contain them. The platform raises
`hydrogens_not_experimental` for exactly this reason.

### A covalent bond, measured

Structure **5TOZ** — JAK3 with the covalent inhibitor PF-06651600, which
targets **Cys909**, a cysteine that JAK1, JAK2 and TYK2 do not have, and the
structural basis of that compound's JAK3 selectivity.

The platform measures the ligand C9 → **CYS909:SG** distance at **1.81 Å** and
reports `covalent_bond_observed_in_model`. A C–S single bond is ~1.8 Å, so the
bond is present in the deposited coordinates.

It does **not** claim to have predicted the bond: no covalent docking was
performed, and no warhead reactivity was estimated.
See [`06_5TOZ_covalent_measured.txt`](06_5TOZ_covalent_measured.txt).

---

## Figures

Rendered with 3Dmol.js from the coordinates in the run records; the numbers on
them come from the runs, not from literature.

| | |
|---|---|
| [`fig1_full_length_domains.png`](figures/fig1_full_length_domains.png) | Full-length JAK3 (AlphaFold P52333), four domains colour-coded |
| [`fig2_JH2_vs_JH1.png`](figures/fig2_JH2_vs_JH1.png) | The two kinase folds side by side, with the motif result |
| [`fig3_JH1_ATP_pocket.png`](figures/fig3_JH1_ATP_pocket.png) | The consensus ATP pocket of 3LXK with tofacitinib and the pocket surface |
| [`fig4_interactions_3d.png`](figures/fig4_interactions_3d.png) | The six PLIP contacts in 3D, each labelled with its residue and distance |
| [`fig5_MI1_2D_interaction_map.png`](figures/fig5_MI1_2D_interaction_map.png) | The same six contacts as a 2D map; ligand drawn by RDKit from its RCSB SMILES |
| [`fig6_1_FERM_domain.png`](figures/fig6_1_FERM_domain.png) | FERM domain lit within the full-length chain, the rest dimmed |
| [`fig6_2_SH2_domain.png`](figures/fig6_2_SH2_domain.png) | SH2 domain lit within the full-length chain, the rest dimmed |
| [`fig6_3_JH2_domain.png`](figures/fig6_3_JH2_domain.png) | JH2 domain lit within the full-length chain, the rest dimmed |
| [`fig6_4_JH1_domain.png`](figures/fig6_4_JH1_domain.png) | JH1 domain lit within the full-length chain, the rest dimmed |

---

## Application screenshots

[`shots/`](shots/) — 25 screenshots of the running application.
`01`–`13` are the CLI/API and earlier GUI states, including
`02_gui_analyse_fails_422.jpg`, kept deliberately as the record of a defect
that was then fixed. `20`–`31` are the live GUI session that the video uses:
landing page, filled request, pipeline stages, classification, kinase
annotation, binding pockets, 3D viewer, ligand interactions, covalent
analysis, the viewer rotated by hand, and a stored run read back from disk.

---

## Raw run output

Plain-text transcripts of the actual commands, kept verbatim:

| File | What it is |
|---|---|
| `00_tests.txt` | The full test suite, passing |
| `01_engines.txt` | Engine availability and the P2Rank install record |
| `02_P52333_alphafold.txt` | Full-length AlphaFold analysis |
| `03_3LXK_tofacitinib.txt` | The 3LXK run — pockets, interactions |
| `04_JH2_no_structure_exists.txt` | The PDB enumeration proving no JH2 structure |
| `05_5TOZ_covalent_PF06651600.txt` | The 5TOZ run |
| `06_5TOZ_covalent_measured.txt` | The covalent bond measurement after the fix |
| `07_gui_api_bug.txt` | The 422 defect, as found |
| `08_api_health.json` | API health and engine report |

Complete machine-readable run records — inputs, engine versions, every
caveat — are in `runs/` at the project root. The run used for the interaction
figures and the video is `20261203T210442249654-2708b339`.

---

## Reproducing this

```powershell
# engines, as the platform sees them
python -m kinasepocket.cli engines

# the 3LXK analysis behind most of this directory
python -m kinasepocket.cli analyse 3LXK --ligand MI1 --mode protein_with_selected_ligands

# the figures
python tools/render/render_figures.py
python tools/render/interaction_diagram.py

# the video (needs ffmpeg and the GUI recording)
python tools/render/build_video.py
```

Engine paths are pinned in `kinasepocket.toml` at the project root.

---

## How to read the provenance labels

Every value the platform reports carries one of five classes, and the class
can only degrade — code that tries to upgrade it raises an error.

| Class | Meaning | Example here |
|---|---|---|
| **Experimental** | Observed in a deposited structure | the 1.81 Å Cys909 bond in 5TOZ |
| **Database annotated** | Curated by UniProt, InterPro or KLIFS | the four domain boundaries |
| **Computationally predicted** | Produced by an engine or model | P2Rank pocket ranks; AlphaFold coordinates |
| **Structurally inferred** | Geometry read off coordinates | the six PLIP interactions |
| **Insufficient evidence** | Always a reachable answer | KLIFS subregion for every pocket here |

When reading any figure or video frame, the badge is the point. A prediction
and a measurement are never presented as the same kind of claim.
