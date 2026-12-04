# Unavailable features and limitations

Written against what was actually observed on this machine on 2026-12-03.
Where something could not be done, the reason is given rather than a
substitute result.

---

## 1. Engines installed but not wired into any analysis

### AutoDock Vina 1.2.7 — installed, version-probed, never invoked

Vina is installed, the platform's registry probes it, and it reports
`available: yes`. But **no pipeline stage calls it**: there is no docking
stage in `src/kinasepocket/analysis/`. The only mention of docking in the
analysis code is `covalent.py`, which states that the platform does *not*
perform covalent docking.

So the engine table in the demonstration honestly reports Vina as installed —
that is what was measured — but no number anywhere in this case study came
from Vina. **Nothing in the JAK3 results is a docking score.**

### DSSP 4.4.11 and Open Babel 3.2.1 — installed, no adapter exists

Both are present in the WSL environment. Neither has an engine adapter in
`src/kinasepocket/engines/` (the package contains only `p2rank.py`,
`fpocket.py`, `vina.py` and `plip.py`), so the platform cannot call them at
all. Secondary-structure assignment is therefore not part of any result here.

### GNINA — not installed

GNINA was configured with `runner = "disabled"`. It is distributed as a
container image and no Docker daemon is running on this host. It was not
installed and nothing was substituted for it.

---

## 2. Python packages that could not be built

`freesasa` and `prody` do not install on this host: neither publishes a
cp312 wheel for Windows, and building from source needs an MSVC 14+ toolchain
that is not present.

**What is lost: nothing in these results.** Both appear only in
`src/kinasepocket/core/versions.py`, which reports optional package versions.
No code path imports or calls either one. In particular, no solvent-accessible
surface area is computed anywhere in this case study — which is why the
platform reports pocket burial as a *proxy* and says so in its own caveats.

---

## 3. KLIFS pocket numbering returned nothing usable

The KLIFS lookup runs and succeeds as a request, but **0 of 85 KLIFS pocket
positions could be mapped** onto the 3LXK chain. Every detected pocket is
therefore reported with subregion `unassigned`, and the platform emits the
caveat `klifs_pocket_partially_mapped` rather than guessing a subregion.

Consequence for the science: pockets in this study are **not** labelled
front-pocket / back-pocket / allosteric. The ATP-site identification rests on
the deposited ligand's position and the three-engine consensus, not on KLIFS
subregion assignment.

---

## 4. No experimental structure of the JAK3 JH2 pseudokinase domain exists

This is a fact about the PDB, not a failure of the platform, and it is the
single most important limitation of the JH2 part of the case study.

All 43 PDB entries for UniProt P52333 were enumerated through the RCSB search
API. The lowest residue number observed across all of them is **806** — inside
the JH1 kinase domain. The JH2 domain spans residues **521–781**. No entry
covers it.

So every statement about JH2 in this demonstration comes from the **AlphaFold
model** (mean pLDDT 92.16 over the domain) and from **UniProt annotation**,
and is labelled as predicted or database-annotated accordingly. The
HRD→HKN and DFG→DLN substitutions are read from the *sequence*, which is
experimental; their structural consequences as rendered are from the model.

Anything presented as a JH2 crystal structure anywhere would be fabricated.
None is presented here.

---

## 5. Scope limits of what *was* computed

These are properties of the methods, not installation problems. The platform
states each of them in its own output.

| Reported value | What it is not |
|---|---|
| Pocket rank (P2Rank / fpocket) | Not biological relevance. The top-ranked pocket is not necessarily the functional site. |
| Pocket "burial" | A geometric proxy. No SASA was computed (see §2). |
| PLIP interactions | Geometric assignments from distance and angle criteria. **Not binding energies, and not affinity.** |
| Hydrogen-bond geometry | Hydrogen positions in an X-ray model are *inferred*, not observed. PLIP protonates the structure; the heavy-atom positions are experimental, the hydrogens are not. |
| Covalent assessment | Bond-distance measurement plus nucleophile enumeration. The platform does **not** perform covalent docking and does not predict intrinsic warhead reactivity. |
| Conformational labels (DFG-in / αC-in) | Distance thresholds that have not been benchmarked against KLIFS in this installation; the distances themselves are measurements, the labels are provisional. |
| AlphaFold coordinates | A prediction. Not an experimental observation, whatever the pLDDT. |

---

## 6. Structure-quality caveats the platform raised for 3LXK

Reported in the run record, not glossed over:

- 5 residues are absent from the deposited model across 1 chain
  (`missing_residues`). Pocket shape and interaction analysis near a gap may
  be wrong; gaps are reported, never filled in.
- 7 residues have incomplete side chains (`missing_side_chain_atoms`).
- Without a UniProt accession supplied alongside the PDB id, domain annotation
  falls back to motif-pattern matching only (`no_accession`).

---

## 7. Limitations of the demonstration media

- The **2D interaction map** (`figures/fig5`) lays residue nodes on an ellipse
  for legibility. Interaction type, partner residue, distance and angle are
  PLIP output; **the positions of the nodes carry no structural meaning.** The
  figure says so on its face. Real geometry is in the 3D figure.
- The **four domain scenes** each caption a domain with one line of biological
  function (what FERM binds, what JH2 regulates, and so on). **That sentence is
  established JAK biology taken from the literature — it is not output of this
  platform**, and each figure says so in its credit line. Everything else on
  those frames is retrieved or computed: the boundaries are UniProt
  annotation, the pLDDT and residue counts come from the AlphaFold model, and
  the coordinates are the model's own.
- Two GUI segments in the video are played back slightly slower than real time
  (≈1.3× and ≈1.7×) so they fit their narration. The footage is unedited
  otherwise: no frame was staged, re-shot or composited.
- **Two cuts exist.** The one to share has **no speech**: a supplied music
  track loops under the picture (each repeat crossfaded so the loop is not
  audible) and the commentary is carried entirely by the burned-in subtitles.
  The narrated cut (`..._narrated.mp4`) uses synthetic speech (edge-tts,
  `en-GB-RyanNeural`), not a recorded human voice.
- The **music is supplied material**, not something produced here. Check you
  hold the right to use it before posting the film publicly.
- The two cuts use **different subtitle text**. The narrated cut's subtitles
  follow the spoken words, which are spelled for the synthesiser ("P.D.B.
  three L X K"). The music cut's subtitles use the written form ("PDB 3LXK",
  "Leu905", "2.20 Å") because with no voice they are the only narration. The
  claims are identical; only the spelling differs.
- The run directory and cache were moved into the project
  (`runs_dir`/`cache_dir` in `kinasepocket.toml`) because this session drove
  the platform from inside an MSIX/AppContainer sandbox, where writes to
  `%LOCALAPPDATA%` are silently redirected to a package-private path that WSL
  cannot see. On an ordinary install the defaults work and this override is
  unnecessary.

---

## 8. What was fixed rather than worked around

Five real defects were found by running the application and were repaired, not
hidden. They are listed here so the demonstration is not mistaken for a tour
of software that was already working.

1. **Engine availability false positive** — `Engine.version()` accepted any
   non-empty output as a version, so `fpocket: command not found` registered
   as an installed engine. Now exit codes 126/127/9009 and
   command-not-found text are detected.
2. **`POST /api/analyse` always returned 422** and `app.openapi()` raised —
   the request model was a function-local class under
   `from __future__ import annotations`, so its forward references could not
   resolve. Moved to `api/models.py` at module scope.
3. **The GUI displayed `Analysis failed / [object Object]`** — FastAPI returns
   validation `detail` as an array. Added `describeError()`.
4. **Covalent analysis missed a real bond** — the pipeline never passed
   `ligand_label` into the preparation request, so the covalent ligand was
   stripped before the covalent stage ran. On 5TOZ it now measures the
   C9↔CYS909:SG bond at **1.81 Å**.
5. **Windows temp-directory locks** (WinError 32/5) broke 7 tests when WSL
   wrote into a Windows scratch tree. Added `remove_scratch_tree()` with
   retries.

The full test suite passes after these changes (`demo/jak3/00_tests.txt`).
