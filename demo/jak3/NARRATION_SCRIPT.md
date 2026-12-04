# Video script

18 scenes, 5 min 11 s, 1920x1080 at 30 fps.

**Two cuts share this script and this timeline.**

- The cut to share has **no speech**. A supplied music track runs under the
  picture and the *on screen* text below is the whole commentary.
- The narrated cut (`..._narrated.mp4`) speaks the *spoken* text instead.

The two say the same things. They differ only in spelling: the spoken form is
written for the synthesiser ("P.D.B. three L X K", "nine zero five"), the
on-screen form is written to be read ("PDB 3LXK", "Leu905").

Narration voice: edge-tts `en-GB-RyanNeural` at rate `+6%`.
Both are generated from `video/narration.json` by `tools/render/build_video.py`,
so this file cannot drift from what the film actually shows.

Scene lengths are the real durations of the rendered audio, which set the
timeline for both cuts.

---

## Scene 1 — `s01_title`

**0:00** · 17.0 s · Title/section card `video/cards/c1_title.png`

**On screen (music cut):**

> KinasePocket AI — a reproducible platform for protein structural intelligence and kinase drug discovery. One rule: every value carries its provenance.

**Spoken (narrated cut):**

> KinasePocket AI is a reproducible research platform for protein structural intelligence and kinase drug discovery. Structural bioinformatics, cheminformatics and molecular modelling behind one interface, built on a single rule: every number carries its provenance.

## Scene 2 — `s02_problem`

**0:17** · 14.2 s · Title/section card `video/cards/c2_problem.png`

**On screen (music cut):**

> Which pocket matters, and how much of the answer is measured rather than predicted? Most tools blur that line. This one keeps it.

**Spoken (narrated cut):**

> Kinase drug discovery depends on knowing which pocket matters, which residues a ligand actually touches, and how much of that is measurement rather than prediction. Most tools blur that line. This platform keeps it.

## Scene 3 — `s03_engines`

**0:31** · 19.9 s · Title/section card `video/cards/c3_engines.png`

**On screen (music cut):**

> Five external engines, verified at run time: P2Rank, fpocket, PLIP, AutoDock Vina and DSSP. This is the live engine check on the machine that produced this film.

**Spoken (narrated cut):**

> Five external engines run alongside the platform's own analysis: P2Rank for machine-learning pocket prediction, fpocket for independent geometric detection, P.L.I.P. for interaction profiling, AutoDock Vina, and D.S.S.P. This table is the live engine check on the machine that produced this demonstration.

## Scene 4 — `s04_architecture`

**0:51** · 21.6 s · Rendered 3D rotation (one full revolution, looped), `video/frames/s1_full_*.png`

**On screen (music cut):**

> Human Janus kinase 3 — UniProt P52333, 1124 residues, four domains. The platform retrieves the AlphaFold model and the UniProt-curated boundaries, then analyses each domain separately.

**Spoken (narrated cut):**

> The case study is human Janus kinase three, UniProt P fifty-two three three three: a eleven hundred and twenty-four residue protein with four domains. The platform retrieves the AlphaFold model and the curated domain boundaries, then analyses each domain separately. These boundaries are database annotation, not a prediction made here.

## Scene 5 — `s04a_ferm`

**1:12** · 17.2 s · Rendered 3D rotation (one full revolution, looped), `video/frames/s_dom1_FERM_*.png`

**On screen (music cut):**

> FERM — residues 24–356. Binds the cytokine receptor's common γ chain and anchors JAK3 to it; the kinase is not active without it. Mean pLDDT 88.4.

**Spoken (narrated cut):**

> The FERM domain, residues twenty-four to three hundred and fifty-six. It binds the cytokine receptor's common gamma chain and anchors JAK3 to it, and the kinase is not active without it. Mean pLDDT across the domain is eighty-eight point four.

## Scene 6 — `s04b_sh2`

**1:29** · 21.1 s · Rendered 3D rotation (one full revolution, looped), `video/frames/s_dom2_SH2_*.png`

**On screen (music cut):**

> SH2-like (atypical) — residues 375–475. The SH2 fold, but it does not read phosphotyrosine canonically. With FERM it forms the receptor-binding module. pLDDT 91.6.

**Spoken (narrated cut):**

> Next, an atypical S.H.2-like domain, three seventy-five to four seventy-five. It has the S.H.2 fold but does not read phosphotyrosine in the canonical way; together with FERM it forms the receptor-binding module. pLDDT ninety-one point six, the most confident region of the model.

## Scene 7 — `s04c_jh2`

**1:51** · 19.0 s · Rendered 3D rotation (one full revolution, looped), `video/frames/s_dom3_JH2_*.png`

**On screen (music cut):**

> JH2 pseudokinase — residues 521–781. The kinase fold without the catalytic machinery. Its job is to hold the catalytic domain in check. pLDDT 92.2.

**Spoken (narrated cut):**

> Then J.H.2, the pseudokinase domain, five twenty-one to seven eighty-one. It has the kinase fold but not the catalytic machinery, and its job is to hold the catalytic domain in check. This is also the domain the platform cannot show you experimentally — more on that shortly.

## Scene 8 — `s04d_jh1`

**2:10** · 17.5 s · Rendered 3D rotation (one full revolution, looped), `video/frames/s_dom4_JH1_*.png`

**On screen (music cut):**

> JH1 catalytic kinase — residues 822–1111. Where ATP binds, where phosphate is transferred, and where every JAK3 inhibitor acts.

**Spoken (narrated cut):**

> And J.H.1, eight twenty-two to eleven eleven: the catalytic tyrosine kinase domain. This is where ATP binds, where phosphate is transferred, and where every JAK3 inhibitor acts. The rest of this analysis concentrates here.

## Scene 9 — `s05_jh2_vs_jh1`

**2:27** · 24.5 s · Figure `figures/fig2_JH2_vs_JH1.png`

**On screen (music cut):**

> Two kinase folds in one protein. JH1: all five catalytic motifs, in canonical order. JH2: HRD → HKN and DFG → DLN. Those substitutions are what make it a pseudokinase.

**Spoken (narrated cut):**

> JAK3 carries two kinase folds, and analysing each separately shows why that matters. In J.H.1 all five catalytic motifs are present and canonical. In J.H.2 the catalytic aspartate is substituted, so H.R.D. reads H.K.N., and D.F.G. reads D.L.N. That is what makes J.H.2 a pseudokinase.

## Scene 10 — `s06_pockets`

**2:51** · 23.2 s · Live GUI recording, 24–37 s of `video/gui/gui_session.webm`

**On screen (music cut):**

> PDB 3LXK — the JAK3 kinase domain at 2.0 Å with tofacitinib bound. Three independent detectors run over the same coordinates. Pocket 1 is found by all three, and the deposited ligand occupies it. The agreement, not the rank, is the confidence signal.

**Spoken (narrated cut):**

> For the catalytic domain we use a real crystal structure: P.D.B. three L X K, the JAK3 kinase domain at two angstroms with tofacitinib bound. Three independent detectors run over the same coordinates. Pocket one is found by all three, and the deposited ligand occupies it. That agreement, not the rank, is the confidence signal.

## Scene 11 — `s07_atp_pocket`

**3:15** · 10.0 s · Rendered 3D rotation (one full revolution, looped), `video/frames/s3_pocket_*.png`

**On screen (music cut):**

> The ATP site of the catalytic domain, with tofacitinib buried in the cleft between the N and C lobes.

**Spoken (narrated cut):**

> This is that pocket in three dimensions: the ATP site of the catalytic domain, with tofacitinib buried in the cleft between the N and C lobes.

## Scene 12 — `s08_interactions`

**3:25** · 26.3 s · Rendered 3D rotation (one full revolution, looped), `video/frames/s4_inter_*.png`

**On screen (music cut):**

> PLIP finds six contacts. Four hydrophobic — Val836, Leu956, Ala966 and the DFG aspartate Asp967. Two hydrogen bonds, the key one to Leu905, the JAK3 hinge, at 2.20 Å and 173°: the canonical hinge bond that ATP-competitive inhibitors are designed to make.

**Spoken (narrated cut):**

> P.L.I.P. then profiles the contacts and finds six. Four are hydrophobic: valine eight thirty-six, leucine nine fifty-six, alanine nine sixty-six, and the D.F.G. aspartate. Two are hydrogen bonds, and the important one reaches leucine nine zero five, the JAK3 hinge, at two point two angstroms. That is the canonical hinge bond kinase inhibitors are designed to make.

## Scene 13 — `s09_2d_map`

**3:51** · 11.8 s · Figure `figures/fig5_MI1_2D_interaction_map.png`

**On screen (music cut):**

> The same result as a 2D map, the ligand drawn from its own chemistry. Type, residue, distance and angle are measured; only the layout is chosen for legibility.

**Spoken (narrated cut):**

> The same result as a two-dimensional map, the ligand drawn from its own chemistry. Type, residue, distance and angle are measured; only the layout is chosen for legibility.

## Scene 14 — `s10_gui`

**4:03** · 12.9 s · Live GUI recording, 3–17 s of `video/gui/gui_session.webm`

**On screen (music cut):**

> All of it runs from the browser. A structure, a ligand, a preparation mode. The pipeline executes live, and every stage reports what it did — or why it was skipped.

**Spoken (narrated cut):**

> All of this runs from the browser. A structure, a ligand, a preparation mode. The pipeline then executes live, and every stage reports what it did, or why it was skipped.

## Scene 15 — `s10b_viewer`

**4:16** · 11.8 s · Live GUI recording, 44–53 s of `video/gui/gui_session.webm`

**On screen (music cut):**

> The result page carries its own 3D viewer: the prepared structure, the candidate pockets, and the residues lining the top-ranked one — rotated here by hand.

**Spoken (narrated cut):**

> The result page carries its own three-dimensional viewer: the prepared structure, the candidate pockets, and the residues lining the top-ranked one — rotated here by hand, in the browser.

## Scene 16 — `s10c_record`

**4:27** · 12.0 s · Live GUI recording, 52–59 s of `video/gui/gui_session.webm`

**On screen (music cut):**

> Every run is written to disk. Reopening a stored run reads it back from its record rather than recomputing it: same inputs, same engine versions, same caveats.

**Spoken (narrated cut):**

> And every run is written to disk. Reopening a stored run reads it back from its record rather than recomputing it: the same inputs, the same engine versions, the same caveats.

## Scene 17 — `s11_provenance`

**4:39** · 15.8 s · Title/section card `video/cards/c4_provenance.png`

**On screen (music cut):**

> Every panel carries a provenance badge and its caveats. And where the JAK3 pseudokinase domain has never been crystallised — in any of the 43 PDB entries for this protein — the platform says exactly that, instead of substituting a model.

**Spoken (narrated cut):**

> Every panel carries a provenance badge and its caveats. And where JAK3's pseudokinase domain has never been crystallised, in any of the forty-three P.D.B. entries for this protein, the platform says exactly that instead of substituting a model.

## Scene 18 — `s12_close`

**4:55** · 15.3 s · Title/section card `video/cards/c5_close.png`

**On screen (music cut):**

> Five engines. Four JAK3 domains. One crystal structure, one predicted model, and every interaction measured rather than asserted. Any number on screen traces back to the tool that produced it.

**Spoken (narrated cut):**

> Five engines, four JAK3 domains, one crystal structure and one predicted model, with every interaction measured rather than asserted. Any number on screen can be traced back to the tool that produced it. KinasePocket AI.

---

**Total: 5:11**
