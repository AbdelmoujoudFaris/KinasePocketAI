# LinkedIn post — draft copy

Attach `KinasePocketAI_JAK3_demonstration.mp4` — the **music cut**, with no
speech. Subtitles are burned into the picture, which matters because LinkedIn
autoplays video **muted**: the film is built to be read, and the music only
rewards anyone who turns the sound on.

Before posting, make sure you hold the rights to the music track.

Upload the **full-quality master**, not the preview copy: LinkedIn accepts up
to 5 GB and 10 minutes, so 85 MiB at 1080p is comfortably within limits and
re-compressing a preview would only cost quality.

---

## Option A — the technical post (recommended)

> **I built a kinase analysis platform that refuses to tell you things it hasn't measured.**
>
> Most structural tools hand you a number. Few tell you whether that number is an
> observation, a database annotation, or a guess. In drug discovery that distinction
> is the whole ballgame — a docking score is not a binding affinity, and the
> top-ranked pocket is not automatically the biological one.
>
> So I wrote KinasePocket AI around a single rule: every value carries its provenance,
> and the provenance can only degrade. Code that tries to upgrade a prediction into an
> observation raises an error.
>
> This 5-minute demo runs the full pipeline on human JAK3 (UniProt P52333) — all four
> domains, FERM through the JH1 kinase domain — using real experimental structures.
>
> What it finds:
>
> → JH1 carries all five catalytic motifs in canonical order. JH2 has HRD→HKN and
> DFG→DLN — the substitutions that make it a pseudokinase.
>
> → On PDB 3LXK, three independent pocket detectors converge on the same site, and the
> deposited tofacitinib occupies it with 96% of its heavy atoms in contact. The
> confidence signal is the agreement between methods, not the rank.
>
> → PLIP measures the hinge hydrogen bond to Leu905 at 2.20 Å and 173° — near-ideal
> geometry, and exactly the contact ATP-competitive inhibitors are engineered to make.
>
> → On 5TOZ it measures the covalent bond from PF-06651600 to Cys909 at 1.81 Å — the
> cysteine JAK1, JAK2 and TYK2 don't have, and the structural basis of that compound's
> selectivity.
>
> And one result that is just as important: **the JAK3 pseudokinase domain has never
> been crystallised.** I enumerated all 43 PDB entries for this protein; the lowest
> residue in any of them is 806, already inside JH1. So the platform says so, and
> labels everything about JH2 as predicted. It doesn't quietly substitute a model and
> hope nobody checks.
>
> Everything on screen is real: live engine output, actual deposited coordinates, and
> an unedited screen recording of the application running. Where a tool was missing or
> a method couldn't answer, that's documented rather than filled in.
>
> Built on P2Rank, fpocket, PLIP and AutoDock Vina, with structures and annotation from
> the RCSB PDB, UniProt, AlphaFold DB and KLIFS.
>
> Happy to talk to anyone working on kinase selectivity or on making computational
> results auditable.
>
> #DrugDiscovery #Cheminformatics #StructuralBiology #Kinase #JAK3
> #ComputationalChemistry #Bioinformatics #OpenScience

---

## Option B — the shorter, wider-audience post

> **A docking score is not a binding affinity. I got tired of software that blurs that line.**
>
> KinasePocket AI attaches provenance to every single value it reports — experimental,
> database-annotated, predicted, structurally inferred, or insufficient evidence — and
> the label can only ever degrade, never be upgraded.
>
> Here it is running end to end on human JAK3, across all four domains.
>
> It measures the hinge hydrogen bond that tofacitinib makes to Leu905: 2.20 Å at 173°.
> It measures the covalent bond PF-06651600 forms with Cys909: 1.81 Å.
>
> And when I asked it about the JAK3 pseudokinase domain, it told me no experimental
> structure exists — all 43 PDB entries for this protein stop short of it — instead of
> handing me a model and calling it a structure.
>
> That last part is the feature.
>
> 5 minutes. Everything on screen was computed, not illustrated.
>
> #DrugDiscovery #StructuralBiology #Kinase #Cheminformatics #Bioinformatics

---

## Notes on posting

- **Lead with the video.** Native uploads outrank link posts; don't put a link in
  the first comment-bait style either — just post it.
- **The first two lines are all most people see** before "…see more". Both drafts
  front-load the claim deliberately.
- **Caption the upload** as "KinasePocket AI — JAK3 case study (5 min)". LinkedIn
  shows this under the player.
- **Don't claim the platform is published or peer-reviewed** unless and until it is.
  Everything in the drafts above is a description of what the software does, which the
  video itself substantiates.
- If anyone asks for the limitations, point them at `LIMITATIONS.md` — being
  forthcoming about what the tool *cannot* do is the most credible thing in the package.
