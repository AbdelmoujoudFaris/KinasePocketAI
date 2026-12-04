# Scientific methods

Every method the platform uses, with its parameters, its provenance class and
its honest status. Thresholds named here are also recorded in the `Method`
record of every result, so a run is interpretable without this document.

---

## 1. Input resolution

| Input | Source | Provenance of the coordinates |
|---|---|---|
| 4-character PDB ID | `files.rcsb.org` (mmCIF) + `data.rcsb.org` (metadata) | `EXPERIMENTAL` |
| UniProt accession | AlphaFold DB prediction | `DATABASE_ANNOTATED` entry, coordinates explicitly flagged as predicted |
| `AF-<accession>-F1` | AlphaFold DB | as above |
| Sequence or FASTA | — | no coordinates; structural stages skipped with a reason |
| Local `.pdb` / `.cif` | the file | unknown; the platform does not assume experimental |

Detection is conservative: ambiguous input raises `UnsupportedFormatError`.
A bare sequence must be ≥ 20 residues and contain at least one letter absent
from nucleotide alphabets, so DNA is never silently treated as protein. Format
detection reads the content first and uses the filename only as a tiebreak,
because mislabelled files are common.

## 2. Structure parsing and quality assessment

Parser: Biopython (`PDBParser` / `MMCIFParser`). Parser warnings are captured
and surfaced as caveats rather than swallowed.

Captured and preserved:

* author residue numbering **including insertion codes** (`A:GLY100A`);
* alternate locations, resolved by a recorded policy — `highest_occupancy`
  (default) or `first`;
* numbering gaps, i.e. residues absent from the model (reported, never filled);
* residues with missing side-chain atoms, against tabulated heavy-atom counts;
* non-standard and modified residues (`MSE`, `SEP`, `TPO`, `PTR`, …) with their
  original names retained and their parent residue only annotated;
* waters, metals, recognised cofactors and candidate ligands, kept separate;
* disulfide bonds (Cys SG pairs within 2.5 Å);
* per-residue B-factor, interpreted as pLDDT **only** when the input is known to
  be a prediction and the values pass a range check.

Candidate ligands exclude waters, metals, known cofactors, common
crystallisation additives, and anything with fewer than 6 heavy atoms.

Structure-quality caveats from RCSB metadata: resolution > 3.0 Å is a warning
(> 3.5 Å critical), 2.5–3.0 Å informational, R-free > 0.30 a warning.

## 3. Preparation

Six modes. Catalytic metals, recognised cofactors and candidate ligands are
**never removed by default**; water retention is user-controlled.

| Mode | Keeps | Notes |
|---|---|---|
| `original` | everything | unmodified |
| `protein_only` | polymer only | **critical caveat**: removes catalytic metals, invalidating ATP-site and catalytic analysis |
| `protein_with_cofactors` | polymer + metals + cofactors | the default |
| `protein_with_selected_ligands` | polymer + metals + cofactors + named groups | — |
| `docking_receptor` | polymer + metals + cofactors | candidate ligands removed to free the site; flagged as a self-docking control |
| `md_ready` | polymer + metals + cofactors + ligands | no force field, protonation or metal parameters assigned |

Water policies: `remove_all` (default), `keep_all`, `keep_near_site` (within a
cutoff of a named ligand or site — structural waters often mediate real
interactions).

**Protonation is not performed** at this stage and never silently assumed; the
report states `none (not performed at this stage)`.

**Metal coordination** is characterised on the *original* structure, before
anything is removed: metal identity, coordinating residues and atoms, distances
to O/N/S/Se donors within 2.8 Å, coordination number, and a geometry label
derived from the coordination number alone — with `geometry_is_assessed = False`,
because proper assignment needs angle analysis that depends on coordinate
quality.

## 4. Catalytic motifs — `STRUCTURALLY_INFERRED`

Five motifs, searched in canonical N-to-C order, each with a canonical pattern
and ordered degenerate variants:

| Motif | Canonical | Role | Key residue |
|---|---|---|---|
| G-loop | `G.G..G` | wraps the ATP phosphates | — |
| VAIK | `[VIL]A[VIL]K` | β3 lysine positions α/β phosphates | the lysine |
| HRD | `HRD` | catalytic base | the aspartate |
| DFG | `DFG` | binds Mg²⁺; defines DFG-in/out | the aspartate |
| APE | `APE` | end of the activation segment | — |

Variants are matched and **labelled as variants**. Three substitutions are
specifically recognised as catalytically impairing: the β3 lysine, the HRD
aspartate and the DFG aspartate.

Confidence = `0.6 × coverage + 0.4 × canonical_fraction`, halved if the matched
order is non-canonical. It is a **coverage figure**, not a probability of being
a kinase.

Limits: pattern matching, not profile alignment. A domain window is required for
reliability on multi-domain proteins. **A missing match is not a missing
residue.**

## 5. Classification — provenance of the weakest contributing input

Weighted evidence aggregation, every item individually inspectable:

| Evidence | Weight | Provenance |
|---|---|---|
| KLIFS curates the structure as a kinase | 1.00 | `DATABASE_ANNOTATED` |
| UniProt annotates a protein kinase domain | 0.80 (× 0.85 without experimental support) | `DATABASE_ANNOTATED` |
| InterPro kinase-fold signature | 0.70 | `DATABASE_ANNOTATED` |
| ≥ 4 motifs in canonical order | 0.60 | `STRUCTURALLY_INFERRED` |
| 2–3 motifs in canonical order | 0.30 | `STRUCTURALLY_INFERRED` |
| Catalytic-residue substitution | 0.70 (impairment) | `STRUCTURALLY_INFERRED` |

A kinase call requires aggregate support ≥ **1.0**, so **motifs alone are never
sufficient**. Decision order:

1. kinase support ≥ 1.0 **and** against ≥ 0.5 → `ABSTAIN` (contradiction)
2. kinase support < 1.0, against ≥ 0.5 → `NOT_A_KINASE`
3. kinase support < 1.0 → `ABSTAIN`
4. fold established, impairment ≥ 0.7 → `PSEUDOKINASE_LIKELY`
5. fold established, all three catalytic elements matched →
   `KINASE_CATALYTICALLY_COMPETENT`
6. otherwise → `KINASE_CATALYTIC_STATUS_UNKNOWN`

Catalytic status is considered **only after** the fold is established, and
pseudokinase requires positive substitution evidence. Confidence is capped at
0.95.

## 6. Kinase structural annotation — `COMPUTATIONALLY_PREDICTED`

**Measurements** (observations of the coordinates):

* **salt bridge**: β3-Lys NZ to αC-Glu carboxylate (OE1/OE2/OD1);
* **D1**: CA of αC-Glu+4 to the DFG-Phe ring centroid;
* **D2**: β3-Lys CA to the DFG-Phe ring centroid.

The αC glutamate is identified **geometrically** — the acidic residue between
the β3 lysine and the HRD whose carboxylate is closest to the lysine NZ (≤ 15 Å)
— which is more robust across families than a sequence guess.

**Assignments** (threshold predictions, parameters recorded):

| State | Criterion (default) |
|---|---|
| αC-in | salt bridge ≤ 4.0 Å |
| αC-out | salt bridge ≥ 6.0 Å |
| αC-intermediate | between — not forced into a category |
| DFG-in | D1 ≥ 11.0 Å and D2 ≤ 11.0 Å |
| DFG-out | D1 ≤ 11.0 Å and D2 ≥ 14.0 Å |
| DFG-intermediate | neither criterion met |

Method reference: two-distance scheme after Modi & Dunbrack, *PNAS* 2019;
salt-bridge criterion is the long-standing Lys–Glu ion pair.

**Status: the thresholds are provisional** until benchmarked against KLIFS.
KLIFS's own call always wins, and disagreement is a critical caveat.

**KLIFS pocket mapping**: the 85-position alignment is mapped onto author
numbering by locating gap-free segments of the pocket string in the chain
sequence. Runs shorter than 3 residues, and runs of < 5 residues that occur more
than once, are **skipped rather than placed ambiguously**. The gatekeeper
(position 45) and hinge (46–48) are named only when the mapping succeeds.

**Inhibitor-type compatibility** is derived from the measured conformation and
is a statement about the conformation, never a binding prediction.

## 7. Pocket detection and consensus — `COMPUTATIONALLY_PREDICTED`

| Detector | Method class | Status |
|---|---|---|
| P2Rank 2.5.1 | machine learning, trained on ligandable sites | primary; JVM, native on Windows |
| fpocket | geometric, alpha spheres | independent method class; WSL2 on Windows |
| `kpai-grid` | LIGSITE-style PSP scan (Hendlich et al. 1997), implemented here with NumPy | **triage only**, always labelled |

`kpai-grid` parameters: 1.0 Å grid, 1.4 Å probe, PSP count ≥ 5 over 7 scan axes
(3 Cartesian + 4 cubic diagonals), 26-connectivity clustering, ≥ 30 points per
cluster. The grid is coarsened automatically above 12 M points, and the spacing
actually used is recorded.

**Consensus**: pockets from different engines are the same site when their
lining-residue sets overlap by Jaccard ≥ 0.3, matched by **chain and author
number** so engines that omit residue names still merge. Nothing is averaged
away — each engine's own rank, score and residue list is preserved inside the
merged record, and `consensus_level` is `multi_engine`, `single_engine` or
`internal_triage_only`.

**Site assignment**:

* `observed_ligand_site` — a deposited ligand occupies ≥ 50% of the pocket
  (**experimental** evidence that the site binds something);
* `orthosteric_atp_site` — overlaps KLIFS β1/β2/β3/G-loop/hinge/GK/linker/β5;
* `allosteric_candidate` — overlaps αC/DFG/b.l/β4/αE/catalytic loop but not the
  ATP site. **A candidate only**;
* `unassigned` — no mapped subregion overlap.

**Descriptors**: residue and heavy-atom counts, lining extent, mean
Kyte–Doolittle hydropathy, charged/polar/aromatic/glycine fractions, plus each
engine's own descriptors prefixed with its name. **No druggability score is
invented** — PockDrug and DoGSiteScorer were rejected as web-service
dependencies, and their absence is a documented gap rather than a hole filled
with a guess.

## 8. Docking — `COMPUTATIONALLY_PREDICTED`

AutoDock Vina 1.2 via `engines/vina.py`. Box construction: the smallest
axis-aligned box containing the target points plus 5 Å padding. Defaults:
exhaustiveness 8, 9 modes, **seed 42** (fixed so runs are reproducible), Vina
scoring function.

Every pose carries its box, exhaustiveness, seed and scoring function, and
`DockingPose` has **no affinity field** — the serialised form states that the
score is dimensionless and not comparable across receptors.

## 9. Interactions

PLIP 3.0.1 as a subprocess, XML report parsed: hydrophobic contacts, hydrogen
bonds, water bridges, salt bridges, π-stacking, π-cation, halogen bonds and
metal complexes, with distances, angles and donor/acceptor roles. Geometric
criteria are PLIP's own thresholds, and they are recorded.

ProLIF is adopted for fingerprints and trajectory occupancy in a later phase —
note that it imports MDAnalysis in-process, which is the GPL question in
`SCIENTIFIC_TOOLS_AUDIT.md` §8.

## 10. Covalent analysis — site and warhead only

**20 warhead classes** by RDKit SMARTS: acrylamide, vinyl sulfone/sulfonamide,
propiolamide, chloro/fluoro/bromoacetamide, α-halo ketone, epoxide, aziridine,
maleimide, cyanoacrylamide, nitrile, aldehyde, boronic acid, sulfonyl fluoride,
fluorosulfate, activated ester, isothiocyanate, β-lactam — each with its typical
nucleophile and reversibility.

**Nucleophiles**: Cys (SG), Lys (NZ), Ser (OG), Thr (OG1), Tyr (OH), His (NE2);
cysteine only by default. Burial is a **proxy** — heavy atoms within 8 Å
(≥ 70 buried, ≥ 40 partially buried) — because no SASA engine is required.

**Geometry**: ≤ 2.2 Å is treated as a bond modelled in the deposited
coordinates (an *observation*, to be confirmed against the deposition's LINK
records); ≤ 6.0 Å is contact, making covalent engagement geometrically
plausible.

**Not done**: covalent docking, and any prediction of reactivity (pKa, local
electrostatics, desolvation).

## 11. Selectivity — `STRUCTURALLY_INFERRED`

KLIFS 85-position pocket comparison, position by position. Positions missing
from either structure are **excluded**, not counted as differences; a comparison
needs ≥ 40 comparable positions.

Substitutions are conservative within {AVLIM}, {FYW}, {ST}, {NQ}, {DE}, {KRH},
{GP}; cysteine stands alone because of its covalent relevance. Weighted
divergence uses position weights: gatekeeper (45) 3.0, DFG-Phe (82) 2.5, hinge
(46–48) and DFG-Asp (81) 2.0, DFG-Gly/αC/β3/solvent-front 1.5, everything else
1.0; a conservative substitution contributes 0.3 × weight.

**Exploitable positions** are those where the query differs from more than half
the comparison set — the structural handles a selective compound could use.

This is a **rationale**, not a prediction. The comparison set is the KLIFS
structures retrieved, which is not the kinome.

## 12. Mutations — `STRUCTURALLY_INFERRED`

Accepts `T790M`, `Thr790Met`, `A:T790M`. Analysis combines:

* **structural role** from the KLIFS subregion or a named catalytic element,
  each with a documented mechanism (gatekeeper → back-pocket access; hinge →
  inhibitor anchor hydrogen bonds; DFG → conformational equilibrium; etc.);
* **property deltas** from tabulated van der Waals volumes and Kyte–Doolittle
  hydropathy: volume change (> ±10 Å³ = larger/smaller), hydropathy, formal
  charge, H-bond donors and acceptors, aromaticity, proline introduction,
  glycine loss;
* **observed ligand contacts** within 4.5 Å (an *observation*);
* **UniProt variant annotation** at that position, if any.

Output is a mechanistic hypothesis with an explicit confidence statement. **No
affinity, fold-change or phenotype is predicted.**
