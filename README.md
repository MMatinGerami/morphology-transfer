# How much of a cell's morphological response to a perturbation belongs to the perturbation?

**Status (18 October 2026):** Stages A to C done on public data, then audited by an independent strict
review and recomputed with the corrections it demanded. Hypotheses and decision rules are written in
[`prereg/PREREGISTRATION.md`](prereg/PREREGISTRATION.md) with dated amendments (A1 to C11). The
pre-registration was written the same day as the analyses, in a local git repository; it is not
independently time-stamped. Every number below is from `results/tables/` and is the position-corrected
("polished") value unless stated; raw values are kept in the same tables.

## The question

Image-based profiling (Cell Painting) exists at atlas scale, but the largest public atlas, JUMP-CP, was
produced in one osteosarcoma line (U2OS). When a compound or a knockout changes the morphology of U2OS
cells, how much of that change is a property of the perturbation and how much a property of the cell, and
how does that loss compare with the loss from measuring in a different laboratory? The answer decides
whether an atlas in one line can be reused for other cell models, and what a model would have to predict.

Prior work the project builds on: the JUMP pilot paper (Chandrasekaran et al., Nat Methods 2024) profiled
the same perturbations in A549 and U2OS, analysed each line separately, and warned that same-position
plate layouts inflate replicate retrieval; Arevalo et al. (Nat Commun 2024) benchmarked label-free batch
correction across JUMP laboratories; Way et al. (Cell Systems 2022) and Haghighi et al. (Nat Methods 2022)
measured dose dependence and low agreement between Cell Painting datasets; Lejal et al. (2024) and Wolff
et al. (2024, EU-OPENSCREEN) described cell-line and site differences. What is added here: the same
compounds, the same named features and the same statistic for a change of cell line, of laboratory, of
year, and of all three, each against its replicate ceiling and a mismatched-pair null; an explicit
treatment of plate-position artefacts; and a harmonisation benchmark on compounds the aligner never saw.

## Data

| Dataset | Cells | Role | Licence |
|---|---|---|---|
| JUMP pilot cpg0000 (Chandrasekaran et al. 2024) | A549 and U2OS, one lab, same layouts | line effect inside one lab; 302 compounds, 160 knockouts, 175 ORFs | CC0 |
| JUMP cpg0016 Target-2 plates (141 plates, 11 labs) | U2OS, randomised layouts | laboratory effect; same 302 compounds | CC0 |
| EU-OPENSCREEN bioactives cpg0036 (Wolff et al. 2024) | U2OS and HepG2 at FMP; HepG2 at IMTM, MEDINA, USC | independent replication: line vs site in one consortium; 2,464 compounds | CC BY 4.0 |
| LINCS Cell Painting (Way et al. 2022) | A549, 6 doses | cross-dataset test; 1,163 compounds shared with JUMP | CC0 |
| RxRx3-core (Recursion 2025) | HUVEC, 8 doses, OpenPhenom embeddings | cross-dataset test; 1,294 compounds, 557 CRISPR genes shared with JUMP | non-commercial |
| Human Protein Atlas cell-line RNA | A549, U2OS | target and gene expression | CC BY-SA 3.0 |

Compounds are matched by InChIKey connectivity layer. Profiles are well-level CellProfiler features,
robust-standardised per plate on DMSO wells, then corrected for plate-position effects by per-plate
row-and-column median polish (see "The artefact"). Unit of analysis is the perturbation; intervals are
95% bootstrap intervals over perturbations, blocked by Bemis-Murcko scaffold. A perturbation "matches"
across two contexts when the cosine between its two consensus signatures exceeds the cosines to every
other perturbation at p < 0.05 (chance level 5%). Noise correction divides by the Spearman-Brown corrected
split-half replicate ceiling.

## The artefact that the review caught

In the pilot and in EU-OPENSCREEN every compound sits at the same well on every plate, in both cell lines
and at every site. DMSO wells at the same position in the two pilot lines have median cosine 0.24 against
a null of 0.00 (30% beyond chance), and 0.60 across plates within one line. A row-and-column median polish
per plate reduces this to 0.17 (16%); a local 5 x 5 median does not reduce it further, so a residual
shared-layout signal remains and bounds any shared-layout comparison. The JUMP laboratories randomise
layouts, so the laboratory effect is free of this confound. Before polishing, the pilot's line effect was
inflated (compound matching 45% instead of 34%; knockout retrieval 63% instead of 29%) and the ordering
"laboratory costs more than line" that an earlier version of this README stated was an artefact of it.

## Results

### 1. A change of cell line costs at least as much as a change of laboratory

Same 227 compounds, same 589 named features, all polished (`scripts/22`, prereg C1, C3, C11):

| Same compound, measured in | Median cosine (95% CI) | Noise-corrected | Matching beyond chance |
|---|---|---|---|
| Same line, other lab (JUMP, 55 lab pairs) | **0.26** (0.24 to 0.29); 0.32 without the one failed source; 0.46 among the four deepest sources | 0.49 | **43%** |
| Same lab, other line (pilot, A549 vs U2OS) | **0.23** (0.20 to 0.25) | 0.46 | **35%** |
| Same line, other lab and year (pilot U2OS vs JUMP) | 0.15 | 0.36 | |
| Same line, same lab, one year apart (Broad vs Broad) | 0.25 | | |
| Other lab, other line, other year | 0.09 (0.07 to 0.11) | 0.17 | |

Paired difference line minus lab: -0.055 (95% CI -0.09 to -0.04); -0.11 without source_9; -0.23 against
the four sources with 20 or more plates. Bootstrapping over laboratories gives 0.17 to 0.39 for the lab
effect, so the two effects are of the same order and the line change is not the smaller one. The two
losses compound multiplicatively: both changes together give a noise-corrected 0.17, equal to the product
of the single effects (0.19).

Independent replication in EU-OPENSCREEN (`scripts/24` and `25`, prereg C8), 2,464 compounds, polished:
U2OS versus HepG2 inside one laboratory, 17% matching; HepG2 across four laboratories of the same
consortium, 41%. Within a consortium that shares one protocol, the cell-line change costs clearly more
than the laboratory change.

<p align="center"><img src="results/figures/fig12_site_line_apples_to_apples_polished.png" width="90%"></p>

*Figure 1. Same compounds, same named features, position-corrected: a change of laboratory, of cell line,
of year, or all three. Right, divided by the replicate ceiling.*

### 2. What transfers across cell lines inside one laboratory, and what carries it

Pilot, polished (`scripts/02` and `03`, prereg A, C10):

| | Compounds (n = 260) | CRISPR knockouts (n = 130 genes) |
|---|---|---|
| Matching beyond chance, 24 h / 48 h (knockouts 96 h / 144 h) | **38% / 34%** (raw 53% / 45%) | 22% / 20% (raw 35% / 14%) |
| Both-active subset | 51% / 41% | 32% / 22% |
| Count-matched subset (relative cell count 0.7 to 1.3 in both lines) | 33% / 27% | 19% / 18% |
| After regressing every feature on the cell-count proxy within plate | **12% / 13%** | 10% |
| Top-10 retrieval (chance 3.8% / 7.7%) | 37% / 31% | 28% |
| Activity across lines: Spearman of mAP, and partialled on cell count | 0.73 / 0.73; 0.62 / 0.50 | 0.30; 0.10 |
| Association of activity calls (phi; base rate in U2OS 0.67 to 0.72) | 0.36 / 0.23 | 0.10 |

- Roughly a third of the compounds keep their signature across the line change. Most of that signal is
  carried by features that move with cell number: once every feature is regressed on the cell-count proxy,
  13% still match (chance 5%). Cell loss is the strongest single predictor of transfer (Spearman of cross-
  line cosine with the count deviation 0.33 to 0.40), and the best-transferring classes are the
  antiproliferative ones: tubulin binders 4 of 4, mitotic kinase inhibitors 4 of 7, receptor tyrosine
  kinase inhibitors 7 of 12, against GPCR ligands 17 of 60 and ion-channel ligands 6 of 25 (classes with
  fewer than ten members are not interpreted).
- Knockouts share a large generic response within a line (mismatched-pair cosine 0.23 to 0.41). After
  removing it and polishing, 22% of knockouts match across lines at the gene level, and knockouts of
  genes expressed in both lines (HPA nTPM >= 1) match better at 96 h (32% vs 16%, p = 0.027). Section 5
  shows that this is carried by guide-specific and proliferation-related signal, not by target biology.
  For compounds, cross-line transfer correlates weakly with the expression of the annotated target in the
  less-expressing line (Spearman 0.17, p = 0.009 at 48 h); a dichotomised test is not significant.
- Sensitivity: with the unselected feature variant (5,672 features, no selection step on the analysed
  data) the compound numbers are 33% and 31%; conclusions unchanged.
- The within-line time effect (24 h vs 48 h, cosine 0.6) remains smaller than the line effect.
- ORFs replicate poorly in this pilot (the authors' own replicability is 4 to 37%) and are not used.

### 3. Across public datasets compound identity is nearly lost; activity survives

JUMP (U2OS, 12 labs), LINCS (A549) and RxRx3-core (HUVEC) differ in laboratory, protocol, year, feature
pipeline and, for RxRx3, time point, so this is a dataset comparison, not a line comparison
(`scripts/10` to `12`, prereg B). With representational similarity (each compound represented by its
similarity to the other shared compounds; validated on JUMP lab pairs, where it recovers 48%):

| | JUMP vs LINCS (1,163 cpds) | JUMP vs RxRx3 (1,294) | LINCS vs RxRx3 (752) |
|---|---|---|---|
| Matching beyond chance (chance 5%), all / both-reproducible | 10% / 13% | 8% / 12% | 9% / 20% |
| Ridge map, scaffold-blocked, mAP vs mean-profile baseline vs chance | 0.010 vs 0.007 vs 0.024 | 0.009 vs 0.006 vs 0.024 | 0.011 vs 0.006 vs 0.024 |
| Activity: Spearman of signature strength | 0.49 | 0.45 | 0.43 |
| Match at each LINCS dose, 0.04 to 10 uM | 6, 6, 7, 7, 9, 10% (trend, not strictly monotonic) | | |

With 374 named features and the same 64 compounds, the direct comparison gives: JUMP U2OS versus LINCS
A549 14%; pilot A549 versus LINCS A549 (same line, other laboratory and year) 16%; pilot across lines 34%.
The ridge map equals the mean-profile baseline, which is a collapse, not evidence that the map does not
exist. The compounds that do cross datasets are strong antiproliferative agents (dasatinib, encorafenib,
mebendazole, I-BET-762).

### 4. Harmonisation: a bridge plate recovers the laboratory loss on unseen compounds, not the line loss

Benchmark on the Target-2 panel plus the pilot's two lines (`scripts/23`, prereg C4 to C7, C11). Five folds
over compounds blocked by scaffold; supervised methods are fitted on the training ("bridge") compounds
only; every method is scored by the fraction of held-out compounds that match beyond chance. Matched
cosine is not used as the criterion because Harmony raises it (0.69) while matching stays flat: it pulls
laboratories together regardless of compound.

| Held-out compounds matching beyond chance (polished) | Same line, other lab | Same lab, other line (pilot) | Other lab and other line |
|---|---|---|---|
| Within-lab split-half ceiling on the same test folds (lower bound) | 71% | | |
| No correction | 43% | 29% | 17% |
| Harmony (source as batch; treats the line as a batch too) | 42% | 31% | 17% |
| Sphering on DMSO (best regulariser of three) | 53% | 30% | 16% |
| Orthogonal Procrustes on bridge compounds | 48% | 36% | 19% |
| Contrastive alignment on bridge compounds (supervised contrastive loss, linear encoders) | **73%** (bootstrap over laboratories 57 to 93%) | 49% | 19% |
| Pre-named test: contrastive vs Harmony (lab); Procrustes vs Harmony (line; both) | **+31** (29 to 33) | +5 (-1 to 11) | +2 (-1 to 5) |

A laboratory change is largely removable: a bridge plate of shared compounds and a contrastive alignment
bring held-out compounds to the within-laboratory ceiling, where label-free correction gains at most ten
points. A cell-line change is not removable by the same means when laboratory and line change together,
and only partly (the contrastive aligner, not pre-named for this pair, reaches 49% from 29%) when the two
lines were profiled in one laboratory. What is lost across cell lines behaves like biology that has to be
predicted rather than corrected.

<p align="center"><img src="results/figures/fig14_harmonisation_polished.png" width="95%"></p>

*Figure 2. Harmonisation benchmark on held-out compounds (right: matching beyond chance).*

### 5. Knockouts: what transfers is guide-specific and proliferation-related, not target biology

Guide level (`scripts/30` and `31`, prereg D1, D2; 117 genes with two guides, polished, generic response
removed). The same guide transfers across lines (cosine 0.12 at 96 h and 144 h; 0.17 for genes expressed
in both lines; about half of its within-line ceiling of 0.27 to 0.31), a different guide against the same
gene barely does (0.03 to 0.04, 8 to 12% beyond chance), and two guides of one gene agree only weakly
even within one line (0.06 to 0.11). Same-guide minus other-guide: +0.09 to +0.13, every 95% CI above
zero. Copy number of the target locus (DepMap 24Q4) does not explain it (Spearman -0.07), but knockouts
of genes essential in both lines transfer twice as well (0.27 vs 0.12). So the knockout arm says the same
thing as the compound arm: what crosses a cell-line change is the proliferation-arrest response plus a
guide-specific residue, and the earlier statements about "knockout biology" transferring are withdrawn.

### 6. Predicting the other line: a learned map beats copying, and knows when it is guessing

EU-OPENSCREEN, same laboratory, 2,444 compounds, U2OS to HepG2 (`scripts/32`, prereg D3). Five
scaffold-blocked folds; every predictor is scored on held-out compounds by whether the predicted HepG2
signature retrieves the true one among all held-out compounds (p < 0.05, chance 5%).

| Predictor of the HepG2 signature | Held-out compounds matched | Strong U2OS signatures | Cosine to truth |
|---|---|---|---|
| HepG2 split-half ceiling | **71%** | | 0.50 |
| Copy the U2OS signature | 21% | 26% | 0.09 |
| Mean HepG2 profile | 5% | 7% | -0.06 |
| 5-nearest neighbours in U2OS space | 30% | 39% | 0.36 |
| Ridge map / PLS map | 30% / 28% | 39% / 37% | 0.35 / 0.32 |
| Two-layer network, cosine loss | **35%** | **44%** | 0.46 |

The network beats copying by 15 points (95% CI 13 to 17) and reaches half of the ceiling. Its errors are
predictable: the distance of a compound to its nearest training compound in U2OS space ranks the error
with Spearman 0.56 (0.53 to 0.59), the disagreement among eleven laboratories' U2OS signatures ranks it
too (0.30, n = 127), and strong U2OS signatures are predicted better (-0.55). Split-conformal lower bounds
on cosine-to-truth at the 90% level cover 91% of held-out compounds (88 to 93% within distance terciles).
The gain is not only toxicity: it holds in every HepG2 cell-count tercile (+23, +11, +12 points), after
removing the HepG2 generic response (+9) and after regressing every feature on cell count (+8)
(`scripts/34`, prereg D5). This is the baseline the internship's context-conditioned model has to beat,
with its uncertainty already calibrated.

<p align="center"><img src="results/figures/fig16_predict_hepg2.png" width="70%"></p>

*Figure 3. Predicting a compound's HepG2 signature from its U2OS signature, held-out compounds.*

### 7. A line the model never saw: the honest gap

Train the same network on U2OS to HepG2 (2,444 EU-OPENSCREEN compounds) with the target line described
by its basal DMSO profile, and apply it zero-shot to the pilot's A549 (`scripts/33`, prereg D4). Held-out
A549 matching: copy the U2OS signature 31%; zero-shot network 11% (12% with the wrong descriptor, so the
descriptor is ignored); few-shot with the pilot's training folds added 29%; a network trained on the
pilot's own 200 A549 pairs 34%; A549 ceiling 86%. Nothing learned on one line pair transfers to another
through a basal descriptor, and a few hundred paired compounds are not enough to beat copying even
in-context, whereas 2,444 were (section 6). That is the problem the internship addresses and the data it
needs: several lines with thousands of shared compounds, in one laboratory or bridge-aligned.

### 8. The statistics checked against known truth

A simulator (`src/morphology_transfer/simulator.py`, `scripts/40`) plants a cross-line transfer, plate-
position artefacts, a toxicity axis, a generic response and a laboratory feature mixing, and the project's
statistics are scored against the planted values (ten seeds each):

- Planted transfer 0, 0.3, 0.6, 0.9 is recovered as noise-corrected cosine 0.00, 0.36, 0.71, 1.05, with
  the mismatched-pair null calibrated at chance (5.7% at zero transfer).
- A shared-layout position artefact raises the matched cosine of non-transferring compounds from 0.20 to
  0.84; median polish brings it back to 0.62, removing the row-and-column part and not the per-well part,
  which is what the real data showed; randomised layouts do not inflate identity.
- A generic response shared by all compounds halves the apparent transfer (0.39 to 0.07); leave-one-out
  generic removal restores the planted value exactly (0.38).
- A toxicity axis alone raises matched cosine but not identity in the simulator; the real count effect
  is richer than one direction (prereg C9, CRITIQUE phase 5).
- A laboratory change that fully mixes features drops untreated matching to chance (5%); a Procrustes
  map fitted on a bridge half restores 99% matching on the other half, at every mixing strength.

The simulator shares no code with the statistics; agreement is a test, not a tautology.

## What this does and does not show

Shown: in one laboratory about a third of compounds and a fifth of knockouts keep their signature across a
cell-line change, mostly through antiproliferative morphology; a cell-line change costs at least as much as
a laboratory change and more within a consortium that shares one protocol; across public datasets compound
identity is close to chance while activity transfers; and a bridge-compound alignment removes most of the
laboratory loss on compounds it never saw.

Not shown: any ordering that survives every data set (the relative size of lab and line effects depends on
how heterogeneous the laboratories are); transfer for library chemistry beyond the curated Target set (the
302 compounds were chosen for detectable activity in U2OS); whether a residual shared-layout signal of about
0.17 still inflates the pilot and EU-OS numbers; the cause of the count-independent transfer; and anything
about predicting the line-specific part, which is the modelling target that remains.

Limitations: cell counts are proxies from aggregated profiles; dye anomalies are present on several pilot
plates; ORFs are unusable; source_9 in JUMP is a failed data set (within-source ceiling 0.06) and is kept
as pre-specified; RxRx3 time point is unknown; the pilot features are the authors' per-batch selected set
(the unselected variant is built and available for a sensitivity check).

## Reproduce

```bash
uv sync && uv run pytest
uv run scripts/00_download_pilot.py && uv run scripts/01_build_pilot_table.py
uv run scripts/02_pilot_concordance.py --polished && uv run scripts/03_pilot_biology.py --tag _polished
uv run scripts/10_download_stage_b.py && uv run scripts/11_build_stage_b_table.py && uv run scripts/12_stage_b_concordance.py
uv run scripts/20_download_jump_target2.py && uv run scripts/21_build_target2_panel.py
uv run scripts/22_site_vs_line.py --polished && uv run scripts/23_harmonisation_benchmark.py --polished
uv run scripts/24_build_euos_panel.py && uv run scripts/25_euos_site_vs_line.py --polished
```

Omit `--polished` for the raw versions. JUMP assembled profiles, RxRx3-core, EU-OPENSCREEN and HPA
downloads are listed in `data/raw/MANIFEST.md`. Library: `src/morphology_transfer/concordance.py` (15 tests).
Background and the project plan: `docs/`.

Built from 18 October 2026, during my M1 (GENIOMHE-AI, Université Paris-Saclay).
