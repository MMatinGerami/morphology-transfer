# How much of a cell's morphological response to a perturbation belongs to the perturbation?

**Status (19 October 2026):** four stages on public data, three independent strict reviews, every finding
of both recorded with its fix in [`prereg/PREREGISTRATION.md`](prereg/PREREGISTRATION.md) (sections C9,
E1) and [`CRITIQUE.md`](CRITIQUE.md). The pre-registration was written the same day as the analyses, in
git; it is not independently time-stamped. Every number below is produced by a script and read from
`results/tables/`; the primary correction for plate position is the control-well-only polish (ADR-004
revised), and "matching" means one criterion everywhere: the true counterpart ranks within the top 5% of
candidates, with the realised chance level printed (ADR-011).

## The question

Cell Painting exists at atlas scale, but the largest public atlas, JUMP-CP, was produced in one cell line
(U2OS). Reusing it in another cell model requires knowing how much of a perturbation's signature belongs
to the perturbation and how much to the cell, and how that loss compares with the loss any reuse also
implies: measuring in a different laboratory. Prior work: the JUMP pilot (Chandrasekaran et al. 2024)
profiled the same perturbations in A549 and U2OS, analysed the lines separately and warned about plate
layouts; Arevalo et al. (2024) benchmarked label-free batch correction across JUMP laboratories; Way et
al. (2022), Haghighi et al. (2022), Lejal et al. (2024) and Wolff et al. (2024) described dose, cross-
dataset, cell-line and site differences. What is added here: the same compounds, the same named features
and the same statistic for a change of line, of laboratory, of year and of all three, each against its
replicate ceiling and a mismatched-pair null, with plate-position artefacts measured and removed; a
harmonisation benchmark on compounds the aligner never saw; and a prediction of the other line with
controls and calibrated confidence.

## Data

| Dataset | Cells | Role | Licence |
|---|---|---|---|
| JUMP pilot cpg0000 | A549 and U2OS, one lab, shared layouts | line effect inside one lab; 302 compounds, 160 knockouts | CC0 |
| JUMP cpg0016 Target-2 plates, 141 plates, 11 labs | U2OS, one layout per lab, different between labs | laboratory effect on the same 302 compounds | CC0 |
| EU-OPENSCREEN bioactives cpg0036 | U2OS and HepG2 at FMP; HepG2 at IMTM, MEDINA, USC; one plate map | line versus site inside one consortium; 2,464 compounds | CC BY 4.0 |
| LINCS Cell Painting | A549, 6 doses | cross-dataset test; 1,163 compounds shared with JUMP | CC0 |
| RxRx3-core | HUVEC, 8 doses, OpenPhenom embeddings | cross-dataset test; 1,294 compounds shared | non-commercial |
| HPA cell-line RNA; DepMap 24Q4 | expression; copy number, gene effect | covariates | CC BY |

Profiles are well-level CellProfiler features, robust-standardised per plate on DMSO wells, then
corrected for plate position by row-and-column effects estimated from the DMSO wells only. Compounds are
matched by InChIKey connectivity layer. The unit is the perturbation; intervals are bootstraps over
perturbations blocked by scaffold, and over laboratories where a claim is about laboratories. Noise
correction divides by the Spearman-Brown corrected split-half ceiling; the simulator recovers planted
transfer of 0.3, 0.6 and 0.9 as 0.30, 0.59 and 0.87 with it.

## The artefact, measured by code

In the pilot and in EU-OPENSCREEN every compound sits in the same well on every plate, in both lines and
at every site; in JUMP each laboratory uses one layout, different between laboratories
(`scripts/07`, `results/tables/position_diagnostics.csv`):

| DMSO wells at the same position, median cosine | raw | all-well polish | control-only polish |
|---|---|---|---|
| Pilot, A549 vs U2OS | 0.24 | 0.17 | **0.09** |
| Pilot, A549 plate halves | 0.60 | 0.49 | **0.26** |

| Same compound, JUMP deep sources, median cosine | raw | all-well polish | control-only polish |
|---|---|---|---|
| Within source (fixed layout) | 0.85 | 0.81 | 0.71 |
| Between sources (different layouts) | 0.39 | 0.51 | **0.39** |

The all-well polish inflated the between-laboratory comparison from 0.39 to 0.51 because row and column
medians taken over treated wells carry compound content; the control-only polish leaves that comparison
unchanged and removes more of the shared-position artefact. It is the primary correction; its cost is
noisier ceilings. An earlier version of this README stated a laboratory-versus-line ordering on the
all-well polish; that ordering changes sign under the control-only polish and is withdrawn (ADR-013).

## Results

### 1. Each change removes most of a compound's signature; the two changes compound

Same 227 compounds, same 589 named features, JUMP sources subsampled to the pilot's four plates
(`scripts/22 --polished --depth-matched`, control polish):

| Same compound measured in | Median cosine | Noise-corrected | Matching (chance 5%) |
|---|---|---|---|
| Same lab, other line (pilot A549 vs U2OS) | 0.21 (0.18 to 0.26) | 0.40 | 36% (30 to 42) |
| Same line, other lab (55 JUMP laboratory pairs, each scored in both directions) | 0.07 (0.06 to 0.11); 0.10 without the failed source | 0.27 | 27% (24 to 30) |
| Other lab and other line | 0.04 (0.02 to 0.06) | 0.10 | |

Paired difference line minus laboratory +0.06 (0.03 to 0.09); without the failed source +0.02 (0.002 to
0.07); at full laboratory depth +0.03 (0.01 to 0.06) and -0.01 (-0.03 to 0.03) without the failed source;
under the all-well polish the sign is reversed. The ordering of the two effects is therefore not
determined by these data, and no claim is made about it. What is robust: each change leaves about a
quarter to a third of compounds retrievable, and both together leave a tenth of the ceiling, consistent
with multiplicative composition (paired difference from the product +0.02, -0.004 to 0.04) and not with a
"minimum of the two" model (-0.09, -0.11 to -0.07).

**The line effect without any shared plate position** (`scripts/26`, post-hoc, prereg E5). The benchmark
holds a contrast in which nothing shares a layout: the pilot's U2OS against each JUMP laboratory
(laboratory changes) and the pilot's A549 against the same laboratories (laboratory and line change),
same compounds, laboratories, folds and criterion. Matching falls from 26% to 17%, paired difference
-8.5 points (-11 to -5, scaffold-blocked; -9 over laboratories), the same without the failed source: a
line change keeps 0.67 of what survives a laboratory change. The shared-layout pilot pair keeps 0.60 of
its within-line ceiling, so the headline line estimate is reproduced where no position is shared, and
the residual layout signal in the pilot does not drive it. On the noise-corrected cosine (each arm divided
by its replicate ceilings, `scripts/22` per-compound table) the agreement is closer still: the layout-free
arms give 0.30 to 0.12 (paired -0.15, -0.19 to -0.11), a line change keeps 0.39, and the shared-layout
pilot pair keeps 0.39 of its ceiling. In the aligned space the line change keeps 0.76 at the matching
level, the aligner's gain across a line being a few points.

Inside EU-OPENSCREEN (one consortium, one plate map, column effects not identifiable from its DMSO
layout), identity matching for U2OS versus HepG2 in one laboratory is 11 to 17% against 26 to 41% for
HepG2 across four sites, in every polish mode (`scripts/25`). The sites behave close to technical
replicates of one plate set, so this says "line costs more than site inside one consortium", not more.

### 2. What transfers across cell lines inside one laboratory

Pilot, control polish (`scripts/02`, `03`, `05`, `06`):

| | Compounds (n = 260) | Knockouts (130 genes) |
|---|---|---|
| Matching, 24 h / 48 h (knockouts 96 / 144 h) | **37% / 35%** | 15% / 14% |
| Count-matched subset (relative cell count 0.7 to 1.3 in both lines) | 32% / 27% | 10% / 12% |
| After removing the within-plate linear dependence on the cell-count proxy (control-anchored) | **34% / 32%** | 18% / 18% |
| Activity across lines: Spearman of mAP; partialled on cell count | 0.72; 0.61 / 0.48 | 0.25; 0.09 |

A third of compounds keep their signature across the line change, and that is not the morphology of
cell loss: removing the within-plate linear dependence of every feature on the cell-count proxy leaves
34% and 32%, and the count-matched subset gives 32% and 27%. An earlier version of this README said 13%
and "mostly proliferation-related"; that came from a residualisation that subtracted slope times the
full count and so left a plate-wide constant in every well, which destroys discrimination (prereg E6,
ADR-015). The corrected version subtracts slope times (count minus the plate's control count). The
layout-free design of section 1 agrees: after residualisation a line change keeps 0.38 of the
noise-corrected signal that survives a laboratory change, against 0.39 without. At 48 h, tubulin binders (4 of 4), mitotic kinase inhibitors (5 of 7) and receptor tyrosine
kinase inhibitors (7 of 12) transfer; GPCR ligands (13 of 60) and ion-channel ligands (9 of 25) transfer
less often (at 24 h: 23 of 60 and 7 of 25).
Cross-line transfer correlates with the expression of the annotated target in the less-expressing line
(Spearman 0.15 and 0.20 at 24 and 48 h); a dichotomised test is not significant. Curated mechanism
classes are too small in this 302-compound set to be used (largest class 7). Dropping Mitotracker-channel
features (48 h) or AGP-channel features (24 h) instead of anomalous plates leaves 29% and 37%.

### 3. Knockouts: what transfers is guide-specific

Guide level, control polish, position-structured null (`scripts/30`, `31`): the same guide transfers
across lines (cosine 0.13; 0.18 for genes expressed in both lines; within-line same-guide ceiling 0.21 to
0.27), a different guide against the same gene does not (0.02 to 0.04), and mismatched guides in the same
row or column score 0.02, so residual position structure does not explain the gap (same minus other
+0.10 to +0.14, 95% CIs above zero). Copy number of the target locus is unrelated (Spearman -0.07);
knockouts of genes essential in both lines transfer twice as well (0.27 vs 0.12; only 7 such genes, CI 0.10 to
0.34 against 0.09 to 0.15; `stage_d_knockout_essentiality.csv`). The transferable part
of a knockout signature is reagent-specific plus proliferation arrest, not target biology.

### 4. Across public datasets identity is near chance, activity transfers

JUMP (U2OS), LINCS (A549), RxRx3-core (HUVEC): 8 to 13% of shared compounds match across datasets by
representational similarity (validated on JUMP laboratory pairs: 48%), activity strength transfers with
Spearman 0.43 to 0.49, and a scaffold-blocked ridge map matches 4 to 12% of compounds across the six directed
data-set pairs against a chance of 5% (mAP 0.010 against 0.007 for a mean-profile baseline; `scripts/12`). These are dataset comparisons (laboratory, protocol,
year, pipeline and, for RxRx3, time point all differ), not line comparisons.

### 5. A bridge plate recovers the laboratory loss on unseen compounds, not the line loss

Target-2 panel plus the pilot's two lines, JUMP laboratories subsampled to the pilot's four plates, five
folds over compounds blocked by scaffold, supervised methods fitted on bridge compounds only, scored on
held-out compounds with the single criterion (`scripts/23 --polished --depth-matched`, control polish).

| Held-out compounds matched (chance about 5%) | Same line, other lab (55 pairs) | Same lab, other line (pilot; shared layout) | Other lab and other line |
|---|---|---|---|
| Within-lab split-half ceiling, raw features / in the aligner's own space | 56% / 93% | | |
| No correction | 31% | 38% | 17% |
| Harmony (source as batch; treats the line as a batch too) | 34% | 43% | 19% |
| Sphering on DMSO (pre-named eps 0.1; 0.01 and 1 give 30% and 38%) | 36% | 29% | 18% |
| Orthogonal Procrustes on bridge compounds | 42% | 51% | 22% |
| Contrastive alignment on bridge compounds (supervised contrastive loss, linear encoders) | **76%** (bootstrap over laboratories 58 to 91%) | 82% | 27% |
| Pre-named test: contrastive vs Harmony (lab); Procrustes vs Harmony (line; both) | **+42** (39 to 45) | +8 (1 to 15) | +3 (0 to 5) |

The aligner reaches 76% of held-out compounds against a within-laboratory ceiling of 93% measured in its
own representation on the same held-out compounds (56% in raw features, which a supervised projection
can exceed by denoising), so it recovers most of the attainable laboratory loss where label-free
correction recovers a few points. Matched cosine is not a valid criterion here: Harmony raises it while
matching stays flat, because it pulls laboratories together regardless of compound.

The line-change column is not clean. The pilot's two lines share one plate layout, and a control the
third review asked for shows that the aligner amplifies that artefact: DMSO wells at the same position
in A549 and U2OS, never used in training, match 64% of the time in the aligner's 64-dimensional space
(median cosine 0.40) against 25% (0.11) in the corrected features
(`stage_c_harmonisation_dmso_control_*.csv`). The 82% on that pair is therefore an upper bound that
mixes biology with layout. Where layouts differ (pilot versus each JUMP laboratory, 22 pairs) the same
control sits at chance: 9% matched in features (chance 6%, cosine -0.01) and 11% in the aligned space
(cosine 0.07), so the aligner learns layout only where a layout is shared. On the eleven A549-to-JUMP-U2OS pairs, where layouts differ, the aligner
gives 19 to 27% against 12 to 22% uncorrected (`stage_c_harmonisation_line_pairs_by_layout_*.csv`; the
failed source_9 is excluded from that range: it reaches 63% from 5%, which says only that the aligner
can learn a source whose own replicates do not agree). What the bridge recovers across a line change is
therefore a few points, not most of the loss. At full laboratory depth the same picture holds
(`scripts/23 --polished`, tables without `_depth4`).

### 6. Predicting the other line: a learned map beats copying, a nearest neighbour does as well

EU-OPENSCREEN, same laboratory, 2,036 held-out compounds in five scaffold-blocked folds, a sixth fold
reserved for conformal calibration (`scripts/32`, control polish; criterion rank 21 of about 407, chance
5.2%):

| Predictor of the HepG2 signature | Matched | Strong U2OS signatures | Cosine to truth / mismatched |
|---|---|---|---|
| HepG2 split-half ceiling on the same held-out sets | **52%** | 55% | |
| Copy the U2OS signature | 16% | 16% | 0.36 / 0.27 |
| Mean HepG2 profile | 5% | 5% | 0.57 / 0.54 |
| Position-only (row and column effects of training compounds) | 12% | 12% | 0.61 / 0.50 |
| Network refitted on shuffled pairings | 5% | 5% | 0.61 / 0.57 |
| 1-nearest neighbour in U2OS space | **44%** | 44% | 0.67 / 0.37 |
| Ridge map | 34% | 35% | 0.75 / 0.50 |
| Two-layer network, cosine loss | **43%** | 43% | 0.77 / 0.46 |

The network's gain over copying is +27 points (25 to 29), over the position-only predictor +31, over
shuffled pairings +38, over ridge +8 (7 to 10); a nearest neighbour reaches the same level, so the map
that can be learned is largely "look up the most similar bridge compound". The gain holds in every HepG2
cell-count tercile and after count residualisation (`scripts/34`). Errors are ranked by the nearest-
neighbour distance (Spearman 0.50). A split-conformal lower bound on cosine-to-truth, calibrated on the
reserved scaffold-blocked fold with a compound-specific score, covers 89% at the 90% level; its median is
0.57 (interquartile 0.38 to 0.68), and 0.71, 0.58, 0.27 by distance tercile.

### 7. A context the model never saw

Four HepG2 contexts (FMP, IMTM, MEDINA, USC), train on three, hold one out (`scripts/33`): copying 13 to
16%, zero-shot 21 to 25%, in-context 42 to 57%. The four basal descriptors are nearly identical, so the
descriptor itself is not tested by this design (own minus wrong descriptor -3 to +1 points). The pilot's
A549 as a new line and a new data set: copying 34%, zero-shot 8%. A learned map transfers partly across
sites of one line and not across the data-set and line boundary; a descriptor that carries a line change
remains to be found, and that is the modelling problem the internship addresses.

### 8. The statistics against known truth

`src/morphology_transfer/simulator.py`, `scripts/40`, ten seeds: planted transfer 0, 0.3, 0.6, 0.9 is
recovered as 0.00, 0.30, 0.59, 0.87 (the uncorrected split-half version ran 1.18 times high; the
Spearman-Brown correction removes that); the null is at chance; a shared-layout artefact raises matched cosine from 0.20 to 0.84 and the row-and-column polish
removes its structured part only; generic removal restores the planted value; with a compound-position
confounded layout and a structured artefact the all-well and control-only polishes give 0.61 and 0.73
against a planted 0.5 (raw 0.75), so neither removes a per-well artefact completely and the simulator
does not reproduce the real-data denoising of the all-well polish; a laboratory mixing that drops untreated matching to chance is undone by a bridge-fitted
Procrustes map, but a monotone warp does not hurt identity, so the simulated laboratory effect is milder
than the real one. The simulator shares no code with the statistics.

## What this does and does not show

Shown: inside one laboratory about a third of compounds keep their signature across a cell-line change,
and that part is not the morphology of cell loss; a laboratory change and a line change each remove most
of the signal and compose multiplicatively; knockout transfer is reagent-specific; across public datasets
identity is near chance while activity transfers; a bridge plate with a supervised aligner recovers most
of the laboratory loss on unseen compounds and a few points of the line loss; a learned map, or a nearest neighbour, predicts
the other line far better than copying, with calibrated bounds.

Not shown: which of the two losses is larger; transfer to a line never seen through a basal descriptor;
anything prospective. Limitations: the 302 Target compounds were chosen for activity in U2OS; EU-OS sites
share one plate set and its DMSO layout prevents column correction; RxRx3's time point is unknown; the
simulated laboratory effect is milder than real ones.

## Reproduce

```bash
uv sync && uv run pytest        # 23 tests
export MT_POLISH=control         # primary correction (unset for the all-well sensitivity)
make stage_a stage_b stage_c stage_d simulate paper
uv run scripts/07_position_diagnostics.py
```

Layout: `src/morphology_transfer/` (statistics and simulator, tested), `scripts/` (numbered), `prereg/`,
`STATUS.md`, `DECISIONS.md`, `CRITIQUE.md`, `paper/` (manuscript with generated numbers), `docs/`,
`data/raw` (immutable, manifest), `results/`. Built from 18 October 2026, during my M1 (GENIOMHE-AI,
Université Paris-Saclay).
