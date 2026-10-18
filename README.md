# How much of a cell's morphological response to a perturbation belongs to the perturbation?

**Status: Stage A done (18 October 2026), Stage B starting.** Hypotheses and decision rules are
pre-registered in [`prereg/PREREGISTRATION.md`](prereg/PREREGISTRATION.md); every change made after a
result was seen is a dated amendment there.

## The question

Image-based profiling (Cell Painting) now exists at atlas scale, but the largest public atlas, JUMP-CP,
was produced in one osteosarcoma line (U2OS). When a compound or a gene knockout changes the morphology
of U2OS cells, how much of that change is a property of the perturbation and how much a property of the
cell? If the perturbation-specific part transfers, the atlas can be ported to other cell models with a
confidence score; if it does not, every disease-relevant line needs its own screen. Nobody has measured
the transferable fraction against replicate ceilings, decomposed it by mechanism, or tried to predict it
in a line never seen perturbed. This repository does that in stages, on public data only.

- **Stage A (this release):** the JUMP pilot (cpg0000), where the same 302 compounds, 160 CRISPR knockouts
  and 175 ORFs were profiled in A549 and U2OS cells in one laboratory with one protocol. This is the
  cleanest possible measurement of a cell-line effect.
- **Stage B (next):** 1,163 compounds shared between JUMP (U2OS) and LINCS Cell Painting (A549, six doses),
  1,294 compounds and 557 CRISPR genes shared between JUMP and RxRx3-core (HUVEC), 632 compounds in all
  three lines, and HepG2 from EU-OPENSCREEN. Site effects are separated from line effects with the
  JUMP-Target-2 plates that every JUMP site ran in U2OS.
- **Stage C:** prediction of the response in a held-out line with a context-conditioned transport model
  and conformal uncertainty.

## Stage A results (JUMP pilot, A549 vs U2OS)

Unit of analysis is the perturbation; intervals are 95% bootstrap intervals over perturbations, blocked
by Bemis-Murcko scaffold for compounds. Profiles are the published well-level CellProfiler features,
robust-standardised to each plate's negative controls. "Null" is the cosine between a perturbation in
one line and a *different* perturbation in the other line, so each perturbation gets an empirical p-value
for matching itself across lines. Seed 20261018.

| | Compounds (n = 260) | CRISPR knockouts (n = 130 genes) | ORFs (n = 130) |
|---|---|---|---|
| Within-line replicate ceiling (median cosine) | 0.55 to 0.84 | 0.61 to 0.69 | 0.38 to 0.49 |
| Cross-line cosine, same perturbation (median) | **0.37** (24 h), **0.31** (48 h) | 0.35 (96 h), 0.29 (144 h) | 0.28, 0.17 |
| Mismatched-pair null (median) | 0.04, 0.02 | 0.15, 0.17 | 0.04, 0.04 |
| Perturbations matching themselves across lines, p < 0.05 | **53%** (24 h), **45%** (48 h) | 35%, 14% (raw); after removing the context-wide generic response: retrieval improves, see below | 35%, 18% |
| Retrieval of the U2OS match from the A549 signature, top 10 of all | 50%, 39% (chance 3.8%) | 45%, 23% raw; **63%**, 39% on the specific part (chance 7.7%) | 48%, 27% |
| Activity transfer: Spearman of signature strength across lines | **0.86, 0.87** | 0.60, 0.51 | 0.61, 0.57 |
| Active in A549 and also active in U2OS | 86%, 78% | 93%, 93% | 84%, 61% |
| Count-matched subset (relative cell count within 0.7 to 1.3 in both lines): fraction p < 0.05 | 55%, 39% | 32%, 13% | 35%, 19% |
| Same perturbation, same line, across time (median cosine) | 0.63 (A549), 0.60 (U2OS) | 0.79 (A549), 0.34 (U2OS) | 0.28, 0.33 |

What this says, in order of confidence:

1. **A compound's morphological signature partly survives the change of cell line, and it is not just
   cytotoxicity.** Half of the compounds match themselves across lines beyond chance, the activity of a
   compound (how far it moves cells from controls) transfers with rank correlation 0.86, and the
   count-matched subset gives the same picture. The time effect inside a line (24 h vs 48 h, cosine 0.6)
   is smaller than the line effect at matched time (cosine 0.3 to 0.4): cell line is a real axis.
2. **Knockouts share a large context-wide generic response** (mismatched knockouts within one line have
   cosine 0.23 to 0.41, against 0.03 to 0.05 for compounds). Raw cross-line concordance of knockouts is
   therefore inflated by a shared component. After subtracting, for each knockout, the mean signature of all
   other knockouts in the same context (leave-one-out), 63% of knockouts at 96 h retrieve their own U2OS
   signature in the top 10 of 130 from A549 (chance 7.7%), with the null centred on zero.
3. **Which mechanisms transfer** (compounds, 48 h, by annotated targets): tubulin binders (median cosine
   0.58, 4 of 4 significant), receptor tyrosine kinase inhibitors (0.45, 10 of 12), mitotic and cell-cycle
   kinase inhibitors (0.38, 5 of 7), other kinase inhibitors (0.37), DNA and topoisomerase agents (0.33),
   ion-channel ligands (0.30, 11 of 25), GPCR ligands (0.29, 22 of 60), other enzyme inhibitors (0.26).
   Broad antiproliferative mechanisms transfer best; receptor ligands least. Kinase inhibitors transfer
   with only mild cell loss (relative count 0.83), so this is not only toxicity.
4. **Target expression does not explain transfer.** Compounds whose annotated targets are expressed
   (HPA nTPM >= 1) in both lines do not transfer better than compounds with a target absent from one line
   (median cosine 0.32 vs 0.29 at 48 h, p = 0.20; 0.39 vs 0.35 at 24 h, p = 0.82). The same holds for
   knockouts: 77 of the 130 knocked-out genes are not expressed in at least one line, yet their transfer is
   indistinguishable from the rest (p = 0.3 to 1.0). The conserved part of a knockout signature is
   therefore not obviously the biology of the target. This is the most interesting open question Stage A
   leaves.
5. **ORFs are unreliable in this pilot** (the authors' own replicability is 4 to 37%), and they are
   reported but not used for any decision.

Pre-registered decision rules: H1 (majority of both-active perturbations match across lines) is supported
for compounds (60%, 50%) and not for knockouts on the raw analysis (34%, 14%); H2 (activity transfers more
than direction) supported for compounds; H4 (time effect smaller than line effect) supported for compounds
and for A549 knockouts; H3 (compounds transfer more than knockouts) not supported on the noise-corrected
cosine (0.53 vs 0.48); H0 (transfer survives count matching) supported for all types. Full tables:
`results/tables/pilot_summary.csv`, `pilot_hypotheses.csv`, `pilot_per_perturbation.csv`,
`pilot_biology_*.csv`.

<p align="center"><img src="results/figures/fig1_cross_line_concordance.png" width="90%"></p>

*Figure 1. Cross-line concordance of the same perturbation (A549 vs U2OS) against the mismatched-pair
null (grey), raw (top) and divided by the within-line replicate ceiling (bottom).*

<p align="center"><img src="results/figures/fig6_mechanism_classes.png" width="70%"></p>

*Figure 2. Which mechanisms transfer: cross-line cosine at 48 h by annotated target class.*

### Limitations of Stage A

Two cell lines, one laboratory, 260 compounds at one dose. Plate-level dye anomalies recorded by the
authors (WGA, Phalloidin, Mitotracker) are present on several plates; the anomaly-free sensitivity
analysis for compounds at 48 h gives a lower but consistent picture (cosine 0.27, 36% significant, with
two instead of four U2OS plates). Cell count is a proxy derived from object numbers in the aggregated
profiles, not a direct count. The generic-response decomposition has an artefact for sets with many
inactive perturbations (inactive items become "minus generic"), so it is used for knockouts only.

## Stage B results (across datasets: JUMP-U2OS, LINCS-A549, RxRx3-HUVEC)

Stage B asks the same question across laboratories, where feature spaces also differ (JUMP: 737
harmonised CellProfiler features; LINCS: 1,719 CellProfiler features normalised to DMSO; RxRx3-core:
384-d OpenPhenom embeddings centred on intron-control wells). Because the spaces differ, each compound is
represented inside each dataset by its similarity to all other shared compounds, and the two
representations are compared by Spearman correlation ("representational similarity"), with the same
mismatched-pair null as Stage A. The statistic is validated on a known positive: pairs of JUMP
laboratories that profiled the same 302 compounds in the same U2OS line recover 48% of compounds
(top-10 retrieval 39%). Design and rules: `prereg/PREREGISTRATION.md`, sections B1 to B8.

| | Same line, other laboratory (JUMP sources, U2OS, 302 cpds) | Same laboratory, other line (pilot, A549 vs U2OS) | JUMP-U2OS vs LINCS-A549 (1,163 cpds) | JUMP-U2OS vs RxRx3-HUVEC (1,294) | LINCS-A549 vs RxRx3-HUVEC (752) |
|---|---|---|---|---|---|
| Replicate ceiling within context (median cosine) | 0.67 | 0.55 to 0.84 | 0.39 / 0.16 | 0.39 / 0.15 | 0.16 / 0.15 |
| Same compound matched across contexts (median cosine) | **0.21** | **0.32** | n/a (different features) | n/a | n/a |
| Compounds matching themselves beyond chance (p < 0.05) | 38% (direct), 48% (RSA) | 45 to 53% | **10%** (13% of both-reproducible) | 8% (12%) | 9% (20%) |
| Top-10 retrieval | 37% | 39 to 50% | 1.7% (chance 0.9%) | 1.0% (0.8%) | 2.8% (1.3%) |
| Ridge map (scaffold-blocked CV), mAP vs chance | | | 0.010 vs 0.024 | 0.009 vs 0.024 | 0.011 vs 0.024 |
| Activity transfer: Spearman of signature strength | | 0.86 | **0.49** | **0.45** | **0.43** |
| Reproducible in LINCS or RxRx3 and also reproducible in JUMP | | 78 to 86% | 79% | 79% | 61% |

What this says:

1. **The laboratory effect is larger than the cell-line effect.** On the same 227 compounds, the same
   compound in the same line in two JUMP laboratories agrees less (median cosine 0.21, within-laboratory
   ceiling 0.67) than the same compound in two lines in one laboratory (0.32; paired difference 0.05,
   95% CI 0.01 to 0.08). This is after JUMP's own Harmony batch correction.
2. **Across datasets, compound identity is almost lost; activity survives.** Only 10 to 13% of compounds
   match themselves between JUMP and LINCS beyond chance, the ridge map and a structure-only
   nearest-neighbour baseline both retrieve at chance, and this holds for compounds that are reproducible
   in both datasets. But how strongly a compound perturbs morphology transfers with rank correlation
   0.43 to 0.49, and 79% of compounds reproducible in LINCS or RxRx3 are reproducible in JUMP. Match rises
   monotonically with LINCS dose (6% at 0.04 uM to 10% at 10 uM): part of the loss is potency.
3. **The compounds that do cross datasets are the broad antiproliferative ones** (dasatinib, encorafenib,
   AZD8931, alectinib, mebendazole, I-BET-762), the same classes that transferred across lines in the pilot.

Reading, in one sentence: within one laboratory a perturbation's signature partly survives a change of cell
line; across laboratories and feature pipelines it does not, while phenotypic activity does. For anyone who
wants to port the JUMP atlas to another cell model, the first obstacle is not biology but harmonisation,
and the first transferable quantities are activity and mechanism class, not feature vectors.

<p align="center"><img src="results/figures/fig10_site_vs_line.png" width="60%"></p>

*Figure 3. Site effect versus line effect on the same compounds.*

### Stage C, part 1: the same comparison done properly

Self-criticism of the table above: the site effect used JUMP's batch-corrected, anonymised features and the
line effect used the pilot's raw features, so the two cosines were not comparable. Fix: the raw profiles
of all 141 JUMP-Target-2 plates (11 laboratories, U2OS, 48 h) were downloaded and processed with the
pilot's recipe (per-plate robust standardisation on DMSO, no cross-plate correction), and every
comparison below uses the same 227 compounds and the same 589 named CellProfiler features
(`scripts/20` to `22`, prereg C1 to C3).

| Same compound, measured in | Median cosine | Noise-corrected | Matching beyond chance |
|---|---|---|---|
| Same lab, other cell line (pilot, A549 vs U2OS) | **0.35** (0.30 to 0.38) | 0.54 | 45% |
| Same cell line, other lab (JUMP sources, U2OS) | **0.20** (0.18 to 0.22) | 0.33 | 32% (mean over 55 lab pairs) |
| Same cell line, same lab, one year apart (Broad pilot vs Broad JUMP) | 0.25 | | |
| Same cell line, other lab, other year (pilot U2OS vs JUMP sources) | 0.13 | 0.26 | |
| Other lab, other line, other year (pilot A549 vs JUMP sources) | **0.10** (0.08 to 0.12) | 0.14 | |

The paired difference line-minus-site is 0.08 (95% CI 0.05 to 0.13), so a change of cell line costs less
than a change of laboratory. The two losses compound multiplicatively: the noise-corrected value for both
changes (0.14) matches the product of the single effects (0.15). With 374 named features shared with
LINCS, the direct JUMP-U2OS versus LINCS-A549 comparison on 82 compounds gives median cosine 0.04 and
16% matching beyond chance, against 34% for the same compounds across lines inside the pilot; the same
line in two laboratories (pilot A549 versus LINCS A549) gives 0.08 and 13%. The Stage B result was not a
feature-space artefact.

<p align="center"><img src="results/figures/fig12_site_line_apples_to_apples.png" width="90%"></p>

*Figure 4. Same compounds, same named features: what a change of laboratory, of cell line, of year, or all
three does to a compound's signature. Right, divided by the replicate ceiling.*

### Stage C, part 2: can harmonisation recover compound identity across laboratories, and across lines?

Benchmark on the same panel (11 laboratories, 302 compounds, 589 named features, plus the pilot's A549
and U2OS as two more contexts). Five folds over compounds, blocked by scaffold; supervised methods are
fitted on the training compounds only ("bridge compounds"), and every method is scored on the held-out
compounds: the fraction that match themselves across contexts beyond the mismatched null (`scripts/23`,
prereg C4 to C7). Matched cosine alone is not a valid criterion here: Harmony raises it to 0.69 while
identity matching stays at 37%, because it pulls all laboratories together regardless of compound.

| Held-out compounds matching beyond chance | Same line, other lab (55 lab pairs) | Same lab, other line (pilot) | Other lab and other line |
|---|---|---|---|
| Within-laboratory ceiling (split-half) | 85% | | |
| No correction (per-plate DMSO standardisation) | 34% | 37% | 15% |
| Best label-free (sphering on DMSO; Harmony 37%) | 40% | 41% | 16% |
| Orthogonal Procrustes on bridge compounds | 48% | **52%** | **20%** |
| Contrastive alignment on bridge compounds (InfoNCE, linear encoders) | **71%** (top-10 retrieval 85%, chance 17%) | 35% | 20% |
| Gain of best supervised over best label-free (95% CI) | +30 (28 to 33) | +10 (4 to 17) | +4 (1 to 7) |

Reading: a laboratory change is largely a measurement problem, and a bridge plate of shared compounds
plus a contrastive alignment removes most of it on compounds the aligner never saw (34% to 71%, against
a ceiling of 85%), where label-free batch correction does not (40%). A cell-line change is not: the same
bridge alignment gains 10 points across lines and 4 points when laboratory and line change together.
What is lost across cell lines is biology, which is exactly the part a model has to predict rather than
correct. This is the modelling target for the internship.

<p align="center"><img src="results/figures/fig14_harmonisation.png" width="95%"></p>

*Figure 5. Harmonisation benchmark on held-out compounds. Right: fraction of compounds matching
themselves across contexts beyond chance, by method and by kind of context change.*

### Limitations of Stage B

Time points differ (JUMP and LINCS 48 h, RxRx3 unknown), the JUMP assembled profiles are already
batch-corrected whereas LINCS and RxRx3 are only plate-normalised, representational similarity is a
conservative statistic when most anchors are inactive (mitigated by the reproducible-anchor analysis,
which gives the same picture), and the Harmony-corrected JUMP features are anonymised, so a direct
feature-level comparison with LINCS was not possible. Cell counts are proxies.

### What Stage C should do

The modelling target is cross-laboratory and cross-line harmonisation at the compound level, evaluated
exactly as here (scaffold-blocked, against replicate ceilings, against the within-JUMP site effect as the
benchmark a harmoniser must at least reach). Candidate approaches: contrastive alignment trained on the
302 Target compounds present in every context, with held-out compounds for evaluation; predicting
activity and mechanism class rather than raw profiles; and conformal confidence on which compounds'
signatures can be trusted in a new context.

## Reproduce

```bash
uv sync
uv run scripts/00_download_pilot.py        # 224 files, about 350 MB, CC0
uv run scripts/01_build_pilot_table.py
uv run scripts/02_pilot_concordance.py     # about 3 minutes
uv run scripts/03_pilot_biology.py         # needs data/raw/hpa/rna_celline.tsv (see data/raw/MANIFEST.md)
uv run pytest
```

Layout: `src/morphology_transfer/` (library, tested), `scripts/` (numbered, re-runnable), `prereg/`,
`docs/` (project plan and background), `data/raw` (immutable, manifest), `results/`.

## Data

| Dataset | Cells | Used for | Licence |
|---|---|---|---|
| JUMP pilot cpg0000 (Chandrasekaran et al., Nat Methods 2024) | A549, U2OS | Stage A | CC0 |
| Human Protein Atlas cell-line RNA | A549, U2OS, HUVEC, HepG2, MCF-7 | target expression | CC BY-SA 3.0 |
| JUMP cpg0016 (Chandrasekaran et al., 2023) | U2OS, 12 sites | Stage B | CC0 |
| LINCS Cell Painting (Way et al., Cell Systems 2022) | A549, 6 doses | Stage B | CC0 |
| RxRx3-core (Recursion, 2025) | HUVEC | Stage B | non-commercial |
| EU-OPENSCREEN bioactives cpg0036 (Wolff et al., 2024) | HepG2, U2OS | Stage B | see source |

Built from 18 October 2026, during my M1 (GENIOMHE-AI, Université Paris-Saclay).
