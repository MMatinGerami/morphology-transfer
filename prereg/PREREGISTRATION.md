# Pre-registration: cross-context transfer of Cell Painting perturbation signatures

Written 18 October 2026, before any profile was loaded or any number computed. Amendments made after
results are seen will be appended as dated entries in section 7, never edited into the text above.

## 1. Question

When a compound or a genetic perturbation changes the morphology of one human cell line, how much of that
change is a property of the perturbation and how much is a property of the cell? Operationally: how well
does a perturbation's Cell Painting displacement, measured in one cell line relative to that line's own
controls, predict its displacement in another line, relative to the within-line replicate ceiling?

## 2. Data, in the order they will be used

Stage A (this pre-registration): the JUMP pilot, cpg0000 (Chandrasekaran et al. 2024, Nat Methods).
Two cell lines (A549, U2OS) in one laboratory with one protocol; 302 compounds (JUMP-Target-1), 160 CRISPR
genes (335 guides), 175 ORFs; compounds at 24 h and 48 h, CRISPR at 96 h and 144 h, ORF at 48 h and 96 h.
Profiles: the published well-level CellProfiler profiles, variant `normalized_feature_select_negcon_batch`
(MAD-robustised to DMSO or control wells per plate, features selected per batch), plus the `augmented`
files for metadata and cell count. Only plates with Anomaly == "none" (or the WGA anomaly, which affects one
channel and is recorded) and Density == 100, Antibiotics == absent, Cell_line == Parental, Time_delay ==
Day0, Times_imaged == 1 enter the primary analysis. The other conditions (density, antibiotics, Cas9 lines,
bleaching, delayed imaging) are nuisance axes and will be used only as additional controls.

Stage B (later pre-registration amendment): LINCS Cell Painting (A549), RxRx3-core (HUVEC), JUMP cpg0016
(U2OS, 12 sites), EU-OPENSCREEN bioactives (HepG2). Not touched before Stage A results are frozen.

## 3. Definitions

- Profile: one well's feature vector after per-plate robust standardisation to negative controls.
- Consensus: for a (perturbation, line, time point), the median over its treated wells across plates.
- Displacement: consensus minus zero (profiles are already centred on the plate's negative controls).
- Activity: the mAP of a perturbation's wells against negative-control wells of the same plates
  (Kalinin et al. 2025), and, as a simpler score, the Euclidean norm of the consensus.
- Features: the intersection of selected features across the plates being compared. Where feature sets
  differ between lines, the intersection is used; the number of features is reported.

## 4. Primary quantities

Q1. Within-line replicate ceiling. For each (perturbation, line, time), split the treated wells into two
disjoint halves (by plate where possible, else randomly), compute the cosine similarity of the two
half-consensuses, and the Pearson correlation. Repeat 20 random splits. The median over perturbations is
the replicate ceiling for that line and time.

Q2. Cross-line concordance. For each perturbation and time point, cosine similarity (and Pearson) between
the full consensus in A549 and in U2OS. Reported (a) raw, (b) divided by the geometric mean of the two
within-line replicate ceilings (noise-corrected), (c) within each perturbation type (compound, CRISPR,
ORF).

Q3. Null distribution. The same statistic for mismatched pairs (perturbation i in A549 against
perturbation j in U2OS, i != j), 10,000 random pairs, to give the chance level and an empirical p-value
per perturbation.

Q4. Transfer accuracy as retrieval. Using the A549 consensus of perturbation i as a query against all
U2OS consensuses, the rank of the true U2OS consensus; report mAP and the fraction of perturbations whose
match is in the top 1, 5, 10. Both directions. Chance = 1/number of perturbations.

Q5. Activity transfer. Spearman correlation between activity scores in A549 and in U2OS; and the fraction
of perturbations classed active in one line that are active in the other (threshold: mAP p-value < 0.05
against negative controls, per Kalinin et al.).

Q6. Cell-count control. For each perturbation and line, the median cell count relative to the plate's
negative controls. Q2 to Q5 are recomputed (i) after regressing cell-count-related features out, which
here means repeating the analysis on the subset of perturbations whose relative cell count is within
[0.7, 1.3] in both lines, and (ii) with a count-only predictor (does relative cell count in A549 predict
relative cell count in U2OS; does it alone predict the U2OS signature). The count-only baseline is drawn
in every figure.

Q7. Time. Q2 recomputed for the matched pairs across time points within a line (24 h vs 48 h in the same
line) to compare the time effect with the line effect on identical perturbations.

## 5. Hypotheses and decision rules

H1. Cross-line concordance is above chance for the majority of active perturbations: the median per-
perturbation empirical p-value (Q3) is below 0.05 for more than 50% of perturbations that are active in
both lines.

H2. Activity transfers more than direction: the Spearman correlation of activity scores (Q5) exceeds the
median noise-corrected cosine (Q2b).

H3. The conserved fraction (Q2b median) differs between perturbation types, with compounds > CRISPR
(because the compound set is enriched for broad cytotoxic and cytoskeletal mechanisms). Decision: a
difference in medians whose 95% bootstrap interval (over perturbations) excludes zero.

H4. The time effect within a line is smaller than the line effect at matched time: median cosine for
(same perturbation, same line, 24 h vs 48 h) exceeds the median cosine for (same perturbation, same time,
A549 vs U2OS). This is the pilot's answer to "is cell line a real axis".

H0. Cell count explains part of the concordance: Q2b falls when restricted to count-matched
perturbations; the size of the fall is reported; if the restricted median noise-corrected cosine remains
above the chance level of Q3, the conserved fraction is not only cell count.

Hypotheses are judged on the pre-specified statistics. Any additional analysis is labelled exploratory.

## 6. Unit of analysis and intervals

The unit is the perturbation (compound, gene). Wells and plates are replicates. Confidence intervals are
percentile bootstrap intervals over perturbations (2,000 resamples). For compounds, resampling is
blocked by Bemis-Murcko scaffold to avoid near-duplicate molecules inflating precision. Random seed 20261018
everywhere.

## 7. Amendments (dated, after results were seen)

(none yet)

A1 (2026-10-18, before any profile statistic was computed; after reading experiment-metadata.tsv and the
authors' README). The plate filter in section 2 was wrong for this design: all CRISPR plates use Cas9-
expressing cells, and the 24 h compound plates and the 96 h CRISPR plates carry dye anomalies (WGA,
Phalloidin, Mitotracker) that the authors state are not expected to have a significant effect. New primary
filter: Density == 100, Antibiotics == absent, Time_delay == Day0, Times_imaged == 1, any Cell_line, any
Anomaly. Cell_line (Parental/Cas9) and Anomaly are recorded per plate and used in a sensitivity analysis:
Q2 recomputed on anomaly-free plates only where both lines have them (compounds 48 h). Also recorded: the
authors' own replicability fractions (benchmark/output/cellprofiler_replicability_fr.csv) show ORFs
replicate poorly (fraction 0.04 to 0.37), so ORF results are expected to be dominated by noise and are
reported but not used to judge H3.
Cell count is not in the published well-level files; the proxy used is the per-well mean of
Cells_Number_Object_Number from the augmented profiles (ObjectNumber restarts per image, so 2 x mean - 1
estimates cells per field). This is a density proxy, labelled as such.

A2 (2026-10-18, after the first Stage A run; exploratory, added because of what the data showed).
(i) Bug fix, not a design change: summary rows named fraction_* were bootstrapped with the median instead
of the mean, which turned 0/1 vectors into exactly 0 or 1. The decision rules for H1 are re-evaluated
with the mean; the first run's H1 verdicts are void.
(ii) Generic component. Within one line, mismatched CRISPR pairs have median cosine 0.41 (A549, 144 h)
and 0.23 (U2OS), against 0.03 to 0.05 for compounds: knockouts share a large context-wide response that
inflates both the replicate ceiling and the raw cross-line cosine. Added analysis, reported next to the
pre-registered one and labelled exploratory: each context's consensus matrix is decomposed as
generic + specific, where generic for perturbation i is the mean consensus of all other perturbations in
that context (leave-one-out), and Q1, Q2, Q3 and Q4 are recomputed on the specific part. The pre-
registered mismatched-pair null (Q3) already controls for the generic part, so the H1 verdict is unchanged
by this; the noise-corrected "conserved fraction" is the quantity that needs the decomposition.
(iii) Anomaly sensitivity. Compounds at 48 h: A549 has four anomaly-free plates, U2OS two anomaly-free and
two Mitotracker plates. Q2 and Q4 are recomputed with U2OS restricted to its two anomaly-free plates.
(iv) The noise-correction floor of 0.05 is too low to be stable for ORFs (ceilings 0.38 to 0.49): ORF
noise-corrected values are reported but flagged, and the ORF arm is not used for any decision rule.

A3 (2026-10-18, after the second Stage A run). The leave-one-out generic removal of A2(ii) has an
artefact for compounds: inactive compounds (about 20 to 25% of the set) become "minus generic" after
centring, and because the generic responses of the two lines are correlated, mismatched pairs of inactive
compounds acquire positive cosine (specific-part null mean 0.22 to 0.23 for compounds, against 0.000 for
CRISPR, where every knockout is active). Decision: the decomposition is used as the primary exploratory
analysis for CRISPR only (where the null is centred on zero), and reported for compounds with this caveat;
the compound conclusions rest on the pre-registered raw analysis, whose mismatched null is 0.02 to 0.04.
Also fixed: the mean statistic for fraction rows is now applied to every row whose name contains
"fraction" (the A2 fix had missed the specific_* rows).
Pre-specified before running scripts/03_pilot_biology.py (exploratory): (a) target expression: a compound
is "target-expressed in both lines" if at least one annotated target has HPA nTPM >= 1 in both A549 and
U2OS; expectation: higher cross-line cosine and lower empirical p for that group than for compounds with
no target expressed in at least one line. (b) Mechanism classes assigned by keyword rules on the
annotated target genes (tubulin, HDAC, proteasome, topoisomerase/DNA, mitotic and cell-cycle kinases,
PI3K/mTOR/AKT, other kinases, GPCR, ion channel, nuclear receptor, enzyme/other); expectation: broad
antiproliferative classes transfer best, GPCR and ion-channel ligands worst.

## Stage B pre-registration (added 2026-10-18 before any Stage B statistic was computed)

### B1. Contexts
- JUMP-U2OS: cpg0016 assembled compound profiles (737 harmonised CellProfiler features, well level,
  10 uM, 48 h, 12 sources). Source is kept as a covariate.
- LINCS-A549: batch 2016_04_01_a549_48hr_batch1, per-plate profiles normalised to DMSO
  (normalized_dmso), 6 doses, 48 h. Primary dose: the dose closest to 10 uM per compound; the dose series
  is a secondary axis.
- RxRx3-HUVEC: OpenPhenom 384-d embeddings, 8 concentrations; primary dose 10 uM (closest at or below
  10 uM if absent). Negative controls: wells labelled "Intron controls" on compound plates; each plate's
  embeddings are centred and scaled on those wells before use. Time point not stated in the metadata and
  recorded as unknown.
- Compounds are matched across contexts by the 14-character InChIKey connectivity layer.

### B2. Site effect versus line effect (the key design element)
JUMP-Target-2 compounds (302) were run by 11 sources in U2OS. Statistic S_site: for each compound, the
median over source pairs of the cosine between its source-A consensus and its source-B consensus (same
line, different laboratory and instrument), with the mismatched-pair null per source pair. Statistic
S_line: the same compound between JUMP-U2OS (all sources) and LINCS-A549 at 10 uM, which differ in line
and in laboratory. Decision rule H5: S_line < S_site (median over the compounds present in both
analyses; 95% bootstrap CI of the difference excludes zero). If H5 holds, cell line adds a loss beyond the
laboratory change; if S_line is about S_site, the pilot's line effect is of the same size as a site effect.

### B3. Comparing contexts with different feature spaces
JUMP and LINCS share CellProfiler feature names only partly, and RxRx3 is an embedding. Two
pre-specified comparisons:
(a) Representational similarity (no fitting). In each context, represent each shared compound by its
vector of cosine similarities to a fixed anchor set (the compounds present in all contexts, excluding the
compound itself), then compare those similarity vectors across contexts with Spearman correlation;
mismatched-pair null and empirical p-values exactly as in Stage A. This is the primary cross-context
statistic for pairs with different feature spaces.
(b) Linear map (fitted). Ridge regression from the source context's consensus space to the target's,
trained on shared compounds under 5-fold cross-validation with folds blocked by Bemis-Murcko scaffold;
evaluated by retrieval (mAP, top-k) of the held-out compounds' true target consensus among all target
consensuses, against the identity-free baselines: predict the target's mean active profile; nearest
training neighbour by Tanimoto similarity (structure-only baseline); and the within-target replicate
ceiling. Hyperparameter (ridge alpha) chosen by inner cross-validation only.
For JUMP-U2OS versus LINCS-A549 with the intersected feature names, the direct cosine of Stage A is also
reported.

### B4. Hypotheses (Stage B)
H5 as in B2. H6: the fraction of compounds matching themselves across contexts (RSA p < 0.05) is above
50% for JUMP-U2OS versus LINCS-A549 at the dose closest to 10 uM, consistent with Stage A. H7: the ridge
map beats both baselines on retrieval but stays below the replicate ceiling of the target context. H8:
mechanism ordering of Stage A (tubulin and kinase inhibitors above GPCR and ion-channel ligands) is
reproduced in JUMP vs LINCS and JUMP vs RxRx3. H9 (dose): concordance between JUMP-U2OS (10 uM) and
LINCS-A549 rises monotonically with the LINCS dose, i.e. part of the apparent non-transfer at low doses
is potency, not biology. All reported before and after cell-count matching where counts exist (LINCS has
Metadata cell counts; JUMP assembled profiles do not, so JUMP count matching uses the LINCS side only).

### B5. Unit of analysis and intervals
Compound; bootstrap over compounds blocked by scaffold, 2,000 resamples, seed 20261018.

B2 clarification (2026-10-18, before any Stage B statistic was computed). Because JUMP and LINCS do not
share a feature space, the primary H5 comparison is made with direct cosines where both sides have the
same feature type: S_site = per-compound median over JUMP source pairs of the matched cosine of
JUMP-Target-2 compounds (same U2OS line, different laboratories, 737 harmonised CellProfiler features);
S_line = the Stage A pilot's matched cosine of compounds at 48 h (same laboratory, A549 vs U2OS, 904
CellProfiler features). Both are population medians of per-compound matched cosines with their own
mismatched nulls; the compound sets differ (Target-2 versus Target-1), which is recorded as a limitation.
Secondary: S_site and S_line both as representational-similarity Spearman (B3a) within Stage B.
For the RSA statistic, self-similarity entries are set to 0 in both contexts before ranking so that
matched and mismatched pairs are treated identically. Ridge alpha is selected by efficient leave-one-out
inside the training folds (not scaffold-blocked), which affects only the regularisation strength.
Correction to B2 clarification (same day, before computation): JUMP-Target-1 and JUMP-Target-2 contain
the same 302 compounds (verified by InChIKey14), so S_site and S_line are computed on the same compound
set; the "compound sets differ" caveat is withdrawn.

B7 (2026-10-18, after seeing only the per-context replicate ceilings of Stage B, before any cross-context
statistic). Replicate ceilings at the primary dose are low in LINCS-A549 (median cosine 0.16) and
RxRx3-HUVEC (0.15) against 0.39 in JUMP-U2OS: most library compounds are inactive at 10 uM in these
assays, and an inactive compound cannot transfer. All Stage B cross-context statistics are therefore
reported (i) on all shared compounds and (ii) on the "both reproducible" subset, defined before looking:
within-context replicate ceiling cosine >= 0.2 in both contexts of the pair. The decision rule H6 is
evaluated on subset (ii), mirroring Stage A's both-active rule.

B8 (2026-10-18, after the full Stage B run; interpretation notes, no change to statistics).
Verdicts: H5 reversed: the laboratory effect (same compounds, same U2OS line, two JUMP sources: median
cosine 0.21, within-source ceiling 0.67) is larger than the line effect (same compounds, one laboratory,
A549 vs U2OS: 0.32); paired difference -0.05, 95% CI -0.08 to -0.01. H6 not supported: across datasets
(JUMP-U2OS vs LINCS-A549) only 10% of all compounds and 13% of both-reproducible compounds match
themselves beyond chance (RSA), against 48% for JUMP source pairs with the same statistic, which validates
the statistic. H7 not supported: the scaffold-blocked ridge map retrieves at chance (mAP 0.008 to 0.014
against chance 0.009 to 0.024), as does the structure-only nearest-neighbour baseline. H8 partly: the
compounds that do match across datasets are kinase, tubulin, BET and RAF inhibitors; MoA-level fractions
are low throughout. H9 supported in direction only: match rises monotonically with LINCS dose (6% at 0.04
uM to 10% at 10 uM). Activity transfers: Spearman 0.45 to 0.49 of consensus norm across datasets; 79% of
compounds reproducible in LINCS or RxRx3 are reproducible in JUMP.
Reading: within one laboratory, perturbation signatures survive a change of cell line (Stage A); across
laboratories and feature pipelines, compound identity is largely lost even inside the same line, while
phenotypic activity survives. The modelling target for Stage C is therefore cross-laboratory and
cross-line harmonisation at the level of compounds, with activity and mechanism class as the first
transferable quantities, not raw feature vectors.

## Stage C pre-registration, part 1 (added 2026-10-18 before any Stage C statistic was computed)

### C1. Apples-to-apples site effect versus line effect
Self-criticism of Stage B's H5: the site effect used JUMP's assembled, Harmony-corrected, feature-selected
and anonymised features (737), the line effect used the pilot's 904 raw CellProfiler features in one
batch. The two cosines are not directly comparable. Fix: download the raw per-plate profiles of all 141
JUMP-Target-2 plates (full CellProfiler feature set, nine sources, U2OS, 48 h) and process them with the
pilot's recipe: per plate, robust standardisation (median and MAD) on that plate's DMSO wells; feature
set = intersection of named features present in all Target-2 plates and in the pilot; no cross-plate
correction. Then, on the same 302 compounds and the same named features:
- S_site: per compound, median over source pairs of the matched cosine between source consensuses.
- S_line: the pilot's matched cosine A549 vs U2OS at 48 h, recomputed on the same feature intersection.
- S_site_x_line: per compound, median over sources of the cosine between a JUMP source's U2OS consensus
  and the pilot's A549 consensus (both laboratory and line change).
- S_lab_pilot: pilot U2OS (Broad, 2020) versus each JUMP source's U2OS (2021 to 2022): same line, different
  laboratory and year, including the Broad itself as source_4 (same laboratory, different year).
Decision rule H5' (replaces H5): S_line > S_site if the 95% bootstrap CI (over compounds, scaffold-blocked)
of the paired difference excludes zero. H10: S_site_x_line is below both S_site and S_line (effects
compound), and the loss is closer to multiplicative than additive on the noise-corrected scale
(reported descriptively).
### C2. Direct named-feature comparison across datasets
With named CellProfiler features, JUMP-Target-2 (U2OS) and LINCS (A549) share compounds (82) and
feature names (intersection to be reported); the direct matched cosine and the RSA statistic are both
reported for those 82 compounds, next to the pilot's values for the same compounds. This tests whether
the near-chance cross-dataset result of Stage B is due to the feature-space mismatch or to the data.

C3 (2026-10-18, verdicts after running scripts/22_site_vs_line.py; no change to statistics).
H5' supported: on the same 227 compounds and 589 named features, S_line (0.35; noise-corrected 0.54)
exceeds S_site (0.20; 0.33); paired difference 0.08, 95% CI 0.05 to 0.13. H10 supported: S_site_x_line
(0.10; 0.14) is below both, and the noise-corrected value matches the product of the two single effects
(0.15): the losses compound multiplicatively. S_lab_pilot (pilot U2OS 2020 vs JUMP sources 2021 to 2022,
same line): 0.13; the Broad against itself a year later: 0.25. C2: with 374 named features and 82 shared
compounds, JUMP-Target-2 (U2OS) vs LINCS (A549) gives median cosine 0.04 and 16% matching beyond chance,
against 34% for the same compounds across lines inside the pilot; pilot A549 vs LINCS A549 (same line,
other laboratory and year) gives 0.08 and 13%. The near-chance cross-dataset result of Stage B is therefore
not a feature-space artefact. Source_9 is an outlier (within-source ceiling 0.35, site concordance 0.01)
and is flagged; results are reported with it included, as pre-specified.

## Stage C pre-registration, part 2: harmonisation benchmark (added 2026-10-18 before running it)

Positioning: Arevalo et al. (Nat Commun 2024) benchmarked label-free batch correction on JUMP and found
Harmony best. Nobody has (i) expressed what remains after correction in units comparable to the
cell-line effect, or (ii) tested whether a bridge-plate (shared compounds) alignment generalises to
compounds not on the bridge. This part does both on the Target-2 panel (11 sources, 302 compounds, 589
named features, per-plate DMSO standardisation as input).

### C4. Design
Splits: 5 folds over compounds, blocked by Bemis-Murcko scaffold, seed 20261018. Supervised methods are
fitted on training-fold compounds only; every method is evaluated on test-fold compounds only, so that
"matching" is always measured on compounds the aligner never saw as labelled pairs.
Evaluation (per source pair, median over the 55 pairs, then pooled over folds): matched cosine of test
compounds; fraction matching beyond chance (null = mismatched test-compound pairs); top-10 retrieval among
test compounds; all divided where stated by the within-source replicate ceiling.
Methods:
 U0 none (per-plate DMSO standardisation only; the Stage C part 1 numbers);
 U1 per-source standardisation on all wells (mean, sd);
 U2 per-source sphering: PCA whitening fitted on the source's DMSO wells (typical variation normalisation);
 U3 Harmony on well profiles with source as batch (harmonypy, default parameters), label-free but
    transductive (it sees test compounds' wells without labels, as in Arevalo et al.);
 S1 orthogonal Procrustes from each source to source_4 (the Broad, the largest producer), fitted on the
    training compounds' consensus vectors;
 S2 ridge map to source_4, same fitting;
 S3 contrastive alignment: one linear encoder per source into a 64-d space, trained with InfoNCE where
    the positives are wells of the same training compound in different sources, 30 epochs, Adam 1e-3,
    temperature 0.1, on Apple MPS when available; test compounds are embedded with the fitted encoders.
Cross-line extension: the pilot A549 and U2OS contexts are added as two further "sources" (same 302
compounds), and the same metrics are reported for the pairs (pilot A549, each JUMP source) to see whether
alignment learned on the bridge compounds transfers a cell-line change as well as a laboratory change.
### C5. Decision rules
H11: the best label-free method (U1 to U3) raises the cross-source matched cosine above U0 but remains
below the within-source ceiling (median noise-corrected value below 0.8).
H12: at least one supervised bridge-plate method (S1 to S3) gives a higher test-compound matched cosine
than the best label-free method, with a paired 95% bootstrap CI over compounds excluding zero.
H13 (reported, no rule): whether the supervised gain also appears for the cross-line pairs.

C6 (2026-10-18, after a quick 2-fold run of the harmonisation benchmark, before the full run). The
quick run showed that matched cosine is not a valid criterion for H11 and H12 on its own: Harmony raised
the matched cosine of held-out compounds to 0.69 while their chance-corrected matching stayed at 38%,
because it pulls all sources together and inflates matched and mismatched cosines alike; sphering did the
opposite (cosine 0.08, matching 42%). Amendment: the decisive criterion for H11 and H12 is the fraction of
held-out compounds matching themselves beyond the mismatched null (p < 0.05), with top-10 retrieval and
its chance level reported next to it; matched cosine is reported but not used for the decision. The
paired-difference rule for H12 is applied to the per-compound matching indicator (mean difference, 95%
bootstrap CI over compounds, scaffold-blocked).

C7 (2026-10-18, verdicts of the full harmonisation benchmark, 5 scaffold-blocked folds).
Within-source matching ceiling (split-half, same laboratory): 85% of compounds match beyond chance.
Lab pairs (same U2OS line, 11 laboratories), held-out compounds: U0 34%, U1 33%, U2 sphering 40%,
U3 Harmony 37% (its matched cosine 0.69 is non-specific, see C6); S1 Procrustes 48%, S2 ridge 37%,
S3 contrastive 71% (top-10 85%, chance 17%). H11 supported: the best label-free method improves on U0 but
stays far below the ceiling. H12 supported: S3 minus best label-free = +30 points (95% CI 28 to 33).
Line pair (pilot A549 vs U2OS, same laboratory): U0 37%, best label-free 41%, Procrustes 52% (+10, CI 4
to 17), contrastive 35% (the two pilot contexts have four plates each; the linear encoders are under-
trained). Lab x line (pilot A549 vs JUMP sources): U0 15%, best 20% (+4, CI 1 to 7). Lab and year, same
line (pilot U2OS vs JUMP sources): 24% to 29% (+4). H13: the supervised gain is large for a laboratory
change, modest for a line change, and nearly absent when both change: the cell-line part of the loss is
not removed by bridge-compound alignment, consistent with it being biology rather than measurement.
Caveats: the contrastive encoders are linear and per source; test compounds are structurally distinct by
scaffold blocking but come from the same 302-compound Target set, so generalisation to a wider chemistry
is untested; values clipped at |z| <= 50 (0.3% of entries) before all methods.
