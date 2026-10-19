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

## Stage C pre-registration, part 3: independent replication with EU-OPENSCREEN (added 2026-10-18, before computing)

### C8. Design
EU-OPENSCREEN bioactives (Wolff et al. 2024): 2,464 compounds at 10 uM, 24 h, four replicate batches,
U2OS and HepG2 at FMP (same laboratory), HepG2 also at IMTM, MEDINA and USC. Processed exactly as the
Target-2 panel (per-plate robust standardisation on DMSO; named features; feature names mapped Nuc_ ->
Nuclei_, Cyto_ -> Cytoplasm_). Statistics as in C1 (matched cosine, mismatched null, fraction p < 0.05,
within-context replicate ceiling by batch split).
- E_line: FMP U2OS vs FMP HepG2 (same laboratory, other line), all compounds reproducible in both.
- E_site: HepG2 across the four sites (median over the six site pairs).
- E_lab_sameline: FMP U2OS vs each JUMP source U2OS on the 128 shared Target compounds, named-feature
  intersection with the Target-2 panel.
- E_lab_x_line: FMP HepG2 vs JUMP sources U2OS on the same 128 compounds.
Decision rule H14: E_line > E_site on compounds present in both analyses (paired difference, scaffold-
blocked bootstrap CI excludes zero), replicating H5' in an independent laboratory, a different second
line (HepG2) and an eightfold larger compound set. H15 (reported): E_lab_x_line is below both E_site and
E_lab_sameline. Note: EU-OS is 24 h, JUMP 48 h, so E_lab comparisons also carry a time difference.
Because most of the 2,464 compounds are inactive at 10 uM (the authors report 28% low activity in U2OS
and 61 to 72% in HepG2), E_line and E_site are reported for all compounds and for the "both reproducible"
subset (replicate ceiling cosine >= 0.2 in both contexts), as in B7.

## C9 (2026-10-18): independent strict review and planned fixes (recorded before recomputing)

An independent reviewer (fresh context, no access to the author's reasoning) audited the repository.
Findings accepted and the fix pre-specified for each, in order of severity:
1. Well-position confound. In the pilot each compound occupies the same well on every plate in both
   lines; in EU-OS every compound occupies the same well at every site and in both lines; JUMP sources
   randomise layouts. A shared position artefact therefore inflates matched cosines wherever layouts are
   shared (pilot line effect, pilot ceilings, EU-OS line and site effects) but not the JUMP site effect.
   Diagnostic (first): cosine between DMSO wells at the same position across pilot lines versus at
   different positions. Correction: per-plate two-way median polish (row and column effects removed per
   feature, Tukey) applied after DMSO standardisation, for every context; all Stage A, C1 and C8
   statistics recomputed on polished profiles and reported next to the unpolished ones. The ordering
   claim (line versus laboratory) is made only on polished profiles.
2. Pre-registration timestamping: the repository is a local git repository with same-day commits; this is
   stated plainly in the README as "written the same day as the analyses" rather than claimed as
   independent time-stamping.
3. Activity transfer: conditional fractions that equal base rates are removed; replaced by phi
   coefficients with CIs; activity Spearman reported on mAP and partialled on the cell-count proxy.
4. Cytotoxicity: reported as the strongest single predictor of transfer; features residualised on the
   count proxy within plate and Q2 to Q5 recomputed on residuals.
5. Source_9: results with and without; sources bootstrapped as well as compounds for laboratory-level
   claims.
6. Year/batch framing: the within-Broad year effect is reported as a batch effect and the pilot's time
   contrast is used as the within-line batch change.
7. Noise correction: Spearman-Brown correction of split-half reliability (r_full = 2r / (1 + r)) and the
   fraction of clipped values reported; ceilings also computed leave-one-plate-out.
8. Dose: "monotonic" withdrawn; trend test reported; the 5% chance level printed in every fraction row.
9. Target expression: both the dichotomised and the continuous (Spearman 0.15, p = 0.02 at 48 h) results
   reported together.
10. CRISPR: guide-level concordance and cross-guide agreement as ceiling; copy number as covariate
    (deferred to Stage D).
11. Pre-registration deviations recorded here: (a) the mean-active-profile baseline of B3b was not
    computed, only the Tanimoto baseline; (b) RSA anchors were the compounds shared by the pair, not by
    all contexts; (c) the H3 bootstrap was unblocked and compared 48 h compounds with 144 h CRISPR;
    (d) H2 compares a correlation with a cosine ratio and is withdrawn as a decision rule.
12. Ridge: alpha grid extended to 1e6 and the chosen alpha reported; mean-profile baseline added.
13. Harmonisation: the comparison is pre-named as S3 versus U3 (and S1 versus U3 for line pairs);
    ceilings recomputed on the same test folds; sources bootstrapped.
14. Contrastive: seed set once; same-source same-compound pairs masked from negatives; loss named
    (supervised contrastive).
15. Sphering: regulariser sensitivity (eps, PCA rank) reported.
16. Harmony on the pilot lines treats the line as a batch; stated.
17. Mechanism classes: curated MoA field used; classes with n < 10 not interpreted.
18. C2: all three comparisons restricted to the same 64 compounds.
19. Stage B columns labelled as dataset comparisons, not line comparisons.
20. Dye anomalies: Mitotracker-channel features dropped in both lines instead of dropping plates.
21. Pilot features: the per-batch feature-selected variant replaced by the full normalised variant
    (normalized_negcon) so that no selection step sees the data.
22. Library composition stated as a limitation; Stage B transfer stratified by Target-set membership.
23. Prior art: Chandrasekaran et al. 2024 (cross-cell-type matching in the pilot), Arevalo et al. 2024,
    Way et al. 2022 and Haghighi et al. 2022 cited as prior measurements; "nobody has measured" withdrawn.

C10 (2026-10-18, Stage A verdicts after position correction; scripts 02 and 03 with --polished).
Position diagnostic: DMSO wells at the same position in the two lines have median cosine 0.24 (null
0.00; 30% beyond chance), and 0.60 across plates within A549. Per-plate median polish reduces this to
0.17 (16%); a local 5x5 median does not reduce it further, so a residual shared-layout signal remains and
is reported as a bound. All shared-layout statistics are now reported on polished profiles.
Compounds, 48 h, polished: cross-line cosine 0.21 (raw 0.31); matching beyond chance 34% (raw 45%);
both-active 41%; count-matched 27%; top-10 retrieval 31%; noise-corrected (Spearman-Brown) 0.43, 1.5%
clipped. H1 at 48 h is no longer supported (41%, rule 50%); at 24 h it is (51%). H4 (time effect smaller
than line effect) still supported. Activity: Spearman of mAP across lines 0.73, partialled on the
count proxy 0.50; phi of activity calls 0.23 to 0.36 (base rate 0.67 to 0.72). The fractions "active in
A549 also active in U2OS" are withdrawn (they equal base rates).
Cell count: after regressing every feature on the count proxy within plate, 13% (48 h) and 12% (24 h) of
compounds match beyond chance (chance 5%); the count-only association with cross-line cosine is
Spearman 0.33 to 0.40. Conclusion rewritten: most of the transferable compound signal in the pilot is
carried by antiproliferative and cytotoxic morphology; a smaller count-independent part remains.
CRISPR, polished: cross-line cosine 0.12 (raw 0.35); specific-part top-10 retrieval 29% (raw 63%); the
earlier knockout result was largely a shared-layout artefact and is withdrawn. After polishing, knockouts
of genes expressed in both lines transfer better than knockouts of unexpressed genes at 96 h (specific
cosine 0.18 vs 0.10, p = 0.013; matching 32% vs 16%, p = 0.027), which is the expected biology; not at
144 h. Compounds: Spearman of cross-line cosine with min-line target expression 0.17 (p = 0.009, 48 h);
the dichotomised comparison is not significant. "Target expression does not explain transfer" is
withdrawn and replaced by "weakly, and only after position correction".
Mechanism classes (polished, 48 h): tubulin 4/4, mitotic kinases 4/7, RTK inhibitors 7/12, GPCR 17/60,
ion channels 6/25; classes with n < 10 are not interpreted.

C11 (2026-10-18, verdicts of C1, C2 and C4 after position correction; scripts 22 and 23 --polished).
Site versus line, same 227 compounds, 589 named features, polished: S_site 0.26 (0.24 to 0.29; without
source_9 0.32; sources with 20 or more plates 0.46), S_line 0.23 (0.20 to 0.25); matching beyond chance
43% (site, mean over 55 pairs) versus 35% (line). H5' is reversed: the paired difference line minus site
is -0.055 (95% CI -0.09 to -0.04), -0.11 without source_9, -0.23 for the deep sources. The raw-profile
ordering reported in C3 ("laboratory costs more than line") was produced by the shared plate layout of the
pilot and is withdrawn. Both changes together: 0.09 (0.07 to 0.11), matching the product of the two
noise-corrected single effects (0.19 vs 0.17); H10 stands. Bootstrap over sources for S_site: 0.17 to 0.39.
EU-OS (C8, polished): E_line 17% (U2OS vs HepG2, same laboratory) versus E_site 41% (HepG2, four
laboratories of one consortium); H14 reversed in the same direction (paired difference -0.19).
C2, 64 compounds, polished: JUMP (11 laboratories, U2OS) versus LINCS (A549) direct 14%; pilot A549 versus
LINCS A549 (same line, other laboratory, other year) 16%; pilot across lines 34%.
Harmonisation (C4, polished), held-out compounds, laboratory pairs: U0 43%, Harmony 42%, sphering (eps 1)
53%, Procrustes 48%, contrastive 73% (bootstrap over sources 57 to 93%); within-source split-half
matching ceiling on the same test folds 71% (a lower bound, since it uses half the plates). H11: label-
free methods gain at most 10 points. H12 (pre-named S3 versus U3): +31 points (29 to 33), supported. Line
pair (pre-named S1 versus U3): +5 (-1 to 11), not supported; the contrastive aligner, not pre-named for
this pair, reaches 49% against 29% uncorrected (exploratory). Laboratory and line together: +2 (-1 to 5),
not supported.
Conclusion as it now stands: a change of cell line costs at least as much as a change of laboratory, and
within a consortium that shares one protocol it costs clearly more; bridge-compound alignment removes most
of the laboratory loss on unseen compounds and part of the line loss only when the two lines were
profiled in one laboratory.

## Stage D pre-registration, part 1: guide-level knockouts (added 2026-10-18, before computing)

### D1. Is the transferable part of a knockout signature on-target biology or guide-specific?
Pilot CRISPR arm: 130 genes, 117 with two guides, each guide in one well per plate, four plates per line
and time point. Polished profiles, generic response removed per context (leave-one-out, as in A2).
Statistics at the guide level:
- Within-line cross-guide agreement: cosine between the two guides of the same gene in the same line (the
  on-target consistency ceiling), with the mismatched null over other genes' guides.
- Cross-line same-guide: guide g in A549 versus the same guide g in U2OS.
- Cross-line other-guide same-gene: guide g1 in A549 versus guide g2 of the same gene in U2OS.
Decision rule H16: if what transfers is on-target biology, cross-line other-guide-same-gene concordance
equals cross-line same-guide concordance (paired difference, 95% CI over genes includes zero); if what
transfers is guide-specific (cutting toxicity, off-target), same-guide exceeds other-guide. Reported for
96 h and 144 h, with and without restriction to genes expressed in both lines (HPA nTPM >= 1).
### D2. Copy number
DepMap 24Q4 gene-level copy number (OmicsCNGene) for A549 and U2OS (ACH ids from Model.csv), and
Chronos gene effect for the same lines. Exploratory: Spearman of cross-line knockout concordance with the
minimum copy number of the target locus across the two lines and with the mean gene effect; expectation
under the cutting-toxicity explanation: concordance rises with copy number regardless of expression.

D1 verdict (2026-10-19). Specific-part, polished, 234 guides (117 genes with two guides). Within-line
same-guide split-half ceiling 0.27 to 0.31; within-line other-guide same-gene 0.06 to 0.11; cross-line
same-guide 0.12 (96 h) and 0.12 (144 h), 0.17 for genes expressed in both lines; cross-line other-guide
same-gene 0.04 and 0.03 (0.07 and 0.01 for expressed genes), 8 to 12% beyond chance (chance 5%). H16:
same-guide exceeds other-guide by 0.09 to 0.13 (95% CIs exclude zero) in every subset. Verdict: the
knockout signal that reproduces and transfers is predominantly guide-specific; the gene-level on-target
component is small in this pilot, so the earlier statements about knockout transfer and about expressed
genes transferring better are reinterpreted as guide-level effects. This is consistent with the pilot
authors' own 7 to 17% sister-guide matching. The knockout arm is therefore not used for any claim about
gene biology until guide-specific effects (cutting toxicity, off-target) are modelled; D2 tests copy number.

## Stage D pre-registration, part 2: predicting the other line (added 2026-10-19, before computing)

### D3. Can a compound's HepG2 signature be predicted from its U2OS signature?
Data: EU-OPENSCREEN FMP U2OS and FMP HepG2 (same laboratory, 2,464 compounds, polished, named features),
with JUMP-Target-2 (11 laboratories, U2OS) and the pilot (A549, U2OS) as additional U2OS and A549 sources
for the 128 Target compounds present in EU-OS; features = named intersection of EU-OS and the Target-2
panel. Task: for a held-out compound (5 folds, scaffold-blocked), predict its HepG2 consensus from its
U2OS consensus; score by retrieval of the true HepG2 consensus among all held-out compounds' HepG2
consensuses (fraction p < 0.05 against the mismatched null; top-10), and by cosine to the truth, against
the HepG2 split-half ceiling.
Predictors, in order: P0 copy the U2OS signature (identity map); P1 the mean HepG2 signature of training
compounds (uninformative); P2 nearest training neighbour in U2OS space, returning its HepG2 signature
(k-NN transfer, k = 1 and 5); P3 ridge map U2OS -> HepG2 fitted on training compounds (alpha by inner
LOO); P4 reduced-rank (PLS) map, 20 components; P5 a two-layer MLP (256 hidden, dropout 0.1) trained on
training compounds, Apple MPS, 50 epochs, early stopping on an inner validation fold.
Uncertainty: for each held-out compound, the disagreement between the U2OS signatures from different
sources (JUMP laboratories, FMP, pilot; available for the 128 Target compounds) and the k-NN neighbour
distance are tested as predictors of the prediction's cosine error (Spearman); split-conformal intervals
on the cosine-to-truth are calibrated on training folds and their coverage reported on held-out folds.
Decision rules. H17: at least one learned predictor (P2 to P5) beats P0 and P1 on retrieval (paired
difference of the matching indicator, 95% CI over compounds excludes zero). H18: the k-NN distance or
the source disagreement ranks errors (Spearman with cosine-to-truth, 95% CI excludes zero). H19 (reported):
the gap between the best predictor and the HepG2 ceiling, and whether it is smaller for compounds whose
U2OS signature is strong (replicate ceiling >= 0.2) than for weak ones.

D2 verdict (2026-10-19). DepMap 24Q4, A549 = ACH-000681, U2OS = ACH-000364. Same-guide cross-line
concordance at 96 h is unrelated to the minimum copy number of the target locus (Spearman -0.07, p = 0.44,
n = 124) and to mean Chronos gene effect (-0.02, p = 0.85); other-guide concordance is weakly related to
gene effect (-0.19, p = 0.045). Knockouts of genes essential in both lines (effect < -0.5) transfer much
better than the rest (same-guide cosine 0.27 vs 0.12). Reading: copy-number cutting toxicity does not
explain guide-level transfer; what transfers for knockouts, as for compounds, is the proliferation-arrest
response, and the guide-specific part on top of it remains unexplained.

D3 verdict (2026-10-19, full run, 5 scaffold-blocked folds, 2,444 compounds). HepG2 split-half ceiling:
matching 71%, cosine 0.50. Held-out compounds, matching beyond chance: copy the U2OS signature 21%; mean
HepG2 profile 5%; 1-NN 28%; 5-NN 30%; ridge 30%; PLS 28%; MLP 35% (44% for compounds with a strong U2OS
signature). H17 supported: MLP minus identity +15 points (13 to 17), minus mean +30 (28 to 32). H18
supported: the nearest-neighbour distance in U2OS space ranks the MLP's errors (Spearman 0.56, 0.53 to
0.59); the disagreement among U2OS sources, available for 127 Target compounds, also does (0.30, 0.13 to
0.46); strong U2OS signatures are predicted better (-0.55). Split-conformal lower bounds on cosine-to-
truth at the 90% level cover 91% on held-out compounds overall and 88, 93 and 91% within distance
terciles. H19: the best predictor reaches half of the ceiling (35% of 71%); the gap is smaller for
strong U2OS signatures (44%).
Sensitivity (C9.21): with the unselected pilot feature variant (5,672 features, no selection step), the
polished compound results are 33% (24 h) and 31% (48 h) matching against 38% and 34% with the authors'
selected set; count-residualised 12 to 16%; conclusions unchanged.

## Stage D pre-registration, part 3: a line the model never saw (added 2026-10-19, before computing)

### D4. Zero-shot cell line
The internship's target is a model that predicts a perturbation's signature in a line it never saw
perturbed, from that line's basal state. A first, deliberately simple test with the data at hand:
contexts are FMP U2OS -> FMP HepG2 (EU-OS, 2,444 compounds, same laboratory) and pilot U2OS -> pilot
A549 (260 compounds, same laboratory), in the named-feature intersection of EU-OS, the Target-2 panel and
the pilot, polished. The target line is described by its basal DMSO profile relative to U2OS in the same
laboratory: the vector of mean DMSO-well differences (HepG2 minus U2OS at FMP; A549 minus U2OS in the
pilot), which needs no perturbation data from the target line.
Model M1: a network that takes the U2OS signature and the target-line descriptor and outputs the target-
line signature, trained on the EU-OS pairs only, then applied zero-shot to the pilot's A549 (descriptor
from the pilot's DMSO wells). Comparators on the same A549 compounds: copy the U2OS signature; the
EU-OS-trained network applied with the HepG2 descriptor (wrong context); a network trained on the pilot's
own A549 pairs with scaffold-blocked folds (the in-context upper reference); the A549 split-half ceiling.
Decision rule H20: M1 beats copying on A549 retrieval (paired difference of the matching indicator, 95%
CI over compounds excludes zero). H21 (reported): the gap between zero-shot and in-context training, which
is the size of the problem the internship addresses. With a single training line this test is expected to
be weak; it is run to establish the gap honestly, not to claim a solution.

D4 verdict (2026-10-19). 452 shared named features, 2,444 EU-OS pairs for training, 256 pilot A549 pairs
for testing; cosine between the HepG2 and A549 basal descriptors 0.16. A549 held-out matching: copy the
U2OS signature 31%; zero-shot network with the A549 descriptor 11%; the same network with the wrong
(HepG2) descriptor 12%; joint few-shot (EU-OS pairs plus the pilot's training folds) 29%; in-context
network trained on the pilot's own A549 pairs 34%; A549 split-half ceiling 86%. H20 not supported:
zero-shot is 20 points below copying (95% CI -26 to -14), and the descriptor is ignored. Even in-context
training on about 200 compounds does not beat copying (+3, -4 to 10), whereas on 2,444 EU-OS compounds
the same network gained +15. Reading: the line-specific map is learnable only with thousands of paired
compounds per line pair, and nothing learned on one line pair transfers to another line through a basal
descriptor. This is the size of the problem the internship addresses, and the data requirement it implies
(several lines, thousands of compounds each, one laboratory or bridge-aligned laboratories).

C12 (2026-10-19, sensitivity analyses promised in C9.17 and C9.20). Dye-anomaly channels: dropping
every Mitotracker-channel feature at 48 h (774 features left) gives 29% cross-line matching against 34%
with all features; dropping AGP-channel features at 24 h gives 37% against 38%. Conclusions unchanged;
the anomaly-free-plate analysis (36%) and the channel-free analysis bracket the headline. Curated
mechanism classes: 504 of 520 compound rows carry a Drug Repurposing Hub MoA, but the 302 Target
compounds spread over so many mechanisms that no MoA class has ten members (largest: calcium channel
blockers 7, cyclooxygenase inhibitors 6, neither transferring). The target-family keyword classes remain
the only usable grouping for the pilot and are labelled as such.

D5 (2026-10-19, decomposition of the HepG2 prediction gain; scripts/34). Network minus copying on held-out
compounds: by HepG2 relative cell count tercile, low count (toxic) 59% vs 36% (+23), mid 27% vs 16% (+11),
high count 22% vs 10% (+12); with the HepG2 generic response removed from predictions and truths 31% vs
22% (+9); with every HepG2 feature regressed on cell count within plate (and the network trained on those
residuals) 24% vs 16% (+8); reference 36% vs 21% (+16). Reading: toxic compounds are predicted best, but the
gain over copying survives count stratification, generic removal and count residualisation, so the network
learns more than the toxicity axis and the generic response.

## E1 (2026-10-19): second independent review and planned fixes (recorded before recomputing)

A second reviewer audited the corrected project. Findings accepted, with the fix pre-specified:
1. Position confound remains dominant in the pilot and EU-OS (residual 0.17 to 0.22 against signals of
   0.13 to 0.23); the all-well median polish subtracts a shared, partly real component in shared-layout
   comparisons and denoises the cross-source arm, so the two arms are biased in opposite directions by
   more than the claimed difference. Fix: polish estimated from control (DMSO) wells only; a position-
   structured null (same row or column mismatches versus far mismatches); calibration on the four deep
   JUMP sources (within-source split half, fixed layout, against cross-source, different layouts, before
   and after each polish). Ordering claims are suspended until this is done.
2. The pilot DMSO diagnostic and the local-median claim were not produced by any script. Fix:
   scripts/07_position_diagnostics.py writes them to results/tables/position_diagnostics.csv.
3. Spearman-Brown was claimed and not implemented (the earlier patch had not applied). Fix: implemented
   in cc.noise_corrected (brown=True) with a test; all noise-corrected values recomputed; the simulator's
   S1 bias re-measured.
4. "73% at ceiling 71%" compared different spaces and candidate pools. Fix: ceilings computed inside each
   method's representation, per source pair, Spearman-Brown corrected, range reported; one matching
   criterion across the project (rank <= ceil(0.05 n), realised chance printed) with a pooled candidate
   set for the harmonisation benchmark.
5. Guide-level knockout story is not separable from the same-well artefact. Fix: position-structured
   null at the guide level; otherwise demoted to "not identifiable with this layout".
6. Conformal procedure circular and bound near zero. Fix: calibration on a scaffold-blocked fold never
   used for fitting, the bound printed next to the coverage, and a compound-specific nonconformity score
   (cosine error scaled by k-NN distance).
7. Predictor controls missing. Fix: shuffled-pairing refit; position-only predictor (row and column
   effects from training compounds); mismatched-pair cosine of predictions reported; subset ceiling for
   strong signatures; best predictor pre-named (the network) rather than chosen on the test metric;
   retrieval among held-out compounds as pre-specified.
8. EU-OS: no noise-corrected E_site; U2OS is the least reliable context; sites share one plate map.
   Fix: noise-corrected and depth-matched E_site and E_line on the same compounds; reframed as "line
   versus site within one consortium using one plate map".
9. Depth mismatch (4 pilot plates versus 21 to 25 per deep source). Fix: JUMP sources subsampled to 4
   plates and the pilot's compounds for every cross-arm statement.
10. Multiplicativity untested. Fix: paired bootstrap of nc_both minus nc_site x nc_line on a common
    compound set after de-biasing by the simulator-measured factor; wording "consistent with".
11. Zero-shot descriptor was a constant column. Fix: multi-context design with EU-OS's four HepG2 sites
    (train on three, hold one out), plus an in-domain control.
12. Simulator: S5 tautological (orthogonal mixing undone by Procrustes by construction); S1 bias not
    propagated; no compound-position structure; i.i.d. features. Fix: non-linear lab effect (per-feature
    monotone warp), correlated features, fixed-layout scenario with compound-position confounding, and
    the measured bias stated with every noise-corrected number.
13. Numerical errors in README (ridge chance 0.0066 not 0.024, so ridge exceeds chance 1.5x; CRISPR 144 h
    17.7% not 20%; chance levels misplaced; Harmony values raw versus polished; sphering eps chosen post hoc;
    different compound subsets after the floor). Fix: corrected, and the sphering regulariser pre-named at
    eps = 0.1 for any comparison.

## E2 (2026-10-19): verdicts after the second review's fixes (control-only polish, one criterion)

Position diagnostics (scripts/07, results/tables/position_diagnostics.csv). Pilot DMSO same-position
cross-line cosine: raw 0.241, all-well polish 0.169, control-only polish 0.091, all-well plus local 5x5
0.174; within A549 plate halves 0.600 / 0.494 / 0.257 / 0.521. Compounds: near-position mismatches
(same row or column) against far mismatches 0.078 vs 0.012 raw, 0.032 vs 0.010 after control polish.
JUMP deep sources: within-source split half (fixed layout) 0.846 raw, 0.814 all-well, 0.713 control-only;
between sources (different layouts) 0.388 raw, 0.511 all-well (the all-well polish subtracts compound-
correlated row and column content and thereby denoises an arm it should not touch), 0.386 control-only
(unchanged, as it must be). Decision: control-only polish is the primary correction (ADR-004 revised);
the all-well polish is reported as a sensitivity. Its cost: estimates from four control wells per row are
noisy, so within-source ceilings fall (JUMP 0.67 to 0.35) and every noise-corrected value is less
precise; the floor drops 24 to 35 of 227 compounds (reported).
Stage A (control polish): compounds 37% (24 h) and 35% (48 h) match (chance 5%), cosine 0.19;
count-matched 32% and 27%; count-residualised 14% and 13%; activity Spearman 0.72, partial on count
0.48 to 0.61. CRISPR gene level 15% and 14%. Target expression: Spearman 0.15 (p = 0.02) and 0.20
(p = 0.002) at 24 and 48 h; dichotomised not significant. Mechanism ordering unchanged.
Site versus line (control polish). Full depth: S_site 0.13 (without source_9 0.17), S_line 0.21, both
0.045; matching site 31%, line 36%; paired difference line minus site +0.03 (0.01 to 0.06), without
source_9 -0.01 (-0.03 to 0.03); bootstrap over sources 0.08 to 0.21. Depth-matched (4 plates per source,
same 227 compounds): S_site 0.07, line 0.21; matching 27% vs 36%; difference +0.06 (0.03 to 0.09),
without source_9 +0.02 (0.002 to 0.07). Under the all-well polish (C11) the sign was the opposite.
Verdict: the ordering of the laboratory and cell-line effects is not determined by these data; what is
robust is that each change removes most of the signal (both arms at 26 to 36% matching against
within-context ceilings), and that both together remove more: noise-corrected 0.10 against 0.26 and
0.40, consistent with multiplicative composition (paired difference from the product +0.007, -0.02 to
0.04; from the minimum -0.09, -0.12 to -0.05, so the minimum model is rejected).
EU-OS (control polish, column effects not identifiable because DMSO occupies only columns 23 and 24):
identity matching line 11% vs site 26% (raw 15% vs 26%; all-well 17% vs 41%); cosines are not
comparable across polish modes. The sites share one plate map and E_site concordance sits at the within-
site ceiling, so EU-OS speaks to "line versus site inside one consortium with one plate set" only; by
identity matching the line change costs more than the site change in every polish mode.
Guide level (control polish): same guide 0.13, other guide 0.02 to 0.04, near-position mismatches 0.02,
far mismatches 0.00; H16 difference 0.10 to 0.14 with CIs above zero. The guide-specific transfer is not
explained by residual position structure (0.02) and stands.
Prediction (control polish, criterion rank <= 21 of about 407, chance 5.2%): copy 16%, mean 5%, 1-NN 44%,
5-NN 41%, ridge 34%, PLS 30%, network 43%, position-only 12%, shuffled pairs 5%; HepG2 split-half ceiling
on the same held-out sets 52% (55% strong subset). Network minus copy +27 (25 to 29), minus ridge +8 (7 to
10), minus position-only +31, minus shuffled +38. A nearest neighbour in U2OS space is as good as the
network: the learnable map is largely "look up the most similar bridge compound". Conformal, calibrated
on a scaffold-blocked fold the predictor never saw, compound-specific score: coverage 89% at the 90%
level; median lower bound on cosine 0.57 (IQR 0.38 to 0.68); by distance tercile 0.71, 0.58, 0.27 with
coverage 85, 88, 94%.
Multi-context zero-shot (four HepG2 sites, train on three, hold one out): copy 13 to 15%, zero-shot
21 to 25%, in-context 42 to 57%; the four descriptors are nearly identical (HepG2 everywhere), so the
descriptor cannot be tested there (own minus wrong -3 to +1 points). Pilot A549 as a new line and a new
data set: copy 34%, zero-shot 8%. Verdict: cross-site transfer of a learned map within one line works
partly; transfer to a new line through a basal descriptor is untested by the available designs and
fails across the data-set boundary.
Simulator additions: S6 (compound-position confounded layout, structured artefact): raw 0.68, all-well
polish 0.48, control polish 0.61 against a planted 0.5 (noise-corrected 0.77 / 0.61 / 0.74, bias factor
about 1.18 from S1); the all-well polish lands nearer the planted value in this scenario, so over-removal
by compound structure is not reproduced there; the real-data JUMP calibration above is the decisive
evidence for preferring the control-only polish. S7 (monotone warp plus mixing): identity matching is
insensitive to a monotone warp, so the simulated laboratory effect remains milder than the real one.
Harmonisation (control polish, one criterion, ceilings per fold on held-out compounds): none 33%, Harmony
36%, sphering (pre-named eps 0.1) 41%, Procrustes 41%, contrastive 77% (bootstrap over laboratories 62
to 96%); ceiling in raw features 59% (median over sources), in the aligner's own space 98% (0.84 to 1.00
over sources). H12 pre-named: contrastive minus Harmony +41 (38 to 44); line pair, Procrustes minus
Harmony +9 (2 to 15); both changed, +2 (-1 to 4). Simulator with Spearman-Brown implemented: planted 0.3,
0.6, 0.9 recovered as 0.30, 0.59, 0.87 (C9.7 now genuinely fixed; the earlier 1.18 factor was the
uncorrected statistic).

E3 (2026-10-19). A line descriptor from basal expression (HPA, DepMap) cannot be tested with the public
data: a leave-one-line-out design needs at least two distinct target lines in training, and the available
paired sets provide HepG2 (EU-OS, 2,444 compounds) and A549 (pilot, 256 compounds) only, in different
laboratories and data sets. With one training line the descriptor is a constant and unidentifiable
(E1.11). Recorded as the first data requirement of the internship: a third and fourth line paired with
U2OS in one laboratory on the same compound set. Harmonisation benchmark re-run with JUMP sources
subsampled to four plates (--depth-matched) to match the pilot's depth; results appended when available.
Depth-matched harmonisation (JUMP sources subsampled to four plates): none 29%, Harmony 32%, sphering
(pre-named) 34%, Procrustes 39%, contrastive 74% (bootstrap over laboratories 58 to 91%; ceiling in its own
space 95%); pre-named gain +41 (38 to 45). Line pair unchanged (30% to 45% Procrustes, 73% contrastive);
both changed 14% to 21%. The full-depth numbers stand.

E4 (2026-10-19, third independent review). Findings that changed numbers or claims, and what was done:
1. The contrastive line-pair result (73% on pilot A549 vs U2OS) was measured on a pair that shares one
   plate layout, and the aligner had never been tested for layout leakage. Added a control: DMSO wells
   are encoded by the trained encoders (never trained on) and same-position DMSO wells in the two lines
   are matched in the 64-d space and in the corrected features. Result (depth-matched, control polish):
   64% matched, median cosine 0.40 in the aligned space against 25%, 0.11 in features. The aligner
   amplifies the artefact; the shared-layout line number is reported as an upper bound only. On the eleven
   A549-to-JUMP pairs with different layouts: 19 to 27% aligned against 12 to 22% uncorrected (source_9
   excluded: 63% from 5%, a source whose own replicates do not agree). Claim revised: the bridge recovers
   a few points of the line loss, not most of it.
2. The method rows in `scripts/23` still used the empirical-p criterion while the ceilings used the rank
   rule. Both now use `match_rule` (ADR-011). In re-implementing this, a first version let DMSO wells into
   the contrastive training set and contrastive fell to 50%; DMSO is now encoded but excluded from
   training and from the compound id list; final depth-matched numbers: none 31%, Harmony 34%, sphering
   36%, Procrustes 42%, contrastive 76% (58 to 91% over laboratories); ceiling 93% own space (78 to 97),
   56% raw features; gain +42 (39 to 45); line pair 38% to 82% (upper bound, see 1); both 17% to 27%.
3. Paper macros read full-depth harmonisation tables while the text claimed depth-matched: now depth4.
4. Essentiality result (0.27 vs 0.12) rested on seven genes with no interval: table written with CIs
   (0.10 to 0.34 against 0.09 to 0.15).
5. Text errors fixed: zero-shot copy 13 to 16%; mechanism counts given with their time point (ion channel
   9 of 25 at 48 h, not 6); multiplicativity numbers from the depth-matched table (+0.02, -0.09); "ridge
   retrieves at chance" replaced by 4 to 12% against 5%; essentiality n stated; artefact table split;
   proposal dated 19 October with the Avité arXiv id; laboratory pairs stated as scored in both directions.
Done next (E5): the cross-layout DMSO control, see E5.

E5 (2026-10-19, post-hoc, specified after the third review). Two additions.
1. A layout-free line effect (`scripts/26`): pilot U2OS vs each JUMP laboratory (laboratory change)
   against pilot A549 vs the same laboratories (laboratory and line change), paired per compound and
   laboratory, scaffold-blocked bootstrap and bootstrap over laboratories, with and without source_9.
   The two marginal fractions (26% and 17%) were visible in the benchmark output before the analysis was
   specified; the paired statistics and intervals were not. Decision rule: if the fraction kept across the
   line (lab-and-line over lab-only) lies within 0.15 of the shared-layout pilot estimate (line matching
   over the within-line ceiling), the pilot estimate is taken as not layout-driven. Result: 0.67 against
   0.60; paired difference -8.5 points (-11 to -5). Passed. Noise-corrected cosine (ceiling-divided, from
   `scripts/22`): kept 0.39 against 0.39 on the pilot pair; paired difference -0.15 (-0.19 to -0.11).
2. The DMSO same-position control extended to the different-layout pairs (pilot vs each JUMP source), in
   features and in the aligned space; expected at chance. Result (depth-matched, 22 pairs): features 9%
   matched (chance 6%), cosine -0.01; aligned 11%, cosine 0.07. Passed: the aligner learns layout only
   where a layout is shared.

E6 (2026-10-19). Count residualisation corrected (ADR-015). The inline residualisation in `scripts/02`
(C9.4) and `scripts/34` subtracted slope times the full count and so left a plate-wide constant vector in
every well; it was found when the same code applied to the Target-2 arms raised cosines while matching
fell. Replaced by `cc.count_residualise` (slope times count minus the plate's control count; tested).
Changed numbers: pilot compounds after residualisation 34% (24 h) and 32% (48 h), from 13 to 14%;
knockouts 18% at both time points, from 9 to 10%; prediction decomposition unchanged (network gain 0.37
against 0.39 reference). Changed claim: "mostly proliferation-related morphology" is withdrawn; the
cross-line transfer of a third of compounds is not the morphology of cell loss. Layout-free design with
the corrected residualisation: a line change keeps 0.38 of the noise-corrected signal (0.39 without);
shared-layout pilot pair 0.42 (0.39 without). `scripts/22 --count-residualised` and `scripts/21`
(count proxy from the object number of the raw Target-2 profiles, all 11 sources) added; Makefile
updated.
