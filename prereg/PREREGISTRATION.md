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
