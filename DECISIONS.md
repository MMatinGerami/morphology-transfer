# Design decisions (ADR style)

ADR-001 (2026-10-18). Unit of analysis is the perturbation; wells and plates are replicates. Confidence
intervals by bootstrap over perturbations, blocked by Bemis-Murcko scaffold for compounds; laboratory-
level claims additionally bootstrapped over laboratories. Rationale: near-identical molecules and wells
of one plate are not independent.

ADR-002 (2026-10-18). Cosine on per-plate DMSO-standardised profiles as the primary similarity; every
comparison uses the same statistic against its own mismatched-pair null and replicate ceiling.
Rationale: scale-free, standard in the field, and the null absorbs any component shared by all compounds.

ADR-003 (2026-10-18). Identity matching beyond the mismatched null (p < 0.05, chance 5%) is the decisive
criterion wherever methods are compared; matched cosine is reported but never decisive. Rationale:
Harmony raised matched cosine to 0.69 while matching stayed flat (prereg C6).

ADR-004 (2026-10-18). Position artefacts are removed by per-plate row-and-column median polish, applied
to every context, and the residual is measured with DMSO wells and reported as a bound. Rationale: the
independent review (C9.1) showed shared layouts inflate shared-layout comparisons; a local median did
not reduce the residual further.

ADR-005 (2026-10-18). Split-half replicate ceilings are Spearman-Brown corrected before noise
correction; clipped fractions are reported. Rationale: cross-context cosines use all replicates.

ADR-006 (2026-10-18). The generic (context-wide) response is removed by a leave-one-out mean for
knockouts only. Rationale: for compound sets with many inactive members the centring turns inactive
compounds into "minus generic" and shifts the null (prereg A3).

ADR-007 (2026-10-18). Harmonisation is evaluated on held-out, scaffold-blocked compounds; supervised
methods see only bridge compounds; comparisons are pre-named (contrastive vs Harmony). Rationale: the
practical scenario is a bridge plate and new chemistry; post-hoc selection of the best method inflates
gains (C9.13).

ADR-008 (2026-10-19). Knockout claims are made at the guide level, with other-guide-same-gene as the
test of on-target biology. Rationale: D1 showed transfer is guide-specific.

ADR-009 (2026-10-19). Prediction of another line is scored by retrieval of the true signature among held-
out compounds, against copying the source signature and the mean profile, with conformal bounds whose
coverage is tested on held-out folds. Rationale: a predictor must beat the two trivial maps and say when
it is guessing.

ADR-010 (2026-10-19). The simulator shares no code with the statistics library; agreement is a test.

ADR-004 (revised 2026-10-19). Position effects are removed by per-plate row and column effects estimated
from control (DMSO) wells only. Rationale: the second review showed that medians over all wells subtract
compound-correlated content; on JUMP the control-only estimate leaves cross-layout comparisons unchanged
(0.388 to 0.386) where the all-well estimate inflated them (to 0.511), and it removes the pilot's same-
position DMSO artefact better (0.24 to 0.09 against 0.17). The all-well polish is kept as a sensitivity.
Cost: noisier ceilings. Where controls occupy too few columns (EU-OPENSCREEN), column effects are not
identifiable and this is stated.

ADR-011 (2026-10-19). One matching criterion everywhere: a perturbation matches across contexts when the
rank of its true counterpart among the candidate set is at most ceil(0.05 n); the realised chance level
(ceil(0.05 n) / n) is printed with every fraction. Rationale: the earlier p < 0.05 rule meant rank 1 or 2
of 57 in one table and rank 11 of 227 in another.

ADR-012 (2026-10-19). Ceilings for a method are computed in that method's own representation, per fold,
on held-out compounds only, with the range over sources reported. Rationale: a supervised projection can
exceed a raw-feature ceiling by denoising, so the raw ceiling does not bound it.

ADR-013 (2026-10-19). The ordering of the laboratory and cell-line effects is reported as undetermined
when it changes sign between defensible corrections (it did: all-well versus control-only polish). The
robust statements are the magnitudes of each loss and the composition of the two.

## ADR-014: the shared-layout line pair is an upper bound for any supervised aligner (2026-10-19)

A supervised aligner trained on bridge compounds can learn plate position when the paired contexts share
a layout. The DMSO-in-aligner-space control (same-position DMSO wells, never trained on, matched in the
aligned space) is now the required companion of every supervised line-change result; where it exceeds its
value in the corrected features, the line-change number is reported as an upper bound and the
different-layout pairs carry the claim.

## ADR-015: count residualisation is control-anchored and lives in the library (2026-10-19)

Every count residualisation uses `concordance.count_residualise`: per plate, the slope of each feature on
the cell-count proxy is fitted on all wells and slope times (count minus the plate's control median
count) is subtracted. The earlier inline form subtracted slope times the full count, which left a
plate-wide constant in every well, inflated cosine, collapsed identity matching (13% in the pilot) and
produced the withdrawn claim that cross-line transfer is mostly proliferation morphology. Corrected pilot
values: 34% and 32% at 24 and 48 h.
