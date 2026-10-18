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
