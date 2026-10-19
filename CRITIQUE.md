# Red-team record

For each phase: the strongest objections a sceptical reviewer would raise, and for each whether it was
fixed (with evidence) or recorded as a limitation. Standing checklist, applied every phase: plate
position and layout; cell count and toxicity; batch, laboratory and year; dose and time; feature
selection that saw the data; base rates behind every fraction; chance level printed; independence of
wells, plates and sources; post-hoc selection of methods or comparisons; prior art stated rather than
"nobody has measured"; claims no larger than the data.

## Phase 1 (Stage A, pilot), 2026-10-18

1. "Your plate filter removes every CRISPR plate." True; corrected before any result (A1).
2. "Knockouts share a generic response that inflates everything." True; leave-one-out generic removal
   added (A2), null then centred on zero; not applied to compounds because inactive compounds become
   "minus generic" (A3).
3. "Fractions bootstrapped with the median are 0 or 1." True; fixed (A2, A3).
4. "ORFs are unusable." True by the authors' own replicability; never used for decisions.

## Phase 2 (Stages B and C), 2026-10-18

1. "The lab effect and the line effect were measured on different features." True; raw Target-2
   plates reprocessed with the pilot recipe, same 227 compounds and 589 named features (C1).
2. "Representational similarity is a weak statistic; near-chance could be the method." Validated on JUMP
   lab pairs with identical features (48% recovered) and with reproducible anchors only (B7, C2).
3. "Matched cosine rewards non-specific collapse." True: Harmony 0.69 cosine, 37% matching; criterion
   switched to identity matching (C6).
4. "Source_9 is a failed data set." True; kept as pre-specified and reported without (C9.5).

## Phase 3 (independent review), 2026-10-18

An external reviewer with no access to the author's reasoning listed 23 findings (prereg C9). The ones
that changed conclusions:

1. Well-position confound in every shared-layout comparison. Fixed by median polish and a DMSO
   diagnostic; residual 0.17 reported as a bound; the "laboratory costs more than line" ordering was an
   artefact and is withdrawn (C10, C11).
2. "Activity transfers" partly equals base rates; cell loss is the main carrier. Fixed: phi and partial
   correlations reported; features residualised on count; the README leads with toxicity (C10).
3. Noise correction without Spearman-Brown; clipped values hidden. Fixed (C9.7).
4. Dose "monotonic" and target-expression results selectively reported. Fixed (C9.8, C9.9).
5. Ridge alpha at the grid boundary. Grid extended; ridge equals the mean-profile baseline, reported as
   a collapse rather than impossibility (C9.12).
6. Post-hoc choice of the best method in H12; ceilings on different candidate sets. Fixed: pre-named
   comparisons, ceilings on the same test folds, bootstrap over sources (C9.13).
7. Contrastive aligner re-seeded every epoch and treated same-source replicates as negatives. Fixed.
8. Prior art implied absent. Fixed: Chandrasekaran 2024, Arevalo 2024, Way 2022, Haghighi 2022 cited;
   "nobody has measured" withdrawn.
Recorded as limitations: residual layout signal; curated Target chemistry; RxRx3 time point unknown;
dye anomalies handled by sensitivity rather than channel removal; keyword mechanism classes.

## Phase 4 (Stage D), 2026-10-19

1. "Knockout transfer could be target biology or guide artefact." Tested at the guide level: same guide
   transfers, other guide of the same gene does not; copy number irrelevant; essential genes transfer
   twice as well (D1, D2). Claims about target biology withdrawn.
2. "A learned map that beats copying may be learning the toxicity axis." Partly: strong-signature
   compounds are predicted better; the residual beyond copying (+15) is not decomposed by count. Open.
3. "Zero-shot failure may be the descriptor, not the problem." The wrong descriptor gives the same
   result, so the descriptor is ignored; the gap is stated as the data requirement, not as impossibility.
4. "Conformal coverage on a random half is trivially near nominal." Conditional coverage by distance
   tercile reported (88 to 93%); exchangeability across compounds assumed and stated.

## Phase 5 (simulator), 2026-10-19

1. "The statistics were never checked against known truth." Simulator added with planted transfer,
   position artefacts, cell count, generic response and laboratory mixing; noise-corrected cosine recovers
   planted transfer with a mild upward bias at high values, the null is calibrated, polish removes the
   structured part of a position artefact and not the per-well part, generic removal restores the planted
   value exactly.
2. "The simulator is too close to the statistics." It shares no code and plants multiplicative lab
   effects and additive artefacts that the statistics do not model.
3. Recorded: a toxicity axis alone inflates matched cosine but not identity in the simulator, whereas in
   the pilot count matching changed identity too; the real count effect is richer than one direction.

## Phase 6 (second independent review), 2026-10-19

The reviewer found 18 problems in the corrected project (prereg E1). The ones that changed conclusions:
1. The all-well median polish subtracted compound-correlated content and biased the two arms of the
   line-versus-laboratory comparison in opposite directions. Fixed by a control-well-only estimate,
   calibrated on JUMP (ADR-004 revised). The ordering claim is withdrawn: its sign depends on the
   correction (ADR-013).
2. The pilot position diagnostic had no code path; the local-median claim was unrun. Fixed: scripts/07
   writes every diagnostic to a table.
3. Spearman-Brown was claimed and not implemented. Fixed with a test; all noise-corrected values
   recomputed; the simulator's 1.18 bias is now stated with them.
4. "73% at ceiling 71%" compared different representations and candidate pools. Fixed: ceilings per
   fold in the method's own space on held-out compounds (ADR-012); one criterion (ADR-011).
5. Guide-level knockouts versus the same-well artefact. Tested with a position-structured null: near-
   position mismatches 0.02 against same-guide 0.13; the claim stands under the control polish.
6. Conformal circular and vacuous. Fixed: scaffold-blocked calibration fold, compound-specific score,
   bound printed (median 0.57, coverage 89%).
7. Predictor without controls. Fixed: shuffled pairings (5%, chance), position-only predictor (12%),
   mismatched cosines, subset ceiling, pre-named primary; and the honest observation that a nearest
   neighbour matches the network.
8. Zero-shot descriptor constant. Fixed with a four-context design; the descriptors turned out nearly
   identical across HepG2 sites, so the descriptor remains untested and the result is stated as such.
9. EU-OS: no site ceiling, least reliable U2OS arm, shared plate map, unidentifiable column effects.
   Reframed as "line versus site inside one consortium"; identity matching reported under three polish
   modes.
10. Depth mismatch. Fixed: JUMP sources subsampled to four plates for every cross-arm statement.
11. Multiplicativity untested. Fixed: paired tests against the product and the minimum.
12. Simulator S5 tautological. Replaced by S7 (warp plus mixing, low-rank features) and S6 (confounded
    layout); their limits recorded.
13. Numerical errors in README. Corrected in the rewrite.
Recorded as limitations: a nearest-neighbour map is as good as the network; the descriptor for a new
line is untested; the simulated laboratory effect is milder than the real one.

## Phase 7 (third independent review), 2026-10-19

1. "The aligner's 73% across the line change is measured on a shared-layout pair and could be layout."
   True. A DMSO-in-aligner-space control shows same-position DMSO wells match 64% in the aligned space
   against 25% in features: the aligner amplifies the artefact. The number is now an upper bound; on
   pairs with different layouts the gain across a line change is a few points (prereg E4.1).
2. "Method rows and ceilings used different criteria again." True; one rule everywhere now. The first
   re-implementation let DMSO into contrastive training and the result collapsed, which was caught by
   comparing with the previous run before any text was written (E4.2).
3. "The paper's harmonisation numbers were full-depth while the text said depth-matched." Fixed.
4. "Seven essential genes, no interval." Interval written; the claim keeps its 'twice' with n stated.
5. Numerical and wording errors (zero-shot copy range, mechanism counts without time point, ridge 'at
   chance', multiplicativity numbers from the wrong table). Fixed.
6. Self-raised after the review: "every line-change number comes from one shared-layout pair." Answered
   with a layout-free contrast (pilot U2OS vs JUMP laboratories against pilot A549 vs the same
   laboratories): a line change keeps 0.67 of what survives a laboratory change, against 0.60 of the
   ceiling on the pilot pair, so the headline line estimate is not layout-driven (prereg E5.1). The
   cross-layout DMSO control sits at chance in both spaces (E5.2).
Recorded as limitation: source_9 behaves as a learnable but non-replicating source under the aligner;
the layout-free line estimate is measured on top of a laboratory change.

## Phase 8 (self-review while extending the count analysis), 2026-10-19

1. Extending the count residualisation to the Target-2 arms produced cosines that rose while matching
   fell, the signature of a shared constant. The residualisation in `scripts/02` and `scripts/34`
   subtracted slope times the full count (the "add the intercept back" form), leaving slope times the
   plate's typical count in every well: a plate-wide vector shared by all compounds that inflates cosine
   and destroys identity. Replaced by one library function (`cc.count_residualise`, tested) that subtracts
   slope times (count minus the plate's control count). Pilot count-residualised matching moves from 13%
   to 32 to 34%; the claim "mostly proliferation-related morphology" was the artefact and is withdrawn.
   The count-matched subset (27 to 32%) had said so all along and was explained away.
2. The layout-free design (phase 7) after the corrected residualisation: a line change keeps 0.38 of the
   noise-corrected signal (0.39 without), so the line effect is neither layout nor cell count.
Lesson recorded: a correction that lowers a number is not thereby conservative; check that it did not
add structure (here, with the cosine-up-matching-down signature).
