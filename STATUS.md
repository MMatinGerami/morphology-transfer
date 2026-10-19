# STATUS

Last updated: 2026-10-19 (after the second review)

## Achieved

- Repository with locked environment (uv), ruff, pytest (23 tests: statistics library and ground-truth
  simulator), CI workflow, Makefile with stage targets, CITATION.cff, MIT licence.
- Public data for five contexts loaded into one well-level schema with per-plate DMSO standardisation
  and position polish: JUMP pilot (A549, U2OS), JUMP Target-2 plates (U2OS, 11 laboratories), LINCS
  (A549), RxRx3-core (HUVEC), EU-OPENSCREEN (U2OS, HepG2 at four sites); HPA expression; DepMap copy
  number and gene effect. Every download recorded in data/raw/MANIFEST.md.
- Pre-registered analyses (prereg/PREREGISTRATION.md, A1 to D4) with every amendment dated and the
  superseded numbers kept; an independent strict review recorded in full (C9) with each finding's fix.
- Stage A: cross-line transfer inside one laboratory, by mechanism, by cell count, by target expression.
- Stage B: cross-dataset transfer (identity versus activity), dose axis, ridge-map collapse.
- Stage C: site versus line on the same compounds and features; harmonisation benchmark on held-out
  compounds; EU-OPENSCREEN replication.
- Stage D: guide-level knockouts with copy number; U2OS-to-HepG2 prediction with calibrated uncertainty;
  zero-shot line test (the gap).
- Ground-truth simulator with scenarios for planted transfer, position artefacts, cell count, generic
  response and laboratory effects, scoring the project's statistics against known truth.
- Manuscript draft (paper/main.tex, builds with latexmk) whose 80 numbers are generated from the committed result tables by scripts/50_paper_numbers.py.

## Main findings (control-only position correction, one matching criterion)

- Inside one laboratory about a third of compounds keep their signature across a cell-line change
  (37% and 35% at 24 and 48 h), and that is not the morphology of cell loss (34% and 32% after a
  control-anchored count residualisation; the earlier 13% was a residualisation artefact, ADR-015); knockout transfer is
  reagent-specific (same guide 0.13, other guide 0.02 to 0.04, position null 0.02).
- A laboratory change and a cell-line change each remove most of the signal (27% and 36% matching on
  the same 227 compounds, depth-matched) and compose multiplicatively; which is larger is not determined
  (the sign flips between defensible corrections) and no ordering is claimed.
- Across public datasets compound identity is near chance (8 to 13%) while activity transfers
  (Spearman 0.43 to 0.49).
- Free of any shared plate position (pilot lines against the JUMP laboratories), a line change keeps 0.67
  of what survives a laboratory change (26% to 17% matched, -8.5 points, -11 to -5), against 0.60 of the
  ceiling on the shared-layout pilot pair: the headline line estimate is reproduced without layout.
- A bridge plate with a supervised contrastive aligner recovers a large part of the laboratory loss on
  held-out compounds (31% to 76% depth-matched, pre-named gain over Harmony +42, 39 to 45; bootstrap over laboratories
  58 to 91%), a few points across a line change where layouts differ (the shared-layout pilot pair is
  an upper bound: the aligner amplifies its layout artefact), and little when both change.
- A learned map, or a nearest neighbour, predicts the other line far better than copying (43 to 44% vs
  16%, ceiling 52%), beats position-only (12%) and shuffled-pair (5%) controls, and carries a scaffold-
  blocked conformal bound (median 0.57, coverage 89%). Across HepG2 sites a map trained on three sites
  transfers to the fourth (21 to 25% vs 13 to 15%); to a new line in a new data set it does not (8% vs
  34%), and the basal descriptor is untested by the available designs.

## Not achieved, or open

- No prospective wet-lab validation.
- A residual shared-layout signal (DMSO same-position cosine 0.09 after control-only polish) bounds the pilot and
  EU-OS numbers from above.
- The count-independent part of transfer is small and unexplained; the guide-specific part of knockout
  transfer is unexplained (not copy number).
- Dye-anomaly features are not removed channel-wise (plates kept); mechanism classes are keyword-based
  for the pilot (curated MoA only for LINCS).
- Only the Target chemistry (302 curated compounds) is shared by every context; library-wide transfer is
  measured in EU-OS and cross-dataset only.
- No model yet predicts a line never seen perturbed; that is the internship.
