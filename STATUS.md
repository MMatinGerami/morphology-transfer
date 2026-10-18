# STATUS

Last updated: 2026-10-19

## Achieved

- Repository with locked environment (uv), ruff, pytest (21 tests: statistics library and ground-truth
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

## Main findings (position-corrected)

- Inside one laboratory about a third of compounds and a fifth of knockouts keep their signature across a
  cell-line change; most of that is proliferation-related morphology (13% remain after regressing on cell
  count); knockout transfer is guide-specific.
- A cell-line change costs at least as much as a laboratory change on the same compounds and features
  (0.23 vs 0.26 cosine; 35% vs 43% matching), and clearly more within a consortium sharing one protocol
  (17% vs 41%); the two losses compound multiplicatively.
- Across public datasets compound identity is near chance (8 to 13%) while activity transfers
  (Spearman 0.45 to 0.49).
- Bridge-compound contrastive alignment recovers the laboratory loss on unseen compounds (43% to 73%,
  ceiling 71%; Harmony 42%) but not the line loss (17% to 19% when both change).
- A network trained on 2,444 compound pairs predicts the other line's signature better than copying
  (35% vs 21%, ceiling 71%) with errors ranked by nearest-neighbour distance and conformal coverage at the
  nominal level; the same model does not transfer to a line never seen (11% vs 31%), and 200 pairs are
  not enough.

## Not achieved, or open

- No prospective wet-lab validation.
- A residual shared-layout signal (DMSO same-position cosine 0.17 after polish) bounds the pilot and
  EU-OS numbers from above.
- The count-independent part of transfer is small and unexplained; the guide-specific part of knockout
  transfer is unexplained (not copy number).
- Dye-anomaly features are not removed channel-wise (plates kept); mechanism classes are keyword-based
  for the pilot (curated MoA only for LINCS).
- Only the Target chemistry (302 curated compounds) is shared by every context; library-wide transfer is
  measured in EU-OS and cross-dataset only.
- No model yet predicts a line never seen perturbed; that is the internship.
