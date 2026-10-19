# Internship proposal (draft 3, 19 October 2026): predicting what a cell line does to a perturbation's phenotype

Matin Gerami, M1 GENIOMHE-AI, Université Paris-Saclay. For Auguste Genovesio, Computational Bioimaging
and Bioinformatics, IBENS. Numbers from a repository (`morphology-transfer`) with pre-registered hypotheses, dated amendments, and
three independent strict reviews whose corrections were applied.

## The question

JUMP-CP profiles 116,000 compounds and 16,000 genes in one osteosarcoma line, and your Communications
Biology paper names that single line as its first limitation. When a perturbation changes how U2OS cells
look, how much of the change belongs to the perturbation and how much to the cell, how does that compare
with the change of laboratory that any reuse of the atlas also implies, and can the cell-specific part be
predicted?

## What I measured before writing to you

Same compounds, same named CellProfiler features, one statistic (a perturbation matches across two contexts
when its true counterpart ranks within the top 5% of candidates), everything against replicate ceilings,
after a plate-position correction estimated from control wells and calibrated on data where layouts are
known to differ. Three independent strict reviews; every finding and fix is in the repository.

1. **Inside one laboratory, a third of compounds keep their signature across a cell-line change** (37% at
   24 h, 35% at 48 h; chance 5%), and that is not the morphology of cell loss (34% and 32% after removing each feature's
   within-plate dependence on cell count; the count-matched subset gives the same). Tubulin and kinase inhibitors transfer; receptor ligands do not.
2. **A laboratory change removes a comparable share** (27% vs 36% matching on the same 227 compounds,
   laboratories subsampled to the pilot's depth). Which loss is larger changes sign between defensible
   corrections, so I do not claim an ordering; the two losses compose multiplicatively. Where no plate
   position is shared at all (the pilot's two lines each against the JUMP laboratories), a line change
   keeps 0.67 of what survives a laboratory change, against 0.60 of the ceiling on the shared-layout
   pair, so the line estimate is not a layout artefact.
3. **Across public datasets identity is near chance, activity survives** (8 to 13% vs Spearman 0.43 to
   0.49), and a scaffold-blocked linear map matches 4 to 12% against 5% chance.
4. **A bridge plate removes most of the laboratory loss on unseen compounds.** Contrastive alignment on
   bridge compounds: 31% to 76% across eleven laboratories (within-lab ceiling 93% in its own space; Harmony
   34%). Across a line change it gains a few points where plate layouts differ (12 to 22% to 19 to 27%),
   and where the two lines share a layout it amplifies the layout artefact (a DMSO-position control I
   added after the third review), so the line loss is not a bridge problem.
5. **The other line is predictable from this one, with calibrated confidence, and a nearest neighbour does
   as well as a network.** U2OS to HepG2, 2,036 held-out compounds: copying 16%, nearest neighbour 44%,
   network 43%, ceiling 52%; position-only and shuffled-pair controls 12% and 5%; conformal bound median
   0.57 with 89% coverage. Across HepG2 sites a map trained on three transfers to the fourth; to a new line
   in a new data set it does not (8% vs 34%), and no basal descriptor has yet been shown to carry a line
   change. That is the gap.
6. **Knockout transfer is reagent-specific** (same guide 0.13, other guide of the same gene 0.02, position
   null 0.02; copy number irrelevant; essential genes twice as transferable).

## The proposed internship (April to September 2027)

**Aim.** Learn the map from (perturbation, source context, target context) to the target-context phenotype
in the bridge-aligned space, and know when the map is guessing.

- **Model.** Extend your conditional neural optimal transport (Avité et al. 2026, arXiv:2608.14293) by a context axis: the
  transport from the target line's DMSO distribution to its perturbed distribution is conditioned on the
  perturbation (fingerprint; ESM-2 for genes) and on the target context (its DMSO embedding and basal
  expression), trained leave-one-line-out across U2OS, A549, HepG2 and HUVEC in the aligned space, with
  the lab's image decoders for inspection. Baselines, ceilings and the position-corrected benchmark exist.
- **Uncertainty.** Disagreement between source lines plus split-conformal calibration on held-out
  compounds, with coverage tested on the held-out line.
- **Biology.** Separate the count-dependent and count-independent parts of transfer; guide-level
  knockout analysis with copy number (DepMap) as covariate; mechanism classes from curated annotations.
- **Validation.** One Cell Painting plate at BioPhenics (Institut Curie): compounds predicted to transfer
  and not to transfer, in a line the model never saw, powered on the measured base rates.

**Why this lab.** It extends your newest model by the axis your paper lists next, it uses your
preprocessing and your position on baselines and on what representations really learn, and the result
bears on PhenoSeeker and on reusing JUMP for partner cell models. **Why me.** The framework is built,
tested and public, it survived an adversarial review, and I built the same for transcriptomic
perturbation responses in the Virtual Cell Challenge.
