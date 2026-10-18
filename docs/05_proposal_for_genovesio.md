# Internship proposal (draft 2, 18 October 2026): predicting what a cell line does to a perturbation's phenotype

Matin Gerami, M1 GENIOMHE-AI, Université Paris-Saclay. For Auguste Genovesio, Computational Bioimaging
and Bioinformatics, IBENS. Numbers from a public repository (`morphology-transfer`) with pre-registered
hypotheses, dated amendments, and an independent strict review whose corrections were applied.

## The question

JUMP-CP profiles 116,000 compounds and 16,000 genes in one osteosarcoma line, and your Communications
Biology paper names that single line as its first limitation. When a perturbation changes how U2OS cells
look, how much of the change belongs to the perturbation and how much to the cell, how does that compare
with the change of laboratory that any reuse of the atlas also implies, and can the cell-specific part be
predicted?

## What I measured before writing to you

Same compounds, same named CellProfiler features, same statistic (a perturbation matches across two
contexts when its signature is closer to itself than to any other perturbation, p < 0.05, chance 5%),
everything against replicate ceilings and after removing plate-position artefacts, which the review
showed inflate every shared-layout comparison.

1. **A change of cell line costs at least as much as a change of laboratory.** On 227 compounds: same lab,
   other line (JUMP pilot) 35% match, cosine 0.23; same line, other lab (11 JUMP laboratories) 43%, 0.26;
   both changes 0.09, the product of the two. In EU-OPENSCREEN (2,464 compounds), U2OS versus HepG2 in
   one laboratory 17% against HepG2 across four laboratories 41%.
2. **What transfers across lines is mostly antiproliferative morphology.** A third of the pilot compounds
   keep their signature across the line change; after regressing every feature on cell count, 13% do.
   Tubulin and kinase inhibitors transfer, receptor ligands do not. Knockouts of genes expressed in both
   lines transfer better than knockouts of unexpressed genes, which appears only after position
   correction.
3. **Across public datasets identity is near chance, activity survives** (8 to 13% versus Spearman 0.45 to
   0.49 of signature strength), and a scaffold-blocked linear map collapses to the mean profile.
4. **The line-specific part is predictable, with calibrated confidence.** Same laboratory, U2OS to HepG2,
   2,444 compounds, scaffold-blocked: a small network predicts the HepG2 signature of unseen compounds
   so that 35% retrieve themselves (copying the U2OS signature: 21%; ceiling 71%; 44% for strong
   signatures), the nearest-neighbour distance ranks its errors (Spearman 0.56), and conformal bounds
   cover at the nominal level. Knockout transfer, at the guide level, is guide-specific plus proliferation
   arrest, not target biology; copy number is irrelevant.
5. **The map does not yet generalise to a line never seen perturbed.** Trained on U2OS to HepG2 and
   applied to A549 through a basal descriptor, it falls to 11% against 31% for copying; with 200 paired
   A549 compounds it only matches copying. This is the gap: the line-specific map needs thousands of
   paired compounds per line and a representation of context that carries over between lines.
6. **A bridge plate removes the laboratory loss on unseen compounds, not the line loss.** Contrastive
   alignment trained on bridge compounds brings held-out compounds from 43% to 73% across laboratories
   (within-laboratory ceiling 71%; Harmony 42%), but only from 17% to 19% when laboratory and line change
   together. What is lost across lines behaves like biology to be predicted, not noise to be corrected.

## The proposed internship (April to September 2027)

**Aim.** Learn the map from (perturbation, source context, target context) to the target-context phenotype
in the bridge-aligned space, and know when the map is guessing.

- **Model.** Extend your conditional neural optimal transport (Avité et al. 2026) by a context axis: the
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
