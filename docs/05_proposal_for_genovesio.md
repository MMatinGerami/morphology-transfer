# Internship proposal (draft, 18 October 2026): predicting what a cell line does to a perturbation's phenotype

Matin Gerami, M1 GENIOMHE-AI, Université Paris-Saclay. For Auguste Genovesio, Computational Bioimaging
and Bioinformatics, IBENS. Two pages when compressed; the numbers below come from a public repository
built in October 2026 (`morphology-transfer`), with pre-registered hypotheses and dated amendments.

## The question

JUMP-CP profiles 116,000 compounds and 16,000 genes, in one osteosarcoma line. Your Communications
Biology paper uses it to pre-select compounds before screens and names the single cell line as its first
limitation. So: when a perturbation changes how U2OS cells look, how much of that change belongs to the
perturbation and how much to the cell? And can the part that belongs to the cell be predicted?

## What I measured before writing to you

All public data, all compounds matched by InChIKey connectivity layer, unit of analysis the compound,
intervals by scaffold-blocked bootstrap, every result reported after cell-count matching.

1. **Within one laboratory, a perturbation's signature partly survives a change of cell line.** In the JUMP
   pilot (same 302 compounds, 160 knockouts, 175 ORFs in A549 and U2OS), half of the compounds and, after
   removing the context-wide generic knockout response, 63% of knockouts retrieve their own signature in
   the other line beyond chance. Tubulin and kinase inhibitors transfer best, receptor ligands least.
   Signature strength transfers with rank correlation 0.86. Target expression in both lines does not
   predict which perturbations transfer.
2. **A laboratory change costs more than a cell-line change.** On the same 227 compounds and 589 named
   features: same lab, other line, cosine 0.35; same line, other lab (11 JUMP sources), 0.20; both, 0.10,
   which equals the product of the two. The same laboratory a year apart: 0.25.
3. **Across public datasets compound identity is nearly lost, activity survives.** JUMP (U2OS) vs LINCS
   (A549) vs RxRx3-core (HUVEC), 632 to 1,294 shared compounds: 8 to 13% match beyond chance, a scaffold-
   blocked ridge map retrieves at chance, while activity transfers with rank correlation 0.45 to 0.49.
4. **A bridge plate plus contrastive alignment removes most of the laboratory effect, not the line
   effect.** On compounds the aligner never saw: cross-laboratory matching rises from 34% to 71% (ceiling
   85%; Harmony 37%); across a cell-line change it rises from 37% to 52%; with both changes, from 15% to
   20%. What is lost across cell lines is biology, not measurement.

## The proposed internship (April to September 2027)

**Aim.** Learn the function that maps (perturbation, source cell context, target cell context) to the
target-context phenotype, in the aligned space above, and know when it is guessing.

- **Model.** Extend your conditional neural optimal transport (Avité et al. 2026) by a context axis: the
  transport from the target line's DMSO distribution to its perturbed distribution is conditioned on the
  perturbation (fingerprint, or ESM-2 for genes) and on the target context (its DMSO embedding and basal
  expression), trained leave-one-line-out on the four lines above, in the bridge-aligned space, with a
  decoder to images for inspection. The benchmark, the ceilings and the baselines already exist.
- **Uncertainty.** Disagreement between source lines plus split-conformal calibration on held-out
  compounds, tested for coverage on the held-out line, so that each predicted signature carries a
  confidence a chemist can act on.
- **Biology.** Why does target expression not predict transfer? Test copy number and essentiality
  (DepMap) for the knockouts, and promiscuity and physicochemistry for compounds.
- **Validation.** One Cell Painting plate at BioPhenics (Institut Curie): 20 compounds predicted to
  transfer and 20 predicted not to, in a line the model never saw.

**Why this lab.** It extends your newest model by the axis your paper lists next, it uses your
preprocessing and your stance on baselines, and the harmonisation result bears directly on PhenoSeeker
and on reusing JUMP for partner cell models. **Why me.** The framework (decomposition, ceilings,
leave-one-context-out, disagreement-based uncertainty, conformal coverage under shift) is built and public;
I built the same for transcriptomic perturbation responses in the Virtual Cell Challenge.
