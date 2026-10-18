# Status after Stage B (18 Oct 2026) and plan for Stage C

Stage A and Stage B are complete; results in README.md, rules and verdicts in prereg/PREREGISTRATION.md
(sections B1 to B8). Scripts: 00 to 03 (Stage A), 10 to 12 (Stage B). All data under data/raw with manifest.

## Main findings to carry into the Genovesio proposal
1. Within one laboratory, perturbation signatures partly survive a change of cell line (pilot: half of
   compounds, 63% of knockouts after generic removal).
2. The laboratory effect exceeds the cell-line effect (JUMP source pairs 0.21 vs pilot cross-line 0.32,
   same 227 compounds), even after Harmony.
3. Across public datasets compound identity is near chance; activity transfers (Spearman 0.43 to 0.49;
   79% reproducibility overlap); linear maps and structure baselines fail at chance.
4. Target expression in both lines does not predict transfer (pilot).

## Stage C candidates (pre-register before running)
- Harmonisation benchmark: a method must at least reach the within-JUMP site concordance (48% RSA
  match, 37% top-10) when applied across datasets. Train alignment on the 302 Target compounds present
  everywhere, evaluate on held-out shared compounds (scaffold-blocked).
- Methods to compare: (a) per-dataset PCA + Procrustes on shared compounds; (b) CCA; (c) contrastive
  alignment (small MLP per dataset, InfoNCE on matched compounds, trained on Target compounds only);
  (d) context-conditioned transport in a shared space (the Genovesio-style extension).
- Transferable quantities first: activity (replicate ceiling / norm) and MoA class prediction across
  datasets, with conformal prediction sets calibrated on one dataset and tested on another.
- Add EU-OS HepG2 (cpg0036, Zenodo 13309566) as a fourth context once the harmoniser exists.
- Open question from Stage A: why target expression does not matter; test copy-number and essentiality
  (DepMap) for the knockouts.
