# Profile: Auguste Genovesio and the Computational Bioimaging and Bioinformatics team (IBENS), as of 18 October 2026

Legend: [V] verified from a primary source; [I] inference; [U] could not be verified.

## 1. Who he is
- [V] Head of "Bio-imagerie Computationnelle et Bioinformatique", IBENS (ENS, PSL; CNRS UMR 8197 / Inserm U1024). DR INSERM. auguste.genovesio@ens.psl.eu.
  Sources: https://www.ibens.bio.ens.psl.eu/spip.php?rubrique47 , https://www.ibens.bio.ens.psl.eu/spip.php?article135
- [V] Maths/CS at UPMC; PhD computer vision 2005, Institut Pasteur Paris; Head of Image Mining Group, Institut Pasteur Korea (c. 2005-2010); Broad Institute (c. 2010-2013); ENS since 2013.
- [U] No link found to any startup he founded or advises.
- [I] Evolution: 2013-19 image-analysis tools + NGS bioinformatics; 2019-23 conditional GANs for "invisible" phenotypes, SSL for microscopy; 2023-26 three lines: (a) JUMP-CP-scale Cell Painting for compound selection/MoA; (b) diffusion / Schrödinger bridge / optimal transport generative models for phenotypes and dynamics; (c) critical benchmarking of microscopy foundation models.

## 2. Team (2026) [V]
| Person | Role | Topic |
|---|---|---|
| Clémence Réda | CR CNRS (new permanent) | drug repurposing via collaborative filtering, bandits, GRNs |
| Maxime Sanchez(-Renauld) | PhD 2023-, CIFRE Iktos | MoA identification by multimodal deep learning |
| Thomas Boyer | PhD 2023- | reconstructing cellular visual processes (Static2Dynamic) |
| Nicolas Bourriez | PhD | diffusion inversion, malaria, XFACTORS |
| Ivan Svatko | PhD (co-affil IRD MERIT) | foundation-model benchmark critique |
| Pierre Pauchet | PhD 2025- | generative model of active molecules conditioned on cell phenotype |
| Arnaud Aillaud | PhD 2025- | generative models for cell-interaction dynamics |
| Philippe Bouchet | Engineer | |
Graduated: Anis Bourou (2025), Ihab Bendidi (2025, now Valence Labs/Recursion), Ethan Cohen (2024, CIFRE Synsight/Iktos), Raphaël Bricout (2024).
M2 interns 2026: Frere, Perkovic, Leroy, Duran de Alba. 2025: Myara, Gravier, Pauchet, Avité.
KEY PATTERN [V]: nearly every PhD student first did an M2 internship in the team; several M2 projects became first-author papers (Myara: XFACTORS; Gravier: ICML 2026; Avité: ECCV BIC 2026; Castaño: CVPR CVDD 2025; Mahanta: Malaria J).
Positions page: no listed openings, spontaneous applications encouraged at all levels incl. M2. https://www.ibens.bio.ens.psl.eu/spip.php?article340

## 3. Publications 2023-2026 [V]
### 2026
1. Deep Learning for BioImaging: What Are We (Really) Learning? Svatko, Sanchez, Bendidi, Cottrell, Genovesio. ICML 2026. arXiv:2603.13377. Untrained random ViT/ResNets and pixel statistics match microscopy FMs on RxRx3-core, JUMP-CP, JUMP-MoA; nucleus-centroid graphs rival histology FMs on HEST-1k.
2. Multi-marginal temporal Schrödinger Bridge Matching from unpaired data. Gravier*, Boyer*, Genovesio. ICML 2026. arXiv:2510.01894.
3. Large scale compound selection guided by cell painting reveals activity cliffs and functional relationships. Sanchez et al., Calzone, Genovesio. Communications Biology 9:225, Jan 2026. doi:10.1038/s42003-025-09500-y. DINOv2-Giant features, per-plate whitening on DMSO + inverse-normal transform; 112,480 JUMP-CP compounds (U2OS); validated on 65 HTS assays; activity cliffs; MSigDB pathway convergence. Tool PhenoSeeker https://www.phenoseeker.bio.ens.psl.eu
4. Conditional Neural Optimal Transport for Predicting Cellular Phenotypes from Molecular Structure. Avité, Sanchez-Renauld, Bourriez, Genovesio. ECCV 2026 BIC workshop. arXiv:2608.14293. Molecule-conditioned neural OT (Monge gap) from DMSO to treated phenotype in 50-d autoencoded DINOv2 space; Morgan FP + RDKit beat MoLFormer and Uni-Mol2; molecular encoder is the bottleneck.
5. Detection of malaria infection from parasite-free blood smears. Bourriez*, Mahanta* ... Genovesio. Malaria Journal, July 2026. doi:10.1186/s12936-026-06047-z.
6. Static2Dynamic: Reconstructing videos of unobservable cellular, developmental, and disease processes. Boyer, Del Nery, Spassky, Genovesio. bioRxiv May 2026, doi:10.64898/2026.05.18.725860. "Pseudotime microscopy".
7. XFACTORS: Disentangled Information Bottleneck via Contrastive Supervision. Myara*, Bourriez*, Boyer* ... Genovesio. NeurIPS 2026 Interp4Discovery workshop. arXiv:2601.21688.
8. Spectral Collapse in Diffusion Inversion. Bourriez, Verine, Genovesio. arXiv:2602.13303.
9. Collaborations: eLife 2026 (Drosophila FLIM, Plaçais); Cancer Research 2026 (mesothelioma pharmacogenomics, middle author).
### 2025
10. Cross Modal Knowledge Distillation & Data Augmentation Recipe for Improving Transcriptomics Representations through Morphological Features. Bendidi ... Genovesio, Noutahi (Valence Labs). ICML 2025. arXiv:2505.21317.
11. Revealing Subtle Phenotypes in Small Microscopy Datasets Using Latent Diffusion Models. Bourou*, Castaño* ... CVPR 2025 CVDD workshop. arXiv:2502.09665.
12. DiffEx: Explaining a Classifier with Diffusion Models. arXiv:2502.09663.
13. DiViD: Disentangled Video Diffusion. Gheisari, Genovesio. ICCV 2025 workshop. arXiv:2507.13934.
### 2024
15. PhenDiff (MICCAI 2024). 16. ChAda-ViT (CVPR 2024). 17. Weakly supervised cross-modal learning in HCS (ISBI 2024). 18. Exploring SSL biases for microscopy (Biological Imaging 2024). 19. Super-resolution via regularized latent search (Biological Imaging 2024). 20. One Style is All you Need (WACV 2024). 21. GANs Conditioning Methods survey (arXiv:2408.15640).
### 2023
22. Revealing invisible cell phenotypes with conditional generative modeling. Lamiable* ... Kwon (Ksilink), Genovesio. Nature Communications 2023. doi:10.1038/s41467-023-42124-6. Phenexplain.
23. Cell painting transfer increases screening hit rate. Cohen et al. Biological Imaging 2023.
24. Transfer learning for versatile and training free HCS analyses. Corbe et al. Sci Rep 2023.
Caution: PubMed "Genovesio A" mixes in Aldo Genovesio (Rome, neurophysiology).

## 4. Code [V]
GitHub org biocompibens (SME, pySpacell, phenexplain, ALFA, livespin, BioPhenics_app). PhenoSeeker and Phenexplain web demos.

## 5. Grants / industry [V]
ANR SMMALA (ANR-23-CE19-0021, 2023-26, malaria smartphone diagnosis, Benin). ANR-24-CE19-3949 COMPURES [U details]. CIFRE theses with Synsight (acquired by Iktos, July 2024) and Iktos. Bendidi -> Valence Labs (Recursion). Collaborators: Elaine Del Nery (BioPhenics, Curie), Laurence Calzone (Curie), Nathalie Spassky (IBENS), Valérie Mezger, Plaçais/Preat (ESPCI), Cottrell/Argy (IRD), Ksilink, Iktos. No ERC, no PRAIRIE chair found. ICML 2026 reviewer.

## 6. Visibility
BME Paris seminar Nov 2024; ICLR 2026 LMRL talk; ICML 2026 (two papers); ECCV 2026 BIC. LinkedIn only.

## 7. His own stated questions [V]
- Lab page: "What phenotype ranges do these perturbations produce, and how are they related to each other and to their molecular sources? How do individual cells respond differently to the same perturbation?" Long-term: "link a graph of molecular regulation to a graph of morphological state transitions in the cell". https://www.ibens.bio.ens.psl.eu/spip.php?article328
- 2019 thesis proposal: visual pseudotime from static images (became Static2Dynamic 2026): he pursues ideas over 6+ years.
- ICML 2026: benchmarks reward low-level statistics; need pixel-statistics, untrained-encoder and cell-count baselines, calibration subtasks, biological-replicate upper bounds.
- Comms Bio 2026: future = generative model conditioned on phenotypic profiles; structure-to-phenotype model for novel compounds.

## What he cares about most in 2026
1. Cell Painting at JUMP-CP scale as a practical drug-discovery instrument (Comms Bio 2026, PhenoSeeker, Iktos CIFRE).
2. Predicting phenotype from chemical structure (and soon genetic perturbation) with transport/generative models, and inverting it (Avité 2026, Pauchet thesis).
3. Reconstructing unobservable dynamics from static snapshots (MMtSBM, Static2Dynamic, Boyer/Aillaud theses).
4. Scepticism about microscopy FMs; diagnostic benchmarks (ICML 2026, No Free Lunch).
5. Explainable disentangled generative models for subtle phenotypes (PhenDiff, DiffEx, XFACTORS).
6. Multimodal transcriptomics + morphology (Bendidi ICML 2025).
7. Field-deployable imaging for global health (SMMALA).
8. Real biological questions with nearby wet labs.

## Gaps his own papers name as future work
- Comms Bio 2026: JUMP-CP is U2OS only; structure-to-phenotype CLIP "not extensively evaluated as a selection tool"; need generative model conditioned on phenotypic profiles; CellProfiler vs deep-feature comparison confounded by normalisation.
- Avité 2026: molecular encoder bottleneck; extend conditioning to genetic perturbations; scaffold-level splits not tested; decoder back to image space.
- Static2Dynamic: single dominant process assumed; branching fates and rare events not captured; need stochasticity/uncertainty on future fates; biological validation of reconstructed dynamics.
- ICML 2026: cell-count/density confounds; benchmarks need calibration subtasks, QC, biological-replicate upper bounds; interpretable architectures combining spatial organisation with morphology.
- ICML 2025 cross-modal: weakly paired only; extend to Cell Painting + transcriptomics in JUMP-like settings.
