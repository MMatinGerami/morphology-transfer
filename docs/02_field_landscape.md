# Field landscape: AI for image-based perturbation biology, 2025 to October 2026

Compiled 18 Oct 2026 from a research agent's verified sources plus direct checks in this session. Items marked [checked] were verified directly here (fetched page or computed from downloaded metadata).

## 1. The field's own roadmap
- Serrano et al., "Progress and new challenges in image-based profiling", Mol Syst Biol 22:624 (Mar 2026), doi:10.1038/s44320-026-00197-7 (Carpenter, Singh, Caicedo, Way senior). States [checked]: "none of the evaluated methods could adequately remove batch effects in the most complex cases"; whether deep features beat CellProfiler features "remains a case-by-case basis and an open research question"; "Channel adaptation is a challenging hurdle for foundation models"; no standardised single-cell QC; deep features "present a unique challenge for interpretation"; need to "connect image-derived representations with other sources of biological knowledge".
- Chandrasekaran et al., Nat Methods 22:1742 (2025), doi:10.1038/s41592-025-02753-9: morphological map of 15,243 genes (ORF + CRISPR) in U2OS; ORF and CRISPR give complementary, not identical, clustering.
- Kalinin et al., Nat Commun 2025, doi:10.1038/s41467-025-60306-2: mAP as the standard retrieval metric.
- Ramezani et al., Nat Methods 22:621 (2025): PERISCOPE optical pooled screens, >20,000 KOs.

## 2. Negative results and pitfalls (the most important inputs for a defensible question)
1. Seal et al., Nat Commun 17 (Feb 2026), doi:10.1038/s41467-026-68725-5: counting cells alone matches state of the art on widely used bioactivity benchmarks; a cell-count baseline must be reported.
2. Svatko ... Genovesio, ICML 2026, arXiv:2603.13377: untrained networks and pixel statistics match microscopy foundation models on RxRx3-core, JUMP-CP, JUMP-MoA; cell count is a confounder.
3. Ahlmann-Eltze, Huber, Anders, Nat Methods 22:1657 (2025), doi:10.1038/s41592-025-02772-6 (deep perturbation models do not beat linear baselines) versus Miller et al., Nat Biotechnol (Oct 2026), doi:10.1038/s41587-026-03307-w (the metrics were miscalibrated; with WMSE / weighted R2-delta deep models do win). Unresolved, live.
4. Arc Virtual Cell Challenge 2025 wrap-up: models "not consistently outperforming naive baselines".
5. Treis et al., arXiv:2609.12761 (CP-BG-Bench): four evaluation protocols rank the same Cell Painting encoders differently; within-study signal does not transfer across batches; intensity/texture features predicted more reliably than shape.
6. Lejal, Rouquié, Taboureau, bioRxiv 10.1101/2024.08.30.610494 [checked]: in 106 compounds x U2OS/A549/MCF7 x 6/24/48 h, Cell Painting profiles cluster by cell line and time regardless of compound; they did not attempt cross-line prediction.
7. Wolff et al. (EU-OPENSCREEN), bioRxiv 10.1101/2024.08.27.609964 [checked]: 2,464 bioactives at 10 uM, HepG2 at four sites + U2OS at one site; only about 26% of 564 active compounds had significantly paired profiles across HepG2/U2OS; 78% of HepG2-toxic compounds were also toxic in U2OS. Descriptive only.

## 3. Generative and predictive models of morphology
- Structure -> phenotype: Avité ... Genovesio, ECCV BIC 2026, arXiv:2608.14293 [checked]: molecule-conditioned neural OT in 50-d DINOv2 space on JUMP-CP; OOD split holds out molecules (not scaffolds); R@10 plate-level 0.095 vs identity 0.059 vs plate-mean 0.004; limitations: encoder bottleneck, no scaffold split, no image decoder; future work: genetic perturbations via Geneformer/ESM-2.
- Image generation: MorphoDiff (ICLR 2025), CellFlux (ICML 2025, flow matching), MorphGen (arXiv:2510.01298), MultiVCDiff (Cell Rep Methods 2026), joint dose-conditioned flow matching (arXiv:2608.16424).
- Cross-cell-line prediction: Prophet (Theis lab, bioRxiv 10.1101/2024.08.12.607533) [checked] predicts scalar outcomes for unseen cell lines using CCLE expression as context, but its Cell Painting data is JUMP (one cell line), so it never tested morphology transfer across lines. No paper found that trains on some cell lines and evaluates Cell Painting prediction on a held-out line.
- Cross-modal: Bendidi ... Genovesio, Noutahi, ICML 2025 (morphology -> transcriptomics distillation); PhenoSeq (Bakal, ICML 2026) recovers ~29% of the gap to real transcriptomics; no dataset pairs Cell Painting and transcriptomics in the same cells.

## 4. Public datasets relevant to a cross-context project [checked where marked]
| Dataset | Cells | Perturbations | Dose / time | Access | Notes |
|---|---|---|---|---|---|
| JUMP cpg0016 | U2OS | 115,796 compounds [checked], 7,977 CRISPR genes, 12,602 ORF genes [checked] | 10 uM (source_7: 0.625 uM), 48 h compounds, 96 h CRISPR [checked]; 12 sites; JUMP-Target-2 (302 cpds) run in every batch at all sites [checked] | CC0, S3 + GitHub well-level profiles | the atlas |
| cpg0000 pilot (CPJUMP1) | A549 and U2OS, same lab | 302 compounds, 160 CRISPR genes (335 guides), 175 ORFs [checked] | compounds 24/48 h, CRISPR 96/144 h, ORF 48/96 h; 117 plates [checked] | CC0; CellProfiler + DeepProfiler well profiles on GitHub (LFS) | the clean cell-line contrast |
| LINCS Cell Painting (Pilot 1 + LKCP) | A549 | 1,571 compounds, 6 doses, 5 replicates; 271 plates [checked] | 48 h | CC0, GitHub/Zenodo profiles | 1,163 compounds shared with JUMP [checked] |
| RxRx3-core | HUVEC | 1,674 compounds x 8 concentrations (0.0025 to 10 uM), 736 CRISPR genes [checked] | | HF, OpenPhenom embeddings 532 MB, metadata with SMILES | 1,294 compounds and 557 CRISPR genes shared with JUMP; 752 compounds shared with LINCS [checked] |
| EU-OS bioactives cpg0036 | HepG2 (4 sites), U2OS (1 site) | 2,464 compounds | 10 uM, 24 h | Cell Painting Gallery + Zenodo 13309566 | overlap with JUMP not yet computed |
| OASIS hepatocyte set | primary human hepatocytes | 1,085 compounds x 8 conc | | Cell Systems 2026, doi:10.1016/j.cels.2026.101566; availability to check | disease-relevant primary cells |
| Three-way intersection | U2OS, A549, HUVEC | 632 compounds [checked] | | | |

## 5. Explicitly stated open problems (with the source that states it)
1. Generalisation of representations to new datasets / contexts (Serrano 2026; Treis 2026).
2. Batch correction in the hardest cases (Serrano 2026).
3. Deep vs handcrafted features, confounded by normalisation (Serrano 2026; Sanchez/Genovesio Comms Bio 2026).
4. Cell-count confounding of bioactivity and representation benchmarks (Seal 2026; Svatko/Genovesio 2026).
5. Whether deep perturbation models beat linear baselines, and which metrics are calibrated (Ahlmann-Eltze 2025; Miller 2026).
6. JUMP is U2OS only; targets not expressed are missed (Sanchez/Genovesio Comms Bio 2026).
7. Structure -> phenotype models: scaffold-level generalisation untested; need genetic-perturbation conditioning and an image decoder (Avité/Genovesio 2026).
8. Cell line and time dominate morphology profiles; the compound-specific, context-invariant component is unquantified (Lejal 2024; Wolff 2024).
9. Pairing morphology and transcriptomics in the same cells (PhenoSeq 2026; scGeneScope).
10. Dose and time as continuous conditions in generative morphology models (arXiv:2608.16424).
11. Branching fates and uncertainty in pseudotime microscopy (Boyer/Genovesio Static2Dynamic 2026).
12. Interpretability of deep image features and linking them to biological knowledge (Serrano 2026).
