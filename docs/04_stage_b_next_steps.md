# Stage B: where things stand (written 18 Oct 2026, end of session)

Downloads in progress or done (check data/raw/*/download.log):
- data/raw/rxrx3_core/: OpenPhenom embeddings (532 MB) and metadata (done).
- data/raw/jump/: assembled JUMP compound well-level profiles (2.8 GB parquet, harmony-corrected) and
  CRISPR profiles (80 MB), from manifests/profile_index.json of jump-cellpainting/datasets. If the log
  lacks "compound_done", rerun the curl in the last commit's shell command (see git log) or re-download.
- LINCS Cell Painting (A549): per-plate profiles live on the public gallery bucket, listable without
  credentials:
  https://cellpainting-gallery.s3.amazonaws.com/?list-type=2&prefix=cpg0004-lincs/broad/workspace/profiles/
  Files per plate: <plate>_normalized_dmso.csv.gz (about 2 MB) and <plate>_normalized_feature_select.csv.gz.
  Batch 2016_04_01_a549_48hr_batch1 (136 plates, 1,571 compounds, 6 doses) is the one to use. The GitHub
  repo holds only DVC pointers.

Next scripts to write:
1. scripts/10_download_stage_b.py: LINCS batch-1 normalized_dmso profiles for all 136 plates plus the
   platemap/metadata (metadata/platemaps in the lincs-cell-painting repo), JUMP well metadata
   (jump-cellpainting/datasets metadata/well.csv.gz, plate.csv.gz), and record everything in MANIFEST.md.
2. scripts/11_build_stage_b_table.py: one table of (InChIKey14, line, dataset, dose, well profile, cell
   count where available). Match compounds by InChIKey connectivity layer (docs/evidence/compound_overlaps.py
   has the code). Anchor at 10 uM.
3. Pre-register Stage B (amendment to prereg/PREREGISTRATION.md) BEFORE running: same Q1 to Q7 as Stage A,
   plus the site-vs-line contrast using JUMP-Target-2 plates across the 12 JUMP sources, and feature-space
   alignment learned on shared compounds under scaffold-blocked cross-validation (RxRx3 is OpenPhenom
   embeddings, LINCS and JUMP are CellProfiler features).
4. Reuse src/morphology_transfer/concordance.py unchanged.

Open scientific question from Stage A to carry forward: target expression in both lines does not predict
transfer, for compounds or knockouts. Candidate explanations to test in Stage B: (a) annotation quality of
target lists; (b) the conserved part of a knockout signature is a cutting/DNA-damage or proliferation
response rather than target biology (check against copy number and essentiality from DepMap); (c) for
compounds, off-target or physicochemical effects dominate at 10 uM.
