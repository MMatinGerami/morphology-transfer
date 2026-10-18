# /// script
# requires-python = ">=3.12"
# dependencies = ["pandas", "rdkit"]
# ///
"""Compute compound and gene overlaps between public Cell Painting datasets in different cell lines.
Run: uv run compound_overlaps.py   (downloads ~25 MB of metadata into ./dl)
Sources: jump-cellpainting/datasets (JUMP cpg0016), broadinstitute/lincs-cell-painting (A549),
recursionpharma/rxrx3-core on Hugging Face (HUVEC), jump-cellpainting/JUMP-Target (pilot plates)."""
import pathlib, urllib.request, gzip, shutil
import pandas as pd
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
dl = pathlib.Path("dl"); dl.mkdir(exist_ok=True)
files = {
 "jump_compound.csv.gz": "https://github.com/jump-cellpainting/datasets/raw/main/metadata/compound.csv.gz",
 "jump_crispr.csv.gz": "https://github.com/jump-cellpainting/datasets/raw/main/metadata/crispr.csv.gz",
 "lincs_moa.tsv": "https://raw.githubusercontent.com/broadinstitute/lincs-cell-painting/master/metadata/moa/repurposing_info_external_moa_map_resolved.tsv",
 "target1.tsv": "https://raw.githubusercontent.com/jump-cellpainting/JUMP-Target/master/JUMP-Target-1_compound_metadata.tsv",
 "crispr_meta.tsv": "https://raw.githubusercontent.com/jump-cellpainting/JUMP-Target/master/JUMP-Target-1_crispr_metadata.tsv",
 "rxrx3_meta.csv": "https://huggingface.co/datasets/recursionpharma/rxrx3-core/resolve/main/metadata_rxrx3_core.csv",
}
for name, url in files.items():
    p = dl / name
    if not p.exists():
        urllib.request.urlretrieve(url, p)
    if name.endswith(".gz") and not p.with_suffix("").exists():
        with gzip.open(p) as f, open(p.with_suffix(""), "wb") as g: shutil.copyfileobj(f, g)
jump = pd.read_csv(dl / "jump_compound.csv"); jump14 = set(jump.Metadata_InChIKey.dropna().str[:14])
lincs = pd.read_csv(dl / "lincs_moa.tsv", sep="\t"); l14 = set(lincs.InChIKey14.dropna())
t1 = pd.read_csv(dl / "target1.tsv", sep="\t"); t14 = set(t1.InChIKey.dropna().str[:14])
rx = pd.read_csv(dl / "rxrx3_meta.csv", low_memory=False)
def ik14(s):
    if not isinstance(s, str): return None
    m = Chem.MolFromSmiles(s.split(" |")[0]); return Chem.MolToInchiKey(m)[:14] if m else None
cp = rx[rx.perturbation_type == "COMPOUND"].drop_duplicates("treatment"); r14 = set(cp.SMILES.map(ik14).dropna())
jc = set(pd.read_csv(dl / "jump_crispr.csv").Metadata_Symbol.dropna()); rxg = set(rx[rx.perturbation_type == "CRISPR"].gene.dropna().astype(str))
pg = set(pd.read_csv(dl / "crispr_meta.tsv", sep="\t").gene.dropna())
print(f"JUMP U2OS compounds: {len(jump14)}")
print(f"LINCS A549 compounds: {len(l14)}; shared with JUMP: {len(l14 & jump14)}")
print(f"RxRx3-core HUVEC compounds: {len(r14)}; shared with JUMP: {len(r14 & jump14)}; with LINCS: {len(r14 & l14)}")
print(f"Three-way (U2OS, A549, HUVEC): {len(jump14 & l14 & r14)}")
print(f"Pilot Target-1 compounds: {len(t14)}; in JUMP: {len(t14 & jump14)}; in LINCS: {len(t14 & l14)}; in RxRx3: {len(t14 & r14)}")
print(f"CRISPR genes: JUMP {len(jc)}, RxRx3 {len(rxg)}, shared {len(jc & rxg)}; pilot {len(pg)}, in RxRx3 {len(pg & rxg)}")
