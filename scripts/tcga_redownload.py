"""Helpers for re-creating the TCGA VCFs from the GDC (called by 00_download_resources.sh --tcga).

  python scripts/tcga_redownload.py manifest > tcga_vcfs_manifest.tsv
  gdc-client download -t TOKEN -m tcga_vcfs_manifest.tsv -d tcga_vcfs
  python scripts/tcga_redownload.py split tcga_vcfs

`split` writes the PASS SNVs and indels of each downloaded VCF to the same relative paths
as listed in reference/tcga_samples.tsv, under tcga_vcfs/. Then run the analysis with
  export TCGA_ROOT=$PWD/tcga_vcfs
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from selection.vcf import split_vcf

samples = pd.read_csv(ROOT / "reference" / "tcga_samples.tsv", sep="\t")

if sys.argv[1] == "manifest":
    print("id")
    for file_id in samples.gdc_file_id:
        print(file_id)

elif sys.argv[1] == "split":
    out_root = Path(sys.argv[2])
    for s in samples.itertuples():
        downloaded = list((out_root / s.gdc_file_id).glob("*.vcf.gz"))
        if len(downloaded) != 1:
            print(f"missing download for {s.sample} ({s.gdc_file_id})")
            continue
        snv, indel = out_root / s.snv_vcf, out_root / s.indel_vcf
        snv.parent.mkdir(parents=True, exist_ok=True)
        split_vcf(downloaded[0], snv, indel)
