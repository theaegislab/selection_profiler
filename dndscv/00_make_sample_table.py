"""Step 0. Sample table from the Chromoscope configuration.

  python dndscv/00_make_sample_table.py

Writes reference/tcga_samples.tsv with one row per tumour:
  sample, project, cohort (breast / other), gdc_file_id, snv_vcf, indel_vcf
VCF paths are relative to TCGA_ROOT (environment variable; default below). The gdc_file_id is
the GDC UUID of the original (unsplit) Mutect2 VCF, the prefix of the split file names.
The table is kept in git, so this only needs rerunning if the Chromoscope bundle changes.

Samples lacking either VCF are dropped and reported.
"""
import json
import os
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
TCGA_ROOT = Path(os.environ.get("TCGA_ROOT",
                                "/n/data1/bidmc/path/glodzik/lab/Chromoscope_TCGA_PORTABLE"))
CHROMOSCOPE_CONFIG = TCGA_ROOT / "config" / "Chromoscope_portable.json"
BREAST_PROJECT = "TCGA-BRCA"     # cohort "breast"; every other TCGA project is "other"


def relative(url):
    """http://127.0.0.1:8080/data/X/... -> data/X/..."""
    return url.split("/", 3)[3]


def main():
    samples = json.load(open(CHROMOSCOPE_CONFIG))["samples"]
    rows, dropped = [], []
    for s in samples:
        if "vcf" not in s or "vcf2" not in s:
            dropped.append(s["id"])
            continue
        snv, indel = relative(s["vcf"]), relative(s["vcf2"])
        assert snv.endswith(".snv.vcf.gz") and indel.endswith(".indel.vcf.gz"), s["id"]
        file_id = Path(snv).name.split("__")[0]
        assert Path(indel).name.split("__")[0] == file_id, s["id"]
        rows.append({"sample": s["id"], "project": s["cancer"],
                     "cohort": "breast" if s["cancer"] == BREAST_PROJECT else "other",
                     "gdc_file_id": file_id, "snv_vcf": snv, "indel_vcf": indel})
    table = pd.DataFrame(rows)
    assert table["sample"].is_unique, "a sample appears twice"

    missing = [p for p in list(table.snv_vcf) + list(table.indel_vcf)
               if not (TCGA_ROOT / p).exists()]
    if missing:
        print(f"WARNING: {len(missing)} VCF files listed in the config are not on disk, e.g. {missing[0]}")

    out = REPO / "reference" / "tcga_samples.tsv"
    table.to_csv(out, sep="\t", index=False)
    print(f"{len(table)} samples written to {out}; dropped (no SNV or indel VCF): {len(dropped)}")
    print(table.cohort.value_counts().to_string())


if __name__ == "__main__":
    main()
