"""Step 3. Pull every PASS mutation inside the analysed genes' transcript spans from each
tumour's SNV and indel VCF.

  python scripts/03_extract_mutations.py                   # all samples, N_PROCESSES workers
  python scripts/03_extract_mutations.py --shard 3 --of 50 # samples 3, 53, 103, ... (SLURM array)

Writes work/mutations/part_<k>_of_<n>.tsv.gz with columns
  sample, project, cohort, chrom, pos, ref, alt
and part_<k>_of_<n>.done listing the samples processed (step 4 checks that every sample in
reference/tcga_samples.tsv was processed exactly once).
"""
import argparse
import sys
from multiprocessing import Pool
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config
from selection.vcf import merge_regions, read_pass_variants

genes = pd.read_csv(config.WORK / "genes.tsv", sep="\t")
REGIONS = merge_regions(list(zip(genes.chrom, genes.start, genes.end)))


def one_sample(s):
    rows = []
    for col in ("snv_vcf", "indel_vcf"):
        for chrom, pos, ref, alt in read_pass_variants(config.TCGA_ROOT / s[col], REGIONS):
            rows.append((s["sample"], s["project"], s["cohort"], chrom, pos, ref, alt))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--of", type=int, default=1)
    args = ap.parse_args()

    samples = pd.read_csv(config.ROOT / "reference" / "tcga_samples.tsv", sep="\t")
    mine = samples.iloc[args.shard::args.of].to_dict("records")
    print(f"shard {args.shard} of {args.of}: {len(mine)} samples, {len(REGIONS)} regions")

    with Pool(config.N_PROCESSES) as pool:
        rows = [r for sample_rows in pool.map(one_sample, mine, chunksize=4) for r in sample_rows]

    out = config.WORK / "mutations"
    out.mkdir(parents=True, exist_ok=True)
    stem = out / f"part_{args.shard:03d}_of_{args.of:03d}"
    pd.DataFrame(rows, columns=["sample", "project", "cohort", "chrom", "pos", "ref", "alt"]) \
        .to_csv(f"{stem}.tsv.gz", sep="\t", index=False)
    Path(f"{stem}.done").write_text("\n".join(s["sample"] for s in mine) + "\n")
    print(f"{len(rows)} mutations written to {stem}.tsv.gz")


if __name__ == "__main__":
    main()
