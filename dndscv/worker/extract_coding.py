"""Worker: pull every PASS, single-ALT mutation inside the coding regions (dndscv/work/
coding_regions.bed) from each tumour's SNV and indel VCF.

  python dndscv/worker/extract_coding.py --shard 3 --of 10     # samples 3, 13, 23, ...

Writes dndscv/work/mutations/part_<k>_of_<n>.tsv.gz with the columns dndscv expects
  sampleID, chr, pos, ref, mut          (chr without the 'chr' prefix, as in dndscv's hg38 RefCDS)
and part_<k>_of_<n>.done listing the samples processed.

Each VCF is read whole, chromosome by chromosome (a WGS VCF has ~10k PASS records; querying
the ~200k exons one by one would be far slower), and records are kept if their position falls
inside a region.
"""
import argparse
import csv
import gzip
import os
from bisect import bisect_right
from multiprocessing import Pool
from pathlib import Path

import pysam

HERE = Path(__file__).resolve().parents[1]                      # dndscv/
REPO = HERE.parent
TCGA_ROOT = Path(os.environ.get("TCGA_ROOT",
                                "/n/data1/bidmc/path/glodzik/lab/Chromoscope_TCGA_PORTABLE"))
SAMPLES = REPO / "reference" / "tcga_samples.tsv"
REGIONS = HERE / "work" / "coding_regions.bed"
OUT = HERE / "work" / "mutations"


def read_regions(path):
    """{chrom: (starts, ends)} with 1-based inclusive coordinates, sorted, non-overlapping."""
    regions = {}
    with open(path) as fh:
        for chrom, start, end in csv.reader(fh, delimiter="\t"):
            s, e = regions.setdefault(chrom, ([], []))
            s.append(int(start) + 1)
            e.append(int(end))
    return regions


def in_regions(pos, starts, ends):
    i = bisect_right(starts, pos) - 1
    return i >= 0 and pos <= ends[i]


def coding_variants(vcf, regions):
    """Sorted unique (chrom, pos, ref, alt) of PASS single-ALT records inside the regions."""
    out = set()
    with pysam.TabixFile(str(vcf)) as tbx:
        for chrom in tbx.contigs:
            if chrom not in regions:
                continue
            starts, ends = regions[chrom]
            for line in tbx.fetch(chrom):
                f = line.split("\t", 8)
                if f[6] != "PASS" or "," in f[4]:
                    continue
                pos, ref = int(f[1]), f[3].upper()
                # a deletion covers pos..pos+len(ref)-1: keep it if either end is in a region
                if in_regions(pos, starts, ends) or in_regions(pos + len(ref) - 1, starts, ends):
                    out.add((chrom, pos, ref, f[4].upper()))
    return sorted(out)


def one_sample(args):
    sample, regions = args
    rows = []
    for col in ("snv_vcf", "indel_vcf"):
        for chrom, pos, ref, alt in coding_variants(TCGA_ROOT / sample[col], regions):
            rows.append((sample["sample"], chrom.removeprefix("chr"), pos, ref, alt))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--of", type=int, default=1)
    args = ap.parse_args()

    regions = read_regions(REGIONS)
    with open(SAMPLES) as fh:
        samples = list(csv.DictReader(fh, delimiter="\t"))
    mine = samples[args.shard::args.of]
    print(f"shard {args.shard} of {args.of}: {len(mine)} samples, "
          f"{sum(len(s) for s, _ in regions.values())} regions")

    with Pool(int(os.environ.get("N_PROCESSES", 4))) as pool:
        per_sample = pool.map(one_sample, [(s, regions) for s in mine], chunksize=4)

    OUT.mkdir(parents=True, exist_ok=True)
    stem = OUT / f"part_{args.shard:03d}_of_{args.of:03d}"
    n = 0
    with gzip.open(f"{stem}.tsv.gz", "wt") as fh:
        fh.write("sampleID\tchr\tpos\tref\tmut\n")
        for rows in per_sample:
            for r in rows:
                fh.write("\t".join(map(str, r)) + "\n")
                n += 1
    Path(f"{stem}.done").write_text("\n".join(s["sample"] for s in mine) + "\n")
    print(f"{n} mutations written to {stem}.tsv.gz")


if __name__ == "__main__":
    main()
