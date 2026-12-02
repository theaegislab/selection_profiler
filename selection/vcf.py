"""Reading the TCGA Mutect2 VCFs (bgzipped and tabix-indexed)."""
import gzip

import pysam


def merge_regions(regions):
    """Merge overlapping (chrom, start, end) regions."""
    merged = []
    for chrom, s, e in sorted(regions):
        if merged and merged[-1][0] == chrom and s <= merged[-1][2] + 1:
            merged[-1] = (chrom, merged[-1][1], max(e, merged[-1][2]))
        else:
            merged.append((chrom, s, e))
    return merged


def read_pass_variants(path, regions):
    """PASS variants with a single ALT allele inside the (merged) regions.
    Returns a list of (chrom, pos, ref, alt), without duplicates."""
    out = set()
    with pysam.TabixFile(str(path)) as tbx:
        contigs = set(tbx.contigs)
        for chrom, start, end in regions:
            if chrom not in contigs:
                continue
            for line in tbx.fetch(chrom, start - 1, end):
                f = line.split("\t", 8)
                if f[6] == "PASS" and "," not in f[4]:
                    out.add((f[0], int(f[1]), f[3].upper(), f[4].upper()))
    return sorted(out)


def split_vcf(src, snv_out, indel_out):
    """Split a GDC Mutect2 VCF into PASS SNVs and PASS indels (bgzipped + tabix index).
    Only used when re-creating the data from GDC downloads (00_download_resources.sh --tcga).
    Records that are neither (e.g. multi-base substitutions) are dropped."""
    snv_txt, indel_txt = str(snv_out)[:-3], str(indel_out)[:-3]
    with gzip.open(src, "rt") as fin, open(snv_txt, "w") as fs, open(indel_txt, "w") as fi:
        for line in fin:
            if line.startswith("#"):
                fs.write(line)
                fi.write(line)
                continue
            f = line.split("\t", 8)
            ref, alts = f[3], f[4].split(",")
            if f[6] != "PASS":
                continue
            if len(ref) == 1 and all(len(a) == 1 for a in alts):
                fs.write(line)
            elif all(len(a) != len(ref) for a in alts):
                fi.write(line)
    for txt in (snv_txt, indel_txt):
        pysam.tabix_index(txt, preset="vcf", force=True)   # bgzips to txt.gz, writes .tbi
