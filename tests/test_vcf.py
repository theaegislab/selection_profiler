import gzip

import pysam

from selection.vcf import merge_regions, read_pass_variants, split_vcf

HEADER = ("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=10000>\n"
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
RECORDS = [
    "chr1\t100\t.\tC\tT\t.\tPASS\t.",
    "chr1\t200\t.\tC\tT\t.\tweak_evidence\t.",   # not PASS
    "chr1\t300\t.\tC\tT,G\t.\tPASS\t.",          # two ALT alleles
    "chr1\t400\t.\tCA\tC\t.\tPASS\t.",           # deletion
    "chr1\t500\t.\tCA\tTG\t.\tPASS\t.",          # 2-base substitution
    "chr1\t5000\t.\tG\tA\t.\tPASS\t.",           # outside the queried region
]


def write_vcf(path, records):
    txt = path.with_suffix("")                   # x.vcf
    txt.write_text(HEADER + "".join(r + "\n" for r in records))
    pysam.tabix_index(str(txt), preset="vcf", force=True)
    return path


def test_merge_regions():
    assert merge_regions([("chr1", 50, 60), ("chr1", 1, 10), ("chr1", 5, 20), ("chr2", 1, 5)]) == \
        [("chr1", 1, 20), ("chr1", 50, 60), ("chr2", 1, 5)]


def test_read_pass_variants(tmp_path):
    vcf = write_vcf(tmp_path / "x.vcf.gz", RECORDS)
    got = read_pass_variants(vcf, [("chr1", 1, 1000), ("chrX", 1, 10)])   # chrX absent: skipped
    assert got == [("chr1", 100, "C", "T"), ("chr1", 400, "CA", "C"), ("chr1", 500, "CA", "TG")]


def test_split_vcf(tmp_path):
    src = tmp_path / "all.vcf.gz"
    with gzip.open(src, "wt") as fh:
        fh.write(HEADER + "".join(r + "\n" for r in RECORDS))
    split_vcf(src, tmp_path / "s.snv.vcf.gz", tmp_path / "s.indel.vcf.gz")
    everything = [("chr1", 1, 10000)]
    snvs = read_pass_variants(tmp_path / "s.snv.vcf.gz", everything)
    indels = read_pass_variants(tmp_path / "s.indel.vcf.gz", everything)
    assert snvs == [("chr1", 100, "C", "T"), ("chr1", 5000, "G", "A")]   # multi-ALT dropped on read
    assert indels == [("chr1", 400, "CA", "C")]
