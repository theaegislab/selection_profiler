import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))


class FakeGenome:
    """Stands in for pysam.FastaFile: a dict of chromosome -> sequence."""
    def __init__(self, seqs):
        self.seqs = seqs

    def fetch(self, chrom, start0, end0):
        return self.seqs[chrom][start0:end0]
