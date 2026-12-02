"""Integration test on the real KMT2C gene model (needs reference/ to be populated;
skipped otherwise). The expected numbers are independent: they were produced by the earlier
analysis (selection_profiler, src/01_gene_model.py) from Ensembl REST on GRCh37 for the same
transcript, ENST00000262189 / NM_170606.3."""
from collections import Counter

import pytest

import config
from selection import genes as G
from selection.genetics import translate

pysam = pytest.importorskip("pysam")
pytestmark = pytest.mark.skipif(not (config.REFERENCE_FASTA.exists() and config.MANE_GTF.exists()),
                                reason="reference files not downloaded")


@pytest.fixture(scope="module")
def kmt2c():
    transcripts, exons = G.read_mane_gtf(config.MANE_GTF)
    return transcripts["KMT2C"], exons, pysam.FastaFile(str(config.REFERENCE_FASTA))


def test_kmt2c_cds(kmt2c):
    tx, _, genome = kmt2c
    assert tx["chrom"] == "chr7" and tx["strand"] == "-"
    seq = G.cds_sequence(tx, genome)
    assert len(seq) == 14736 and G.check_cds(seq)
    assert len(translate(seq)) == 4911 + 1          # 4,911 amino acids + stop


def test_kmt2c_site_classes_match_previous_analysis(kmt2c):
    tx, _, genome = kmt2c
    counts = Counter(r["class"] for r in G.coding_sites(tx, genome))
    assert counts == {"missense": 32250, "synonymous": 9942, "nonsense": 2008, "stop_lost": 8}


def test_kmt2c_introns(kmt2c):
    tx, exons, genome = kmt2c
    introns = G.intron_intervals(tx, exons)
    cds = set(G.cds_positions(tx))
    assert all(tx["start"] <= s <= e <= tx["end"] for s, e in introns)
    assert not any(s <= p <= e for p in list(cds)[::50] for s, e in introns)
    assert 250_000 < sum(e - s + 1 for s, e in introns) < 300_000   # span is 301 kb
