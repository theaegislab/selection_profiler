"""Gene models on a tiny synthetic gene whose numbers were worked out by hand.

    position:  1-20     21-26    27-70                 71-76    77-96
    sequence:  C x 20   ATGAAA   GT + A x 40 + AG      TGGTAA   C x 20
                        exon 1   intron (44 bp)        exon 2
CDS = ATG AAA TGG TAA = M K W *.  The same gene is also placed on the minus strand.
"""
from collections import Counter

import numpy as np
import pytest

from conftest import FakeGenome
from selection import genes as G
from selection.genetics import CHANNEL_INDEX, revcomp

CONSTRUCT = "C" * 20 + "ATGAAA" + "GT" + "A" * 40 + "AG" + "TGGTAA" + "C" * 20
L = len(CONSTRUCT)   # 96


def plus():
    tx = {"chrom": "chrT", "strand": "+", "start": 21, "end": 76, "cds": [(21, 26), (71, 76)]}
    return tx, FakeGenome({"chrT": CONSTRUCT})


def minus():
    flip = lambda p: L + 1 - p           # mirror coordinates on the reverse strand
    tx = {"chrom": "chrT", "strand": "-", "start": flip(76), "end": flip(21),
          "cds": [(flip(26), flip(21)), (flip(76), flip(71))]}
    return tx, FakeGenome({"chrT": revcomp(CONSTRUCT)})


@pytest.mark.parametrize("make", [plus, minus])
def test_cds_sequence(make):
    tx, genome = make()
    assert G.cds_sequence(tx, genome) == "ATGAAATGGTAA"
    assert G.check_cds("ATGAAATGGTAA")


def test_check_cds_rejects_broken_cds():
    assert not G.check_cds("ATGTAATGGTAA")   # internal stop
    assert not G.check_cds("ATGAAATGG")      # no stop
    assert not G.check_cds("ATGAAATAAG")     # not a whole number of codons
    assert G.check_cds("CTGAAATAA")          # non-AUG start (MANE: MYC, VEGFA, WT1)


@pytest.mark.parametrize("make", [plus, minus])
def test_coding_site_classes_counted_by_hand(make):
    # ATG: 9 missense. AAA: 7 missense, 1 nonsense (TAA), 1 synonymous (AAG).
    # TGG: 7 missense, 2 nonsense (TAG, TGA). TAA: 2 synonymous (TGA, TAG), 7 stop_lost.
    tx, genome = make()
    sites = G.coding_sites(tx, genome)
    assert len(sites) == 36
    assert Counter(r["class"] for r in sites) == {"missense": 23, "nonsense": 3,
                                                  "synonymous": 3, "stop_lost": 7}


def test_channels_identical_on_both_strands():
    channels = [sorted(r["channel"] for r in G.coding_sites(*make())) for make in (plus, minus)]
    assert channels[0] == channels[1]


def test_channel_of_one_site():
    tx, genome = plus()
    # first base of ATG (pos 21), context C-A-T, A>C  ==  ATG>G on the pyrimidine strand
    row = [r for r in G.coding_sites(tx, genome) if r["pos"] == 21 and r["alt"] == "C"][0]
    assert row["channel"] == CHANNEL_INDEX["ATG>G"]
    assert row["class"] == "missense"              # ATG -> CTG


def test_coding_opportunities_sum_to_class_counts():
    opp = G.coding_opportunities(G.coding_sites(*plus()))
    assert {c: v.sum() for c, v in opp.items()} == {"synonymous": 3, "missense": 23, "nonsense": 3}


def test_subtract_intervals():
    assert G.subtract_intervals(1, 100, [(90, 120), (10, 20), (15, 30)]) == [(1, 9), (31, 89)]
    assert G.subtract_intervals(1, 10, []) == [(1, 10)]
    assert G.subtract_intervals(1, 10, [(1, 10)]) == []


@pytest.mark.parametrize("make", [plus, minus])
def test_introns_exclude_exons_and_flanks(make):
    tx, genome = make()
    exons = {"chrT": tx["cds"]}
    introns = G.intron_intervals(tx, exons)
    assert introns == [(37, 60)]             # 27..70 minus 10 bp on each side
    opp = G.intron_opportunities("chrT", introns, genome)
    assert opp.sum() == 3 * 24
    # every intronic base is A (or T on the minus strand) inside AAA: T>A, T>C, T>G
    for c in ["TTT>A", "TTT>C", "TTT>G"]:
        assert opp[CHANNEL_INDEX[c]] == 24


def test_read_mane_gtf(tmp_path):
    attrs = 'gene_id "g"; transcript_id "t"; gene_name "{}"; {}'
    mane, other = 'tag "MANE_Select";', 'tag "MANE_Plus_Clinical";'
    lines = [
        ("chr1", "transcript", 100, 400, "+", attrs.format("GENE1", mane)),
        ("chr1", "exon", 100, 150, "+", attrs.format("GENE1", mane)),
        ("chr1", "CDS", 120, 150, "+", attrs.format("GENE1", mane)),
        ("chr1", "exon", 300, 400, "+", attrs.format("GENE1", mane)),
        ("chr1", "CDS", 300, 350, "+", attrs.format("GENE1", mane)),
        ("chr1", "stop_codon", 351, 353, "+", attrs.format("GENE1", mane)),
        ("chr1", "transcript", 100, 900, "+", attrs.format("GENE1", other)),   # ignored
        ("chr1", "exon", 800, 900, "+", attrs.format("GENE1", other)),         # ignored
        # the same gene again on a patch contig: must not overwrite the chr1 entry
        ("chr1_KN538364v1_fix", "transcript", 10, 90, "+", attrs.format("GENE1", mane)),
        ("chr1_KN538364v1_fix", "exon", 10, 90, "+", attrs.format("GENE1", mane)),
        ("chr1_KN538364v1_fix", "CDS", 20, 40, "+", attrs.format("GENE1", mane)),
    ]
    gtf = tmp_path / "x.gtf"
    gtf.write_text("".join(f"{c}\tsrc\t{f}\t{s}\t{e}\t.\t{st}\t.\t{a}\n"
                           for c, f, s, e, st, a in lines))
    tx, exons = G.read_mane_gtf(gtf)
    assert tx["GENE1"] == {"chrom": "chr1", "strand": "+", "start": 100, "end": 400,
                           "cds": [(120, 150), (300, 350), (351, 353)]}
    assert exons == {"chr1": [(100, 150), (300, 400)]}


# ------------------------------------------------------------------- homopolymer runs
def test_homopolymer_runs():
    starts, lengths = G.homopolymer_runs("AAGCCCCT")
    assert starts.tolist() == [0, 2, 3, 7] and lengths.tolist() == [2, 1, 4, 1]


@pytest.mark.parametrize("make", [plus, minus])
def test_run_opportunities_counted_by_hand(make):
    """Plus strand. CDS ATGAAA | TGGTAA, preceded by C and followed by GT / C:
         A T G AAA  T GG T AA  -> runs of length 1: 5, length 2: 2, length 3: 1  (= 12 bp)
       Intron GT + A x 40 + AG: G, T, a run of 41 A (the A of 'AG' joins it), G
         -> length 1: 3, length >= 8: 1  (= 44 bp)
       Minus strand (CDS TTACCA | TTTCAT, intron CT + T x 41 + AC): the same counts."""
    tx, genome = make()
    cds = G.run_opportunities("chrT", tx["cds"], genome)
    assert cds.tolist() == [5, 2, 1, 0, 0, 0, 0, 0]
    assert G.run_opportunities("chrT", [(27, 70)], genome).tolist() == [3, 0, 0, 0, 0, 0, 0, 1]
    # the analysed intron (37-60, after removing 10 bp splice flanks) lies inside the long
    # run, which starts in the flank: its indels sit in the flank, so nothing is counted
    introns = G.intron_intervals(tx, {"chrT": tx["cds"]})
    assert G.run_opportunities("chrT", introns, genome).sum() == 0


def test_run_opportunities_count_a_run_where_it_starts():
    genome = FakeGenome({"c": "GAAAAT"})
    # the AAAA run starts at position 2: counted for an interval containing 2, not for 3-6
    assert G.run_opportunities("c", [(2, 2)], genome).tolist() == [0, 0, 0, 1, 0, 0, 0, 0]
    assert G.run_opportunities("c", [(3, 6)], genome).tolist() == [1, 0, 0, 0, 0, 0, 0, 0]


def test_run_class():
    tx, genome = plus()
    assert G.run_class(genome, "chrT", 24) == 2       # first A of AAA: length 3 -> index 2
    assert G.run_class(genome, "chrT", 26) == 2       # last A of AAA
    assert G.run_class(genome, "chrT", 50) == 7       # inside the 41-A run: >= 8
    assert G.run_class(genome, "chrT", 22) == 0       # T of ATG
