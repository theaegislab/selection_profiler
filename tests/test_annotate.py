import numpy as np
import pandas as pd

from selection.annotate import in_intervals, label_mutations


def test_in_intervals():
    got = in_intervals([5, 10, 11, 19, 20, 25, 31], [(10, 20), (30, 40)])
    assert got.tolist() == [False, True, True, True, True, False, True]
    assert in_intervals([1, 2], []).tolist() == [False, False]


def test_label_mutations():
    # CDS at positions 100-105, intron 200-300
    coding_sites = pd.DataFrame({"pos": [100, 100, 101], "alt": ["T", "G", "A"],
                                 "class": ["nonsense", "missense", "synonymous"]})
    coding_sites = pd.concat([coding_sites,
                              pd.DataFrame({"pos": range(102, 106), "alt": "C", "class": "missense"})])
    muts = pd.DataFrame([
        ("chrT", 100, "C", "T"),        # nonsense SNV
        ("chrT", 101, "G", "A"),        # synonymous SNV
        ("chrT", 99, "AC", "A"),        # deletes base 100: frameshift (anchor at 99)
        ("chrT", 101, "G", "GTTT"),     # 3 bp insertion after 101: in-frame
        ("chrT", 250, "A", "G"),        # intronic SNV
        ("chrT", 250, "A", "AT"),       # intronic indel
        ("chrT", 50, "A", "G"),         # outside the gene model: no label
    ], columns=["chrom", "pos", "ref", "alt"])
    out = label_mutations(muts, coding_sites, [(200, 300)])
    assert out["label"].tolist()[:6] == ["nonsense", "synonymous", "frameshift", "inframe",
                                         "intron_snv", "intron_indel"]
    assert pd.isna(out["label"].iloc[6])
    assert out["indel_length"].tolist() == [0, 0, 1, 3, 0, 1, 0]


def test_gene_without_mutations():
    # real data: a gene with no mutations in its span (empty but string-typed columns)
    muts = pd.DataFrame({"chrom": ["chr1"], "pos": [5], "ref": ["C"], "alt": ["A"]}).iloc[:0]
    sites = pd.DataFrame({"pos": [10], "alt": ["A"], "class": ["missense"]})
    out = label_mutations(muts, sites, [(100, 200)])
    assert out.empty and {"label", "indel_length"} <= set(out.columns)
