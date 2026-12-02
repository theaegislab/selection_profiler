"""estimate_all() on a tiny labelled-mutation table, checked by hand."""
import numpy as np
import pandas as pd
import pytest

from selection.estimate import estimate_all
from selection.genes import RUN_CLASSES
from selection.genetics import CHANNELS


def opportunities():
    rows = []
    for gene in ["X", "Y"]:
        for kind, n in [("synonymous", 100), ("missense", 300), ("nonsense", 10), ("intron", 1000)]:
            rows.append({"gene": gene, "type": kind, **{c: (n if i == 0 else 0)
                                                         for i, c in enumerate(CHANNELS)}})
    return pd.DataFrame(rows)


def indel_opportunities():
    # every gene: 100 coding and 1000 intronic runs, all of length 1 (= 100 and 1000 bp)
    return pd.DataFrame([{"gene": g, "type": t, **{c: (n if i == 0 else 0)
                                                    for i, c in enumerate(RUN_CLASSES)}}
                         for g in ["X", "Y"] for t, n in [("cds", 100), ("intron", 1000)]])


def mutations(cohort, times=1):
    spec = [("X", "intron_snv", 10, 0), ("X", "synonymous", 1, 0), ("X", "missense", 9, 0),
            ("Y", "intron_snv", 30, 0), ("Y", "intron_indel", 4, 1), ("Y", "intron_indel", 2, 3),
            ("Y", "frameshift", 1, 1), ("Y", "inframe", 5, 3)]
    rows = [{"gene": g, "cohort": cohort, "label": lab, "channel": 0, "run_class": 0,
             "indel_length": length}
            for g, lab, n, length in spec for _ in range(n * times)]
    return pd.DataFrame(rows)


def test_estimate_all_by_hand():
    genes = pd.DataFrame({"gene": ["X", "Y"]})
    labelled = pd.concat([mutations("breast"), mutations("other", times=2)])
    res = estimate_all(labelled, genes, opportunities(), indel_opportunities()).set_index(["gene", "cohort", "model", "class"]).sort_index()

    # breast background: 40 intronic SNVs / 2000 channel-0 opportunities = 0.02 per site
    # gene X expected: synonymous 100*0.02 = 2, missense 300*0.02 = 6, intron 1000*0.02 = 20
    x = res.loc["X", "breast"]
    assert x.loc["dNdS", "missense"].ratio == pytest.approx((9 / 6) / (1 / 2))       # 3
    assert x.loc["intron", "missense"].ratio == pytest.approx((9 / 6) / (10 / 20))   # 3
    assert x.loc["intron", "missense"].expected == pytest.approx(6 * 10 / 20)        # 3

    # indels: 6 intronic over 2000 runs of length 1, 4 of them frameshift-length
    # -> frameshift rate 4/2000 = 0.002 per run; gene Y expected frameshift = 100 * 0.002
    # = 0.2; intronic indels expected 1000 * 6/2000 = 3
    y = res.loc["Y", "breast"]
    assert y.loc["intron", "frameshift"].ratio == pytest.approx((1 / 0.2) / (6 / 3))  # 2.5
    assert y.loc["intron", "frameshift"].observed == 1          # in-frame indels not counted

    # cohorts are estimated separately; doubling every count leaves every ratio unchanged
    for key in [("X", "dNdS", "missense"), ("X", "intron", "missense"), ("Y", "intron", "frameshift")]:
        g, m, c = key
        assert res.loc[g, "other", m, c].ratio == pytest.approx(res.loc[g, "breast", m, c].ratio)
        assert res.loc[g, "other", m, c].observed == 2 * res.loc[g, "breast", m, c].observed


def test_q_values_are_bh_adjusted_per_group():
    genes = pd.DataFrame({"gene": ["X", "Y"]})
    res = estimate_all(mutations("breast"), genes, opportunities(), indel_opportunities())
    g = res[(res.model == "dNdS") & (res["class"] == "missense")].dropna(subset=["p_value"])
    p = g.p_value.sort_values().to_numpy()
    expected = np.minimum.accumulate((p * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    assert np.allclose(np.sort(g.q_value), np.minimum(expected, 1))


def test_hypermutated():
    # 2 Mb sequenced, cutoff 10/Mb = more than 20 mutations: B (21) out, A (20) in
    from selection.estimate import hypermutated
    muts = pd.DataFrame({"sample": ["A"] * 20 + ["B"] * 21})
    out = hypermutated(muts, span_bp=2_000_000, max_per_mb=10)
    assert out["sample"].tolist() == ["B"]
    assert out["per_mb"].tolist() == [10.5]


def test_indel_background_uses_run_length_classes():
    """Same intronic indel counts, but all in long runs: coding sequence (only short runs)
    then expects no frameshifts at all; with them in short runs it expects 0.2."""
    genes = pd.DataFrame({"gene": ["X", "Y"]})
    opp_runs = indel_opportunities()
    opp_runs.loc[opp_runs.type == "intron", "run8"] = 10     # a few long intronic runs
    lab = mutations("breast")
    lab.loc[lab.label == "intron_indel", "run_class"] = 7    # all intronic indels in them
    res = estimate_all(lab, genes, opportunities(), opp_runs).set_index(
        ["gene", "cohort", "model", "class"])
    assert res.loc["Y", "breast", "dNdS", "frameshift"].expected == 0
