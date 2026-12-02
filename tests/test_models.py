"""Tests of the two selection models.

1. Small examples that can be checked with a calculator.
2. Invariances that must hold by construction.
3. Simulations: mutations drawn from a known neutral process, with or without selection
   injected into one class, must give back the truth.
"""
import numpy as np
import pytest
from scipy.stats import binomtest

from selection.models import (Background, estimate_background, expected_counts, ratio_ci,
                              run_models)


# ----------------------------------------------------------------- 1. hand-worked examples
def test_ratio_by_hand():
    # 20 observed vs 5 expected = 4x; reference 10 observed vs 5 expected = 2x; ratio = 4/2 = 2
    r = ratio_ci(obs=20, obs_ref=10, exp=5, exp_ref=5)
    assert r["ratio"] == pytest.approx(2.0)
    # with no selection, 20 of the 30 mutations "should" have been X with probability 5/10
    assert r["p_value"] == pytest.approx(binomtest(20, 30, 0.5).pvalue)


def test_ratio_ci_matches_scipy_exact_interval():
    obs, obs_ref, exp, exp_ref = 12, 40, 3.0, 25.0
    r = ratio_ci(obs, obs_ref, exp, exp_ref)
    ci = binomtest(obs, obs + obs_ref).proportion_ci(confidence_level=0.95, method="exact")
    to_ratio = lambda p: p / (1 - p) * exp_ref / exp
    assert r["ci_low"] == pytest.approx(to_ratio(ci.low))
    assert r["ci_high"] == pytest.approx(to_ratio(ci.high))
    assert r["ci_low"] < r["ratio"] < r["ci_high"]


def test_ratio_edge_cases():
    zero = ratio_ci(0, 10, 2.0, 5.0)
    assert zero["ratio"] == 0 and zero["ci_low"] == 0 and np.isfinite(zero["ci_high"])
    no_ref = ratio_ci(10, 0, 2.0, 5.0)
    assert no_ref["ratio"] == np.inf and no_ref["ci_high"] == np.inf
    assert np.isnan(ratio_ci(0, 0, 2.0, 5.0)["ratio"])


def test_background_and_expected_counts_by_hand():
    snvs = np.zeros(96); snvs[0] = 30; snvs[1] = 10
    opp = np.zeros(96); opp[0] = 1000; opp[1] = 1000
    # indels: 1000 intronic runs of length 1 and 500 of length 2 (= 2000 bp);
    # 4 indels in each class, 3 of them frameshift-length
    runs = np.array([1000, 500, 0, 0, 0, 0, 0, 0.])
    by_run = lambda a, b: np.array([a, b, 0, 0, 0, 0, 0, 0])
    bg = estimate_background(snvs, opp, intron_indels_by_run=by_run(4, 4),
                             intron_frameshifts_by_run=by_run(3, 3), intron_runs=runs)
    assert bg.snv_rate[0] == 0.03 and bg.snv_rate[1] == 0.01 and bg.snv_rate[2:].sum() == 0
    assert bg.indel_rate.tolist() == [0.004, 0.008, 0, 0, 0, 0, 0, 0]
    assert bg.frameshift_rate.tolist() == [0.003, 0.006, 0, 0, 0, 0, 0, 0]

    gene = {c: np.zeros(96) for c in ["synonymous", "missense", "nonsense"]}
    gene["synonymous"][0] = 100      # 100 sites x 0.03 = 3
    gene["missense"][1] = 300        # 300 sites x 0.01 = 3
    gene["nonsense"][0] = 10         # 10 x 0.03 = 0.3
    cds_runs = by_run(300, 100)
    e = expected_counts(gene, cds_runs=cds_runs, intron_opportunities=opp, intron_runs=runs, bg=bg)
    assert e["synonymous"] == pytest.approx(3) and e["missense"] == pytest.approx(3)
    assert e["nonsense"] == pytest.approx(0.3)
    assert e["frameshift"] == pytest.approx(300 * 0.003 + 100 * 0.006)   # 1.5
    assert e["intron_snv"] == pytest.approx(40)                    # = all intronic SNVs
    assert e["intron_indel"] == pytest.approx(8)                   # = all intronic indels

    # observed: missense 9 (3x), synonymous 3 (1x), intronic SNVs 80 (2x the cohort rate),
    # intronic indels 24 (3x the cohort rate)
    counts = {"synonymous": 3, "missense": 9, "nonsense": 0, "frameshift": 3,
              "intron_snv": 80, "intron_indel": 24}
    res = {(r["model"], r["class"]): r for r in run_models(counts, e)}
    assert res["dNdS", "missense"]["ratio"] == pytest.approx(3.0)      # (9/3)/(3/3)
    assert res["intron", "missense"]["ratio"] == pytest.approx(1.5)    # (9/3)/(80/40)
    assert res["intron", "missense"]["expected"] == pytest.approx(6)   # 3 x 2
    assert res["dNdS", "frameshift"]["ratio"] == pytest.approx(2.0)    # (3/1.5)/(3/3)
    assert res["intron", "frameshift"]["ratio"] == pytest.approx(2 / 3)  # (3/1.5)/(24/8)
    assert res["dNdS", "nonsense"]["ratio"] == 0


# ----------------------------------------------------------------- 2. invariances
def random_gene(rng):
    opp = {c: rng.integers(0, 200, 96).astype(float) for c in ["synonymous", "missense", "nonsense"]}
    opp["missense"] *= 3                                   # missense sites are the most common
    opp["nonsense"] = (opp["nonsense"] / 10).round()
    return opp


def test_ratios_do_not_depend_on_the_overall_mutation_rate():
    """Multiplying every neutral rate by the same constant changes no ratio: only relative
    rates matter. (Each gene's own reference absorbs the absolute rate.)"""
    rng = np.random.default_rng(1)
    gene, intron_opp = random_gene(rng), rng.integers(0, 5000, 96).astype(float)
    cds_runs, intron_runs = rng.integers(0, 2000, 8) * 1.0, rng.integers(0, 30000, 8) * 1.0
    bg = Background(rng.random(96) * 1e-3, rng.random(8) * 1e-3, rng.random(8) * 1e-3)
    bg10 = Background(bg.snv_rate * 10, bg.indel_rate * 10, bg.frameshift_rate * 10)
    counts = {"synonymous": 7, "missense": 40, "nonsense": 9, "frameshift": 6,
              "intron_snv": 300, "intron_indel": 30}
    a = run_models(counts, expected_counts(gene, cds_runs, intron_opp, intron_runs, bg))
    b = run_models(counts, expected_counts(gene, cds_runs, intron_opp, intron_runs, bg10))
    for x, y in zip(a, b):
        assert x["ratio"] == pytest.approx(y["ratio"])
        assert x["ci_low"] == pytest.approx(y["ci_low"])


# ----------------------------------------------------------------- 3. simulations
# Run-length composition, as in the real data: introns have many more long homopolymer
# runs than coding sequence, and the indel rate per run rises steeply with run length.
INTRON_RUN_SHARE = np.array([.719, .186, .062, .021, .0074, .0021, .0008, .0011])
CDS_RUN_SHARE = np.array([.726, .201, .051, .016, .0046, .0011, .0002, 1e-5])
TRUE_INDEL_PER_RUN = 2e-3 * np.array([1, 1.7, 3.1, 5.3, 9.7, 33, 100, 460])
TRUE_FS_FRACTION = np.array([.7, .75, .8, .85, .9, .9, .9, .9])


def simulate(rng, selection=None, gene_rate=1.0, n_genes=200):
    """One simulated cohort.
    True neutral rates (per SNV channel, per run-length class for indels) apply to every
    gene; each gene's rate is also multiplied by its own random factor (the focus gene:
    gene_rate). selection: {class: factor} multiplies the focus gene's expected count of
    that class. Returns (counts of the focus gene, expected counts from the *estimated*
    background)."""
    selection = selection or {}
    true_snv = rng.gamma(2, 1e-2, 96)
    true_fs = TRUE_INDEL_PER_RUN * TRUE_FS_FRACTION

    # background: pooled introns of many genes, each with its own rate factor
    intron_opp = rng.integers(1000, 20000, (n_genes, 96)).astype(float)
    intron_runs = np.outer(intron_opp.sum(1) / 3 / 1.4, INTRON_RUN_SHARE).round()
    factors = rng.lognormal(0, 0.3, n_genes)
    intron_snvs = rng.poisson(factors[:, None] * intron_opp * true_snv)
    intron_fs = rng.poisson(factors[:, None] * intron_runs * true_fs)
    intron_indels = intron_fs + rng.poisson(factors[:, None] * intron_runs
                                            * (TRUE_INDEL_PER_RUN - true_fs))
    bg = estimate_background(intron_snvs.sum(0), intron_opp.sum(0),
                             intron_indels.sum(0), intron_fs.sum(0), intron_runs.sum(0))

    # focus gene: its introns are those of background gene 0
    gene = random_gene(rng)
    cds_runs = (15000 * CDS_RUN_SHARE).round()
    truth = Background(true_snv * gene_rate, TRUE_INDEL_PER_RUN * gene_rate, true_fs * gene_rate)
    mean = expected_counts(gene, cds_runs, intron_opp[0], intron_runs[0], truth)
    counts = {k: rng.poisson(v * selection.get(k, 1.0)) for k, v in mean.items()}
    return counts, expected_counts(gene, cds_runs, intron_opp[0], intron_runs[0], bg)


def run_sims(n, **kw):
    rng = np.random.default_rng(2024)
    return [{(r["model"], r["class"]): r for r in run_models(*simulate(rng, **kw))}
            for _ in range(n)]


@pytest.mark.parametrize("gene_rate", [0.5, 1.0, 3.0])
def test_neutral_gene_gives_ratio_one_and_correct_ci_coverage(gene_rate):
    """No selection: the median ratio is ~1 and the 95% CI contains 1 in >=93% of
    simulations, whatever the gene's own mutation rate (both models adjust for it)."""
    sims = run_sims(1000, gene_rate=gene_rate)
    for key in sims[0]:
        ratios = np.array([s[key]["ratio"] for s in sims])
        covered = np.mean([s[key]["ci_low"] <= 1 <= s[key]["ci_high"] for s in sims])
        assert 0.85 < np.median(ratios[np.isfinite(ratios)]) < 1.15, key
        assert covered >= 0.93, (key, covered)


@pytest.mark.parametrize("cls,factor", [("missense", 1.5), ("nonsense", 4.0), ("frameshift", 3.0)])
def test_injected_selection_is_recovered(cls, factor):
    """Selection injected into one class is recovered by both models; other classes stay ~1."""
    sims = run_sims(500, selection={cls: factor}, gene_rate=2.0)
    for (model, c) in sims[0]:
        median = np.median([s[model, c]["ratio"] for s in sims])
        target = factor if c == cls else 1.0
        assert median == pytest.approx(target, rel=0.15), (model, c, median)


def test_rate_model_failure_mode():
    """The difference between the two models: if the gene's CDS mutates faster than its
    introns (e.g. a coding-specific artefact or process), the intron model reports that as
    selection on every class, while dN/dS (calibrated on synonymous) does not."""
    rng = np.random.default_rng(7)
    sims = []
    for _ in range(300):
        counts, exp = simulate(rng, selection={"synonymous": 2, "missense": 2, "nonsense": 2})
        sims.append({(r["model"], r["class"]): r["ratio"] for r in run_models(counts, exp)})
    for c in ["missense", "nonsense"]:
        assert np.median([s["intron", c] for s in sims]) == pytest.approx(2.0, rel=0.15)
        assert np.median([s["dNdS", c] for s in sims]) == pytest.approx(1.0, rel=0.15)


def test_flat_indel_rate_would_be_biased():
    """Why indel rates are per run-length class: with the real-data composition (introns
    rich in long runs), one rate per bp overestimates coding frameshifts by ~1.6x, so a
    neutral gene would look under negative selection. The per-class expectation is exact."""
    intron_bp = INTRON_RUN_SHARE @ np.arange(1, 9)
    cds_bp = CDS_RUN_SHARE @ np.arange(1, 9)
    true_fs = TRUE_INDEL_PER_RUN * TRUE_FS_FRACTION
    flat = (true_fs @ INTRON_RUN_SHARE) / intron_bp * cds_bp         # per bp, from introns
    by_class = true_fs @ CDS_RUN_SHARE                                 # what the model uses
    assert flat / by_class > 1.4
