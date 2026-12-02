"""The two selection models.

Both models report, for a mutation class X in one gene and one cohort,

    ratio = (observed_X / expected_X) / (observed_ref / expected_ref)

where "ref" is a set of mutations in the SAME gene that we assume are neutral:

  * dN/dS model  -> ref = synonymous SNVs in the gene's CDS
  * intron model -> ref = mutations in the gene's own introns
                    (intronic SNVs for missense/nonsense, intronic indels for frameshifts)

The expected_* values come from the cohort's neutral mutation rates (`Background`),
estimated from intronic mutations pooled across all genes analysed:
  * SNVs: a rate per site for each of the 96 trinucleotide channels;
  * indels: a rate per homopolymer run for each run-length class (1..7, >= 8), for all
    indels and for frameshift-length indels (length not a multiple of 3). Indel rates rise
    steeply with run length and introns have more long runs than coding sequence, so a
    single rate per bp would overestimate coding indels. Dividing by the reference
cancels the gene's overall mutation rate, so only the *relative* rates matter:
ratio = 1 means no selection, > 1 positive selection, < 1 negative selection.

Confidence interval: conditional on the total n = observed_X + observed_ref,
observed_X ~ Binomial(n, p) with p = ratio*E_X / (ratio*E_X + E_ref). The exact
(Clopper-Pearson) interval for p is converted to an interval for the ratio. The p-value
is the two-sided exact binomial test of ratio = 1.
"""
from dataclasses import dataclass

import numpy as np
from scipy.stats import beta, binomtest


@dataclass
class Background:
    """Neutral mutation rates of one cohort."""
    snv_rate: np.ndarray        # length 96: intronic SNVs / intronic opportunities, per channel
    indel_rate: np.ndarray      # per run-length class: intronic indels / intronic runs
    frameshift_rate: np.ndarray # per run-length class: intronic indels of length not a
                                # multiple of 3 / intronic runs


def _per(n, d):
    d = np.asarray(d, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(d > 0, np.asarray(n, float) / d, 0.0)


def estimate_background(intron_snvs_by_channel, intron_opportunities,
                        intron_indels_by_run, intron_frameshifts_by_run, intron_runs):
    """Pooled over genes: arrays are sums across all genes' introns.
    *_by_run and intron_runs are arrays over the run-length classes."""
    return Background(snv_rate=_per(intron_snvs_by_channel, intron_opportunities),
                      indel_rate=_per(intron_indels_by_run, intron_runs),
                      frameshift_rate=_per(intron_frameshifts_by_run, intron_runs))


def ratio_ci(obs, obs_ref, exp, exp_ref, alpha=0.05):
    """(obs/exp) / (obs_ref/exp_ref), with exact conditional CI and p-value.
    Returns dict(ratio, ci_low, ci_high, p_value)."""
    n = obs + obs_ref
    if n == 0 or exp <= 0 or exp_ref <= 0:
        return {"ratio": np.nan, "ci_low": np.nan, "ci_high": np.nan, "p_value": np.nan}
    to_ratio = lambda p: np.inf if p >= 1 else p / (1 - p) * exp_ref / exp
    p_low = 0.0 if obs == 0 else beta.ppf(alpha / 2, obs, n - obs + 1)
    p_high = 1.0 if obs == n else beta.ppf(1 - alpha / 2, obs + 1, n - obs)
    return {"ratio": to_ratio(obs / n),
            "ci_low": to_ratio(p_low),
            "ci_high": to_ratio(p_high),
            "p_value": binomtest(obs, n, exp / (exp + exp_ref)).pvalue}


def expected_counts(opp, cds_runs, intron_opportunities, intron_runs, bg):
    """Expected neutral counts in one gene and cohort, before any gene-specific scaling.
    opp: {class: length-96 array}; *_runs: homopolymer runs per run-length class."""
    return {
        "synonymous": bg.snv_rate @ opp["synonymous"],
        "missense": bg.snv_rate @ opp["missense"],
        "nonsense": bg.snv_rate @ opp["nonsense"],
        "frameshift": bg.frameshift_rate @ cds_runs,
        "intron_snv": bg.snv_rate @ intron_opportunities,
        "intron_indel": bg.indel_rate @ intron_runs,
    }


def run_models(counts, exp):
    """Both models for one gene and cohort.

    counts: observed counts with keys synonymous, missense, nonsense, frameshift,
            intron_snv, intron_indel
    exp:    expected counts with the same keys, from expected_counts()
    Returns a list of result rows."""
    reference = {
        "dNdS":   {"missense": "synonymous", "nonsense": "synonymous", "frameshift": "synonymous"},
        "intron": {"missense": "intron_snv", "nonsense": "intron_snv", "frameshift": "intron_indel"},
    }
    rows = []
    for model, refs in reference.items():
        for cls, ref in refs.items():
            res = ratio_ci(counts[cls], counts[ref], exp[cls], exp[ref])
            rows.append({"model": model, "class": cls,
                         "observed": counts[cls],
                         # neutral expectation after scaling to the gene's own reference rate
                         "expected": exp[cls] * counts[ref] / exp[ref] if exp[ref] > 0 else np.nan,
                         "reference": ref, "observed_reference": counts[ref], **res})
    return rows
