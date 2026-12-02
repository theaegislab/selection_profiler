"""The two selection models.

Both models report, for a mutation class X in one gene and one cohort,

    ratio = (observed_X / expected_X) / (observed_ref / expected_ref)

where "ref" is a set of mutations in the SAME gene that we assume are neutral:

  * dN/dS model  -> ref = synonymous SNVs in the gene's CDS
  * intron model -> ref = mutations in the gene's own introns
                    (intronic SNVs for missense/nonsense, intronic indels for frameshifts)

The expected_* values come from the cohort's neutral mutation rates (`Background`):
a rate per site for each of the 96 SNV channels and an indel rate per bp, both estimated
from intronic mutations pooled across all genes analysed. Dividing by the reference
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
    snv_rate: np.ndarray       # length 96: intronic SNVs / intronic opportunities, per channel
    indel_rate: float          # intronic indels per intronic bp
    frameshift_fraction: float # fraction of intronic indels whose length is not a multiple of 3


def estimate_background(intron_snvs_by_channel, intron_opportunities,
                        n_intron_indels, n_intron_frameshift_length, intron_bp):
    """Pooled over genes: arrays/numbers are sums across all genes' introns."""
    with np.errstate(divide="ignore", invalid="ignore"):
        rate = np.where(intron_opportunities > 0,
                        intron_snvs_by_channel / intron_opportunities, 0.0)
    return Background(snv_rate=rate,
                      indel_rate=n_intron_indels / intron_bp,
                      frameshift_fraction=n_intron_frameshift_length / n_intron_indels)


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


def expected_counts(opp, cds_length, intron_opportunities, intron_bp, bg):
    """Expected neutral counts in one gene and cohort, before any gene-specific scaling."""
    return {
        "synonymous": bg.snv_rate @ opp["synonymous"],
        "missense": bg.snv_rate @ opp["missense"],
        "nonsense": bg.snv_rate @ opp["nonsense"],
        "frameshift": bg.indel_rate * cds_length * bg.frameshift_fraction,
        "intron_snv": bg.snv_rate @ intron_opportunities,
        "intron_indel": bg.indel_rate * intron_bp,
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
