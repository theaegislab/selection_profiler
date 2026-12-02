"""From labelled mutations to selection estimates, for every gene and cohort."""
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

from .genes import CLASSES
from .models import estimate_background, expected_counts, run_models

COUNTED = ["synonymous", "missense", "nonsense", "frameshift", "intron_snv", "intron_indel"]


def hypermutated(muts, span_bp, max_per_mb):
    """Samples with more than max_per_mb mutations per Mb over span_bp sequenced bases.
    Returns a DataFrame (sample, n_mutations, per_mb) of the samples to exclude."""
    n = muts.groupby("sample").size().rename("n_mutations").reset_index()
    n["per_mb"] = n.n_mutations / (span_bp / 1e6)
    return n[n.per_mb > max_per_mb].reset_index(drop=True)


def cohort_background(labelled, intron_opp, intron_bp):
    """Neutral rates of one cohort, pooled over the introns of all genes.
    labelled:   that cohort's labelled mutations (columns label, channel, indel_length)
    intron_opp: {gene: length-96 array}, intron_bp: {gene: int}"""
    snvs = labelled[labelled.label == "intron_snv"]
    indels = labelled[labelled.label == "intron_indel"]
    return estimate_background(
        intron_snvs_by_channel=np.bincount(snvs.channel.astype(int), minlength=96),
        intron_opportunities=sum(intron_opp.values()),
        n_intron_indels=len(indels),
        n_intron_frameshift_length=int((indels.indel_length % 3 != 0).sum()),
        intron_bp=sum(intron_bp.values()))


def estimate_all(labelled, genes, opportunities):
    """labelled:      mutations with columns gene, cohort, sample, label, channel, indel_length
    genes:         DataFrame with gene, cds_length, intron_bp
    opportunities: DataFrame with gene, type and the 96 channel columns
    Returns one row per gene x cohort x model x class."""
    channels = [c for c in opportunities.columns if ">" in c]       # the 96 channel columns
    assert len(channels) == 96
    opp = {(g, t): v for g, t, v in zip(opportunities.gene, opportunities.type,
                                        opportunities[channels].to_numpy(float))}
    intron_opp = {g: opp[g, "intron"] for g in genes.gene}
    intron_bp = dict(zip(genes.gene, genes.intron_bp))

    rows = []
    for cohort, sub in labelled.groupby("cohort"):
        bg = cohort_background(sub, intron_opp, intron_bp)
        counts = sub.groupby(["gene", "label"]).size()
        for g in genes.itertuples():
            observed = {k: int(counts.get((g.gene, k), 0)) for k in COUNTED}
            exp = expected_counts({c: opp[g.gene, c] for c in CLASSES}, g.cds_length,
                                  intron_opp[g.gene], g.intron_bp, bg)
            for r in run_models(observed, exp):
                rows.append({"gene": g.gene, "cohort": cohort, **r})
    res = pd.DataFrame(rows)
    # Benjamini-Hochberg q-value across genes, separately per cohort x model x class
    res["q_value"] = np.nan
    for _, idx in res.groupby(["cohort", "model", "class"]).groups.items():
        ok = res.loc[idx, "p_value"].notna()
        res.loc[idx[ok], "q_value"] = false_discovery_control(res.loc[idx[ok], "p_value"])
    return res
