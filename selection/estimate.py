"""From labelled mutations to selection estimates, for every gene and cohort."""
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

from .genes import CLASSES, MAX_RUN, RUN_CLASSES
from .models import estimate_background, expected_counts, run_models

COUNTED = ["synonymous", "missense", "nonsense", "frameshift", "intron_snv", "intron_indel"]


def hypermutated(muts, span_bp, max_per_mb):
    """Samples with more than max_per_mb mutations per Mb over span_bp sequenced bases.
    Returns a DataFrame (sample, n_mutations, per_mb) of the samples to exclude."""
    n = muts.groupby("sample").size().rename("n_mutations").reset_index()
    n["per_mb"] = n.n_mutations / (span_bp / 1e6)
    return n[n.per_mb > max_per_mb].reset_index(drop=True)


def cohort_background(labelled, intron_opp, intron_runs):
    """Neutral rates of one cohort, pooled over the introns of all genes.
    labelled:    that cohort's labelled mutations (columns label, channel, run_class,
                 indel_length)
    intron_opp:  {gene: length-96 array}; intron_runs: {gene: length-MAX_RUN array}"""
    snvs = labelled[labelled.label == "intron_snv"]
    indels = labelled[labelled.label == "intron_indel"]
    fs = indels[indels.indel_length % 3 != 0]
    by_run = lambda d: np.bincount(d.run_class.astype(int), minlength=MAX_RUN)
    return estimate_background(
        intron_snvs_by_channel=np.bincount(snvs.channel.astype(int), minlength=96),
        intron_opportunities=sum(intron_opp.values()),
        intron_indels_by_run=by_run(indels),
        intron_frameshifts_by_run=by_run(fs),
        intron_runs=sum(intron_runs.values()))


def estimate_all(labelled, genes, opportunities, indel_opportunities):
    """labelled:            mutations with columns gene, cohort, label, channel (intronic
                         SNVs), run_class (intronic indels), indel_length
    genes:               DataFrame with column gene
    opportunities:       DataFrame with gene, type and the 96 channel columns
    indel_opportunities: DataFrame with gene, type (cds / intron) and the RUN_CLASSES columns
    Returns one row per gene x cohort x model x class."""
    channels = [c for c in opportunities.columns if ">" in c]       # the 96 channel columns
    assert len(channels) == 96
    opp = {(g, t): v for g, t, v in zip(opportunities.gene, opportunities.type,
                                        opportunities[channels].to_numpy(float))}
    intron_opp = {g: opp[g, "intron"] for g in genes.gene}
    runs = {(g, t): v for g, t, v in zip(indel_opportunities.gene, indel_opportunities.type,
                                         indel_opportunities[RUN_CLASSES].to_numpy(float))}
    intron_runs = {g: runs[g, "intron"] for g in genes.gene}

    rows = []
    for cohort, sub in labelled.groupby("cohort"):
        bg = cohort_background(sub, intron_opp, intron_runs)
        counts = sub.groupby(["gene", "label"]).size()
        for g in genes.itertuples():
            observed = {k: int(counts.get((g.gene, k), 0)) for k in COUNTED}
            exp = expected_counts({c: opp[g.gene, c] for c in CLASSES}, runs[g.gene, "cds"],
                                  intron_opp[g.gene], intron_runs[g.gene], bg)
            for r in run_models(observed, exp):
                rows.append({"gene": g.gene, "cohort": cohort, **r})
    res = pd.DataFrame(rows)
    # Benjamini-Hochberg q-value across genes, separately per cohort x model x class
    res["q_value"] = np.nan
    for _, idx in res.groupby(["cohort", "model", "class"]).groups.items():
        ok = res.loc[idx, "p_value"].notna()
        res.loc[idx[ok], "q_value"] = false_discovery_control(res.loc[idx[ok], "p_value"])
    return res
