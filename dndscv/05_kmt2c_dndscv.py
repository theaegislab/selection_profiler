"""Step 5. KMT2C under dndscv: observed / expected with 95% CIs, per class and cohort.

  python dndscv/05_kmt2c_dndscv.py [GENE]        (default KMT2C)

Ratios and CIs: missense, nonsense, essential splice from dndscv::geneci (profile likelihood);
frameshift = wind with the likelihood-ratio CI from 02_run_dndscv.R. Observed counts are
dndscv's (n_mis, n_non, n_spl from sel_cv; n_indused, unique frameshifts, from geneindels);
expected = observed / ratio, i.e. the expected count under neutrality after dndscv's per-gene
rate adjustment (for frameshifts: exp_indcv).

Writes dndscv/results/<gene>_dndscv.tsv and <gene>_dndscv.png/.pdf.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator, NullFormatter

RES = Path(__file__).resolve().parent / "results"
COHORTS = ["breast", "other"]
COHORT_LABEL = {"breast": "Breast (TCGA-BRCA)", "other": "Other cancers"}
COLOR = {"breast": "#257de0", "other": "#f47230"}
CLASSES = ["missense", "nonsense", "essential splice", "frameshift"]
LIMITS = (0.1, 1000)
INK, INK2 = "#191919", "#666666"


def table(gene):
    rows = []
    for c in COHORTS:
        ci = pd.read_csv(RES / f"{c}_geneci.tsv", sep="\t").set_index("gene").loc[gene]
        sel = pd.read_csv(RES / f"{c}_sel_cv.tsv", sep="\t").set_index("gene_name").loc[gene]
        ind = pd.read_csv(RES / f"{c}_geneindels.tsv", sep="\t").set_index("gene_name").loc[gene]
        for cls, key, n, q in (("missense", "mis", sel.n_mis, sel.qmis_cv),
                               ("nonsense", "non", sel.n_non, sel.qtrunc_cv),
                               ("essential splice", "spl", sel.n_spl, sel.qtrunc_cv)):
            w = ci[f"{key}_mle"]
            rows.append(dict(gene=gene, cohort=c, cls=cls, observed=int(n),
                             expected=n / w if w > 0 else np.nan, ratio=w,
                             ci_low=ci[f"{key}_low"], ci_high=ci[f"{key}_high"], q_value=q))
        rows.append(dict(gene=gene, cohort=c, cls="frameshift", observed=int(ind.n_indused),
                         expected=ind.exp_indcv, ratio=ind.wind, ci_low=ind.wind_low,
                         ci_high=ind.wind_high, q_value=ind.qind))
    t = pd.DataFrame(rows).rename(columns={"cls": "class"})
    t["q_test"] = t["class"].map({"missense": "qmis_cv", "nonsense": "qtrunc_cv (nonsense+splice)",
                                  "essential splice": "qtrunc_cv (nonsense+splice)",
                                  "frameshift": "qind_cv"})
    return t


def figure(t, gene):
    fig, ax = plt.subplots(figsize=(8.5, 5.5))
    ticks, labels = [], []
    for i, cls in enumerate(CLASSES):
        y0 = -i
        ticks.append(y0 - 0.15)
        labels.append(cls)
        for k, c in enumerate(COHORTS):
            r = t[(t["class"] == cls) & (t.cohort == c)].iloc[0]
            y = y0 - 0.3 * k
            lo, hi = np.clip([r.ci_low, r.ci_high], LIMITS[0], LIMITS[1])
            ax.plot([lo, hi], [y, y], color=COLOR[c], lw=2.5, solid_capstyle="round")
            ax.plot(np.clip(r.ratio, *LIMITS), y, "o", ms=9, color=COLOR[c], mec="white", mew=1)
            ax.text(LIMITS[1] * 1.6, y, f"{r.ratio:.2f} ({r.ci_low:.2f}-{r.ci_high:.2f})   "
                    f"{r.observed}/{r.expected:.1f}", va="center", fontsize=8, color=INK)
    ax.text(LIMITS[1] * 1.6, 0.42, "ratio (95% CI)   observed/expected", fontsize=8, color=INK2)
    ax.set_xscale("log")
    ax.set_xlim(*LIMITS)
    ax.xaxis.set_major_locator(FixedLocator([0.1, 1, 10, 100, 1000]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_locator(LogLocator(subs=np.arange(2, 10)))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.axvline(1, color=INK2, ls="--", lw=1)
    ax.set_yticks(ticks, labels)
    ax.set_ylim(-len(CLASSES) + 0.4, 0.7)
    ax.set_xlabel("dndscv observed / expected (95% CI)")
    ax.set_title(f"{gene}: dndscv", loc="left", fontweight="bold")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    handles = [plt.Line2D([], [], color=COLOR[c], lw=2.5, marker="o", label=COHORT_LABEL[c])
               for c in COHORTS]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2,
              frameon=False)
    fig.text(0.01, 0.01, "Frameshift: unique frameshift indels vs dndscv's indel regression "
             "(in-frame indels excluded); CI: likelihood ratio under dndscv's negative binomial "
             "model.", fontsize=7, color=INK2)
    fig.tight_layout(rect=(0, 0.03, 0.72, 1))
    for ext in ("png", "pdf"):
        fig.savefig(RES / f"{gene}_dndscv.{ext}", dpi=150)


def main():
    gene = sys.argv[1] if len(sys.argv) > 1 else "KMT2C"
    t = table(gene)
    t.to_csv(RES / f"{gene}_dndscv.tsv", sep="\t", index=False)
    print(t.drop(columns="q_test").round(3).to_string(index=False))
    figure(t, gene)
    print(f"wrote {RES / f'{gene}_dndscv.png'} and {RES / f'{gene}_dndscv.tsv'}")


if __name__ == "__main__":
    main()
