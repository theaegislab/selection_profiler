"""Step 5. The figure, plus a one-row-per-gene summary table.

  A  KMT2C: observed/expected for missense, nonsense and frameshift mutations, in breast
     cancer and in all other cancers, by both models (95% CI).
  B  All IMPACT-468 genes and TTN: the same ratio for every gene (grey dots), with KMT2C and
     TTN highlighted. One panel per model x class; within a panel, breast vs other.

dN/dS frameshift is NOT shown (it stays in the results table): it scales an intronic indel
rate by the gene's synonymous SNV rate, i.e. assumes every gene's indel:SNV rate ratio is
the cohort's, an assumption we consider too strong.

Writes results/figure_selection.png and .pdf, and results/summary_by_gene.tsv.
Usage: python scripts/05_figure.py [results_table]   (default results/selection_all_genes.tsv)
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config

COHORTS = ["breast", "other"]
COHORT_LABEL = {"breast": "Breast (TCGA-BRCA)", "other": "Other cancers"}
COLOR = {"breast": "#257de0", "other": "#f47230"}          # categorical slots 1 and 2
MODELS = ["dNdS", "intron"]
MODEL_LABEL = {"dNdS": "dN/dS model", "intron": "intron model"}
MARKER = {"dNdS": "o", "intron": "s"}
CLASSES = ["missense", "nonsense", "frameshift"]
NOT_SHOWN = {("dNdS", "frameshift")}                       # see module docstring
LIMITS = (0.1, 100)                                        # y range of panel B
LIMITS_A = (0.25, 25)                                      # x range of panel A
GREY, INK, INK2 = "#b5b5b5", "#191919", "#666666"


def clip(x, limits=LIMITS):
    return np.clip(x, limits[0] * 1.05, limits[1] / 1.05)


def dodge(ys, gap=0.13):
    """Label positions on a log axis: keep labels >= gap decades apart, pushing lower ones
    down (and back up if pushed below the axis). Returns positions in the input order."""
    order = np.argsort(ys)[::-1]
    out = np.array(ys, float)
    prev = None
    for i in order:
        if prev is not None:
            out[i] = min(out[i], prev / 10 ** gap)
        prev = out[i]
    low = LIMITS[0] * 1.3
    if len(out) and out.min() < low:                   # shift the stack back inside
        out *= low / out.min()
    return out


def panel_a(ax, res, cohort_n):
    """Forest plot for the focus gene."""
    k = res[res.gene == config.FOCUS_GENE].set_index(["cohort", "model", "class"])
    rows = [(c, m) for c in CLASSES for m in MODELS if (m, c) not in NOT_SHOWN]
    for i, (cls, model) in enumerate(rows):
        for j, cohort in enumerate(COHORTS):
            r = k.loc[cohort, model, cls]
            y = i + (j - 0.5) * 0.32
            lo, hi = clip(r.ci_low, LIMITS_A), clip(r.ci_high, LIMITS_A)
            ax.plot([lo, hi], [y, y], color=COLOR[cohort], lw=2, solid_capstyle="round")
            ax.plot(clip(r.ratio, LIMITS_A), y, MARKER[model], ms=8, color=COLOR[cohort],
                    mfc=COLOR[cohort] if model == "dNdS" else "white", mew=2)
            ax.text(LIMITS_A[1] * 1.15, y, f"{r.ratio:.2f}  ({r.observed}/{r.expected:.1f})",
                    va="center", fontsize=7.5, color=INK2)
    ax.axvline(1, color=INK2, lw=1, ls="--", zorder=0)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([f"{c}\n{MODEL_LABEL[m]}" for c, m in rows], fontsize=8.5)
    for i in (1.5, 3.5):
        ax.axhline(i, color="#e5e5e5", lw=1)
    ax.invert_yaxis()
    ax.set_xscale("log")
    ax.set_xlim(*LIMITS_A)
    ax.set_xlabel("observed / expected (95% CI)")
    ax.set_title(f"A   {config.FOCUS_GENE}", loc="left", fontweight="bold")
    ax.annotate("ratio  (observed/expected)", xy=(1.02, 1.01), xycoords="axes fraction",
                fontsize=7.5, color=INK2)
    handles = [plt.Line2D([], [], color=COLOR[c], lw=2, marker="o", ms=7,
                          label=f"{COHORT_LABEL[c]} (n={cohort_n[c]})") for c in COHORTS]
    handles += [plt.Line2D([], [], color=INK2, lw=0, marker=MARKER[m], ms=7, mew=2,
                           mfc=INK2 if m == "dNdS" else "white", label=MODEL_LABEL[m])
                for m in MODELS]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.09), ncol=2,
              fontsize=7.5, frameon=False)


def panel_b(ax, res, model, cls, rng):
    """All genes as grey dots; KMT2C and the control genes highlighted and labelled."""
    sub = res[(res.model == model) & (res["class"] == cls)]
    highlight = [config.FOCUS_GENE, *config.CONTROL_GENES]
    for j, cohort in enumerate(COHORTS):
        s = sub[(sub.cohort == cohort) & np.isfinite(sub.ratio)]
        bg = s[~s.gene.isin(highlight)]
        ax.scatter(j + rng.uniform(-0.18, 0.18, len(bg)), clip(bg.ratio), s=6, color=GREY,
                   lw=0, zorder=1)
        top = bg.nsmallest(2, "p_value")          # the two most significant genes, right
        for name, y in zip(top.gene, dodge(clip(top.ratio.to_numpy()))):
            ax.text(j + 0.22, y, name, fontsize=6.5, color=INK2, va="center")
        shown = [g for g in highlight if (s.gene == g).any()]
        ys = {g: clip(s.loc[s.gene == g, "ratio"].iloc[0]) for g in shown}
        for gene in shown:
            is_focus = gene == config.FOCUS_GENE
            filled = is_focus and model == "dNdS"              # same convention as panel A
            ax.scatter(j, ys[gene], s=40, zorder=3, marker=MARKER[model],
                       color=COLOR[cohort] if filled else "white",
                       edgecolor=COLOR[cohort] if is_focus else INK, lw=1.5)
        if cohort == "breast":                                 # label once, left of the strip
            for gene, y in zip(shown, dodge([ys[g] for g in shown], gap=0.16)):
                ax.text(j - 0.24, y, gene, fontsize=7, ha="right", va="center", color=INK,
                        fontweight="bold" if gene == config.FOCUS_GENE else "normal")
    ax.axhline(1, color=INK2, lw=1, ls="--", zorder=0)
    ax.set_yscale("log")
    ax.set_ylim(*LIMITS)
    ax.set_xlim(-0.7, 1.7)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["breast", "other"], fontsize=8)
    ax.set_title(cls, fontsize=9)


def summary_table(res):
    """One row per gene: ratio and q-value for every cohort x model x class."""
    wide = res.pivot_table(index="gene", columns=["cohort", "model", "class"],
                           values=["ratio", "q_value"])
    wide.columns = [f"{c}_{m}_{k}_{v}" for v, c, m, k in wide.columns]
    return wide.sort_index(axis=1)


def main():
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else config.RESULTS / "selection_all_genes.tsv"
    res = pd.read_csv(path, sep="\t")
    cohorts_file = path.parent / "cohorts.tsv"
    cohort_n = (pd.read_csv(cohorts_file, sep="\t", index_col=0).n_tumours.to_dict()
                if cohorts_file.exists() else {c: "?" for c in COHORTS})
    n_genes = res.gene.nunique()

    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                         "ytick.color": INK2, "font.size": 9})
    fig = plt.figure(figsize=(13, 6.2))
    grid = fig.add_gridspec(2, 5, width_ratios=[2.4, 0.75, 1, 1, 1], wspace=0.35, hspace=0.45)
    panel_a(fig.add_subplot(grid[:, 0]), res, cohort_n)

    rng = np.random.default_rng(0)
    for i, model in enumerate(MODELS):
        for j, cls in enumerate(CLASSES):
            if (model, cls) in NOT_SHOWN:
                ax = fig.add_subplot(grid[i, 2 + j])
                ax.axis("off")
                ax.set_title(cls, fontsize=9)
                ax.text(0.5, 0.5, "dN/dS not shown\nfor frameshifts:\nassumes the gene's\n"
                        "indel:SNV rate ratio\nequals the cohort's",
                        transform=ax.transAxes, ha="center", va="center", fontsize=7.5,
                        color=INK2)
                continue
            ax = fig.add_subplot(grid[i, 2 + j])
            panel_b(ax, res, model, cls, rng)
            if j == 0:
                ax.set_ylabel(f"{MODEL_LABEL[model]}\nobserved / expected")
            else:
                ax.set_yticklabels([])
    fig.text(0.47, 0.955, f"B   {n_genes} genes: IMPACT-468 panel + TTN", fontweight="bold",
             fontsize=10)
    fig.text(0.47, 0.01, "Grey: one dot per gene (two most significant labelled). "
             f"Values beyond {LIMITS[0]:g}-{LIMITS[1]:g} (A: {LIMITS_A[0]:g}-{LIMITS_A[1]:g}) "
             "are drawn at the edge.",
             fontsize=7.5, color=INK2)

    out = path.parent
    for ext in ("png", "pdf"):
        fig.savefig(out / f"figure_selection.{ext}", dpi=200, bbox_inches="tight")
    summary_table(res).to_csv(out / "summary_by_gene.tsv", sep="\t")
    print(f"wrote {out / 'figure_selection.png'} and {out / 'summary_by_gene.tsv'}")


if __name__ == "__main__":
    main()
