"""Step 4. dndscv results on their own: every gene, per class and cohort.

  python dndscv/04_dndscv_figure.py

One panel per class (missense, nonsense, frameshift: wmis_cv, wnon_cv, wind_cv from
<cohort>_sel_cv.tsv). In each, one strip per cohort: every gene with at least one mutation of
that class is a grey dot (jittered sideways); KMT2C (cohort colour), TTN (open black) and
classical cancer genes (dark grey) are highlighted and labelled. Genes with no mutation of
the class (ratio 0) cannot be drawn on a log axis: they are counted under each strip. Because
only genes with >= 1 mutation are drawn, the grey cloud sits above 1 for rare classes in a
small cohort (a single mutation in a gene with expected count 0.1 gives a ratio of 10).

Writes dndscv/results/dndscv_all_genes.png and .pdf.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator, NullFormatter

RES = Path(__file__).resolve().parent / "results"
COHORTS = ["breast", "other"]
COHORT_LABEL = {"breast": "breast", "other": "other cancers"}
COLOR = {"breast": "#257de0", "other": "#f47230"}           # as in the other figures
CLASSES = [("missense", "wmis_cv", "n_mis"),
           ("nonsense", "wnon_cv", "n_non"),
           ("frameshift", "wind_cv", "n_ind")]
CANCER_GENES = ["TP53", "PIK3CA", "PTEN", "KRAS", "APC", "ARID1A", "CDH1", "GATA3", "MAP3K1",
                "NF1", "RB1"]
LIMITS = (0.1, 1000)
GREY, DARK, INK, INK2 = "#bdbdbd", "#4a4a4a", "#191919", "#666666"


def plain_log(axis):
    axis.set_major_locator(FixedLocator([0.1, 1, 10, 100, 1000]))
    axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    axis.set_minor_locator(LogLocator(subs=np.arange(2, 10)))
    axis.set_minor_formatter(NullFormatter())


def clip(v):
    return np.clip(v, LIMITS[0] * 1.05, LIMITS[1] / 1.05)


def dodge(ys, gap=0.075):
    """Label heights (log10 units) at least `gap` apart, keeping the order of the points."""
    order = np.argsort(ys)
    out = np.array(ys, float)
    for k in range(1, len(order)):
        out[order[k]] = max(out[order[k]], out[order[k - 1]] + gap)
    top = np.log10(LIMITS[1]) - 0.05                       # shift back down if pushed off the top
    if len(out) and out.max() > top:
        out -= out.max() - top
    return out


def panel(ax, tables, cls, wcol, ncol):
    rng = np.random.default_rng(1)
    for k, cohort in enumerate(COHORTS):
        n_zero = (tables[cohort][ncol] == 0).sum()
        df = tables[cohort][tables[cohort][ncol] > 0]      # genes with >= 1 mutation of the class
        x = k + rng.uniform(-0.25, 0.25, len(df))
        ax.scatter(x, clip(df[wcol]), s=3, color=GREY, alpha=0.5, lw=0, rasterized=True)
        ax.text(k, LIMITS[0] * 0.55, f"{len(df):,} genes\n(+{n_zero:,} with none)", ha="center",
                va="top", fontsize=7, color=INK2)

        hl = df[df.gene_name.isin(CANCER_GENES + ["KMT2C", "TTN"])]
        side = -1 if k == 0 else 1                         # labels left of breast, right of other
        y = clip(hl[wcol].to_numpy(float))
        ly = 10 ** dodge(np.log10(y))
        for (_, r), yy, lyy in zip(hl.iterrows(), y, ly):
            g = r.gene_name
            if g == "KMT2C":
                ax.plot(k, yy, "o", ms=9, color=COLOR[cohort], mec="white", mew=1, zorder=4)
            elif g == "TTN":
                ax.plot(k, yy, "o", ms=8, mfc="white", mec=INK, mew=1.5, zorder=4)
            else:
                ax.plot(k, yy, "o", ms=5, color=DARK, zorder=3)
            tx = k + side * 0.42
            ax.plot([k + side * 0.06, tx - side * 0.02], [yy, lyy], color=INK2, lw=0.5)
            ax.text(tx, lyy, g, ha="right" if side < 0 else "left", va="center", fontsize=7,
                    color=INK, fontweight="bold" if g in ("KMT2C", "TTN") else "normal")

    ax.set_yscale("log")
    ax.set_ylim(*LIMITS)
    plain_log(ax.yaxis)
    ax.axhline(1, color=INK2, ls="--", lw=1)
    ax.set_xlim(-0.9, 1.9)
    ax.set_xticks([0, 1], [COHORT_LABEL[c] for c in COHORTS])
    ax.set_title(f"{cls} ({wcol})", fontsize=11)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def main():
    tables = {c: pd.read_csv(RES / f"{c}_sel_cv.tsv", sep="\t") for c in COHORTS}
    fig, axes = plt.subplots(1, 3, figsize=(15, 6.5), sharey=True)
    for ax, (cls, wcol, ncol) in zip(axes, CLASSES):
        panel(ax, tables, cls, wcol, ncol)
    axes[0].set_ylabel("dndscv: observed / expected")
    handles = [
        plt.Line2D([], [], ls="", marker="o", ms=8, color=COLOR["breast"], label="KMT2C (breast)"),
        plt.Line2D([], [], ls="", marker="o", ms=8, color=COLOR["other"], label="KMT2C (other)"),
        plt.Line2D([], [], ls="", marker="o", ms=8, mfc="white", mec=INK, mew=1.5, label="TTN"),
        plt.Line2D([], [], ls="", marker="o", ms=5, color=DARK, label="classical cancer gene"),
        plt.Line2D([], [], ls="", marker="o", ms=4, color=GREY, label="all other genes"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=5, frameon=False, fontsize=9)
    fig.text(0.5, 0.075, "Only genes with at least one mutation of the class can be drawn (log "
             "axis), so for rare classes the grey cloud sits above 1: one mutation where 0.1 is "
             "expected gives 10.\nRatios outside 0.1-1000 are drawn at the edge.", ha="center",
             fontsize=8, color=INK2)
    fig.tight_layout(rect=(0, 0.11, 1, 1))
    for ext in ("png", "pdf"):
        fig.savefig(RES / f"dndscv_all_genes.{ext}", dpi=150)
    print(f"wrote {RES / 'dndscv_all_genes.png'}")


if __name__ == "__main__":
    main()
