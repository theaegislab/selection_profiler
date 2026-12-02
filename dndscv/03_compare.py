"""Step 3. Put dndscv next to the main workflow's two models.

  python dndscv/03_compare.py

Writes
  dndscv/results/comparison.tsv     one row per gene x cohort x method x class, columns
                                    gene, cohort, method, class, ratio, ci_low, ci_high
  dndscv/results/comparison.png/.pdf
      A  KMT2C and TTN: missense, nonsense and frameshift ratios (95% CI) by method and cohort
      B  every gene (IMPACT-468 + TTN): dndscv against the main workflow's dN/dS model
         (missense, nonsense; the main dN/dS frameshift ratio is not used)
      C  every gene: dndscv against the main workflow's intron model
Log axes are labelled with plain numbers (0.1, 1, 10, 100).

Classes (dndscv run with wnon and wspl unconstrained and on frameshift indels only, see
02_run_dndscv.R):
  missense    main: missense                    dndscv: wmis (geneci)
  nonsense    main: nonsense                    dndscv: wnon (geneci)
  frameshift  main: frameshift (intron model)   dndscv: wind (geneindels)
The main workflow's dN/dS frameshift ratio is left out, as in its own figure.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator, NullFormatter
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
RES = HERE / "results"
COHORTS = ["breast", "other"]
COLOR = {"breast": "#257de0", "other": "#f47230"}            # as in the main figure
METHODS = ["dNdS", "intron", "dndscv"]
METHOD_LABEL = {"dNdS": "dN/dS (main)", "intron": "intron (main)", "dndscv": "dndscv"}
MARKER = {"dNdS": "o", "intron": "s", "dndscv": "D"}
CLASSES = ["missense", "nonsense", "frameshift"]
LIMITS = (0.1, 100)
GREY, INK, INK2 = "#b5b5b5", "#191919", "#666666"


def load():
    main = pd.read_csv(REPO / "results" / "selection_all_genes.tsv", sep="\t")
    main = main[~((main.model == "dNdS") & (main["class"] == "frameshift"))]
    main = main.assign(method=main.model)
    rows = [main[["gene", "cohort", "method", "class", "ratio", "ci_low", "ci_high"]]]
    for c in COHORTS:
        ci = pd.read_csv(RES / f"{c}_geneci.tsv", sep="\t")
        for cls, col in (("missense", "mis"), ("nonsense", "non")):
            rows.append(pd.DataFrame({"gene": ci.gene, "cohort": c, "method": "dndscv",
                                      "class": cls, "ratio": ci[f"{col}_mle"],
                                      "ci_low": ci[f"{col}_low"], "ci_high": ci[f"{col}_high"]}))
        ind = pd.read_csv(RES / f"{c}_geneindels.tsv", sep="\t")
        rows.append(pd.DataFrame({"gene": ind.gene_name, "cohort": c, "method": "dndscv",
                                  "class": "frameshift", "ratio": ind.wind,
                                  "ci_low": ind.wind_low, "ci_high": ind.wind_high}))
    return pd.concat(rows, ignore_index=True)


def plain_log(ax, axis="x"):
    """Log axis labelled 0.1, 1, 10, 100 rather than 10^-1 ... 10^2."""
    a = ax.xaxis if axis == "x" else ax.yaxis
    a.set_major_locator(FixedLocator([0.1, 1, 10, 100]))
    a.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    a.set_minor_locator(LogLocator(subs=np.arange(2, 10)))
    a.set_minor_formatter(NullFormatter())


def clip(x):
    return np.clip(x, LIMITS[0] * 1.05, LIMITS[1] / 1.05)


def panel_a(ax, d, gene, ylabels=True):
    d = d[d.gene == gene]
    y, ticks, labels = 0, [], []
    for cls in CLASSES:
        for m in METHODS:
            sub = d[(d["class"] == cls) & (d.method == m)]
            if sub.empty:
                continue
            ticks.append(y - 0.15)
            labels.append(f"{cls}\n{METHOD_LABEL[m]}")
            for k, c in enumerate(COHORTS):
                r = sub[sub.cohort == c]
                if r.empty:
                    continue
                r = r.iloc[0]
                yy = y - 0.3 * k
                ax.plot(clip([r.ci_low, r.ci_high]), [yy, yy], color=COLOR[c], lw=2)
                ax.plot(clip(r.ratio), yy, MARKER[m], color=COLOR[c], ms=7,
                        mfc=COLOR[c] if m != "intron" else "white", mew=2)
                ax.text(LIMITS[1] * 1.3, yy, f"{r.ratio:.2f}", va="center", fontsize=8,
                        color=INK2)
            y -= 1
        y -= 0.4
    ax.set_xscale("log")
    ax.set_xlim(*LIMITS)
    ax.axvline(1, color=INK2, ls="--", lw=1)
    ax.set_yticks(ticks, labels if ylabels else [], fontsize=8)
    plain_log(ax, "x")
    ax.set_title(gene, loc="left", fontweight="bold")
    ax.set_xlabel("observed / expected (95% CI)")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def panel_b(ax, d, cls, ref):
    """Scatter of dndscv (y) against the main workflow's model `ref` (x), one dot per gene."""
    a = d[d.method == ref].set_index(["gene", "cohort", "class"]).ratio
    b = d[d.method == "dndscv"].set_index(["gene", "cohort", "class"]).ratio
    j = pd.concat({"ref": a, "dndscv": b}, axis=1).dropna().reset_index()
    j = j[j["class"] == cls]
    placed = []                                          # label positions, to avoid overlaps
    for c in COHORTS:
        s = j[j.cohort == c]
        ax.scatter(clip(s.ref), clip(s.dndscv), s=8, color=COLOR[c], alpha=0.35, lw=0)
        for g in ("KMT2C", "TTN"):
            r = s[s.gene == g]
            if len(r):
                ax.plot(clip(r.ref), clip(r.dndscv), "o", ms=8, mfc=COLOR[c] if g == "KMT2C"
                        else "white", mec=INK if g == "TTN" else COLOR[c], mew=1.5)
                xy = np.log10([clip(r.ref.iloc[0]), clip(r.dndscv.iloc[0])])
                if all(np.abs(xy - q).max() > 0.25 for q in placed):    # one label per spot
                    placed.append(xy)
                    ax.annotate(g, tuple(10 ** xy), xytext=(6, -3), textcoords="offset points",
                                fontsize=7, color=INK, fontweight="bold")
        # correlation of log ratios over genes where both are finite and > 0 (i.e. observed)
        ok = np.isfinite(s.ref) & np.isfinite(s.dndscv) & (s.ref > 0) & (s.dndscv > 0)
        rho = np.corrcoef(np.log(s.ref[ok]), np.log(s.dndscv[ok]))[0, 1]
        ax.text(0.03, 0.97 - 0.07 * COHORTS.index(c), f"{c}: r(log) = {rho:.2f}, {ok.sum()} genes",
                transform=ax.transAxes, fontsize=7, color=INK2, va="top")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(*LIMITS)
    ax.set_ylim(*LIMITS)
    ax.plot(LIMITS, LIMITS, color=GREY, lw=1)
    ax.set_title(cls)
    plain_log(ax, "x")
    plain_log(ax, "y")
    ax.set_xlabel(METHOD_LABEL[ref])
    ax.set_ylabel("dndscv")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def main():
    d = load()
    d.to_csv(RES / "comparison.tsv", sep="\t", index=False)
    show = d[d.gene.isin(["KMT2C", "TTN"])].sort_values(["gene", "class", "method", "cohort"])
    print(show.round(3).to_string(index=False))

    fig = plt.figure(figsize=(19, 12))
    gs = fig.add_gridspec(3, 5, width_ratios=[1.1, 1.1, 0.05, 1, 1], hspace=0.5, wspace=0.4)
    panel_a(fig.add_subplot(gs[:, 0]), d, "KMT2C")
    panel_a(fig.add_subplot(gs[:, 1]), d, "TTN", ylabels=False)
    for k, cls in enumerate(CLASSES):
        if cls == "frameshift":                    # no main dN/dS frameshift ratio
            ax = fig.add_subplot(gs[k, 3])
            ax.axis("off")
            ax.text(0.5, 0.5, "frameshift: not compared\n(the main dN/dS frameshift ratio\n"
                    "is not used)", ha="center", va="center", fontsize=9, color=INK2)
        else:
            panel_b(fig.add_subplot(gs[k, 3]), d, cls, "dNdS")
        panel_b(fig.add_subplot(gs[k, 4]), d, cls, "intron")
    handles = [plt.Line2D([], [], color=COLOR[c], lw=2, label=c) for c in COHORTS] + \
              [plt.Line2D([], [], ls="", marker=MARKER[m], color=INK2, mfc="white" if m == "intron"
                          else INK2, label=METHOD_LABEL[m]) for m in METHODS]
    fig.legend(handles=handles, loc="lower center", ncol=5, frameon=False)
    fig.text(0.10, 0.93, "A", fontsize=14, fontweight="bold", va="top")
    fig.text(0.56, 0.93, "B  per gene: dndscv vs dN/dS (main)", fontsize=12, fontweight="bold",
             va="top")
    fig.text(0.76, 0.93, "C  per gene: dndscv vs intron model", fontsize=12, fontweight="bold",
             va="top")
    fig.text(0.76, 0.035, "Ratios outside 0.1-100 (incl. 0 and genes\nwithout reference mutations) "
             "are drawn at the edge.", fontsize=7, color=INK2)
    for ext in ("png", "pdf"):
        fig.savefig(RES / f"comparison.{ext}", dpi=150, bbox_inches="tight")
    print(f"wrote {RES / 'comparison.png'} and {RES / 'comparison.tsv'}")


if __name__ == "__main__":
    main()
