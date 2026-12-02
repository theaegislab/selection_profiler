#!/usr/bin/env python
"""Flag figures and the report that are older than the result tables they are drawn from.

Added during packaging after a correction to four SV numbers was applied to the result CSVs
and to one of the three figures that display them; the other two kept showing superseded
values for a while. Nothing in the pipeline noticed, because each stage was individually fine.

Run:  python check_freshness.py
Exit code 1 if anything is stale.
"""
import os
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(ROOT, "figures")
RES, DATA = os.path.join(ROOT, "results"), os.path.join(ROOT, "data")

# figure -> result tables it is rendered from
DEPS = {
    "obs_vs_exp.png": ["kmt2c_selection_results.csv"],
    "dnds_forest.png": ["kmt2c_selection_results.csv"],
    "wgs_breast_forest.png": ["kmt2c_selection_results.csv", "kmt2c_selection_wgs_breast.csv"],
    "selection_summary_heatmap.png": ["kmt2c_selection_summary_all.csv"],
    "sv_null_model.png": ["sv_null_model_results.csv"],
    "biallelic_kmt2c.png": ["kmt2c_biallelic_icgc560.csv"],
    "biallelic_tcga.png": ["kmt2c_biallelic_tcga.csv", "kmt2c_biallelic_icgc560.csv"],
    # spectrum_fit.png is drawn from the fitted spectra in work/state_03.pkl, not a CSV
    "spectrum_fit.png": [],
}
REPORT = "kmt2c_selection_report.md"


def newest(name):
    """Most recent copy of a result table, wherever it lives."""
    times = [os.path.getmtime(os.path.join(d, name))
             for d in (RES, DATA) if os.path.exists(os.path.join(d, name))]
    return max(times) if times else None


def main():
    stale = []
    for fig, deps in DEPS.items():
        p = os.path.join(FIG, fig)
        if not os.path.exists(p):
            print(f"--   {fig}: not rendered yet")
            continue
        ft = os.path.getmtime(p)
        older = [d for d in deps if (newest(d) or 0) > ft + 1]
        if older:
            stale.append((fig, older))
            print(f"STALE {fig}: older than {', '.join(older)}")
        else:
            print(f"ok   {fig}")

    rp = os.path.join(ROOT, REPORT)
    if os.path.exists(rp):
        rt = os.path.getmtime(rp)
        behind = [f for f in DEPS if os.path.exists(os.path.join(FIG, f))
                  and os.path.getmtime(os.path.join(FIG, f)) > rt + 1]
        if behind:
            print(f"note  {REPORT} predates {len(behind)} figure(s): {', '.join(sorted(behind))}"
                  "  (fine if only the image changed, not a number quoted in the text)")

    if stale:
        print(f"\n{len(stale)} figure(s) stale - rerun src/11_figures.py")
        return 1
    print("\nfreshness check: PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
