# Selection on *KMT2C* mutations in cancer — standalone analysis

Estimates what fraction of *KMT2C* missense, nonsense, frameshift, in-frame and structural-variant
events are under positive selection, pan-cancer and in breast cancer, across six cohorts
(TCGA pan-cancer, TCGA-BRCA, three MSK panel cohorts, ICGC-560 breast WGS, SCAN-B breast WGS),
plus a biallelic-inactivation analysis.

The written-up result is **`kmt2c_selection_report.md`**. Its figures are plain relative links to
`figures/*.png`, so it renders with images in any Markdown editor, on GitHub, or through pandoc:

```bash
pandoc kmt2c_selection_report.md -o report.pdf        # or --self-contained -o report.html
```

This README is about rerunning the code.

---

## What this project is, and what it is not

The analysis was originally done interactively, one cell at a time, in a single long-lived Python
kernel. These scripts are those cells, **verbatim**, regrouped into stages. That has two
consequences worth knowing before you read the code:

* It is working code, not refactored code. Variable names are short, cells are not functions, and
  some stages print more than they save. Nothing has been rewritten to look tidier, because
  rewriting it would mean the published numbers no longer come from the code you are reading.
* Where a later cell needed an object an earlier cell had built in memory and never written to
  disk, packaging had to add an explicit handoff. That is `save_state` / `load_state` in
  `src/_helpers.py`, and it is the only machinery in this project that did not exist in the
  original run.

A full verbatim transcript of all 200 executed cells, including the attempts that failed, is in
`session_execution_log.md`.

---

## Install

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
pip install --only-binary=:all: bx-python      # bigWig reader; its sdist does not build everywhere
```

R (>= 4.0) is needed only for `src/06b_rearrangements.R`.

Then edit **`config.py`**: set `LOCAL_DATA_ROOT` to wherever the ICGC-560 / SCAN-B / Battenberg
call files live. Everything else resolves from there.

---

## Run order

Stages write intermediates to `work/`, tables to `results/`, figures to `figures/`.
`res_path()` makes every stage prefer a file this run produced and fall back to the shipped copy in
`data/`, so you can run a later stage without rerunning the whole chain.

| # | script | needs | time | produces |
|---|---|---|---|---|
| 1 | `01_gene_model.py` | Ensembl REST | ~5 min | all 44,208 possible KMT2C coding SNVs |
| 2 | `02_tcga_mafs.py` | GDC, ~820 MB | 1-3 h | 2,570,542 TCGA mutations |
| 3 | `03_background_spectrum.py` | stage 2 | ~20 min | 1,607-gene background, 96-channel spectra |
| 4 | `04_dnds_point_indel.py` | stages 2-3 | ~2 min | `kmt2c_selection_results.csv` |
| 5 | `05_sv_panels.py` | cBioPortal, Ensembl | ~15 min | `sv_panels.csv` |
| 6 | `06_wgs_breast.py` | **local Drive**, Ensembl | ~30 min | `kmt2c_selection_wgs_breast.csv` |
| 6b | `06b_rearrangements.R` | **local Drive** | ~5 min | ICGC-560 rearrangements and breakpoints |
| 7 | `07_sv_null_model.py` | `fetch_public_data.py`, 6, 6b | ~20 min | `sv_null_model_results.csv` |
| 8 | `08_inframe_indels.py` | stages 1, 6 | ~1 min | `kmt2c_inframe_indels.csv` |
| 9a | `09a_extract_icgc560.sh` | **local Drive** | ~10 min | KMT2C rows from the ICGC-560 calls |
| 9 | `09_biallelic_icgc560.py` | stage 9a | ~2 min | `kmt2c_biallelic_icgc560.csv` |
| 10 | `10_biallelic_tcga.py` | GDC, ~1.5 GB | 2-4 h | `kmt2c_biallelic_tcga.csv` |
| 11 | `11_figures.py` | stages 3,4,6,7,9,10 | ~2 min | the eight figures |
| 12 | `12_report_tables.py` | result CSVs | seconds | `report_tables.md` |

Run `python fetch_public_data.py` once before stage 7 (Repli-seq bigWig + GRCh37 GTF, 52 MB).

---

## What was verified, and what was not

Checked honestly, because "it compiles" is not "it runs":

* **Executed end to end during packaging, output diffed against the saved result:**
  `01_gene_model.py` — regenerates the 44,208-site table **byte-identical** to the shipped one
  (32,250 missense / 9,942 synonymous / 2,008 nonsense / 8 stop-loss);
  `12_report_tables.py` — regenerates `normalisation_comparison.csv` **byte-identical**.
* **Executed during packaging:** `05_sv_panels.py` — observed counts reproduced exactly, but the
  expectation did not, and this changed four published numbers. Read `VERIFICATION.md` before
  using the MSK SV estimates.
* **Byte-compiled and statically checked for undefined names, but not executed:** stages 2, 3, 4,
  7, 8, 10, 11. Stages 2 and 10 were not run because they re-download 820 MB and 1.5 GB from the
  GDC; 3, 4, 8 and 11 depend on their output.
* **Cannot be verified here at all:** stages 6, 6b and 9/9a read the ICGC-560, SCAN-B and
  Battenberg files from a private Google Drive folder that this packaging environment cannot see.
  The code is the code that produced the published numbers, but it has not been re-executed.

## Checks

```bash
python check_wiring.py              # every cross-stage object is produced before it is used
python check_freshness.py           # no figure is older than the table it is drawn from
python tests/test_guards.py         # the fetch-completeness guard, incl. the 355/505 regression
python tests/test_biallelic_counts.py   # the 41 vs 39 two-hit counts reconcile
```

All four pass on the shipped tree and need no data beyond `data/`. Run `check_freshness.py`
after any rerun that changes a result table - it catches the case where a number is corrected
in a CSV but a figure still shows the old value.

## Known gaps

1. **GTEx.** The expression covariate in the SV null came from a GTEx API client that is not part
   of this project. The data it returned is shipped as `data/gtex_breast_top5k.json` (top 5,000
   genes by median TPM in breast), re-fetched with the same query during packaging. There is no
   code here that regenerates it.
2. **No literature was retrieved** at any point in this analysis. Section 5 of the report says so
   explicitly. An earlier draft carried a citation and a published frequency that traced to no
   source; both were removed.
3. **The synonymous anomaly is unresolved.** In both WGS cohorts the *KMT2C* coding synonymous rate
   runs about 3x its own intronic rate, which is why the dN/dS and rate-model estimates disagree
   for missense. Caveat 2 of the report lists what was ruled out. The nonsense-versus-missense
   ratio, which needs no synonymous denominator, is the statistic to trust at this locus.
4. **Splice sites are counted but not modelled** — 32 pan-cancer and 4 breast splice-site mutations
   have no expectation term.
5. **Stage 11 needs almost everything.** The figures draw on state from stages 3, 4, 6, 7, 9 and
   10, so there is no shortcut to regenerating them from the shipped CSVs alone.

## Layout

```
config.py              paths, KMT2C coordinates, API endpoints   <- edit this
fetch_public_data.py   Repli-seq bigWig and GRCh37 GTF
requirements.txt
kmt2c_selection_report.md   the write-up
session_execution_log.md    all 200 cells as actually run, verbatim
VERIFICATION.md        what was re-executed during packaging and what came out
src/                   01-12 plus 06b (R), 09a (shell), _helpers.py, figstyle.py
data/                  shipped inputs and results; see data/MANIFEST.md for provenance + sha256
figures/               the report's images (also copied to data/reference_figures/)
work/  results/    outputs (work/ ships with the stage 1 and 5 outputs from the
                       packaging verification runs, so those two stages need not be rerun)
```
