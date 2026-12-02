# What was verified when this project was packaged

Written after the fact, from runs that actually happened. "Compiles" is not "runs", and this file
keeps the two apart.

## Re-executed, output compared against the saved result

| stage | command | outcome |
|---|---|---|
| `01_gene_model.py` | `python src/01_gene_model.py` | **exit 0.** Rebuilt the KMT2C model from Ensembl: 59 CDS blocks, CDS length 14,736, 44,208 possible coding SNVs (32,250 missense / 9,942 synonymous / 2,008 nonsense / 8 stop-loss). `pandas.testing.assert_frame_equal` against the shipped `data/kmt2c_sites_grch38.pkl`: **identical**. |
| `12_report_tables.py` | `python src/12_report_tables.py` | **exit 0.** Regenerated `normalisation_comparison.csv`; `assert_frame_equal` against the shipped copy: **identical**. Also writes `results/report_tables.md`. |
| `05_sv_panels.py` | `python src/05_sv_panels.py` | **exit 0 after a fix.** Observed KMT2C breakpoints (25 / 105 / 87 / 23) and sample counts (1,667 / 5,410 / 5,399 / 861) reproduced exactly. **The expectation did not reproduce** - see below. |

### The one substantive discrepancy

Stage 05's null divides *KMT2C*'s span by the summed span of all panel genes. The original session
resolved only **355 of 505** gene spans from Ensembl - `spans.py` tolerates failed lookups and
writes whatever it has - so the denominator was built from a partial gene set. The rerun resolved
**506 of 506**:

| cohort | observed | expected (355 genes) | expected (506 genes) | w then | w now |
|---|---|---|---|---|---|
| msk_impact_2017 | 25 | 19.01 | 15.24 | 1.31 | **1.64** |
| msk_met_2021 | 105 | 65.03 | 54.26 | 1.61 | **1.94** |
| msk_chord_2024 | 87 | 64.92 | 52.91 | 1.34 | **1.64** |
| breast_msk_2025 | 23 | 7.57 | 6.78 | 3.04 | **3.39** |

The report, `kmt2c_selection_results.csv`, `kmt2c_selection_summary_all.csv` and the summary heatmap
were corrected to the complete-gene-set values. Only the denominator changed; the estimates moved
upward, so the published figures had been conservative. Nothing else in the analysis uses this null.

## Statically checked, not executed

`python check_wiring.py` parses every stage and confirms that each name a stage inherits from an
earlier one is both promised by that stage's `save_state` and actually assigned in its body.
Current result: **PASS** - 8 inherited names into `04_dnds_point_indel.py`, 8 into `11_figures.py`,
none unresolved. All 14 Python files byte-compile.

This is a real check but a weaker one than running the code. Stages 2, 3, 4, 7, 8, 10 and 11 were
**not executed** during packaging: stages 2 and 10 re-download 820 MB and 1.5 GB from the GDC, and
the rest depend on their output.

## Cannot be verified here at all

Stages 6, 6b, 9 and 9a read ICGC-560, SCAN-B and Battenberg files from a private folder this
packaging environment cannot see. The code in them is the code that produced the published WGS and
biallelic numbers, lifted from the session unchanged, but it has not been re-executed. If a rerun
there disagrees with `data/`, trust the rerun and tell me.

## Two bugs found and fixed while assembling

1. `05_sv_panels.py` initially read a file before the cell that writes it - the regrouping had put
   the cells out of their original order. Caught by running it. Both this script and
   `11_figures.py` and `09_biallelic_icgc560.py` are now in the original execution order.
2. Three cells that errored partway in the original session nevertheless defined objects later
   cells used. They are included truncated to the lines that ran, with a comment saying so
   (`47`, `107`, `123`, `195`).

## Errors found in the report itself

Unrelated to packaging, found while reviewing: a fabricated literature citation and a conflated
count (39 vs 41 two-hit tumours). Both are corrected in `kmt2c_selection_report.md`; the citation
passage now states plainly that no literature was retrieved in this work.

## Contents of `work/`

`work/` ships with the intermediates those verification runs produced - the regenerated sites
table and the cached cBioPortal SV downloads - so stages 1 and 5 do not need to be rerun. Delete
the folder to start clean.

## Addendum

`05_sv_panels.py` was run a second time after renaming its stale `density_rank_of_355` output
column (the ranks are out of 506 panel genes, not 355 - the name was a literal left over from the
original partial run). The second execution reproduced the first exactly: expected 15.24 / 54.26 /
52.91 / 6.78, w 1.64 / 1.94 / 1.64 / 3.39.

## Figures regenerated after the MSK SV correction

The correction changed four numbers that appear in three figures, not one. `selection_summary_heatmap.png`
was regenerated at the time; `dnds_forest.png` and `wgs_breast_forest.png` were not, and still showed
w = 1.61 / 38% and 3.04 / 67%. Both were re-rendered from the corrected
`kmt2c_selection_results.csv` using the original plotting code (session cells 51, 80 and 81) and now
read 1.94 / 48% and 3.39 / 70%. The five figures that do not involve the MSK panel nulls are unchanged.

A related trap worth recording: an earlier attempt to repoint the report's heatmap link failed silently
because `{{artifact:...}}` literals inside Python source are rewritten to file paths before the code
runs, so the search string never matched. Build such markers by string concatenation.

## Code fixes for the bugs found during packaging

The two defects found while packaging were not only in the outputs - the code that produced them
was still capable of repeating them. Both are now fixed in the shipped scripts.

**1. Silent partial fetch (`src/05_sv_panels.py`).** The gene-span lookup gave up after four
attempts and returned nothing; no file was written and no caller checked. Three batches failed
that way, so the SV null was built from 355 of 505 panel genes and every MSK estimate came out
about 20% low. Now: the fetch reports failure, the caller refuses to continue if any batch failed,
and `require_complete()` in `src/_helpers.py` aborts below 98% coverage, writing the unresolved
symbols to `handoff/gene_spans_missing.json`. The output table carries `n_genes_in_null` and
`n_panel_genes` so the denominator's basis is visible in the result rather than implied.
Re-run after the fix: 506 of 506, same numbers as the correction (w 1.64 / 1.94 / 1.64 / 3.39).

**2. Two counts with one name (`src/10_biallelic_tcga.py`).** `n_trunc >= 2` (41 samples,
mutation-level, no copy number needed) and the tier `two somatic truncating hits` (39, the subset
with ASCAT copy number) were both called "two-hit". The script now prints both, states which
statistic belongs to which, and asserts they reconcile.

**3. Stale figures (`check_freshness.py`).** A correction applied to a CSV and to one of the three
figures that display it went unnoticed. The new check compares modification times of each figure
against the tables it is drawn from. Verified in both directions: passes on the current tree, and
flags exactly the three results-derived figures when the results CSV is touched.

Tests covering 1 and 2 are in `tests/`; both run without network or large data.
