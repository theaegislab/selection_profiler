# dndscv on the same TCGA data

This folder applies **dndscv** (Martincorena et al. 2017, *Cell* 171:1029,
[im3sanger/dndscv](https://github.com/im3sanger/dndscv)) to the same tumours and cohorts as the
main workflow (`../README.md`), for comparison with its two simple models. It is kept separate:
its own R library, its own worker, its own outputs under `dndscv/work/` and `dndscv/results/`.
It reads four things from the main workflow: `reference/tcga_samples.tsv`,
`work/genes.tsv` (the genes it analysed), `results/excluded_hypermutated.tsv` and, for the
comparison, `results/selection_all_genes.tsv`.

## What dndscv does differently

| | main workflow | dndscv |
|---|---|---|
| genes analysed | 468 IMPACT genes + TTN | all ~19,200 protein-coding genes (GENCODE, bundled GRCh38 RefCDS); results reported for the IMPACT genes + TTN |
| mutations used | whole gene spans (exons and introns) | coding exons and essential splice sites only |
| neutral rate model | 96 trinucleotide rates from pooled introns | 192 strand-specific trinucleotide rates from synonymous sites of all genes |
| per-gene rate | dN/dS: the gene's synonymous count; intron: the gene's intronic count | negative binomial regression across all genes on 20 epigenomic covariates, combined with the gene's synonymous count |
| nonsense | nonsense SNVs vs the reference | `wnon`, nonsense SNVs (essential splice `wspl` fitted separately; see below) |
| frameshift | frameshift indels vs intronic indels (intron model) | `wind`, frameshift indels vs a negative binomial regression across all genes on covariates (no synonymous reference; see below) |
| per-tumour limits | > 10 mutations/Mb excluded | the same exclusion, plus dndscv's defaults: ≤ 3 mutations per gene per tumour, ≤ 3000 coding mutations per tumour |

dndscv runs with the package defaults for GRCh38 (`refdb = "hg38"`, which also selects the
`hg19_hg38_epigenome_pcawg` covariates), with two changes so that its classes match the main
workflow's missense / nonsense / frameshift:

1. **`constrain_wnon_wspl = FALSE`.** By default dndscv fits nonsense and essential-splice
   mutations with one shared "truncating" ratio. Unconstrained, it estimates `wnon` and `wspl`
   separately. This is a dndscv option, at some cost in power.
2. **In-frame indels are removed from the input.** dndscv has a single indel class. With only
   frameshift indels in the input, its indel regression is fitted on frameshift counts, and the
   per-gene `wind` is a frameshift ratio. This is a change to the input, not a dndscv option.
   One side effect: dndscv's limit of 3 mutations per gene per tumour no longer counts in-frame
   indels.

## Reproducing

From the repository root, on O2:

```bash
# 0. once: the R library with only dndscv and its dependencies (~30-60 min, needs internet)
srun --pty -A park_contrib -p priopark -c 4 --mem=8G -t 3:00:00 bash
bash dndscv/setup_R_library.sh
exit

# 1. the main workflow must have run (for results/excluded_hypermutated.tsv), then:
bash dndscv/run_dndscv_o2.sh
```

`run_dndscv_o2.sh` submits four chained jobs (partition `priopark`, account `park_contrib`):

1. `01_coding_regions.R`: writes `dndscv/work/coding_regions.bed`, the coding exons and splice
   sites of dndscv's RefCDS ± 20 bp (190,707 regions, 42 Mb).
2. `worker/extract_coding.py` (10-task array, `worker/extract_coding.sbatch`): reads each
   tumour's SNV and indel VCF and keeps PASS, single-ALT records in those regions; writes
   `dndscv/work/mutations/part_*.tsv.gz` (`sampleID chr pos ref mut`, the dndscv input format).
3. `02_run_dndscv.R breast|other`: runs dndscv per cohort and writes `dndscv/results/`.
   `FROM_STEP=2 bash dndscv/run_dndscv_o2.sh` reruns from here, reusing the extracted mutations.
4. `03_compare.py`: sets dndscv beside the main workflow's models (`comparison.tsv`,
   `comparison.png/.pdf`).
5. `04_dndscv_figure.py`: dndscv on its own, all genes (`dndscv_all_genes.png/.pdf`).
6. `05_kmt2c_dndscv.py [GENE]`: KMT2C (or any gene) under dndscv, with CIs
   (`KMT2C_dndscv.tsv`, `KMT2C_dndscv.png/.pdf`). Steps 4-6 run in the same job.

The environment used by every job is in `env.sh`:

```bash
module load gcc/14.2.0 python/3.13.1 R/4.4.2
export R_LIBS_USER=/n/data1/hms/dbmi/park/dglodzik/Renvs/dndscv-R-4.4.2/library
```

The worker runs with the main workflow's Python environment (for `pysam`).

### The R library

`setup_R_library.sh` creates `/n/data1/hms/dbmi/park/dglodzik/Renvs/dndscv-R-4.4.2/library`
(override with `R_LIB=...`), with only:

* dndscv, pinned to commit `1bd3b15` (master, 2026-11-20);
* its dependencies: Bioconductor 3.20 GenomicRanges, IRanges, Biostrings, Rsamtools,
  rtracklayer; CRAN seqinr, poilog, plyr (MASS comes with R); and whatever those pull in.

It runs R with `R_LIBS_USER` emptied, so nothing is taken from other libraries. The installed
packages and versions are written to `dndscv/R_packages.tsv`.

## Outputs (`dndscv/results/`; per cohort: `breast_*`, `other_*`)

| file | content |
|---|---|
| `*_globaldnds.tsv` | cohort-wide dN/dS for missense, nonsense, splice, truncating, all, with 95% CIs |
| `*_sel_cv.tsv` | the standard dndscv per-gene table for all genes (`wmis_cv`, `wnon_cv`, `wspl_cv`, `wind_cv`, p- and q-values) |
| `*_geneci.tsv` | per-gene missense, nonsense and splice dN/dS with 95% profile-likelihood CIs (`dndscv::geneci`), IMPACT genes + TTN |
| `*_geneindels.tsv` | per-gene frameshift ratio `wind` = observed / expected frameshift indels, IMPACT genes + TTN, with a 95% CI |
| `comparison.tsv` | both cohorts: every gene × method (`dNdS`, `intron` from the main workflow; `dndscv`) × class (`missense`, `nonsense`, `frameshift`) with ratio and 95% CI |
| `comparison.png/.pdf` | A: KMT2C and TTN, all methods and classes; B: per gene, dndscv vs the main dN/dS model (missense, nonsense); C: per gene, dndscv vs the intron model (missense, nonsense, frameshift) |
| `dndscv_all_genes.png/.pdf` | dndscv only: per-gene ratio for every gene with ≥ 1 mutation of the class (grey), by class and cohort, with KMT2C, TTN and classical cancer genes highlighted. Genes with no mutation of the class can't be drawn on the log axis; the count is under each strip, and for rare classes the grey cloud sits above 1 for that reason |
| `KMT2C_dndscv.tsv`, `KMT2C_dndscv.png/.pdf` | KMT2C: missense, nonsense, essential splice and frameshift ratios with 95% CIs, observed and expected counts (expected = observed / ratio, after dndscv's per-gene rate adjustment) and dndscv's q-value, per cohort |
| `*_excluded.tsv` | tumours dndscv dropped for > 3000 coding mutations |

dndscv reports no CI for `wind`. The CI here is a likelihood-ratio interval under dndscv's own
indel model (the count is negative binomial with mean `wind × exp_indcv` and the fitted
`theta`); see `wind_ci` in `02_run_dndscv.R`.

Two of the main workflow's 468 genes have no dndscv per-gene results: CDKN2A (dndscv splits it
into `CDKN2A.p14arf` and `CDKN2A.p16INK4a`, which are in `*_sel_cv.tsv`) and CRLF2 (not in
dndscv's GRCh38 RefCDS).

## Run time

On O2: extraction ~1 min (10 tasks); dndscv 1.5 min (breast) and 4.5 min (other), < 4.5 GB
memory each.
