# Selection on KMT2C mutations in TCGA whole genomes, with dndscv

How much stronger, or weaker, is the observed rate of **missense, nonsense and frameshift**
mutations in *KMT2C* than expected under neutrality? The question is answered with **dndscv**
(Martincorena et al. 2017, *Cell* 171:1029, [im3sanger/dndscv](https://github.com/im3sanger/dndscv)),
separately for **breast cancer** (TCGA-BRCA) and **all other cancers** (the other 31 TCGA
projects); the two sets of tumours do not overlap. Per-gene results are reported for the 469
genes of the MSK-IMPACT panel, which gives known drivers to compare against, and for **TTN**, a
similarly large gene that is probably not under selection.

*This is the simplified workflow (branch `simple-workflow`). The original, more extensive
analysis (six cohorts, structural variants, biallelic events) is on branch `main`. Earlier
commits of this branch also hold two home-grown models (dN/dS and an intron-based model),
removed in favour of dndscv; see the history before the commit "Keep only the dndscv analysis".*

## The method

dndscv runs genome-wide (all ~19,200 protein-coding genes of its bundled GRCh38 RefCDS,
GENCODE), on coding exons and essential splice sites only. Expected counts come from 192
strand-specific trinucleotide rates estimated from synonymous sites of all genes, and each
gene's rate from a negative binomial regression across all genes on 20 epigenomic covariates,
combined with the gene's own synonymous count. **ratio = 1: neutral; > 1: positive selection;
< 1: negative selection.**

It runs with the package defaults for GRCh38 (`refdb = "hg38"`, which also selects the
`hg19_hg38_epigenome_pcawg` covariates; ≤ 3 mutations per gene per tumour; ≤ 3000 coding
mutations per tumour), with two changes so that its classes are missense / nonsense /
frameshift:

1. **`constrain_wnon_wspl = FALSE`.** By default dndscv fits nonsense and essential-splice
   mutations with one shared "truncating" ratio. Unconstrained, it estimates `wnon` and `wspl`
   separately. This is a dndscv option, at some cost in power.
2. **In-frame indels are removed from the input.** dndscv has a single indel class. With only
   frameshift indels in the input, its indel regression is fitted on frameshift counts, and the
   per-gene `wind` is a frameshift ratio. This is a change to the input, not a dndscv option.
   One side effect: dndscv's limit of 3 mutations per gene per tumour no longer counts in-frame
   indels.

### Inputs

* Mutations: Mutect2 **PASS** calls with a single ALT allele from the GDC TCGA WGS pipeline
  (GRCh38), read from `TCGA_ROOT` (default:
  `/n/data1/bidmc/path/glodzik/lab/Chromoscope_TCGA_PORTABLE`).
* `reference/tcga_samples.tsv`: 8,475 tumours (915 breast, 7,560 other), with their VCF paths.
  Made by `dndscv/00_make_sample_table.py` from the Chromoscope configuration; kept in git.
* `reference/excluded_hypermutated.tsv`: **hypermutated tumours, excluded** (1,180; more than
  10 mutations/Mb). This removes MSI and POLE tumours (and others, e.g. UV-heavy melanomas),
  which carry most indels and distort the indel model. The list is fixed: it was computed by
  the removed home-grown pipeline, as all PASS mutations within the transcript spans of the
  IMPACT genes + TTN (~45 Mb), divided by that length.
* `reference/impact468.txt`: the MSK-IMPACT panel (cBioPortal datahub; despite the name it
  lists 469 genes), for the genes whose per-gene CIs are computed.

## Reproducing

### Environments

Python (for `pysam` in the worker, and the figures):

```bash
module load python/3.13.1                       # O2; any Python >= 3.11 works
python3 -m venv /n/data1/hms/dbmi/park/dglodzik/envs/kmt2c_selection
/n/data1/hms/dbmi/park/dglodzik/envs/kmt2c_selection/bin/pip install -r requirements.txt
```

R: a library with only dndscv and its dependencies (~30-60 min, needs internet):

```bash
srun --pty -A park_contrib -p priopark -c 4 --mem=8G -t 3:00:00 bash
bash dndscv/setup_R_library.sh
exit
```

`setup_R_library.sh` creates `/n/data1/hms/dbmi/park/dglodzik/Renvs/dndscv-R-4.4.2/library`
(override with `R_LIB=...`), with only:

* dndscv, pinned to commit `1bd3b15` (master, 2026-11-20);
* its dependencies: Bioconductor 3.20 GenomicRanges, IRanges, Biostrings, Rsamtools,
  rtracklayer; CRAN seqinr, poilog, plyr (MASS comes with R); and whatever those pull in.

It runs R with `R_LIBS_USER` emptied, so nothing is taken from other libraries. The installed
packages and versions are written to `dndscv/R_packages.tsv`. Every job's environment is set in
`dndscv/env.sh`.

### Running

From the repository root, on O2:

```bash
bash dndscv/run_dndscv_o2.sh                    # partition priopark, account park_contrib
#   PARTITION=short ACCOUNT=park bash dndscv/run_dndscv_o2.sh   to override
```

It submits four chained jobs:

1. `01_coding_regions.R`: writes `dndscv/work/coding_regions.bed`, the coding exons and splice
   sites of dndscv's RefCDS ± 20 bp (190,707 regions, 42 Mb).
2. `worker/extract_coding.py` (10-task array, `worker/extract_coding.sbatch`): reads each
   tumour's SNV and indel VCF and keeps PASS, single-ALT records in those regions; writes
   `dndscv/work/mutations/part_*.tsv.gz` (`sampleID chr pos ref mut`, the dndscv input format).
3. `02_run_dndscv.R breast|other`: runs dndscv per cohort and writes `dndscv/results/`.
   `FROM_STEP=2 bash dndscv/run_dndscv_o2.sh` reruns from here, reusing the extracted mutations.
4. `03_dndscv_figure.py`: all genes (`dndscv_all_genes.png/.pdf`), then
   `04_kmt2c_dndscv.py [GENE]`: KMT2C (or any gene) with CIs (`KMT2C_dndscv.tsv`,
   `KMT2C_dndscv.png/.pdf`), in the same job.

`dndscv/00_make_sample_table.py` (step 0) only needs rerunning if the Chromoscope bundle changes.

Run time on O2: extraction ~1 min (10 tasks); dndscv 1.5 min (breast) and 4.5 min (other),
< 4.5 GB memory each.

## Outputs (`dndscv/results/`; per cohort: `breast_*`, `other_*`)

| file | content |
|---|---|
| `*_globaldnds.tsv` | cohort-wide dN/dS for missense, nonsense, splice, truncating, all, with 95% CIs |
| `*_sel_cv.tsv` | the standard dndscv per-gene table for all genes (`wmis_cv`, `wnon_cv`, `wspl_cv`, `wind_cv`, p- and q-values) |
| `*_geneci.tsv` | per-gene missense, nonsense and splice dN/dS with 95% profile-likelihood CIs (`dndscv::geneci`), IMPACT genes + TTN |
| `*_geneindels.tsv` | per-gene frameshift ratio `wind` = observed / expected frameshift indels, IMPACT genes + TTN, with a 95% CI |
| `dndscv_all_genes.png/.pdf` | per-gene ratio for every gene with ≥ 1 mutation of the class (grey), by class and cohort, with KMT2C, TTN and classical cancer genes highlighted. Genes with no mutation of the class can't be drawn on the log axis; the count is under each strip, and for rare classes the grey cloud sits above 1 for that reason |
| `KMT2C_dndscv.tsv`, `KMT2C_dndscv.png/.pdf` | KMT2C: missense, nonsense, essential splice and frameshift ratios with 95% CIs, observed and expected counts (expected = observed / ratio, after dndscv's per-gene rate adjustment) and dndscv's q-value, per cohort |
| `*_excluded.tsv` | tumours dndscv dropped for > 3000 coding mutations |

dndscv reports no CI for `wind`. The CI here is a likelihood-ratio interval under dndscv's own
indel model (the count is negative binomial with mean `wind × exp_indcv` and the fitted
`theta`); see `wind_ci` in `02_run_dndscv.R`.

Two IMPACT genes have no dndscv per-gene results: CDKN2A (dndscv splits it into
`CDKN2A.p14arf` and `CDKN2A.p16INK4a`, which are in `*_sel_cv.tsv`) and CRLF2 (not in dndscv's
GRCh38 RefCDS). `02_run_dndscv.R` prints every panel gene it does not find.
