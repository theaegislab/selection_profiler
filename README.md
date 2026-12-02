# Selection on KMT2C mutations in TCGA whole genomes

How much stronger, or weaker, is the observed rate of **missense, nonsense and frameshift**
mutations in *KMT2C* than expected under neutrality? The question is answered separately for
**breast cancer** (TCGA-BRCA) and **all other cancers** (the other 31 TCGA projects); the two
sets of tumours do not overlap. The same analysis is run on the 468 genes of the
MSK-IMPACT panel, which gives known drivers to compare against, and on **TTN**, a similarly large
gene that is probably not under selection.

Structural variants are not considered.

*This is the simplified workflow (branch `simple-workflow`). The original, more extensive
analysis (six cohorts, structural variants, biallelic events) is on branch `main`.*

*For comparison, the same data are also analysed with **dndscv** (Martincorena et al. 2017):
see [`dndscv/README.md`](dndscv/README.md). That analysis has its own R library, worker and
outputs.*

## The two models

Both report the same quantity for a mutation class X (missense, nonsense or frameshift) in one
gene and one cohort:

```
ratio = (observed_X / expected_X) / (observed_ref / expected_ref)
```

where *ref* is a set of mutations **in the same gene** that are assumed to be neutral:

| model | neutral reference ("ref") |
|---|---|
| **dN/dS** | the gene's synonymous SNVs |
| **intron** | the gene's own intronic mutations: SNVs for missense/nonsense, indels for frameshifts |

The expected counts come from the cohort's **neutral mutation rates**, estimated from the
intronic mutations of all analysed genes pooled together:

* SNVs: a rate per site for each of the 96 trinucleotide channels (e.g. `ACG>T`) =
  intronic SNVs in that channel / intronic sites where that change is possible;
* indels: a rate per **homopolymer run** for each run-length class (1, 2, …, 7, ≥ 8 bp) =
  intronic indels in runs of that class / intronic runs of that class; and the same for
  frameshift-length indels (length not a multiple of 3). A run is a maximal stretch of one
  base (length 1 = an ordinary base). VCF indels are left-aligned, so an indel in a run sits
  at the run's first base (`POS+1`): each run is one opportunity, counted where it starts.

So `expected_missense = Σ_channels rate[channel] × (missense sites in the gene's CDS, that channel)`,
and `expected_frameshift = Σ_classes frameshift_rate[class] × (runs of that class starting in the CDS)`.

Why run-length classes: indel rates rise steeply with run length (slippage), and introns
contain many more long runs than coding sequence. In this data, runs ≥ 8 bp are 0.1% of
intronic runs (≈ 0 in CDS) but carry 25–39% of intronic indels, and their indel rate is ~460×
that of an ordinary base. A single rate per bp overestimated coding indels 1.4–1.8×
(TTN, the neutral control, came out at a frameshift ratio of ~0.2). With run-length classes
the median frameshift ratio across panel genes is ~1 (see Caveats for TTN).
Dividing by the reference cancels the gene's own overall mutation rate, so only *relative*
rates matter. **ratio = 1: neutral; > 1: positive selection; < 1: negative selection.**

**Confidence interval and p-value.** Given n = observed_X + observed_ref, observed_X is binomial
with p = ratio·E_X / (ratio·E_X + E_ref). The exact (Clopper–Pearson) 95% interval for p is
converted into an interval for the ratio; the p-value is the exact binomial test of ratio = 1.
q-values are Benjamini–Hochberg across genes, per cohort × model × class.

**Why two models.** dN/dS assumes synonymous sites are neutral and mutate like the
non-synonymous ones. The intron model instead assumes the gene's CDS mutates at the same rate
as its own introns. They fail in different ways (see Caveats); agreement between them is
reassuring.

All of this is in about 60 lines: `selection/models.py`.

### Definitions

* Gene model: the **MANE Select** transcript (v1.5). CDS includes the stop codon.
* Coding SNV classes, from the codon change: synonymous, missense, nonsense (to a stop),
  stop-lost (not used). A change at the start codon counts as missense.
* **Frameshift**: an indel whose first affected base (VCF `POS+1`) lies in the CDS and whose
  length is not a multiple of 3. In-frame indels, splice-site and stop-lost mutations are not
  analysed.
* **Introns**: the transcript span minus every MANE Select exon (of any gene) ±10 bp.
* Mutations: Mutect2 **PASS** calls with a single ALT allele from the GDC TCGA WGS
  pipeline (GRCh38).
* **Hypermutated tumours are excluded**: more than 10 mutations/Mb (`MAX_MUTATIONS_PER_MB`
  in `config.py`, or the environment variable of the same name), counted over all extracted
  mutations in the ~45 Mb of gene spans. This removes MSI and POLE tumours (and others, e.g.
  UV-heavy melanomas), which carry most indels and distort the indel background. The excluded
  tumours are listed in `results/excluded_hypermutated.tsv`.

## Layout

```
config.py                  every path and setting (each path can be overridden by an env variable)
selection/                 the code that is tested
  genetics.py              codon table, reverse complement, the 96 channels, SNV consequence
  genes.py                 MANE gene models, CDS, introns, mutational opportunities
  vcf.py                   reading tabix-indexed VCFs (and splitting GDC VCFs)
  annotate.py              labelling observed mutations within a gene
  models.py                the two models  <- the core, read this first
  estimate.py              per-cohort background + both models for every gene
scripts/                   the pipeline, run in order
tests/                     pytest suite (see "Tests")
reference/                 inputs: MANE GTF, IMPACT panel, GRCh38 FASTA, tcga_samples.tsv
work/  results/            outputs (not in git)
```

## Reproducing the analysis

### 0. Environment and resources

The code lives in this repository (branch `simple-workflow`); the virtual environment lives
outside it, in `/n/data1/hms/dbmi/park/dglodzik/envs/kmt2c_selection`. Create it once:

```bash
module load python/3.13.1                       # O2; any Python >= 3.11 works
python3 --version                               # must say 3.13 (not the system 3.9)
python3 -m venv /n/data1/hms/dbmi/park/dglodzik/envs/kmt2c_selection
/n/data1/hms/dbmi/park/dglodzik/envs/kmt2c_selection/bin/pip install -r requirements.txt
```

Use `python3`, not `python`: the O2 module provides only `python3`, and `python` is the system
Python 3.9, which the pinned packages do not support. Once the environment is activated,
`python` points to its 3.13 interpreter.

Activate it in every new shell before running anything below:

```bash
source /n/data1/hms/dbmi/park/dglodzik/envs/kmt2c_selection/bin/activate
cd /n/data1/hms/dbmi/park/dglodzik/repos/selection_profiler
bash scripts/00_download_resources.sh           # MANE GTF, IMPACT panel, GDC GRCh38 reference
```

`00_download_resources.sh` downloads each file only if it is missing and checks every file's
checksum (sha256, or md5 as published by the GDC). On O2 the GRCh38 FASTA does not need
downloading: `reference/GRCh38.d1.vd1.fa(.fai)` can be symlinked to
`/n/data1/hms/dbmi/park/dglodzik/TCGA/reference/`.

### 1–5. The pipeline

**On O2, in one command** (submits chained SLURM jobs: tests + step 02, the step-03 array,
then steps 04–05; each starts only if the previous one succeeded):

```bash
bash scripts/run_all_o2.sh                      # partition priopark, account park_contrib
#   (override with PARTITION=... ACCOUNT=... bash scripts/run_all_o2.sh)
squeue --me                                     # progress; logs in work/logs/
```

Or step by step, in an interactive session:

```bash
srun --pty -A park_contrib -p priopark -c 4 --mem=16G -t 4:00:00 bash
```

then:

```bash
python scripts/01_make_sample_table.py    # Chromoscope config -> reference/tcga_samples.tsv
python scripts/02_build_gene_models.py    # -> work/genes.tsv, coding_sites, introns, opportunities
mkdir -p work/logs && sbatch scripts/03_extract_mutations.sbatch   # 50-task SLURM array
#   (or, without SLURM:  N_PROCESSES=8 python scripts/03_extract_mutations.py)
python scripts/04_estimate_selection.py   # -> results/selection_all_genes.tsv
python scripts/05_figure.py               # -> results/figure_selection.png/.pdf, summary_by_gene.tsv
```

| step | reads | writes |
|---|---|---|
| 01 | `Chromoscope_portable.json` | `reference/tcga_samples.tsv`: 8,475 tumours (915 breast, 7,560 other) |
| 02 | MANE GTF, FASTA, IMPACT list | per-gene CDS sites, introns and opportunities (`work/`) |
| 03 | the 16,950 tumour VCFs | mutations within the genes' transcript spans (`work/mutations/`) |
| 04 | all of the above | `work/labelled_mutations.tsv.gz` (every counted mutation), `results/selection_all_genes.tsv` |
| 05 | results table | the figure and a wide one-row-per-gene table |

`reference/tcga_samples.tsv` is kept in git, so steps 02–05 can be run without the Chromoscope
config. The TCGA data are read from `TCGA_ROOT` (default:
`/n/data1/bidmc/path/glodzik/lab/Chromoscope_TCGA_PORTABLE`).

### Re-creating the TCGA data from the GDC

The VCFs are **controlled access** (dbGaP phs000178). With an authorised GDC token and
[`gdc-client`](https://gdc.cancer.gov/access-data/gdc-data-transfer-tool) on your PATH:

```bash
bash scripts/00_download_resources.sh --tcga /path/to/gdc-user-token.txt
export TCGA_ROOT=$PWD/tcga_vcfs
```

This downloads the original Mutect2 VCF of each tumour (GDC file UUIDs from
`reference/tcga_samples.tsv`) and splits it into PASS SNVs and PASS indels, in the same layout
as the Chromoscope bundle. *This path has not been run end-to-end; `split_vcf` is unit-tested
on a synthetic VCF only.*

## Output

`results/excluded_hypermutated.tsv`: tumours removed as hypermutated, with their burden.
`results/cohorts.tsv`: tumours analysed per cohort.

`results/selection_all_genes.tsv`, one row per gene × cohort × model × class:

| column | meaning |
|---|---|
| `observed` | mutations of this class in this gene and cohort |
| `expected` | neutral expectation, scaled to the gene's own reference rate |
| `ratio`, `ci_low`, `ci_high` | observed/expected with 95% CI |
| `p_value`, `q_value` | test of ratio = 1; BH-adjusted across genes |
| `reference`, `observed_reference` | which mutations calibrated the gene's rate, and how many |

`results/figure_selection.png`: **A** — KMT2C, by class, cohort and model, annotated with the
ratio and observed/expected counts. **B** — every gene as a grey dot, KMT2C and TTN highlighted.
**dN/dS frameshift is not shown in the figure** (it is still in the tables): it scales the
cohort's intronic indel rate by the gene's synonymous SNV rate, i.e. it assumes every gene's
indel:SNV rate ratio equals the cohort's, which we consider too strong an assumption.

## Tests

```bash
python -m pytest -q tests                  # about 30 s
```

| file | what it checks |
|---|---|
| `test_models.py` | **the two models.** A hand-calculated example for every model × class; the CI against SciPy's exact binomial interval; edge cases (zero counts); ratios unchanged when all rates are scaled; **simulations**: neutral genes give median ratio ≈ 1 and ≥ 93% CI coverage at any gene mutation rate; selection injected into one class (×1.5 missense, ×4 nonsense, ×3 frameshift) is recovered by both models while other classes stay at 1; and a coding-only rate increase fools the intron model but not dN/dS. Simulated introns have the real run-length composition (rich in long runs), and a flat per-bp indel rate is shown to be biased. |
| `test_estimate.py` | the whole background + model step on a tiny labelled table, by hand; q-values; the indel background follows run-length classes; hypermutation cutoff |
| `test_genes.py` | gene models on a 96-bp synthetic gene on both strands: CDS, the 36 coding sites classified by hand (23 missense, 3 nonsense, 3 synonymous, 7 stop-lost), channels, introns, homopolymer runs counted by hand (same on both strands), GTF parsing |
| `test_annotate.py` | labelling of coding SNVs, frameshift/in-frame indels, intronic mutations |
| `test_genetics.py` | codon table, channels and their strand symmetry, SNV consequences |
| `test_vcf.py` | PASS / multi-allelic filtering, region queries, splitting a GDC VCF |
| `test_real_kmt2c.py` | **the real KMT2C** from MANE + GRCh38: 14,736-bp CDS, 4,911 aa, and the possible coding SNVs, 32,250 missense / 9,942 synonymous / 2,008 nonsense / 8 stop-lost, exactly the counts of the earlier, independent GRCh37 analysis. Skipped if the reference is absent. |

The tests were checked for sensitivity by planting bugs in `models.py` (swapping a reference
set; inverting the CI transformation) and confirming that the suite fails.

## Caveats

1. **Intronic rate ≠ coding rate.** Exons can mutate at a different rate from introns
   (transcription-coupled repair, nucleosome positioning, GC content, read mappability). The
   intron model reads any such difference as selection. In the earlier analysis of breast WGS,
   KMT2C's synonymous rate was ~3× its intronic rate, so for KMT2C missense the two models are
   expected to disagree; compare them.
2. **dN/dS frameshift** scales the cohort's intronic indel rate by the gene's
   synonymous-SNV rate, so it assumes that the gene's indel:SNV rate ratio equals the
   cohort's. The intron-model frameshift needs no such assumption.
   **Indel context** covers single-base runs only; dinucleotide and longer tandem repeats
   are not modelled (an indel in such a repeat is classed by the single-base run at
   `POS+1`).
3. **Pooled cohorts.** Rates are pooled over tumours, so the most highly mutated tumours
   below the hypermutation cutoff still contribute most mutations, and their spectrum
   dominates the expectation. This is exact for the expected counts (they are sums over
   tumours) but means each estimate is mutation-weighted, not tumour-weighted.
4. Exons of non-MANE isoforms count as intronic; overlapping genes share mutations.
5. IMPACT genes without a MANE Select transcript (STK19; RYBP, whose MANE transcript is only on
   a GRCh38 fix patch), or whose CDS does not translate cleanly, are
   skipped; `02_build_gene_models.py` prints which.
6. **TTN is a neutral control for SNVs, not for frameshifts.** Its missense and nonsense
   ratios are ~1, but its coding frameshifts are ~0.45× expected (other cancers), all of the
   deficit in indels outside homopolymers (runs of 1–3 bp), while its intronic indels match
   the cohort background. A likely cause is lower indel-calling sensitivity in TTN's
   near-identical tandem-repeat exons (not verified). Use the panel-wide distribution
   (median ~1) as the frameshift reference instead.
