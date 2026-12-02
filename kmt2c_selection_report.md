# Selection on *KMT2C* mutations in cancer — pan-cancer, breast exomes, and breast whole genomes

*Revision 8. Adds two breast whole-genome cohorts, a replication-timing- and transcription-aware null
for SV breakpoints, pooled breast estimates, a reassessment of the in-frame indel class, and an
explicit statement of which null underlies every reported number, and a biallelic-inactivation
analysis for ICGC-560, TCGA-BRCA and TCGA pan-cancer.*

> **Reading this report.** Every `w` depends on which neutral expectation it is measured against, and
> the three nulls do not always agree. Throughout, each number is tagged with its null:
> **[dN/dS]** = *KMT2C*'s own synonymous mutations as denominator; **[rate model]** = background-gene
> (exome) or intron (WGS) rate model; **[SV null]** = uniform, covariate-aware or matched-window, named
> at each use. Where the choice changes the conclusion — it does for missense — both are given.

**Question.** What proportion of the point mutations (missense, nonsense), frameshift indels and
structural-variant breakpoints observed in *KMT2C* is attributable to positive selection, rather than
to neutral mutation accumulation?

**Answer in one line.** Truncating changes are overwhelmingly selected, missense changes are not, and
SV breakpoints sit in between: pooling 1,759 breast tumours across three datasets, nonsense is **92%**
[rate model] or **85%** [dN/dS] in excess of neutral expectation and frameshift **89%** [rate model],
against missense at **25%** [rate model] or **0%** [dN/dS] — interval includes zero under either —
while SV breakpoints are **~46%** in excess under the covariate-aware null that models replication
timing and gene density.

---

## 1. Datasets

| Dataset | Assay | Samples | Classes contributed |
|---|---|---|---|
| TCGA pan-cancer (33 projects) | WES | 10,549 | missense, nonsense, frameshift, in-frame |
| TCGA-BRCA | WES | 991 | missense, nonsense, frameshift, in-frame |
| MSK-IMPACT 2017 / MetTropism / CHORD | targeted panel | 1,667 / 5,410 / 5,399 | SV breakpoints only |
| MSK breast (`breast_msk_2025`) | targeted panel | 861 | SV breakpoints only |
| **ICGC-560 breast** (Caveman / Pindel / Brass) | **WGS** | **546** (544 with SVs) | all five |
| **SCAN-B / Lund bulk** | **WGS** | **237** (235 with SVs) | all five |

Mutation data for the TCGA arms are GDC open-access ensemble MAFs (10,640 files, 2,570,542 mutations,
610,390 of them synonymous — cBioPortal's profiles strip synonymous calls and cannot support dN/dS).
*KMT2C* is modelled throughout on Ensembl `ENST00000262189` (MANE `NM_170606.3`), 59 exons, CDS
14,736 bp, 4,911 aa, with all 44,208 possible CDS SNVs enumerated (9,942 synonymous, 32,250 missense,
2,008 nonsense, 8 stop-loss).

**Two notes on the WGS files.** The SCAN-B filenames read `1639`, but all three contain **237 distinct
samples** (235 for SVs) — verified independently in the substitution, indel and rearrangement files.
And calls were re-annotated from genomic coordinates rather than from the files' own `Effect` columns;
where SCAN-B carries its own consequence calls the two agreed exactly (5/5 missense, 2/2 nonsense,
4/4 silent), while ICGC-560 labels *KMT2C* rows `-` under an older CCDS-based annotation.

**Why the panel cohorts contribute only SVs.** Two independent blockers. cBioPortal mutation profiles
carry no synonymous calls (8,331 mutations across seven genes in `msk_impact_2017`: zero Silent), so
there is no neutral class for dN/dS. And the panels sequence 410–505 genes which are precisely the
cancer genes excluded when building the background set — there is no passenger baseline inside a
driver panel. SV breakpoints survive both because their expectation normalises on genomic length.

---

## 2. Three expectation models

| Arm | Neutral reference |
|---|---|
| TCGA exomes | 96-channel trinucleotide rates fitted per project from synonymous mutations in 1,607 non-cancer-panel genes (2.64 Mb CDS, 1.81 M synonymous site-alt combinations), shrunk toward the pan-cancer spectrum with 96 pseudo-counts, applied site-by-site to the *KMT2C* CDS |
| Breast WGS | ***KMT2C*'s own introns** — 286,159 bp of the 301.7 kb locus after removing CDS of all transcripts; spectrum shape from a 4.3 Mb window, rate scale pinned to the gene's own introns. This holds replication timing and transcription fixed by construction |
| SV breakpoints | Three nulls: uniform genome length; a Poisson GLM on 30,353 100-kb bins with replication-timing and gene-density strata; and matched 300 kb windows |

`w` = observed / expected; the proportion under selection is `(w − 1)/w`. For missense and nonsense in
**both** the exome and WGS arms, `w` is additionally normalised to *KMT2C*'s own synonymous obs/exp —
a true dN/dS. Both variants are reported throughout and tagged **[dN/dS]** or **[rate model]**.

**Calibration.** In the exome arm the background model reproduces *KMT2C*'s neutral rate almost
exactly: 190 synonymous observed vs 181.9 expected pan-cancer (obs/exp 1.045, CI 0.90–1.20) and 6 vs
6.07 in breast (0.99, CI 0.36–2.15).

### Which neutral reference applies to which class

dN/dS uses synonymous mutations wherever they exist, which is only for the substitution classes. The
split is:

| Class | Neutral reference |
|---|---|
| Missense, nonsense | **Both computed.** Rows labelled `(dN/dS)` use *KMT2C*'s own synonymous mutations as denominator — the classical statistic. Rows labelled `[bg-normalised]` / `[intron-normalised]` use the background-gene or intron rate model |
| Frameshift, in-frame indels | Background-gene (exome) or intron (WGS) indel rate only — **necessarily** |
| SV breakpoints | Genome-wide binned covariate model only |

**There is no "dS" for an indel.** A synonymous substitution rate measures how often base
substitutions occur per site; it carries no information about how often replication slippage or
end-joining produces a 1–3 bp insertion or deletion. The denominators are physically different
mutational processes, so the indel expectation must come from an observed indel rate in neutral
territory. The same applies to SV breakpoints. dNdScv models indels on a separate rate for the same
reason.

**Why an absolute rate model is also needed for substitutions.** dN/dS yields a ratio but no absolute
neutral expectation, and in the WGS arm the synonymous denominator is only 9 and 4 mutations — thin
enough that the ratio is dominated by sampling noise in dS. The intron model supplies an absolute rate
from 265 and 96 intronic substitutions and holds replication timing and transcription fixed by
construction, the reference DNA being the same locus and transcription unit.

**How much the choice moves the answer.** The summary grid and pooled rows use the obs/exp variant,
because it is the only statistic definable for all five classes — mixing dN/dS for substitutions with
obs/exp for indels and SVs would make cells non-comparable. That choice is not free. Pooled across the
three breast datasets (43 nonsense, 46 missense):

| Class | [dN/dS] synonymous denominator | [rate model] background / intron |
|---|---|---|
| Nonsense | w = 6.81 (3.89–12.38) → **85%** (74–92%) | w = 12.91 (9.34–17.39) → **92%** (89–94%) |
| Missense | w = 0.70 (0.40–1.27) → **0%** (0–21%), below neutral | w = 1.33 (0.97–1.77) → **25%** (0–44%) |

The pooled dN/dS is a ratio of ratios on pooled counts — 19 synonymous observed against 10.03 expected
(obs/exp 1.89) — with exact conditional-binomial intervals; the rate-model column uses Poisson
intervals on the observed count.

Nonsense survives either way — 85% versus 92% is the same conclusion. **Missense does not**: dN/dS puts
it below neutral, obs/exp slightly above. The divergence is entirely the unexplained ~3× synonymous
excess at this locus in the WGS cohorts (caveat 2); inflating dS mechanically deflates dN/dS. The
exome arm has no such problem — with synonymous obs/exp at 1.045 the two normalisations agree closely
there (missense 1.13 vs 1.18, nonsense 3.54 vs 3.70). This is why the synonymous-free
nonsense-versus-missense ratio is the statistic to prefer at this locus: it uses neither synonymous
mutations nor the intron rate scale.

![Fitted substitution spectra](figures/spectrum_fit.png)

---

## 3. Results

*Cells show observed / expected under each cohort's own **[rate model]** — background-gene for the
exome arms, intron-based for the WGS arms — expressed as (w−1)/w. This is the only statistic definable
for all five classes, so cells are comparable across the grid; it is not the dN/dS variant (see below).*

![Summary across all datasets](figures/selection_summary_heatmap.png)

### Pooled breast (1,759 tumours, three datasets)

Both nulls, side by side. Substitution classes have both; indels and SV breakpoints have no synonymous
denominator and therefore only a rate-model estimate.

| Class | Observed | [dN/dS] exp · w (95% CI) · % selected | [rate model] exp · w (95% CI) · % selected |
|---|---|---|---|
| missense | 46 | 34.63 · 0.70 (0.40–1.27) · **0%** (0–21%) | 34.63 · 1.33 (0.97–1.77) · **25%** (0–44%) |
| nonsense | 43 | 3.33 · 6.81 (3.89–12.38) · **85%** (74–92%) | 3.33 · 12.91 (9.34–17.39) · **92%** (89–94%) |
| frameshift indel | 47 | — no synonymous denominator exists | 5.31 · 8.85 (6.50–11.77) · **89%** (85–92%) |
| in-frame indel | 4 | — no synonymous denominator exists | 0.25 · 15.94 (4.34–40.80) · **94%** (77–98%) |
| SV breakpoint | 48 | — no synonymous denominator exists | 25.83 · 1.86 (1.11–3.11) · **46%** (10–68%) [covariate-aware SV null] |
| *synonymous (calibration)* | *19* | *—* | *10.03 · 1.89 · see caveat 2* |

The two columns share the same raw expected count for a class; they differ only in whether that count
is rescaled by *KMT2C*'s own synonymous obs/exp (1.89 pooled). Nonsense holds under either null,
missense does not — see §2, *How much the choice moves the answer*.

The SV row uses the **covariate-aware null** with a dispersion-adjusted interval (§3, *SV breakpoints*).
The uniform genome-length null would give 48 / 22.60, w 2.12, 53%; the matched-window null 48 / 24.42,
w 1.97 — both superseded here.

These are the tightest estimates in the analysis. Pooling sums observed and expected counts within a
class, valid for Poisson counts even where contributing cohorts use different neutral references.
Coverage differs by class — the SV row pools the two WGS cohorts only; the in-frame row has no SCAN-B
contribution.

### Per-cohort, exome arm

![Observed vs expected](figures/obs_vs_exp.png)

*Bars show observed against the **[rate model]** expectation (background-gene trinucleotide model).*

![Selection forest plot](figures/dnds_forest.png)

*Forest shows **[dN/dS]** for missense and nonsense (normalised to KMT2C synonymous) and
**[rate model]** for frameshift indels; the SV row uses the uniform panel-gene-density **[SV null]**.*

**Pan-cancer** (10,549 tumours; *KMT2C* mutated in 865, 8.2%)

| Class | Observed | [dN/dS] exp · w (95% CI) · % | [rate model] exp · w (95% CI) · % |
|---|---|---|---|
| missense | 680 | 601.74 · 1.13 (0.96–1.33) · **12%** | 575.91 · 1.18 (1.09–1.27) · **15%** |
| nonsense | 196 | 55.41 · 3.54 (2.88–4.34) · **72%** | 53.04 · 3.70 (3.20–4.25) · **73%** |
| frameshift indel | 145 | — no synonymous denominator exists | 50.97 · 2.85 (2.40–3.35) · **65%** |
| in-frame indel | 10 | — no synonymous denominator exists | 4.05 · 2.47 (1.19–4.54) · **60%** |
| *synonymous (calibration)* | *190* | *—* | *181.85 · 1.045 · expect ~1* |

**TCGA-BRCA** (991 tumours; mutated in 88, 8.9%)

| Class | Observed | [dN/dS] exp · w (95% CI) · % | [rate model] exp · w (95% CI) · % |
|---|---|---|---|
| missense | 29 | 20.12 · 1.44 (0.59–4.25) · **31%** | 20.34 · 1.43 (0.95–2.05) · **30%** |
| nonsense | 29 | 2.07 · 14.01 (5.71–41.27) · **93%** | 2.09 · 13.85 (9.28–19.90) · **93%** |
| frameshift indel | 28 | — no synonymous denominator exists | 1.50 · 18.70 (12.43–27.02) · **95%** |
| in-frame indel | 3 | — no synonymous denominator exists | 0.20 · 14.67 (3.03–42.88) · **93%** |
| *synonymous (calibration)* | *6* | *—* | *6.07 · 0.989 · expect ~1* |

In the exome arm the two nulls agree closely — the synonymous obs/exp is 1.045 and 0.989, so rescaling
by it barely moves anything. SV breakpoints for these arms come from the panel cohorts under the
uniform panel-gene-density **[SV null]**: 1.64, 1.94 and 1.64 pan-cancer (39–48% selected) and 3.39
(2.15–5.09) → 71% for MSK breast.

> **Corrected after packaging.** These four MSK figures were previously 1.31, 1.61, 1.34 and 3.04
> (24–38% and 67%). The expectation divides *KMT2C*'s span by the summed span of all panel genes,
> and in the original run only **355 of 505** gene-span lookups to Ensembl had succeeded, so the
> denominator rested on a partial gene set. A rerun during packaging resolved **506 of 506** and
> gives the values above. The observed breakpoint counts (25, 105, 87, 23) and the sample counts
> are unchanged; only the denominator moved, and it moved the estimates **upward**, so the earlier
> figures were conservative rather than overstated. The WGS SV estimates use a different null and
> are unaffected.

### Per-cohort, breast whole genomes

![Cross-dataset forest](figures/wgs_breast_forest.png)

*Forest shows **[rate model]** throughout — background-gene for the TCGA-BRCA row, intron-based for the
two WGS rows — so the three datasets are directly comparable. The SV panel uses the uniform
panel-gene-density **[SV null]** for MSK breast and the uniform genome-length **[SV null]** for the two
WGS cohorts. The dN/dS variant is in the tables below, not in this figure.*

**ICGC-560 (546 samples with window calls)**

| Class | Obs | [dN/dS] exp · w (95% CI) · % | [rate model, intron] exp · w (95% CI) · % |
|---|---|---|---|
| missense | 12 | 32.58 · 0.37 (0.14–0.99) · **0%** | 10.54 · 1.14 (0.59–1.99) · **12%** |
| nonsense | 12 | 2.94 · 4.08 (1.58–10.97) · **76%** | 0.95 · 12.62 (6.52–22.04) · **92%** |
| frameshift indel | 18 | — none exists | 2.78 · 6.47 (3.84–10.23) · **85%** |
| in-frame indel | 1 | — none exists | 0.05 · 19.42 (0.49–108.20) · **95%** |
| SV breakpoint | 28 | — none exists | 15.41 · 1.82 (1.21–2.63) · **45%** [uniform SV null] |
| *synonymous (calibration)* | *9* | *—* | *2.91 · 3.09 (1.41–5.87) · see caveat 2* |
| *nonsense vs missense (synonymous-free)* | *12* | *1.08 · 11.08 (4.55–26.96) · **91%*** | *—* |

**SCAN-B (222 samples with window calls)**

| Class | Obs | [dN/dS] exp · w (95% CI) · % | [rate model, intron] exp · w (95% CI) · % |
|---|---|---|---|
| missense | 5 | 14.35 · 0.35 (0.08–1.76) · **0%** | 3.75 · 1.33 (0.43–3.11) · **25%** |
| nonsense | 2 | 1.11 · 1.81 (0.16–12.60) · **45%** | 0.29 · 6.90 (0.84–24.93) · **86%** |
| frameshift indel | 1 | — none exists | 1.03 · 0.97 (0.03–5.41) · **0%** |
| in-frame indel | 0 | — none exists | — expectation not estimable |
| SV breakpoint | 20 | — none exists | 7.19 · 2.78 (1.70–4.29) · **64%** [uniform SV null] |
| *synonymous (calibration)* | *4* | *—* | *1.05 · 3.82 (1.04–9.78) · see caveat 2* |
| *nonsense vs missense (synonymous-free)* | *2* | *0.39 · 5.18 (0.49–31.66) · **81%*** | *—* |

In the WGS arm the two nulls diverge sharply, because the synonymous obs/exp is 3.09 and 3.82 rather
than ~1 (caveat 2). Under **[dN/dS]** missense falls below neutral in both cohorts; under
**[rate model]** it sits slightly above. Nonsense stays elevated either way.

The nonsense-versus-missense ratio uses no synonymous mutations and is therefore immune to any
locus-level rate miscalibration: **11.08** (4.55–26.96) in ICGC-560 and 5.18 (0.49–31.66) in SCAN-B,
against 9.7 in TCGA-BRCA. In ICGC-560, 12 nonsense and 12 missense mutations were observed despite
16× more missense than nonsense mutable sites — the same signature as TCGA-BRCA's 29 versus 29.

### SV breakpoints under a timing- and transcription-aware null

![SV null model](figures/sv_null_model.png)

Covariates on 30,353 100-kb bins: replication timing from ENCODE UW Repli-seq **MCF-7** wavelet signal
(GEO GSM923442, a breast line), gene-body density from merged protein-coding intervals in the GRCh37
GTF (20,260 genes), and expression-weighted gene density from GTEx breast (top 4,828 expressed genes,
log-TPM weighted). Poisson GLM with decile/quintile strata, offset = covered bases, fitted with
*KMT2C*'s own four bins excluded, expectation prorated over the exact 301,081 bp span.

| Cohort | Obs | Exp (uniform) | w (uniform) | Exp (covariate) | w (covariate, 95% CI) | w (matched windows) | Percentile |
|---|---|---|---|---|---|---|---|
| ICGC-560 | 28 | 15.41 | 1.82 | 17.43 | **1.61** (0.76–3.41) | 1.74 | 87.9th |
| SCAN-B | 20 | 7.19 | 2.78 | 8.40 | **2.38** (1.25–4.54) | 2.4 | 96.8th |
| Breast WGS pooled | 48 | 22.60 | 2.12 | 25.83 | **1.86** (1.11–3.11) | 1.97 | — |

Two findings run against expectation. First, breakpoint density **rises** with earlier replication in
both cohorts — 80 per Mb in the earliest Repli-seq decile versus 44 in the latest-but-one for
ICGC-560, monotone in SCAN-B. Second, *KMT2C* sits at the **64th–76th percentile** of replication
timing (earlier than average) in near-fully genic DNA (genic fraction 0.80–1.00 vs genome mean 0.42).
An earlier breakpoint-weighted proxy had suggested the opposite — that the locus was late-replicating —
and was wrong; the direct track supersedes it. Because early, gene-dense DNA is breakpoint-rich here,
correcting for timing **raises** the expected count and attenuates the ratio by ~12%, rather than
inflating it. Three structurally different nulls agree within 8%.

The authors' own sample-matched random-breakpoint set (155,390 placements, one per observed
breakpoint) puts 12 breakpoints in the locus where uniform length predicts 15.4 — within Poisson noise,
confirming the uniform assumption was not optimistic.

### Biallelic inactivation (ICGC-560, TCGA-BRCA and TCGA pan-cancer)

A truncating mutation on one allele leaves the gene functional unless the other allele is also lost.
Each truncating-mutant tumour was classified by its second hit, in the three cohorts that have
allele-specific copy number. LOH = minor allele copy number 0 at *KMT2C*; truncating = nonsense,
frameshift or splice-site.

| Cohort | Copy number | Purity | Caller match |
|---|---|---|---|
| ICGC-560 (breast WGS) | Battenberg, 642 profiles | `samplePloidy2.csv` aberrant cell fraction | ASCAT SNP6 purity against Battenberg NGS segments — **not matched** |
| TCGA-BRCA and pan-cancer | ASCAT3 allele-specific segments, 10,531 primary tumours (GDC, GRCh38) | ASCAT v3 release, QC-pass only | matched caller |

The MSK panel cohorts have no allele-specific copy number here and are excluded from this section.

**ICGC-560 first** (32 truncating hits in 30 tumours):

![Biallelic inactivation, ICGC-560](figures/biallelic_kmt2c.png)

| Second hit | Tumours |
|---|---|
| Two somatic truncating hits | 2 |
| Truncating hit + LOH, **single** retained copy | 2 |
| Truncating hit + LOH, ≥2 retained copies | 5 |
| One hit, no LOH | 20 |
| Copy number unavailable | 1 |
| Homozygous deletion | 0 |

**The answer depends on how strictly "biallelic" is defined.** By the literal definition — two somatic
hits, or one hit plus LOH — **9 of 29** evaluable tumours (31%) are biallelic. But five of the seven
hit + LOH tumours retain 2–6 copies of the major allele, and mutation copy number estimated from VAF,
purity and local total copy number runs 0.9–1.9 in those samples, i.e. the mutation sits on only one or
two of several retained copies. Wild-type *KMT2C* is still encoded there. Requiring that **no wild-type
copy remains** — two hits, LOH with a single retained copy, or homozygous deletion — gives **4 of 29
(14%)**.

**TCGA replicates this, with allele-specific copy number and matched purity.** ASCAT3 allele-specific
segments for 10,531 TCGA primary tumours (GDC, GRCh38) were joined to ASCAT v3 purity/ploidy
(QC-pass) and to the same MAF used throughout. Truncating = nonsense, frameshift or splice-site.

| | ICGC-560 (breast WGS) | TCGA-BRCA | TCGA pan-cancer |
|---|---|---|---|
| Truncating-mutant tumours (evaluable) | 29 | 58 | 316 |
| Two somatic truncating hits | 2 | 3 | 39 |
| Hit + LOH, single retained copy | 2 | 2 | 9 |
| Hit + LOH, ≥2 retained copies | 5 | 2 | 29 |
| One hit, no LOH | 20 | 51 | 239 |
| Homozygous deletion | 0 | 0 | 0 |
| **Strict biallelic** (no wild-type copy) | **14%** | **9%** | **15%** |
| **Literal biallelic** (2 hits or any LOH) | **31%** | **12%** | **24%** |

![Biallelic inactivation across cohorts](figures/biallelic_tcga.png)

**The absence of selection on the second hit replicates in every cohort.** LOH at *KMT2C* is as common
in non-mutant as in mutant tumours: 28% vs 25% in ICGC-560 (OR 1.12, *p* = 0.83), 12% vs 11%
pan-cancer (OR 1.12, *p* = 0.52), and in TCGA-BRCA it is if anything *lower* in mutant tumours — 7% vs
15% (OR 0.40, *p* = 0.087). Three cohorts, two sequencing platforms and two copy-number callers give
the same answer: whatever drives LOH at 7q is unrelated to whether *KMT2C* carries a truncating
mutation.

**The pan-cancer two-hit count is inflated by hypermutation, not selection.** 41 pan-cancer tumours
carry two or more truncating hits against 7.2 expected under a uniform Poisson model — but they
concentrate in hypermutator-prone types (BLCA 9, UCEC 9, CESC 6, STAD 5) and carry a median of 2
(mean 3.7) *KMT2C* mutations of any class against 1 (mean 1.4) for single-hit tumours. (39 of
those 41 have ASCAT copy number and so appear in the table above as "two somatic truncating hits";
the remaining two are tiered "CN unavailable". The Poisson comparison and the burden statistics in
this paragraph are computed over all 41, which is the mutation-level set they describe.) Restricting to tumours with ≤2
total *KMT2C* mutations halves the two-hit count to 21 and lowers the strict fraction from 15% to 11%.
A burden-matched null, rather than a uniform one, would likely remove the excess entirely.

**And the LOH is not selected.** LOH at *KMT2C* is common in breast cancer irrespective of mutation
status: 135 of 531 cohort tumours (25.4%) have minor allele copy number 0 at the locus, a consequence
of the frequent 7q loss in this disease. Among truncating-mutant tumours the rate is 8 of 29 (28%)
versus 127 of 502 (25%) in non-mutant tumours — odds ratio 1.12, Fisher *p* = 0.83. The 7.4 "hit + LOH"
tumours expected by chance match the 8 observed almost exactly. Two tumours carry two independent
truncating hits against ~0.9 expected under a uniform Poisson model, a mild and non-significant excess.

So *KMT2C* in breast cancer shows strong selection on the **first** truncating hit (§3) but no
detectable selection for completing a second, and only a minority of mutant tumours end up with no
wild-type copy. That is consistent with haploinsufficiency — one functional allele already confers the
phenotype — rather than with classical two-hit tumour-suppressor inactivation.

### In-frame indels are not missense-equivalent

Their mutational opportunity is set by indel formation, not base substitution, so they are modelled
from the background indel rate × the in-frame fraction of the neutral indel length distribution — not
grouped with missense. Empirically they track the truncating classes (w 2.47 pan-cancer, 14.67
TCGA-BRCA, 19.42 ICGC-560) rather than missense (1.18 / 1.43 / 1.14) — all **[rate model]**, the only
null in which both classes are expressible — but on 10, 3 and 1 events.

Of the 10 TCGA events, 9 are single-codon and 1 is two-codon — structurally closer to missense than to
domain ablation. Four of 10 fall inside annotated PHD/zinc-finger features covering only 17.1% of the
protein (2.3× enrichment, one-sided binomial p = 0.076). `p.E1097del` recurs three times inside PHD-7,
though its codon sits in a slippage-prone `GAA-GAA` tandem repeat, so the recurrence may be technical.
The single ICGC-560 in-frame event is an 18 bp (6-codon) deletion — the only domain-scale one.

---

## 4. Robustness

- Excluding the top decile of coding-indel burden per project (824 samples carrying most MSI indel
  noise) *strengthens* the frameshift signal **[rate model]**: w 4.26 (3.47–5.18) pan-cancer, 47.1
  (30.5–69.6) in TCGA-BRCA.
- *KMT2C* CDS homopolymer content (6.71% of bases in runs ≥4) matches the background-gene mean (6.43%).
- About half of *KMT2C* SV records in the MSK pan-cancer cohorts are intragenic *KMT2C*–*KMT2C*
  rearrangements (8/17, 33/72, 28/59) — gene-disrupting rather than fusion-forming.
- Coding and non-coding positions across the 4.3 Mb window have identical substitution density
  (0.97× and 1.00×), so there is no systematic exon-versus-intron calling bias in the WGS callsets.

---

## 5. Interpretation

The pattern is the canonical signature of a **haploinsufficient tumour suppressor**: strong selection on
anything that truncates the protein, little or none on amino-acid substitutions, and an intermediate
signal on rearrangements. For variant interpretation in breast cancer: a nonsense call has roughly a
9-in-10 chance of being a selected event **[rate model]**, or 6-in-7 **[dN/dS]**, and a frameshift call
roughly 9-in-10 **[rate model]**, the only null available for it; a missense call is most likely a
passenger under either null and should not be treated as a driver without orthogonal evidence; an
in-frame indel is a third category, worth weight only when it falls inside a PHD finger or the SET
domain; and roughly half of breakpoints in the locus look selected under the covariate-aware
**[SV null]**, making SVs a real but less efficient route to inactivation than truncating point
mutations. Finally, a truncating call should not be read as implying complete gene loss: only 14% of
truncating-mutant tumours retain no wild-type copy, and the second hit shows no sign of being selected
(§3, *Biallelic inactivation*).

A tumour-suppressive role for *KMT2C* is widely reported in the breast-cancer literature, but **no
literature was retrieved during this analysis** — an earlier draft of this report carried an author
attribution, a reported mutation frequency and a claim about *KMT2C* being the most frequently
mutated H3K4 methyltransferase, none of which trace to any source fetched in this work. They have
been removed. Every statement in this report now rests on the cohorts analysed here: *KMT2C* carries
a coding mutation of some class in 8.9% of TCGA-BRCA tumours (88 of 991), and the selection estimates above
are computed from those data alone. Comparison against published frequencies is left to the reader.

---

## 6. Caveats

1. **Mappability.** *KMT2C* lies in a segmental-duplication-rich region of 7q36.1. Any residual
   artefact would inflate all classes roughly equally, yet the exome-arm synonymous class sits at
   obs/exp ≈ 1 — evidence against a large artefact contribution.
2. **An unexplained locus effect in the WGS arm.** *KMT2C*'s coding synonymous substitutions exceed its
   own intronic rate ~3-fold in both cohorts (9 vs 2.91; 4 vs 1.05). It is not a general exon/intron
   calling bias, not recurrent mismapping (33 and 11 coding calls at 33 and 11 distinct positions,
   maximum recurrence 1, spread over codons 140–4842, while intronic calls recur up to 5×), and not
   CpG-specific (10 of 13 are non-CpG, themselves 2.6× expectation). Consequently dN/dS and
   intron-normalised obs/exp bracket rather than agree, and disagree most for missense — dN/dS puts it
   *below* neutral (0.35–0.37), intron-normalisation slightly above (1.14–1.33). Prefer the
   synonymous-free nonsense-versus-missense ratio at this locus.
3. **SV overdispersion.** The breakpoint GLM is strongly overdispersed (φ = 4.1 and 2.2 — SVs cluster).
   With dispersion-adjusted intervals, ICGC-560 alone no longer excludes neutrality (0.76–3.41);
   SCAN-B (1.25–4.54) and the pooled estimate (1.11–3.11) do. Earlier Poisson intervals for the SV class
   were too narrow and are superseded.
4. **Transcription is less covered than replication timing.** The substitution model is strand-symmetric
   96-channel, so transcriptional strand asymmetry from transcription-coupled repair is not captured
   (dNdScv's 192 channels exist for this). The GTEx expression covariate is thresholded at the top 5,000
   breast genes; *KMT2C* at 15.4 TPM (rank 20 of 54 tissues) falls just under the 23.6 TPM cutoff, so its
   own transcription enters the SV null only through the gene-density term.
5. **Essential splice sites were not modelled.** 32 splice-site mutations pan-cancer (4 in breast) are
   counted but excluded from the expectation model; including them would raise the truncating total.
6. **Indel expectation is length-proportional** beyond the homopolymer check, and indel calling
   sensitivity differs between callers. SCAN-B's frameshift cell (1 observed, 1.03 expected) carries no
   information either way, and frameshift is the least concordant class across the three breast datasets
   (18.70, 6.47, 0.97 — all **[rate model]**, the only null available for indels).
7. **Panel SV caveats persist** for the three MSK cohorts: uneven intronic tiling, *KMT2C*'s span is
   6.4× the median panel gene, and `msk_met_2021` / `msk_chord_2024` share patients.
8. **Biallelic status is assessed for ICGC-560, TCGA-BRCA and TCGA pan-cancer** (§3); the MSK panel
   cohorts have no allele-specific copy number here, so their SV estimates count breakpoints, not
   inactivated genes. TCGA uses ASCAT3 allele-specific segments with ASCAT v3 purity, matched caller
   and QC-filtered. ICGC-560 caveats: purity comes from
   `samplePloidy2.csv`, whose values are ASCAT SNP6 for 471 of 560 samples while the segmentation used
   is Battenberg NGS, so the two are not strictly matched; mutation copy number was computed only for
   substitutions (Pindel read-count fields were not used), leaving indel hits without a clonality check;
   subclonal LOH is not distinguished from clonal LOH; and the Battenberg directory holds 642 profiles
   against 560 cohort samples, so 531 is the evaluable intersection with the purity table. Negative
   selection within *KMT2C* was not assessed.

---

## 7. Files

- [kmt2c_selection_summary_all.csv](data/kmt2c_selection_summary_all.csv) — the 8-dataset × 5-class grid with pooled rows
- [kmt2c_selection_results.csv](data/kmt2c_selection_results.csv) — exome and panel arms, every count, w, CI, excess fraction
- [kmt2c_selection_wgs_breast.csv](data/kmt2c_selection_wgs_breast.csv) — both breast WGS cohorts, per class
- [sv_null_model_results.csv](data/sv_null_model_results.csv) — SV breakpoints under all three nulls, dispersion-adjusted
- [normalisation_comparison.csv](data/normalisation_comparison.csv) — pooled breast missense and nonsense under both nulls, with the synonymous counts and CI method behind each
- [kmt2c_inframe_indels.csv](data/kmt2c_inframe_indels.csv) — all 11 in-frame events with codon count and domain
- [kmt2c_biallelic_tcga.csv](data/kmt2c_biallelic_tcga.csv) — per-tumour biallelic call, 10,531 TCGA samples
- [kmt2c_biallelic_icgc560.csv](data/kmt2c_biallelic_icgc560.csv) — per-tumour biallelic call: hit counts, major/minor copy number, purity, mutation copy number
- [sv_timing_sensitivity.txt](data/sv_timing_sensitivity.txt) — random-null and timing diagnostics
- [icgc560_SVs.txt](data/icgc560_SVs.txt) / [icgc560_SVs.bedpe](data/icgc560_SVs.bedpe) — all 77,695 ICGC-560 rearrangements
- [kmt2c_wgs_addendum.md](data/kmt2c_wgs_addendum.md) — the standalone WGS write-up this revision absorbs

Figures: substitution spectra, observed vs expected, exome forest, cross-dataset forest, the summary
grid, and the SV null model are embedded above.
