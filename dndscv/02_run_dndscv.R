# Step 2. Run dndscv (Martincorena et al. 2017, Cell) on one cohort: the package defaults for
# GRCh38 (bundled RefCDS, 192-rate trinucleotide model, hg38 epigenomic covariates, max 3
# mutations per gene per tumour, max 3000 coding mutations per tumour) with two changes, so that
# its classes match the main workflow's missense / nonsense / frameshift:
#
#   1. constrain_wnon_wspl = FALSE: nonsense (wnon) and essential-splice (wspl) ratios are fitted
#      separately instead of as one shared truncating ratio.
#   2. In-frame indels are removed from the input, so dndscv's indel model (observed indels vs a
#      negative binomial regression across all genes) is fitted on frameshift indels only and its
#      per-gene indel ratio (wind) is a frameshift ratio. This is a change to the input, not a
#      dndscv option.
#
#   Rscript dndscv/02_run_dndscv.R breast        (or: other)
#
# Tumours are the same as in the main workflow: reference/tcga_samples.tsv minus the hypermutated
# tumours listed in results/excluded_hypermutated.tsv (main workflow, step 4). Per-gene CIs are
# computed for the main workflow's genes, work/genes.tsv (its step 2).
#
# Writes dndscv/results/<cohort>_*.tsv:
#   globaldnds   cohort-wide dN/dS (missense, nonsense, splice, truncating, all) with CIs
#   sel_cv       per-gene dNdScv for every gene (the standard dndscv output table)
#   geneci       per-gene missense, nonsense and splice dN/dS with 95% profile-likelihood CIs
#                (dndscv::geneci), for the main workflow's genes (work/genes.tsv)
#   geneindels   per-gene frameshift ratio wind = observed/expected frameshift indels, with a
#                95% CI added here (see wind_ci below; dndscv reports none)
#   excluded     tumours dndscv itself dropped (> 3000 coding mutations)
suppressPackageStartupMessages(library(dndscv))
cohort <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(cohort %in% c("breast", "other"))
out_dir <- file.path("dndscv", "results")
dir.create(out_dir, showWarnings = FALSE)
out <- function(x, name) write.table(x, file.path(out_dir, sprintf("%s_%s.tsv", cohort, name)),
                                     sep = "\t", quote = FALSE, row.names = FALSE)

# --- tumours and mutations ---------------------------------------------------------------
samples <- read.delim("reference/tcga_samples.tsv")
hyper <- read.delim("results/excluded_hypermutated.tsv")
keep <- samples$sample[samples$cohort == cohort & !(samples$sample %in% hyper$sample)]

parts <- list.files(file.path("dndscv", "work", "mutations"), "^part_.*\\.tsv\\.gz$", full.names = TRUE)
done <- unlist(lapply(sub("\\.tsv\\.gz$", ".done", parts), readLines))
missing <- setdiff(samples$sample, done)
if (length(missing) > 0) stop(length(missing), " tumours not extracted yet, e.g. ", missing[1])
muts <- do.call(rbind, lapply(parts, read.delim, colClasses = c(chr = "character")))
muts <- muts[muts$sampleID %in% keep, ]
indel_len <- abs(nchar(muts$mut) - nchar(muts$ref))
inframe <- indel_len > 0 & indel_len %% 3 == 0
cat(sprintf("%s: %d tumours, %d coding-region mutations; %d in-frame indels removed\n",
            cohort, length(keep), nrow(muts), sum(inframe)))
muts <- muts[!inframe, ]

# --- dndscv -------------------------------------------------------------------------------
dout <- dndscv(muts, refdb = "hg38", constrain_wnon_wspl = FALSE,
               outmats = TRUE)   # outmats: needed by geneci
print(dout$globaldnds)
cat(sprintf("mutations whose reference base disagrees with the RefCDS genome: %d\n",
            NROW(dout$wrongmuts)))
out(dout$globaldnds, "globaldnds")
out(dout$sel_cv, "sel_cv")
out(data.frame(sample = dout$exclsamples), "excluded")

# --- per-gene CIs for the genes of the main workflow -------------------------------------
# the genes the main workflow analysed (IMPACT-468 panel + KMT2C + TTN, from its step 2)
genes <- read.delim("work/genes.tsv")$gene
skipped <- setdiff(genes, dout$genemuts$gene_name)  # named differently in dndscv's GENCODE RefCDS
cat(sprintf("%d of %d genes found in the RefCDS; not found: %s\n", length(genes) - length(skipped),
            length(genes), paste(skipped, collapse = ", ")))
genes <- intersect(genes, dout$genemuts$gene_name)
ci <- geneci(dout, gene_list = genes)
out(ci, "geneci")

# Frameshifts: dndscv models each gene's indel count (here: frameshift count) as negative binomial with mean
# wind * exp_indcv and size theta (its indel regression). A 95% CI for wind is the set of w whose
# likelihood-ratio statistic is below the chi-square(1) quantile, using that same model.
wind_ci <- function(n, mu, theta, level = 0.95) {
  ll <- function(w) dnbinom(n, mu = w * mu, size = theta, log = TRUE)
  w_hat <- n / mu
  crit <- qchisq(level, 1) / 2
  f <- function(w) ll(w_hat) - ll(w) - crit
  low <- if (n == 0) 0 else uniroot(f, c(1e-8, w_hat))$root
  high <- uniroot(f, c(max(w_hat, 1e-8), 1e4 + 100 * w_hat))$root
  c(low, high)
}
gi <- dout$geneindels
gi <- gi[gi$gene_name %in% genes, ]
theta <- dout$nbregind$theta
cis <- t(mapply(wind_ci, gi$n_indused, gi$exp_indcv, MoreArgs = list(theta = theta)))
gi$wind_low <- cis[, 1]
gi$wind_high <- cis[, 2]
out(gi[, c("gene_name", "n_ind", "n_induniq", "n_indused", "exp_indcv", "wind", "wind_low",
           "wind_high", "pind", "qind")], "geneindels")

for (g in c("KMT2C", "TTN")) {
  cat("\n", g, "\n")
  print(ci[ci$gene == g, ])
  print(gi[gi$gene_name == g, c("n_indused", "exp_indcv", "wind", "wind_low", "wind_high")])
}
