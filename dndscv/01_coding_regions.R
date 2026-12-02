# Step 1. Write the regions dndscv annotates (its bundled GRCh38 RefCDS: coding exons and
# essential splice sites of ~20k genes) as a BED file, so the worker extracts only mutations
# dndscv can use.  Padded by PAD bp so that deletions starting just outside an exon are kept.
#
#   Rscript dndscv/01_coding_regions.R      -> dndscv/work/coding_regions.bed (chr-prefixed, 0-based)
suppressPackageStartupMessages(library(dndscv))
PAD <- 20
options(scipen = 99)   # write coordinates as integers, never 1.61e+08
data("refcds_GRCh38_hg38", package = "dndscv")   # RefCDS (list, one entry per gene) + gr_genes
out_dir <- file.path("dndscv", "work")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

reg <- do.call(rbind, lapply(RefCDS, function(g) {
  iv <- rbind(g$intervals_cds, cbind(g$intervals_splice, g$intervals_splice))
  data.frame(chr = g$chr, start = iv[, 1], end = iv[, 2])
}))
reg$start <- pmax(reg$start - PAD, 1)
reg$end <- reg$end + PAD
# merge overlapping intervals per chromosome
reg <- reg[order(reg$chr, reg$start), ]
merged <- do.call(rbind, lapply(split(reg, reg$chr), function(r) {
  grp <- cumsum(c(TRUE, r$start[-1] > cummax(r$end)[-nrow(r)] + 1))
  data.frame(chr = r$chr[1], start = tapply(r$start, grp, min), end = tapply(r$end, grp, max))
}))
bed <- data.frame(paste0("chr", merged$chr), merged$start - 1, merged$end)   # BED: 0-based start
write.table(bed, file.path(out_dir, "coding_regions.bed"), sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE)
cat(sprintf("%d genes, %d merged regions, %.1f Mb\n", length(RefCDS), nrow(bed),
            sum(bed[[3]] - bed[[2]]) / 1e6))
