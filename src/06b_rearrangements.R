# Rearrangement extraction and the breakpoint nulls for ICGC-560.
# Assembled from session cells 66, 87, 88, 90, 91, 92 (R).
# Reads allRearrangements.29.11.RData from the local Drive folder; edit DRIVE below.
DRIVE <- "/Users/dglodzik/Library/CloudStorage/GoogleDrive-d.glodzik@gmail.com/My Drive/data repo"

# ---------------------------------------------------------------- cell 87
p <- paste0(DRIVE,"/breast ICGC/calls/rearrangements/allRearrangements.29.11.RData"
e <- new.env(); load(p, envir=e); o <- get("r", envir=e)
rr <- o[["sample.rearrs.all"]]
rr$sameChr <- as.character(rr$Chromosome.1) == as.character(rr$Chromosome.2)
cat("rows:", nrow(rr), "| samples:", length(unique(rr$sample)), "\n")
print(table(pf=rr$pf, strands=paste0(rr$strand.1, rr$strand.2), sameChr=rr$sameChr))
cat("\npos.1 vs pos.1.min/max identical? ",
    mean(rr$pos.1==rr$pos.1.min, na.rm=TRUE), mean(rr$pos.1==rr$pos.1.max, na.rm=TRUE), "\n")
cat("range of (pos.1.max - pos.1.min):", paste(range(rr$pos.1.max-rr$pos.1.min, na.rm=TRUE), collapse="-"), "\n")
cat("NA counts:", sum(is.na(rr$pos.1)), sum(is.na(rr$pos.2)), sum(is.na(rr$strand.1)), "\n")
# ---------------------------------------------------------------- cell 66
bps <- o[["sample.bps.all"]]
cat("n.samples:", o[["no.samples"]], "| distinct samples in bps:", length(unique(bps$sample)), "\n")
cat("chroms:", paste(utils::head(sort(unique(as.character(bps$chr))),30), collapse=","), "\n")
out <- bps[, c("sample","chr","position","pf","isLeft")]
dir.create("wgs", showWarnings=FALSE)
write.table(out, "wgs/icgc560_breakpoints.tsv", sep="\t", quote=FALSE, row.names=FALSE)
cat("written:", nrow(out), "breakpoints\n")
rr <- o[["sample.rearrs.all"]]
cat("rearrs dim:", dim(rr), "| cols:", paste(colnames(rr), collapse=","), "\n")
# ---------------------------------------------------------------- cell 88
svclass <- ifelse(!rr$sameChr, "translocation",
             ifelse(rr$pf==1, "deletion",
             ifelse(rr$pf==8, "tandem-duplication",
             ifelse(rr$pf %in% c(2,4), "inversion", NA))))
stopifnot(!any(is.na(svclass)))
txt <- data.frame(
  sample = rr$sample, rearr_id = rr$id, svclass = svclass,
  chrom1 = as.character(rr$Chromosome.1), pos1 = rr$pos.1, strand1 = rr$strand.1,
  chrom2 = as.character(rr$Chromosome.2), pos2 = rr$pos.2, strand2 = rr$strand.2,
  svlen = ifelse(rr$sameChr, abs(rr$pos.2 - rr$pos.1), NA),
  score = rr$score, pf = rr$pf,
  non_templated = rr$nts, microhomology = rr$mh, is_clustered = rr$is.clustered,
  pos1_min = rr$pos.1.min, pos1_max = rr$pos.1.max,
  pos2_min = rr$pos.2.min, pos2_max = rr$pos.2.max,
  rep_timing_left = rr$rep.timing.left, rep_timing_right = rr$rep.timing.right,
  stringsAsFactors = FALSE)
ord <- order(match(txt$chrom1, c(as.character(1:22),"X","Y")), txt$pos1, txt$sample)
txt <- txt[ord, ]
write.table(txt, "icgc560_SVs.txt", sep="\t", quote=FALSE, row.names=FALSE, na="NA")

bedpe <- data.frame(
  chrom1 = txt$chrom1, start1 = txt$pos1 - 1L, end1 = txt$pos1,
  chrom2 = txt$chrom2, start2 = txt$pos2 - 1L, end2 = txt$pos2,
  name = paste(txt$sample, txt$rearr_id, sep="_"),
  score = txt$score, strand1 = txt$strand1, strand2 = txt$strand2,
  svclass = txt$svclass, sample = txt$sample,
  stringsAsFactors = FALSE)
con <- file("icgc560_SVs.bedpe", "w")
writeLines("#chrom1\tstart1\tend1\tchrom2\tstart2\tend2\tname\tscore\tstrand1\tstrand2\tsvclass\tsample", con)
write.table(bedpe, con, sep="\t", quote=FALSE, row.names=FALSE, col.names=FALSE)
close(con)
cat("rows written:", nrow(txt), nrow(bedpe), "\n")
print(table(txt$svclass))
cat("\nany start < 0:", sum(bedpe$start1 < 0 | bedpe$start2 < 0), "| duplicate names:", sum(duplicated(bedpe$name)), "\n")
# ---------------------------------------------------------------- cell 90
rb <- o[["random.bps.all"]]
cat("class:", class(rb), "| dim:", dim(rb), "\n"); print(colnames(rb)); print(utils::head(rb,3))
cat("\nrandom bps: n =", nrow(rb), "| samples:", length(unique(rb$sample)),
    "| chroms:", length(unique(as.character(rb$chr))), "\n")
cat("\nrep.timing in rearrs: range", paste(round(range(rr$rep.timing.left, na.rm=TRUE),3), collapse=" to "),
    "| NA frac", round(mean(is.na(rr$rep.timing.left)),3), "\n")
# ---------------------------------------------------------------- cell 91
gs <- 151832010; ge <- 152133090; SPAN <- ge-gs+1
auto <- c(as.character(1:22),"X")
bps <- o[["sample.bps.all"]]; bps <- bps[as.character(bps$chr) %in% auto, ]
rbs <- rb[as.character(rb$chr) %in% auto, ]
obs <- sum(as.character(bps$chr)=="7" & bps$position>=gs & bps$position<=ge)
exp_rand <- sum(as.character(rbs$chr)=="7" & rbs$position>=gs & rbs$position<=ge)
cat("observed KMT2C breakpoints:", obs, "\n")
cat("random-null breakpoints in KMT2C:", exp_rand, " (total random", nrow(rbs), "vs observed", nrow(bps), ")\n")
sc <- nrow(bps)/nrow(rbs)
cat("obs/exp vs sample-matched random null:", round(obs/(exp_rand*sc), 3), "\n")

# replication timing: KMT2C locus +/-2Mb vs genome-wide (rearrangement-level, non-NA only)
rt <- rbind(data.frame(chr=as.character(rr$Chromosome.1), pos=rr$pos.1, t=rr$rep.timing.left),
            data.frame(chr=as.character(rr$Chromosome.2), pos=rr$pos.2, t=rr$rep.timing.right))
rt <- rt[!is.na(rt$t), ]
loc <- rt$chr=="7" & rt$pos>=(gs-2e6) & rt$pos<=(ge+2e6)
cat("\nrep.timing (higher = earlier replication):\n")
cat("  genome-wide  n=", nrow(rt), " median=", round(median(rt$t),3),
    " IQR=", paste(round(quantile(rt$t,c(.25,.75)),3),collapse="-"), "\n", sep="")
cat("  KMT2C +/-2Mb n=", sum(loc), " median=", round(median(rt$t[loc]),3),
    " IQR=", paste(round(quantile(rt$t[loc],c(.25,.75)),3),collapse="-"), "\n", sep="")
cat("  percentile of local median within genome-wide distribution: ",
    round(100*mean(rt$t < median(rt$t[loc])),1), "%\n", sep="")
print(wilcox.test(rt$t[loc], rt$t[!loc])$p.value)
# ---------------------------------------------------------------- cell 92
d <- data.frame(
 check = c("SV expectation: uniform genome-length null",
           "SV expectation: authors' sample-matched random-breakpoint null",
           "Replication timing, genome-wide breakpoints (median, higher=earlier)",
           "Replication timing, KMT2C +/-2 Mb breakpoints (median)",
           "Percentile of KMT2C-local timing within genome-wide breakpoint timing",
           "Wilcoxon p, local vs rest-of-genome timing"),
 value = c("28 obs / 15.41 exp = 1.82",
           paste0("28 obs / ", exp_rand, " random = ", round(obs/(exp_rand*sc),2)),
           round(median(rt$t),3),
           round(median(rt$t[loc]),3),
           paste0(round(100*mean(rt$t < median(rt$t[loc])),1), "%"),
           signif(wilcox.test(rt$t[loc], rt$t[!loc])$p.value,3)),
 n = c("-", paste0("null n=", exp_rand), paste0("n=", nrow(rt)), paste0("n=", sum(loc)), "-", "-"),
 stringsAsFactors = FALSE)
write.table(d, "sv_timing_sensitivity.txt", sep="\t", quote=FALSE, row.names=FALSE)
print(d, right=FALSE)
