#!/bin/bash
# Create a fresh R library holding only dndscv and its dependencies.
#
#   bash dndscv/setup_R_library.sh            # default library location below
#   R_LIB=/some/other/dir bash dndscv/setup_R_library.sh
#
# Needs internet (CRAN, Bioconductor, GitHub). Takes ~30-60 min, mostly compiling Bioconductor
# packages; run it in an interactive job:
#   srun --pty -A park_contrib -p priopark -c 4 --mem=8G -t 3:00:00 bash
# Afterwards dndscv/R_packages.tsv lists every installed package and its version.
set -euo pipefail
cd "$(dirname "$0")"
module load gcc/14.2.0 R/4.4.2
export R_LIB=${R_LIB:-/n/data1/hms/dbmi/park/dglodzik/Renvs/dndscv-R-4.4.2/library}
export DNDSCV_COMMIT=1bd3b1503d9f79b0518bcdadf4034389207a8d48   # im3sanger/dndscv master, 2026-11-20
export MAKEFLAGS="-j${SLURM_CPUS_PER_TASK:-1}"
mkdir -p "$R_LIB"
# R_LIBS_USER is deliberately ignored: only this library and R's own base/recommended packages
# (which include MASS) are visible, so nothing is picked up from other libraries.
R_LIBS_USER= Rscript --vanilla - <<'RSCRIPT'
lib <- Sys.getenv("R_LIB")
.libPaths(lib)
options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = 4)
install.packages("BiocManager", lib = lib)
BiocManager::install(version = "3.20", ask = FALSE, update = FALSE, lib = lib)   # Bioconductor for R 4.4
BiocManager::install(c("GenomicRanges", "IRanges", "Biostrings", "Rsamtools", "rtracklayer"),
                     ask = FALSE, update = FALSE, lib = lib)
install.packages(c("seqinr", "poilog", "plyr"), lib = lib)
tarball <- file.path(tempdir(), "dndscv.tar.gz")
download.file(sprintf("https://github.com/im3sanger/dndscv/archive/%s.tar.gz",
                      Sys.getenv("DNDSCV_COMMIT")), tarball)
install.packages(tarball, repos = NULL, type = "source", lib = lib)
library(dndscv, lib.loc = lib)
ip <- installed.packages(lib.loc = lib)[, c("Package", "Version")]
write.table(ip, "R_packages.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
cat("installed", nrow(ip), "packages into", lib, "\n")
RSCRIPT
