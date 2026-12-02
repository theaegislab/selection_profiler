#!/bin/bash
# Run the dndscv analysis on O2 as four chained SLURM jobs (from anywhere; it only submits):
#
#   job 1  step 1: coding regions from dndscv's GRCh38 RefCDS          1 core, 4 GB
#   job 2  worker: extract coding mutations, 10-task array              4 cores, 4 GB each
#   job 3  step 2: dndscv, one array task per cohort (breast, other)    1 core, 32 GB each
#   job 4  steps 3-5: comparison with the main workflow; dndscv-only figures  1 core, 4 GB
#
#   bash dndscv/run_dndscv_o2.sh
#   PARTITION=short ACCOUNT=park bash dndscv/run_dndscv_o2.sh   # override (defaults: priopark, park_contrib)
#   FROM_STEP=2 bash dndscv/run_dndscv_o2.sh   # rerun dndscv + comparison only, reusing the
#                                              # extracted mutations in dndscv/work/mutations/
#
# Needs: the R library (bash dndscv/setup_R_library.sh, once), the main workflow's Python
# environment (for pysam) and its results/excluded_hypermutated.tsv (main workflow, step 4).
# Logs: dndscv/work/logs/.  Results: dndscv/results/.
set -euo pipefail
cd "$(dirname "$0")/.."
REPO=$PWD
PARTITION=${PARTITION:-priopark}
ACCOUNT=${ACCOUNT:-park_contrib}
source dndscv/env.sh
mkdir -p dndscv/work/logs

Rscript -e 'suppressPackageStartupMessages(library(dndscv))' 2>/dev/null ||
    { echo "dndscv not found in $R_LIBS_USER: run  bash dndscv/setup_R_library.sh  first" >&2; exit 1; }
"$PYTHON" -c "import pysam" 2>/dev/null ||
    { echo "$PYTHON lacks pysam: create the main workflow's environment (README, step 0)" >&2; exit 1; }
[[ -f results/excluded_hypermutated.tsv ]] ||
    { echo "results/excluded_hypermutated.tsv missing: run the main workflow first" >&2; exit 1; }

common=(--parsable -A "$ACCOUNT" -p "$PARTITION" --chdir "$REPO")
env_cmd="source dndscv/env.sh"

if [[ ${FROM_STEP:-1} == 2 ]]; then
    job1=skipped; job2=skipped; dep=()
else
job1=$(sbatch "${common[@]}" -J dndscv_regions -c 1 --mem=4G -t 0:30:00 \
    -o dndscv/work/logs/01_coding_regions.log \
    --wrap "set -e; $env_cmd; Rscript dndscv/01_coding_regions.R")

job2=$(sbatch "${common[@]}" --dependency=afterok:$job1 dndscv/worker/extract_coding.sbatch)
dep=(--dependency=afterok:$job2)
fi

job3=$(sbatch "${common[@]}" "${dep[@]}" -J dndscv_run -c 1 --mem=32G -t 8:00:00 \
    --array=0-1 -o dndscv/work/logs/02_dndscv_%a.log \
    --wrap "set -e; $env_cmd; cohorts=(breast other); \
            /usr/bin/time -v Rscript dndscv/02_run_dndscv.R \${cohorts[\$SLURM_ARRAY_TASK_ID]}")

job4=$(sbatch "${common[@]}" --dependency=afterok:$job3 -J dndscv_compare -c 1 --mem=4G -t 0:30:00 \
    -o dndscv/work/logs/03_compare.log \
    --wrap "set -e; $env_cmd; $PYTHON dndscv/03_compare.py && $PYTHON dndscv/04_dndscv_figure.py && $PYTHON dndscv/05_kmt2c_dndscv.py")

echo "submitted to partition $PARTITION, account $ACCOUNT:"
echo "  $job1  coding regions            -> dndscv/work/logs/01_coding_regions.log"
echo "  $job2  mutation extraction (x10) -> dndscv/work/logs/extract_<task>.log"
echo "  $job3  dndscv (breast, other)    -> dndscv/work/logs/02_dndscv_{0,1}.log"
echo "  $job4  comparison + figures     -> dndscv/work/logs/03_compare.log"
echo "results will be in $REPO/dndscv/results/"
