#!/bin/bash
# Run the whole pipeline on O2 as three chained SLURM jobs:
#
#   job 1  tests, then step 02 (gene models)              1 core, 8 GB
#   job 2  step 03 (extract mutations), 50-task array     4 cores, 4 GB each   after job 1 succeeds
#   job 3  steps 04 + 05 (selection estimates, figure)    1 core, 16 GB        after all of job 2 succeeds
#
# Usage, from anywhere (on a login node is fine; it only submits), with the virtual
# environment activated (see README, step 0):
#   source /n/data1/hms/dbmi/park/dglodzik/envs/kmt2c_selection/bin/activate
#   bash scripts/run_all_o2.sh
#   PARTITION=short ACCOUNT=park bash scripts/run_all_o2.sh   # override (defaults: priopark, park_contrib)
#
# Step 01 (the sample table) is not rerun: reference/tcga_samples.tsv is in the repository.
# Logs: work/logs/. Each job's peak memory is in its log (from /usr/bin/time -v,
# "Maximum resident set size"). Check progress with:  squeue --me
set -euo pipefail
cd "$(dirname "$0")/.."
REPO=$PWD
PARTITION=${PARTITION:-priopark}
ACCOUNT=${ACCOUNT:-park_contrib}
PY=$(command -v python)            # the activated environment's Python
export PYTHON=$PY                  # passed on to the jobs (sbatch exports the environment)
mkdir -p work/logs

"$PY" -c "import sys; assert sys.version_info >= (3, 11)" 2>/dev/null ||
    { echo "$PY is Python $("$PY" -V 2>&1): need >= 3.11, activate the environment (README, step 0)" >&2; exit 1; }
"$PY" -c "import pysam, scipy, matplotlib" 2>/dev/null ||
    { echo "$PY lacks the dependencies: activate the virtual environment (README, step 0)" >&2; exit 1; }
[[ -f reference/tcga_samples.tsv ]] || { echo "run scripts/01_make_sample_table.py first" >&2; exit 1; }

common=(--parsable -A "$ACCOUNT" -p "$PARTITION" --chdir "$REPO")

job1=$(sbatch "${common[@]}" -J kmt2c_genes -c 1 --mem=8G -t 2:00:00 \
    -o work/logs/02_gene_models.log \
    --wrap "set -e; $PY -m pytest -q tests && /usr/bin/time -v $PY scripts/02_build_gene_models.py")

job2=$(sbatch "${common[@]}" --dependency=afterok:$job1 scripts/03_extract_mutations.sbatch)

job3=$(sbatch "${common[@]}" --dependency=afterok:$job2 -J kmt2c_select -c 1 --mem=16G -t 4:00:00 \
    -o work/logs/04_05_selection.log \
    --wrap "set -e; /usr/bin/time -v $PY scripts/04_estimate_selection.py && $PY scripts/05_figure.py")

echo "submitted to partition $PARTITION, account $ACCOUNT:"
echo "  $job1  tests + gene models       -> work/logs/02_gene_models.log"
echo "  $job2  mutation extraction (x50) -> work/logs/extract_<task>.log"
echo "  $job3  selection + figure        -> work/logs/04_05_selection.log"
echo "results will be in $REPO/results/ (figure_selection.png, selection_all_genes.tsv)"
echo "if a job fails, the jobs after it stay pending with reason DependencyNeverSatisfied:"
echo "  fix the problem, scancel them, and rerun this script."
