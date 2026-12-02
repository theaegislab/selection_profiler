#!/bin/bash
# The worker as a SLURM array on O2: 10 tasks x 4 cores, ~850 tumours each (a minute or two).
#   sbatch dndscv/worker/extract_coding.sbatch       (from the repository root, after
#                                                     source dndscv/env.sh)
#SBATCH --job-name=dndscv_extract
#SBATCH --partition=priopark
#SBATCH --account=park_contrib
#SBATCH --time=0:30:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --array=0-9
#SBATCH --output=dndscv/work/logs/extract_%a.log
cd "$SLURM_SUBMIT_DIR"
export N_PROCESSES=$SLURM_CPUS_PER_TASK
"${PYTHON:-python}" dndscv/worker/extract_coding.py --shard "$SLURM_ARRAY_TASK_ID" --of 10
