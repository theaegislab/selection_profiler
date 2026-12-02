#!/bin/bash
# Step 3 as a SLURM array on O2: 50 tasks x 4 cores, each ~170 tumours.
#   sbatch scripts/03_extract_mutations.sbatch
#SBATCH --job-name=kmt2c_extract
#SBATCH --partition=priopark
#SBATCH --account=park_contrib
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --array=0-49
#SBATCH --output=work/logs/extract_%a.log
cd "$SLURM_SUBMIT_DIR"
export N_PROCESSES=$SLURM_CPUS_PER_TASK
"${PYTHON:-python}" scripts/03_extract_mutations.py --shard "$SLURM_ARRAY_TASK_ID" --of 50
