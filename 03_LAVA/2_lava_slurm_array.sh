#!/bin/bash

#SBATCH --time=24:00:00
#SBATCH --partition=cpu
#SBATCH --qos=normal
#SBATCH --job-name=lava_rg
#SBATCH --mem=80000
#SBATCH --array=1-29
#SBATCH --output=lava_results/logs/slurm_%A_%a.out
#SBATCH --error=lava_results/logs/slurm_%A_%a.err

# Each array task runs MDD vs one other trait across all ~2495 loci.
# SLURM_ARRAY_TASK_ID = 1..29 maps to the 29 non-MDD traits.

cd .

Rscript 2_lava_run_one_trait.R ${SLURM_ARRAY_TASK_ID}
