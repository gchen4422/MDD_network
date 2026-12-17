#!/bin/bash

#SBATCH --time=144:00:00
#SBATCH --partition=cpu
#SBATCH --qos=normal
#SBATCH --job-name=scDRS_brain
#SBATCH --cpus-per-task=40
#SBATCH --mem=80G
#SBATCH --output=scDRS_results/slurm_brain_%j.out
#SBATCH --error=scDRS_results/slurm_brain_%j.err

# Run standard scDRS scoring + group analysis for brain (Siletti et al. 2023)
# ~107K cells, ~2GB h5ad — 80G is sufficient
# Expected runtime: ~12-18 hours with n_ctrl=1000

cd .

echo "=== scDRS brain run started: $(date) ==="
echo "Reference: brain"

LD_PRELOAD=./libreco_env/lib/libstdc++.so.6 \
  Rscript 6_scDRS_analysis.R brain

echo "=== scDRS brain run finished: $(date) ==="
