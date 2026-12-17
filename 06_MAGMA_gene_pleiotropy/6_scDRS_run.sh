#!/bin/bash

#SBATCH --time=24:00:00
#SBATCH --partition=highmem
#SBATCH --qos=normal
#SBATCH --job-name=scDRS_multi
#SBATCH --cpus-per-task=64
#SBATCH --mem=900G
#SBATCH --output=scDRS_results/slurm_%j.out
#SBATCH --error=scDRS_results/slurm_%j.err

# Run standard scDRS scoring + group analysis for multitissue (Tabula Sapiens)
# ~480K cells, 42GB h5ad — needs substantial memory for PCA + scoring
# Expected runtime: 6-12 hours with n_ctrl=1000

cd .

echo "=== scDRS run started: $(date) ==="
echo "Reference: multitissue"

LD_PRELOAD=./libreco_env/lib/libstdc++.so.6 \
  Rscript 6_scDRS_analysis.R multitissue

echo "=== scDRS run finished: $(date) ==="
