#!/bin/bash

#SBATCH -p cpu
#SBATCH -q normal
#SBATCH -N 1
#SBATCH -n 20
#SBATCH -t 12:00:00
#SBATCH --mem=16G
#SBATCH -J magma_pipeline
#SBATCH -o magma_pipeline_%j.out
#SBATCH -e magma_pipeline_%j.err


cd ./MAGMA_INPUT || exit 1

echo "=== Step 1: MAGMA annotation ==="
for f in *_magma_full.txt; do
    out="${f%.txt}"
    echo "Annotating $f → $out"
    ~/gwas_software/magma/magma --annotate window=10,10 --snp-loc "$f" --gene-loc ~/gwas_software/magma/NCBI37.3.gene.loc --out "$out"
done

echo "=== Step 2: Fix headers in *_magma_p.txt files ==="
for f in *_magma_p_full.txt; do
    echo "Fixing header in $f"
    { printf 'SNP\tCHR\tBP\tP\tN\n'; tail -n +2 "$f"; } > "${f}.tmp" && mv "${f}.tmp" "$f"
done

echo "=== Step 3: MAGMA gene analysis ==="
for f in *_magma_p_full.txt; do
    prefix="${f%_p_full.txt}"
    out="${prefix%_magma}"
    echo "Running MAGMA gene analysis: $f → $out"
    ~/gwas_software/magma/magma --bfile ./MAGMA_INPUT/magma_full/g1000_eur --gene-annot "${prefix}_full.genes.annot" --pval "$f" ncol=N --out "$out"
done

echo "MAGMA pipeline completed at $(date)"
