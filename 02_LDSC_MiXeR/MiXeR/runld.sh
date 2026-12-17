#!/bin/bash


module load cmake
module load boost



# Loop through chromosomes 1 to 22
for chr in {1..21}; do
    # Constructing the file names and running the Python script for each chromosome
    python3 ~/mixer/precimed/mixer.py ld \
        --lib ~/mixer/src/build/lib/libbgmg.so \
        --bfile 1000G_EUR_Phase3_plink/1000G.EUR.QC.${chr} \
        --out 1000G_EUR_Phase3_plink/1000G.EUR.QC.${chr}.run4.ld \
        --r2min 0.05 \
        --ldscore-r2min 0.05 \
        --ld-window-kb 30000

    echo "Processing chromosome ${chr} completed."
done









