#!/bin/bash



module load cmake
module load boost

# Loop through rep1 to rep20
for rep in {1..20}; do
    # Run the Python command for each repetition with the corresponding seed
    python3 ~/mixer/precimed/mixer.py snps \
        --lib ~/mixer/src/build/lib/libbgmg.so \
        --bim-file 1000G_EUR_Phase3_plink/1000G.EUR.QC.@.bim \
        --ld-file 1000G_EUR_Phase3_plink/1000G.EUR.QC.@.run4.ld \
        --out 1000G_EUR_Phase3_plink/1000G.EUR.QC.prune_maf0p05_rand2M_r2p8.rep${rep}.snps \
        --maf 0.05 \
        --subset 2000000 \
        --r2 0.8 \
        --seed ${rep}

    echo "Completed repetition ${rep}"
done
