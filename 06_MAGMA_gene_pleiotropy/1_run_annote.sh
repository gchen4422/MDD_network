for f in *_magma.txt; do out="${f%.txt}"; echo "Annotating $f → $out"; ~/gwas_software/magma/magma --annotate window=10,10 --snp-loc "$f" --gene-loc ~/gwas_software/magma/NCBI37.3.gene.loc --out "$out"; done



for f in *_magma_p.txt; do   echo "Fixing header in $f";    {     printf 'SNP\tCHR\tBP\tP\tN\n';      tail -n +2 "$f";    } > "${f}.tmp" && mv "${f}.tmp" "$f";  done
