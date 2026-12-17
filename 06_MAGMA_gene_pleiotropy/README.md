# Gene-level evidence, pathways and cell types

| Script | Description |
| --- | --- |
| [`1_run_annote.sh`](1_run_annote.sh) | Annotate SNPs to genes and format MAGMA inputs |
| [`1_run_annote_slurm.sh`](1_run_annote_slurm.sh) | SLURM job for MAGMA annotation and gene-based association tests |
| [`2_extract_magma_result.R`](2_extract_magma_result.R) | Extract and summarize MAGMA gene-level results |
| [`3_overlap_snp_gene.R`](3_overlap_snp_gene.R) | Map pleiotropic SNPs to genes and compare with MAGMA results |
| [`4_pathway_enrichment_by_group.R`](4_pathway_enrichment_by_group.R) | Assess pathway enrichment by disorder group and community |
| [`5_concordance_snp_magma.R`](5_concordance_snp_magma.R) | Assess concordance between SNP mapping and MAGMA evidence |
| [`6_scDRS_analysis.R`](6_scDRS_analysis.R) | Prepare gene sets and summarize scDRS cell-type associations |
| [`6_scDRS_brain.sh`](6_scDRS_brain.sh) | SLURM job for the brain reference analysis |
| [`6_scDRS_run.py`](6_scDRS_run.py) | Compute scDRS scores and cell-type statistics |
| [`6_scDRS_run.sh`](6_scDRS_run.sh) | SLURM job for the multi-tissue reference analysis |
