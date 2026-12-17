# Local genetic correlations

| Script | Description |
| --- | --- |
| [`1_lava_local_rg.R`](1_lava_local_rg.R) | Prepare harmonized GWAS inputs and sample overlap estimates |
| [`2_lava_run_one_trait.R`](2_lava_run_one_trait.R) | Estimate local genetic correlations between MDD and one comorbid trait |
| [`2_lava_slurm_array.sh`](2_lava_slurm_array.sh) | Distribute trait-specific LAVA analyses across SLURM jobs |
| [`3_lava_merge_and_validate.sh`](3_lava_merge_and_validate.sh) | Check trait-level outputs and coordinate merging |
| [`3_lava_merge_results.R`](3_lava_merge_results.R) | Combine trait-level LAVA results |
| [`4_summary_lava_output.R`](4_summary_lava_output.R) | Summarize and visualize local genetic correlations by locus, trait and community |
