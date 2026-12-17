# Mendelian randomization and mediation

| Script | Description |
| --- | --- |
| [`1_extract_sig_snp.R`](1_extract_sig_snp.R) | Select SNP instruments from GWAS summary statistics |
| [`2a_format_data.R`](2a_format_data.R) | Harmonize exposure and outcome data for the initial trait pairs |
| [`2b_format_data_updated.R`](2b_format_data_updated.R) | Harmonize data for additional trait pairs |
| [`2c_format_data_updated_mixer.R`](2c_format_data_updated_mixer.R) | Harmonize data for pairs identified through MiXeR |
| [`3a_mr_analysis.R`](3a_mr_analysis.R) | Estimate MR effects for the initial trait pairs |
| [`3b_mr_analysis_all_trait.R`](3b_mr_analysis_all_trait.R) | Estimate MR effects across trait pairs, including IMRP estimates via `MR_pleio()` |
| [`3c_mr_analysis_mixer.R`](3c_mr_analysis_mixer.R) | Estimate MR effects for MiXeR pairs, including IMRP estimates via `MR_pleio()` |
| [`4_sensitivity.R`](4_sensitivity.R) | Summarize MR estimates and assess sensitivity across methods |
| [`5_mr_result_plot.R`](5_mr_result_plot.R) | Plot MR effect estimates and confidence intervals |
| [`6_mediation_mr.R`](6_mediation_mr.R) | Estimate indirect effects in two-step MR mediation analyses |
| [`7_mediation_figures.R`](7_mediation_figures.R) | Visualize mediation estimates by mediator and outcome |
