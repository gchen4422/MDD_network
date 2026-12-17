# Cross-cohort replication and community detection

| Script | Description |
| --- | --- |
| [`1_annotate_aou_correlation_matrix.R`](1_annotate_aou_correlation_matrix.R) | Annotate the All of Us PheCode correlation matrix |
| [`2_get_edge_list.R`](2_get_edge_list.R) | Extract edges from precomputed phenotypic correlations |
| [`3_plot_network.R`](3_plot_network.R) | Plot UK Biobank and All of Us comorbidity networks |
| [`4_updated_network.R`](4_updated_network.R) | Compare strong MDD associations across cohorts |
| [`5_remove_ncase_100.R`](5_remove_ncase_100.R) | Examine the effect of case-count filtering |
| [`6_extract_sig_aou_ukb.R`](6_extract_sig_aou_ukb.R) | Identify MDD comorbidities replicated in both cohorts |
| [`7_plot_pheno_network_sig_all.R`](7_plot_pheno_network_sig_all.R) | Pool correlations using Fisher’s z transformation, plot the network and assess Louvain community structure |
