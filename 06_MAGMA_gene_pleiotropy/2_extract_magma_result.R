library(data.table)
library(dplyr)

# 1) Your existing mapping of trait codes to file names
mapping_df <- data.frame(
  trait_code = c(
    "abpain","alcoholism","anemia","anx","asthma",
    "backpain","bipolar","bmi","chestpain","chronic",
    "constipation","dep","fibromyalgia","gerd","headache",
    "ost","sleepapno_useful","spondylosis_useful","sud","tobacco",
    "urinary_tract_infection","vomitting","Acute_renal_failure",
    "Essential_hypertension","Hyperlipidemia","IBS",
    "Symptoms_nevous_system","T2D","Urinary_incontinence"
  ),
  summary_stats_file = c(
    "abdominal_pain_format_noMHC.csv.gz",
    "alcoholism_format_noMHC.csv.gz",
    "anemia_format_noMHC.csv.gz",
    "anxiety_format_noMHC.csv.gz",
    "asthma_format_noMHC.csv.gz",
    "backpain_format_noMHC.csv.gz",
    "bipolar_format_noMHC.csv.gz",
    "bmi_format_noMHC.csv.gz",
    "chest_pain_format_noMHC.csv.gz",
    "chronic_airway_obstruction_format_noMHC.csv.gz",
    "constipation_format_noMHC.csv.gz",
    "depression_pgc_format_eaf_noMHC.csv.gz",
    "fibromyalgia_format_noMHC.csv.gz",
    "GERD_format_noMHC.csv.gz",
    "headache_format_noMHC.csv.gz",
    "osteoarthrosis_format_noMHC.csv.gz",
    "sleepapno_format_noMHC_BP37.csv.gz",
    "spondylosis_format_noMHC_BP37.csv.gz",
    "suicide_attempt_format_noMHC.csv.gz",
    "tobacco_use_format_noMHC_BP37.csv.gz",
    "urinary_tract_infection_format_noMHC.csv.gz",
    "vomitting_format_noMHC.csv.gz",
    "Acute_renal_failure_format_noMHC.csv.gz",
    "Essential_hypertension_format_noMHC_BP37.csv.gz",
    "Hyperlipidemia_format_noMHC.csv.gz",
    "IBS_format_noMHC.csv.gz",
    "Symptoms_nevous_system_format_noMHC.csv.gz",
    "T2D_format_noMHC.csv.gz",
    "Urinary_incontinence_format_noMHC.csv.gz"
  ),
  
  stringsAsFactors = FALSE
)


mapping_df$N =  c(
  abpain                     = 157529,
  alcoholism                 = 537349,
  anemia                     = 375919,   # “Other anemias”
  anx                        = 475216,   # Anxiety disorder
  asthma                     = 127699,
  backpain                   = 193303,
  bipolar                    = 413466,
  bmi                        = 694649,       # not provided
  chestpain                  = 382525,   # Nonspecific chest pain
  chronic                    = 321047,   # Chronic airway obstruction
  constipation               = 167875,
  dep                        = 1639572,  # Major depressive disorder
  fibromyalgia               = 277526,   # Myalgia & myositis unspecified
  gerd                       = 385276,
  headache                   = 224073,   # Other headache syndromes
  ost                        = 50549,    # Osteoarthrosis NOS
  sleepapno_useful           = 375657,
  spondylosis_useful         = 290856,
  sud                        = 125844,   # Suicidal ideation
  tobacco                    = 183196,
  urinary_tract_infection    = 392427,
  vomitting                  = 182260,
  Acute_renal_failure        = 5908  + 363177,  # = 369085
  Essential_hypertension     = 92462 + 265626,  # = 358088
  Hyperlipidemia             = 35844 + 373034,  # = 408878
  IBS                        = 53400 + 433201,  # = 486601
  Symptoms_nevous_system     = 1886  + 407075,  # = 408961
  T2D                        = 62892 + 596424,  # = 659316
  Urinary_incontinence       = 8856  + 384930   # = 393786
)


mapping_df$formal_name = c("Abdominal pain","Alcoholism", "Anemia","Anxiety disorder","Asthma","Back pain","Bipolar","BMI","Chest pain" ,"Chronic airway obstruction","Constipation","Major depressive disorder","Fibromyalgia","GERD","Headache","Osteoarthrosis","Sleep apnea","Spondylosis","Suicidal attempt","Tobacco use disorder","Urinary tract infection","Vomitting","Acute renal failure","Essential hypertension","Hyperlipidemia","Irritable Bowel Syndrome","Symptoms mulitple systems","Type 2 diabetes","Urinary incontinence")  

exclude_disease <- c(
  "Anemia",
  "Suicidal attempt"
)

mapping_df = mapping_df %>% filter(!(mapping_df$formal_name %in% exclude_disease)) %>% filter(formal_name != "Major depressive disorder")
gene_map = fread("~/gwas_software/magma/NCBI37.3.gene.loc")


pleio_genes_list <- vector("list", length = nrow(mapping_df))
names(pleio_genes_list) <- mapping_df$trait_code

for (i in 1:nrow(mapping_df)){
  
  
  trait_e <- mapping_df$trait_code[i]
  trait_o <- "dep"
  
  magma_e = fread(paste0("./MAGMA_INPUT/magma_pleio/",trait_e,".genes.out"))
  magma_o = fread(paste0("./MAGMA_INPUT/magma_pleio/dep_pleio_",trait_e,".genes.out"))
  
  thr_e <- 0.05 / 1 #nrow(magma_e)
  thr_o <- 0.05 / 1 #nrow(magma_o)
  
  # significant genes in each
  sig_e <- magma_e[P < thr_e, GENE]
  sig_o <- magma_o[P < thr_o, GENE]
  
  #gene_e = gene_map$V6[match(sig_e,gene_map$V1)] ## We do not need to use the gene name here, just use gene id
  #gene_o = gene_map$V6[match(sig_o,gene_map$V1)] ## because we might miss some genes by name mapping
  
  # store the intersection
  pleio_genes_list[[trait_e]] <- unique(union(sig_e, sig_o))
  
  
}




pleio_genes_list_full <- vector("list", length = nrow(mapping_df))
names(pleio_genes_list_full) <- mapping_df$trait_code
magma_o = fread(paste0("./MAGMA_INPUT/magma_full/dep_magma.genes.out"))

for (i in 1:nrow(mapping_df)){
  
  
  trait_e <- mapping_df$trait_code[i]

  magma_e = fread(paste0("./MAGMA_INPUT/magma_full/",trait_e,"_magma.genes.out"))
  print(nrow(magma_e))

  thr_e <- 0.05 / nrow(magma_e)
  thr_o <- 0.05 / nrow(magma_o)
  
  # significant genes in each
  sig_e <- magma_e[P < thr_e, GENE]
  sig_o <- magma_o[P < thr_o, GENE]
  
  #gene_e = gene_map$V6[match(sig_e,gene_map$V1)]
  #gene_o = gene_map$V6[match(sig_o,gene_map$V1)]
  common_genes = intersect(sig_e, sig_o)
  # store the intersection
  pleio_genes_list_full[[trait_e]] <- magma_e %>%
    filter(GENE %in% common_genes) %>%
    mutate(trait = mapping_df$formal_name[i]) %>%
    full_join(
      magma_o %>% 
        filter(GENE %in% common_genes) %>% 
        mutate(trait = "Major depressive disorder"),
      by = "GENE",
      suffix = paste0("_", c("trait1", "trait2"))
    )
  }

#test = pleio_genes_list_full

save(pleio_genes_list_full, file = "pleio_genes_list_full_14.Rdata")
save(pleio_genes_list_full, file = "pleio_genes_list_fullcolumn14.Rdata")


#Vector of number of gene tested
vals <- c(
  18806, 18274, 18197, 18194, 17752, 18130, 18137, 17840, 17871, 18202,
  18157, 18205, 17878, 18235, 18225, 18205, 18205, 18222, 18241, 18205,
  18167, 18167, 18143, 18259, 18143, 16986, 18143
)

summary(vals)

#> summary(vals)
#   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#  16986   18140   18194   18118   18214   18806 


#common_pleio_list <- Map(intersect, pleio_genes_list, pleio_genes_list_full)


pleio_gene_result = rbindlist(pleio_genes_list_full) %>% arrange(CHR_trait1)

# Filter genes with duplicated GENE ID in pleio_gene_result
pleio_gene_result_dup <- pleio_gene_result %>%
  filter(duplicated(GENE) | duplicated(GENE, fromLast = TRUE))

# Count duplications for each gene
gene_dup_counts <- pleio_gene_result %>%
  group_by(GENE) %>%
  tally(name = "dup_count") %>%
  arrange(desc(dup_count))


pleio_genes_list_counts <- sapply(pleio_genes_list_full, function(x) {
  if(is.null(x)) {
    return(0)
  } else {
    return(nrow(x))
  }
})


pleio_genes_list_counts <- sapply(test, function(x) {
  if(is.null(x)) {
    return(0)
  } else {
    return(nrow(x))
  }
})

pleiotropic_genes = pleio_gene_result  %>% arrange(CHR_trait1)
fwrite(pleiotropic_genes, "./novel_pleio_gene_mdd_26.csv", sep = ",", quote = FALSE, col.names = TRUE)







######### Complete MAGMA result for all 27 traits #########


magma_complete = fread("./MAGMA_INPUT/magma_full/combined_magma_results.tsv", 
                      sep = " ", 
                      header = TRUE, 
                      fill = TRUE,
                      strip.white = TRUE)


magma_complete$trait_code <- magma_complete$trait

# Build lookup (use unfiltered mapping if available; here we add dep manually)
formal_lookup <- setNames(mapping_df$formal_name, mapping_df$trait_code)
formal_lookup["dep"] <- "Major depressive disorder"

# Map to formal names
magma_complete$trait <- formal_lookup[magma_complete$trait_code]


fwrite(magma_complete %>% dplyr::select(-trait_code), "./MAGMA_complete_results.csv", sep = ",", quote = FALSE, col.names = TRUE)

