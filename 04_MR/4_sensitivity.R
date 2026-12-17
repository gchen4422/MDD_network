library(data.table)
library(tidyverse)

ls = c(
  "dep","abpain","alcohol","anxiety","asthma",
  "backpain","bmi","chestpain","chronicpain",
  "GERD","headachepain","sleepapno","spondylosis",#"suicide",
  "tobacco","vomitting","bipolar","fibromyalgia","anemia","constipationpain","acute_renal_failure","essential_hypertension",
  "hyperlipidemia","IBS","osteoarthrosis","symptoms_nevous_system","T2D","urinary_incontinence","urinary"
)



##### All MR results############

trait_ids <- ls   # rename for clarity
summ_list <- list()

for (i in trait_ids){
  message("Processing trait: ", i)
  
  # Directory that contains multiple .tsv result files
  trait_dir <- file.path("summstat_sig", paste0(i, "_outcome_updated_imrp"))
  if (!dir.exists(trait_dir)) {
    warning("Directory not found: ", trait_dir)
    next
  }
  
  # All .tsv files in that directory
  tsv_files <- list.files(trait_dir, pattern = "\\.tsv$", full.names = TRUE)
  if (length(tsv_files) == 0){
    message("  No .tsv files found. Skipping.")
    next
  }
  
  # Read & combine all TSVs for this trait
  trait_dt_list <- lapply(tsv_files, function(f){
    dt <- tryCatch(fread(f, sep = "\t", header = TRUE, fill = TRUE, showProgress = FALSE),
                   error = function(e) NULL)
    if (is.null(dt)) return(NULL)
    if (ncol(dt) == 1 && identical(colnames(dt), "None")) return(NULL)
    dt
  })
  trait_dt_list <- Filter(Negate(is.null), trait_dt_list)
  
  if (length(trait_dt_list) == 0){
    message("  All files empty/invalid. Skipping.")
    next
  }
  
  trait_combined <- rbindlist(trait_dt_list, fill = TRUE)
  trait_combined[, trait := i]
  
  # Write per-trait combined file
  out_file <- file.path(trait_dir, "all_results.tsv")
  fwrite(trait_combined, out_file, sep = "\t")
  message("  Wrote: ", out_file, " (", nrow(trait_combined), " rows)")
  
  summ_list[[i]] <- trait_combined
}

# Final combined across all traits
if (length(summ_list)){
  summ <- rbindlist(summ_list, fill = TRUE, use.names = TRUE)
  message("Final combined rows: ", nrow(summ))
} else {
  summ <- data.frame()
  warning("No trait data combined.")
}

fwrite(summ, "C:/D/Files/Purdue/Research/UKBB_pheSVD-main/MR-analysis/MR_complete_results_supp.csv", sep = ",", quote = FALSE, col.names = TRUE)


##### Significant MR results############
summ = data.frame()
for (i in ls){
  print(i)
  dir = paste0("summstat_sig/",i,"_outcome_updated_imrp/summstat_sig/significant_sig_sumstats.tsv")
  #if(i == "chestpain"){
  #  dir = paste0("summstat_sig/",i,"_outcome/significant/sig_sumstats")
  #}
  dat = fread(dir)
  if(all(colnames(dat) == "None")){
    next
  }
  summ = rbind(summ,dat)
  
}

colnames(summ) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD","F","exposure","outcome")

#thred = 0.05/(464)

thred = 0.05/(438)

method_counts <- summ %>%
  group_by(exposure, outcome) %>%
  summarize(n_methods = n_distinct(METHOD), .groups = "drop")

missing_methods <- method_counts %>%
  filter(n_methods < 2)

summ_extract <- summ %>%
  anti_join(
    missing_methods %>% select(exposure, outcome),
    by = c("exposure", "outcome")
  ) %>%
  mutate(METHOD = recode(METHOD, ivw = "IVW")) %>%
  #filter(METHOD %in% c("IVW", "ML-cML-DP","IMRP")) %>% filter(!(exposure == "Spondylosis" & outcome == "Depression"))
  filter(METHOD %in% c("IMRP")) %>% filter(!(exposure == "Spondylosis" & outcome == "Depression"))
  

fwrite(summ_extract,"causal_pairs_mr_imrp_mixer.csv")


summ_extract = summ_extract %>% mutate(exposure = recode(exposure, essential_hypertension = "Essential hypertension",Depression = "Major depressive disorder", IBS = "Irritable Bowel Syndrome", anxiety = "Anxiety disorder",T2D = "Type 2 diabetes",hyperlipidemia = "Hyperlipidemia",
                                                         Tobacco = "Tobacco use disorder", Abpain = "Abdominal pain", backpain = "Back pain",Chestpain ="Chest pain",
                                                         suicide = "Suicidal attempt", fibromyalgia = "Fibromyalgia", osteoarthrosis = "Osteoarthrosis", urinary = "Urinary tract infection",anemia="Anemia")) %>%
  mutate(outcome = recode(outcome, Depression = "Major depressive disorder",IBS = "Irritable Bowel Syndrome",anxiety = "Anxiety disorder", T2D = "Type 2 diabetes",hyperlipidemia = "Hyperlipidemia",
                          tobacco = "Tobacco use disorder",Abpain = "Abdominal pain", backpain = "Back pain",Chestpain ="Chest pain",
                          suicide = "Suicidal attempt", fibromyalgia = "Fibromyalgia", osteoarthrosis = "Osteoarthrosis", urinary = "Urinary tract infection", anemia="Anemia")) 


summ_extract = summ_extract %>% mutate(exposure = recode(exposure, essential_hypertension = "Essential hypertension",Depression = "Major depressive disorder", IBS = "Irritable Bowel Syndrome", anxiety = "Anxiety disorder",T2D = "Type 2 diabetes",hyperlipidemia = "Hyperlipidemia",
                                                         Tobacco = "Cigarettes per day", Abpain = "Abdominal pain", backpain = "Back pain",Chestpain ="Chest pain",
                                                         suicide = "Suicidal attempt", fibromyalgia = "Fibromyalgia", osteoarthrosis = "Osteoarthrosis", urinary = "Urinary tract infection",anemia="Anemia",`Chronic airway obstruction`= "FEV1",Alcoholism = "Drinks per week",Constipation = "Stool frequency")) %>%
  mutate(outcome = recode(outcome, Depression = "Major depressive disorder",IBS = "Irritable Bowel Syndrome",anxiety = "Anxiety disorder", T2D = "Type 2 diabetes",hyperlipidemia = "Hyperlipidemia",
                          tobacco = "Cigarettes per day",Abpain = "Abdominal pain", backpain = "Back pain",Chestpain ="Chest pain",
                          suicide = "Suicidal attempt", fibromyalgia = "Fibromyalgia", osteoarthrosis = "Osteoarthrosis", urinary = "Urinary tract infection", anemia="Anemia",`Chronic airway obstruction`= "FEV1",Alcoholism = "Drinks per week",Constipation = "Stool frequency")) 


summ_extract = summ_extract %>% filter(exposure != "Suicidal attempt" & outcome != "Suicidal attempt")
pairs <- summ_extract
pairs$r_g <- mapply(function(e, o) gcor[e, o], 
                    pairs$exposure, 
                    pairs$outcome)
pairs %>% filter(r_g == 0)

summ_extract = summ_extract %>% filter(!(exposure == "BMI" & outcome == "Urinary incontinence"))





fwrite(summ_extract,"causal_pairs_mr_imrp_mixer.csv")












test = summ_extract %>% filter(exposure == "Depression" | outcome == "Depression")


ls_outcome = unique(summ$outcome)

ls_update = c("abpain","alcohol_dis","alcohol","anxiety","asthma","backpain","bipolar","bmi","chestpain","chronicpain","dep","GERD","headachepain","sleepapno","spondylosis","suicide","tobacco")
ls_update = c("abpain","alcohol_dis","alcohol","anxiety","asthma","backpain","bipolar","bmi","chestpain","chronicpain","constipationpain","dep","GERD","headachepain","sleepapno","spondylosis","suicide","tobacco",
                   "fibromyalgia","osteoarthrosis","panic","urinary")


summ_het = data.frame()
summ_pleio = data.frame()

for (i in 10:length(ls_outcome)) {
  summ_sub = summ %>% filter(outcome == ls_outcome[i])
  for (j in unique(summ_sub$exposure)){
    dir = paste0("summstat_sig/",ls_update[i],"_outcome_updated/",ls_outcome[i],"_",j,"_result.Rdata")
    if(ls_outcome[i] == "Chestpain"){
      dir = paste0("summstat_sig/chestpain_outcome/",ls_outcome[i],"_",j,"_result.Rdata")
    }
    load(dir)
    print(dir)
    #Check for leave-one-out result
    print(plot)
    #Check for any heterogeneous left
    if(any(het$Q_pval < 0.05)){
      dat_het = het[,c("outcome","exposure","method","Q_pval")]
      summ_het = rbind(summ_het,dat_het)
    }
    #Check for any pleiotropy left
    if(any(pleio$pval < 0.05)){
      dat_pleio = pleio[,c("outcome","exposure","pval")]
      summ_pleio = rbind(summ_pleio,dat_pleio)
    }
  }
  
}
  
fwrite(summ_pleio,file = "summstat_sig/sensitivity/pleio_check_updated")


####By the plot, we find some direction of causality is weird, expecially for summary stats without eaf, like bipolar to anxiety

##Coufounders
library(LDlinkR)
  

##write out to network

network <- summ %>% group_by(exposure,outcome) %>% summarise_at(vars(BETA), list(strength = mean))

network$exposure = gsub("anxiety","Anxiety",network$exposure)
network$outcome = gsub("anxiety","Anxiety",network$outcome)
network$outcome = gsub("alcohol_dis","Alcohol disorder",network$outcome)
network$outcome = gsub("Alcohol_dis","Alcohol disorder",network$outcome)
network$exposure = gsub("Alcohol_dis","Alcohol disorder",network$exposure)
network$outcome = gsub("tobacco","Tobacco",network$outcome)
network$outcome = gsub("Chestpain","Chest pain",network$outcome)
network$outcome = gsub("Backpain","Back pain",network$outcome)
network$outcome = gsub("Abpain","Abdominal pain",network$outcome)
network$outcome = gsub("suicide","Suicide attempt",network$outcome)
network$outcome = gsub("fibromyalgia","Fibromyalgia",network$outcome)
network$outcome = gsub("osteoarthrosis","Osteoarthrosis",network$outcome)
network$outcome = gsub("panic","Panic disorder",network$outcome)




library(igraph)
g = graph_from_data_frame(network, directed = TRUE)
plot(g, edge.width=2, edge.arrow.size=0.5)


fwrite(network[-25,], file = "summstat_sig/sensitivity/causal_network.csv")
fwrite(network, file = "summstat_sig/sensitivity/causal_network_updated.csv")

