library(data.table)
library(dplyr)
library(IMRP)
library(tools)
source("utility.R")



load("../02_LDSC_MiXeR/LDSC/ldsc_result_updated_30traits.Rdata")
gcor = ldsc.covstruct$S_Stand
rownames(gcor)= colnames(gcor)
SE = matrix(0,nrow(ldsc.covstruct$S),nrow(ldsc.covstruct$S))
SE[lower.tri(SE, diag = T)] = sqrt(diag(ldsc.covstruct$V_Stand))
SE = SE + t(SE)
diag(SE) = 1
pval = 2*pnorm(abs(gcor/SE), lower.tail = F)
rownames(pval)= colnames(pval)
diag(pval) = 1
bonfer_p_thred = (2*0.05)/(30*29)
gcor[pval > bonfer_p_thred  ] = 0
pval[pval > bonfer_p_thred  ] = 0
rho_mat = ldsc.covstruct$I
colnames(rho_mat) = rownames(rho_mat) = colnames(gcor)
exclude <- c("mental_status", "hypovolemia","sud")
gcor <- gcor[!rownames(gcor) %in% exclude,
             !colnames(gcor) %in% exclude]
rho_mat <- rho_mat[!rownames(rho_mat) %in% exclude,
                   !colnames(rho_mat) %in% exclude]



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



causal_pairs = fread("causal_pairs_mr_imrp_mixer.csv")
causal_pairs = causal_pairs %>% mutate(exposure = recode(exposure, essential_hypertension = "Essential hypertension",Depression = "Major depressive disorder", IBS = "Irritable Bowel Syndrome", anxiety = "Anxiety disorder",T2D = "Type 2 diabetes",hyperlipidemia = "Hyperlipidemia",
                                                         Tobacco = "Tobacco use disorder", Abpain = "Abdominal pain", backpain = "Back pain",Chestpain ="Chest pain",
                                                         suicide = "Suicidal attempt", fibromyalgia = "Fibromyalgia", osteoarthrosis = "Osteoarthrosis", urinary = "Urinary tract infection")) %>%
  mutate(outcome = recode(outcome, Depression = "Major depressive disorder",IBS = "Irritable Bowel Syndrome",anxiety = "Anxiety disorder", T2D = "Type 2 diabetes",hyperlipidemia = "Hyperlipidemia",
                          tobacco = "Tobacco use disorder",Abpain = "Abdominal pain", backpain = "Back pain",Chestpain ="Chest pain",
                          suicide = "Suicidal attempt", fibromyalgia = "Fibromyalgia", osteoarthrosis = "Osteoarthrosis", urinary = "Urinary tract infection")) 


# base folder where all your gzipped files live:
base_dir <- "../30_trait_summstats/formatted_all"

# output folder for MR results
out_dir <- "../30_trait_summstats/formatted_all/mrlap_results"
dir.create(out_dir, showWarnings = FALSE)



causal_pairs_extract = causal_pairs %>% filter(METHOD == "IMRP")

new_rows <- fread("additional_imrp_rows.csv")



# 2) Stack them onto your original table:
causal_pairs_extract <- rbind(causal_pairs_extract, new_rows, use.names = TRUE)


common_disease <- c(
  "Asthma",
  "Alcoholism",
  "Bipolar",
  "BMI",
  "Constipation",
  "Chronic airway obstruction",
  "Essential hypertension",
  "GERD",
  "Headache",
  "Hyperlipidemia",
  "Sleep apnea",
  "Spondylosis",
  "Tobacco use disorder",
  "Major depressive disorder",
  "Type 2 diabetes"
)




causal_pairs_extract_dep =  causal_pairs_extract %>% 
  filter(exposure == "Major depressive disorder" | outcome == "Major depressive disorder") %>% 
  filter(exposure %in% common_disease &outcome %in% common_disease) %>% mutate(SE = (BETA_U95 - BETA)/1.96)


dat_list <- vector("list", nrow(causal_pairs_extract_dep))
names(dat_list) <- paste0(causal_pairs_extract_dep$exposure, "_vs_", causal_pairs_extract_dep$outcome)

print(nrow(causal_pairs_extract_dep))


for (i in 1:nrow(causal_pairs_extract_dep)){
  
  trait_e <- causal_pairs_extract_dep$exposure[i]
  trait_o <- causal_pairs_extract_dep$outcome[i]
  
  # look up file names and Ns
  file_e <- mapping_df %>% filter(formal_name == trait_e) %>% pull(summary_stats_file) 
  file_o <- mapping_df %>% filter(formal_name == trait_o) %>% pull(summary_stats_file) 
  
  trait_name_e <- mapping_df %>% filter(formal_name == trait_e) %>% pull(trait_code)
  trait_name_o <- mapping_df %>% filter(formal_name == trait_o) %>% pull(trait_code)
  
  exposure <- fread(file.path(base_dir, file_e)) #%>% filter(PVAL <5e-2)
  outcome <- fread(file.path(base_dir, file_o)) #%>% filter(PVAL <5e-2)

  
  
  if("OR" %in% colnames(exposure)){
    exposure$BETA = log(exposure$OR)
    exposure$SE = abs(exposure$BETA/exposure$Z)
    
  }
  
  if("OR" %in% colnames(outcome)){
    outcome$BETA = log(outcome$OR)
    outcome$SE_test = abs(outcome$BETA/outcome$Z)
    
  }
  
  # Rename POS column to BP if it exists
  if("POS" %in% colnames(exposure)){
    exposure <- exposure %>% rename(BP = POS)
  }

  if("POS" %in% colnames(outcome)){
    outcome <- outcome %>% rename(BP = POS)
  }
  
  if("EAF" %in% colnames(exposure)){
    exposure <- exposure %>% rename(FRQ = EAF)
  }
  
  if("EAF" %in% colnames(outcome)){
    outcome <- outcome %>% rename(FRQ = EAF)
  }
  
  if (!("FRQ" %in% names(exposure))) exposure$FRQ <- 0.5
  if (!("FRQ" %in% names(outcome)))  outcome$FRQ <- 0.5
  
  
  
  exposure <- exposure %>%
    dplyr::rename(POS = BP, ALT = A1, REF = A2, MAF = FRQ)
  
  
  outcome <- outcome %>%
    dplyr::rename(POS = BP, ALT = A1, REF = A2, MAF = FRQ)
  
  exposure_qced = GWAS_QC(exposure,0.01)
  oucome_qced = GWAS_QC(outcome,0.01)
  
  
  common_snp <- find_common_snps(exposure_qced, oucome_qced)
  exposure_common = exposure_qced %>% filter( CHR_POS %in% common_snp) %>% arrange(CHR,POS)
  outcome_common = oucome_qced %>% filter( CHR_POS %in% common_snp)%>% arrange(CHR,POS)
  outcome_common <- allele_flip(exposure_common, outcome_common)


  dat = merge(exposure_common,outcome_common,by = "SNP") %>% dplyr::select(SNP,CHR.x,POS.x,ALT.x,REF.x,BETA.x,SE.x,BETA.y,SE.y) %>% dplyr::rename(CHR = CHR.x, BP = POS.x,A1 = ALT.x, A2 =REF.x )
  
  #dat = merge(exposure_common,outcome_common,by = "SNP") %>% dplyr::select(SNP,CHR.x,BP,BETA.x,SE.x,BETA.y,SE.y) %>% dplyr::rename(CHR = CHR.x)
  
  
  colidx = which(colnames(rho_mat) == trait_name_e)
  rowidx = which(rownames(rho_mat) == trait_name_o)
  
  
  rho = rho_mat[rowidx,colidx]
  
  pleio_pval = SearchPleio("BETA.y","BETA.x","SE.y","SE.x",as.data.frame(dat),rho=rho,causal_pairs_extract_dep$BETA[i],causal_pairs_extract_dep$SE[i])$pleio_p
  
  dat_pleio_test = dat %>% mutate(p_pleio = pleio_pval,exposure = trait_e, outcome = trait_o, causal_effect =causal_pairs_extract_dep$BETA[i], causal_effect_se =  causal_pairs_extract_dep$SE[i])
  
  dat_list[[i]] <- dat_pleio_test

  cat("running", trait_e, "->", trait_o, "\n")

}


saveRDS(
  dat_list, 
  file = file.path("./all_pleio_dat_list_imrp_updated_14_corrected_completed.rds")
)

  # Save results
output_file <- "all_pleio_dat_list_imrp_updated_14_corrected.rds"
cat("Saving results to:", output_file, "\n")

successful_analyses <- sum(sapply(dat_list, function(x) !is.null(x)))
cat("\nAnalysis completed!\n")
cat("Successful analyses:", successful_analyses, "/", nrow(causal_pairs_extract_dep), "\n")
cat("Results saved to:", output_file, "\n")
cat("Timestamp:", Sys.time(), "\n")







