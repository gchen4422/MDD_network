library(data.table)
library(TwoSampleMR)
library(RadialMR)
library(IMRP)
library(MendelianRandomization)


load("ldsc_result_updated_30traits.Rdata")
gcor = ldsc.covstruct$S_Stand
rownames(gcor)= colnames(gcor)
SE = matrix(0,nrow(ldsc.covstruct$S),nrow(ldsc.covstruct$S))
SE[lower.tri(SE, diag = T)] = sqrt(diag(ldsc.covstruct$V_Stand))
SE = SE + t(SE)
diag(SE) = 1
pval = 2*pnorm(abs(gcor/SE), lower.tail = F)
rownames(pval)= colnames(pval)
diag(pval) = 1
#bonfer_p_thred = (2*0.05)/(30*31)
bonfer_p_thred = 0.05/229
#bonfer_p_thred = (2*0.05)/(29*30)

gcor[pval > bonfer_p_thred  ] = 0
pval[pval > bonfer_p_thred  ] = 0
rho_mat = ldsc.covstruct$I
colnames(rho_mat) = rownames(rho_mat) = colnames(gcor)
exclude <- c("mental_status", "hypovolemia","sud")
gcor <- gcor[!rownames(gcor) %in% exclude,
             !colnames(gcor) %in% exclude]
rho_mat <- rho_mat[!rownames(rho_mat) %in% exclude,
                   !colnames(rho_mat) %in% exclude]



colnames(rho_mat)[21] = "urinary"
rownames(rho_mat) = colnames(rho_mat)
sum(gcor !=0)
#422 tests, add 42 mixer pairs
#464

#392 tests, add 46 mixer pairs
#438



# 1) Outcomes:
outcomes <- sort(c(
  "dep","abpain","alcohol","anxiety","asthma",
  "backpain","bmi","chestpain","chronicpain",
  "GERD","headachepain","sleepapno","spondylosis","suicide",
  "tobacco","vomitting","bipolar","fibromyalgia",
  "anemia","constipationpain","acute_renal_failure","essential_hypertension","hyperlipidemia","IBS","osteoarthrosis","symptoms_nevous_system","T2D","urinary_incontinence","urinary"
))


name_map <- setNames(sort(outcomes), sort(colnames(rho_mat)))
colnames(rho_mat) <- recode(colnames(rho_mat), !!!name_map)
rownames(rho_mat) = colnames(rho_mat)


# helper to compute F-statistic
compute_F <- function(hm, exp_sig) {
  r2 <- exp_sig$beta^2/(exp_sig$beta^2 + exp_sig$se^2 * exp_sig$samplesize)
  merged <- merge(hm, exp_sig[, .(SNP, r2, samplesize)], by="SNP")
  k <- nrow(merged)
  merged$f <- (sum(merged$r2)*(merged$samplesize[1]-k-1)) /
    (k*(1 - sum(merged$r2)))
  merged$f[1]
}



outcomes = c("alcohol","anxiety","bipolar","bmi","chronicpain","headachepain","sleepapno","T2D","essential_hypertension","hyperlipidemia","IBS")
# 2) outer loop
for(outcome in outcomes){
  
  message(">>> processing outcome = ", outcome)
  
  # load the harmonised exposures → outcome file
  harmonise_file <- sprintf("summstat_sig/%s_outcome_updated/%s_outcome_harmonise_mixer.Rdata",
                            outcome, outcome)
  if(!file.exists(harmonise_file)) next
  load(harmonise_file)    # loads `my_list`
  
  # prepare output folder
  outdir <- sprintf("summstat_sig/%s_outcome_updated_imrp/", outcome)
  dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
  
  # 3) inner loop over each exposure in my_list
  for(i in seq_along(my_list)){
    hm_all <- my_list[[i]]
    if(nrow(hm_all) == 0) next
    
    # IV QC
    hm <- subset(hm_all, mr_keep)
    if(nrow(hm) < 3){
      cat("not enough SNPs as IVs, skip", names(my_list)[i], "\n")
      next
    }
    
    # read the raw summary‐stats for that exposure
    sig_name <- sub(paste0("_", "dep", "_harmonise"), "_sig", names(my_list)[i])
    
    
    
    #sig_name <- paste0(
    #sub("_.*", "", names(my_list)[i]),  # drop everything from the first '_' onward
    #"_sig"
    #)
    
    #exposure_name <- sub("_.*", "", names(my_list)[i])
    
    exposure_name = sub(paste0("_", "dep", "_harmonise"), "", names(my_list)[i])
    exposure_name <- ifelse(
      exposure_name == "depression",
      "dep",
      exposure_name
    )    
    
    exp_sig <- fread(file.path("summstat_sig", sig_name))
    
    # compute F‐statistic
    Fval <- compute_F(hm, exp_sig)
    
    # radial outlier detection & removal
    if (nrow(hm) > 10){
      r1 <- ivw_radial(hm,0.05,1,0.0001)
      r2 <- egger_radial(hm,0.05,1)
      outliers <- unique(c(r1$outliers[[1]], r2$outliers[[1]]))
    }else{
      r2 <- egger_radial(hm,0.05,1)
      outliers <- unique(c(r2$outliers[[1]]))
    }
    
    hm <- subset(hm, !SNP %in% outliers)
    
    # drop SNPs strongly associated with the outcome
    hm <- subset(hm, pval.outcome > 5e-6)
    if(nrow(hm) < 3){
      cat("after outlier/outcome‐assoc removal, skip", sig_name, "\n")
      next
    }
    
    
    #Add IMRP estimation
    res_imrp <- tryCatch(
      MR_pleio(
        "beta.outcome", "beta.exposure",
        "se.outcome", "se.exposure",
        as.data.frame(hm),
        SignifThreshold = 0.05,
        rho         = rho_mat[outcome, exposure_name],
        method      = "IVW"
      ),
      error = function(e) {
        list(
          SNPPvalue       = numeric(0),
          CausalEstimate  = 0,
          SdCausalEstimate = 0,
          Causal_p        = 1
        )
      }
    )
    
    # run all MR methods
    res_wm <- mr(hm, method_list="mr_weighted_median")
    res_ivw<- mr(hm, method_list="mr_ivw")
    res_egger <- mr(hm, method_list="mr_egger_regression")
    res_wmode<- mr(hm, method_list="mr_weighted_mode")
    dat = hm[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
    dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
    res_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
    
    
    
    # assemble into one data.frame
    allres <- rbind(
      cbind(res_wm$nsnp,   res_wm$b,   res_wm$b-1.96*res_wm$se,   res_wm$b+1.96*res_wm$se,   res_wm$pval,   "Weight Median"),
      cbind(res_ivw$nsnp,  res_ivw$b,  res_ivw$b-1.96*res_ivw$se,  res_ivw$b+1.96*res_ivw$se,  res_ivw$pval,  "IVW"),
      cbind(res_egger$nsnp,res_egger$b,res_egger$b-1.96*res_egger$se,res_egger$b+1.96*res_egger$se,res_egger$pval,"Egger"),
      cbind(res_wmode$nsnp,res_wmode$b,res_wmode$b-1.96*res_wmode$se,res_wmode$b+1.96*res_wmode$se,res_wmode$pval,"Weight Mode"),
      cbind(res_cml$SNPs,res_cml$Estimate,(res_cml$Estimate-1.96*res_cml$StdError),(res_cml$Estimate+1.96*res_cml$StdError),res_cml$Pvalue,"ML-cML-DP"),
      cbind(length(res_imrp$SNPPvalue>0.05),unique(res_imrp$CausalEstimate),unique((res_imrp$CausalEstimate-1.96*res_imrp$SdCausalEstimate)),unique((res_imrp$CausalEstimate+1.96*res_imrp$SdCausalEstimate)),unique(res_imrp$Causal_p),"IMRP")
    )
    
    colnames(allres) <- c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
    allres <- as.data.frame(allres)
    allres$F        <- Fval
    allres$exposure <- hm$exposure[1]
    allres$outcome  <- hm$outcome[1]
    
    # write out
    prefix <- paste0(hm$outcome[1], "_", hm$exposure[1])
    write.table(allres,
                file=file.path(outdir, paste0(prefix, "_result.tsv")),
                sep="\t", quote=FALSE, row.names=FALSE)
    write.table(hm$SNP,
                file=file.path(outdir, paste0(prefix, "_snplist.txt")),
                sep="\t", quote=FALSE, row.names=FALSE, col.names=FALSE)
  }
  
  # 4) aggregate all “_result.tsv” files and pick significant
  res_files <- list.files(outdir, pattern="_result\\.tsv$", full.names=TRUE)
  all <- do.call(rbind, lapply(res_files, fread))
  sig <- subset(all,
                METHOD %in% c("IVW","ML-cML-DP","IMRP") &
                  P < 0.05/464)  
  dir.create(paste0(outdir,"summstat_sig/"))
  write.table(sig,
              file=file.path(outdir, "summstat_sig/significant_sig_sumstats.tsv"),
              sep="\t", quote=FALSE, row.names=FALSE)
  
  # clear my_list before next outcome
  rm(my_list)
  gc()
}


###########################
#
# Addtional pairs from LDSC
#
###########################
library(data.table)
library(TwoSampleMR)
library(RadialMR)
library(IMRP)
library(MendelianRandomization)


load("ldsc_result_updated_30traits.Rdata")
gcor = ldsc.covstruct$S_Stand
rownames(gcor)= colnames(gcor)
SE = matrix(0,nrow(ldsc.covstruct$S),nrow(ldsc.covstruct$S))
SE[lower.tri(SE, diag = T)] = sqrt(diag(ldsc.covstruct$V_Stand))
SE = SE + t(SE)
diag(SE) = 1
pval = 2*pnorm(abs(gcor/SE), lower.tail = F)
rownames(pval)= colnames(pval)
diag(pval) = 1
bonfer_p_thred = (2*0.05)/(30*31)
gcor[pval > bonfer_p_thred  ] = 0
pval[pval > bonfer_p_thred  ] = 0
rho_mat = ldsc.covstruct$I
colnames(rho_mat) = rownames(rho_mat) = colnames(gcor)
exclude <- c("mental_status", "hypovolemia")
gcor <- gcor[!rownames(gcor) %in% exclude,
             !colnames(gcor) %in% exclude]
rho_mat <- rho_mat[!rownames(rho_mat) %in% exclude,
                   !colnames(rho_mat) %in% exclude]



colnames(rho_mat)[21] = "urinary"
rownames(rho_mat) = colnames(rho_mat)



# 1) Outcomes:
outcomes <- sort(c(
  "dep","abpain","alcohol","anxiety","asthma",
  "backpain","bmi","chestpain","chronicpain",
  "GERD","headachepain","sleepapno","spondylosis","suicide",
  "tobacco","vomitting","bipolar","fibromyalgia",
  "anemia","constipationpain","acute_renal_failure","essential_hypertension","hyperlipidemia","IBS","osteoarthrosis","symptoms_nevous_system","T2D","urinary_incontinence","urinary"
))


name_map <- setNames(sort(outcomes), sort(colnames(rho_mat)))
colnames(rho_mat) <- recode(colnames(rho_mat), !!!name_map)
rownames(rho_mat) = colnames(rho_mat)


# 1) Outcomes:
outcomes <- sort(c(
  "alcohol","backpain","tobacco",
  "IBS","symptoms_nevous_system","T2D","urinary_incontinence","urinary"
))




# helper to compute F-statistic
compute_F <- function(hm, exp_sig) {
  r2 <- exp_sig$beta^2/(exp_sig$beta^2 + exp_sig$se^2 * exp_sig$samplesize)
  merged <- merge(hm, exp_sig[, .(SNP, r2, samplesize)], by="SNP")
  k <- nrow(merged)
  merged$f <- (sum(merged$r2)*(merged$samplesize[1]-k-1)) /
    (k*(1 - sum(merged$r2)))
  merged$f[1]
}

# 2) outer loop
for(outcome in outcomes){
  
  message(">>> processing outcome = ", outcome)
  
  # load the harmonised exposures → outcome file
  harmonise_file <- sprintf("summstat_sig/%s_outcome_updated/%s_outcome_harmonise_updated.Rdata",
                            outcome, outcome)
  if(!file.exists(harmonise_file)) next
  load(harmonise_file)    # loads `my_list`
  
  # prepare output folder
  outdir <- sprintf("summstat_sig/%s_outcome_updated_imrp/", outcome)
  dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
  
  # 3) inner loop over each exposure in my_list
  for(i in seq_along(my_list)){
    hm_all <- my_list[[i]]
    if(nrow(hm_all) == 0) next
    
    # IV QC
    hm <- subset(hm_all, mr_keep)
    if(nrow(hm) < 3){
      cat("not enough SNPs as IVs, skip", names(my_list)[i], "\n")
      next
    }
    
    # read the raw summary‐stats for that exposure
    sig_name <- sub(paste0("_", "dep", "_harmonise"), "_sig", names(my_list)[i])
    
    
    
    #sig_name <- paste0(
    #sub("_.*", "", names(my_list)[i]),  # drop everything from the first '_' onward
    #"_sig"
    #)
    
    #exposure_name <- sub("_.*", "", names(my_list)[i])
    
    exposure_name = sub(paste0("_", "dep", "_harmonise"), "", names(my_list)[i])
    exposure_name <- ifelse(
      exposure_name == "depression",
      "dep",
      exposure_name
    )    
    
    exp_sig <- fread(file.path("summstat_sig", sig_name))
    
    # compute F‐statistic
    Fval <- compute_F(hm, exp_sig)
    
    # radial outlier detection & removal
    if (nrow(hm) > 10){
      r1 <- ivw_radial(hm,0.05,1,0.0001)
      r2 <- egger_radial(hm,0.05,1)
      outliers <- unique(c(r1$outliers[[1]], r2$outliers[[1]]))
    }else{
      r2 <- egger_radial(hm,0.05,1)
      outliers <- unique(c(r2$outliers[[1]]))
    }
    
    hm <- subset(hm, !SNP %in% outliers)
    
    # drop SNPs strongly associated with the outcome
    hm <- subset(hm, pval.outcome > 5e-6)
    if(nrow(hm) < 3){
      cat("after outlier/outcome‐assoc removal, skip", sig_name, "\n")
      next
    }
    
    
    #Add IMRP estimation
    res_imrp <- tryCatch(
      MR_pleio(
        "beta.outcome", "beta.exposure",
        "se.outcome", "se.exposure",
        as.data.frame(hm),
        SignifThreshold = 0.05,
        rho         = rho_mat[outcome, exposure_name],
        method      = "IVW"
      ),
      error = function(e) {
        list(
          SNPPvalue       = numeric(0),
          CausalEstimate  = 0,
          SdCausalEstimate = 0,
          Causal_p        = 1
        )
      }
    )
    
    # run all MR methods
    res_wm <- mr(hm, method_list="mr_weighted_median")
    res_ivw<- mr(hm, method_list="mr_ivw")
    res_egger <- mr(hm, method_list="mr_egger_regression")
    res_wmode<- mr(hm, method_list="mr_weighted_mode")
    dat = hm[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
    dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
    res_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
    
    
    
    # assemble into one data.frame
    allres <- rbind(
      cbind(res_wm$nsnp,   res_wm$b,   res_wm$b-1.96*res_wm$se,   res_wm$b+1.96*res_wm$se,   res_wm$pval,   "Weight Median"),
      cbind(res_ivw$nsnp,  res_ivw$b,  res_ivw$b-1.96*res_ivw$se,  res_ivw$b+1.96*res_ivw$se,  res_ivw$pval,  "IVW"),
      cbind(res_egger$nsnp,res_egger$b,res_egger$b-1.96*res_egger$se,res_egger$b+1.96*res_egger$se,res_egger$pval,"Egger"),
      cbind(res_wmode$nsnp,res_wmode$b,res_wmode$b-1.96*res_wmode$se,res_wmode$b+1.96*res_wmode$se,res_wmode$pval,"Weight Mode"),
      cbind(res_cml$SNPs,res_cml$Estimate,(res_cml$Estimate-1.96*res_cml$StdError),(res_cml$Estimate+1.96*res_cml$StdError),res_cml$Pvalue,"ML-cML-DP"),
      cbind(length(res_imrp$SNPPvalue>0.05),unique(res_imrp$CausalEstimate),unique((res_imrp$CausalEstimate-1.96*res_imrp$SdCausalEstimate)),unique((res_imrp$CausalEstimate+1.96*res_imrp$SdCausalEstimate)),unique(res_imrp$Causal_p),"IMRP")
    )
    
    colnames(allres) <- c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
    allres <- as.data.frame(allres)
    allres$F        <- Fval
    allres$exposure <- hm$exposure[1]
    allres$outcome  <- hm$outcome[1]
    
    # write out
    prefix <- paste0(hm$outcome[1], "_", hm$exposure[1])
    write.table(allres,
                file=file.path(outdir, paste0(prefix, "_result.tsv")),
                sep="\t", quote=FALSE, row.names=FALSE)
    write.table(hm$SNP,
                file=file.path(outdir, paste0(prefix, "_snplist.txt")),
                sep="\t", quote=FALSE, row.names=FALSE, col.names=FALSE)
  }
  
  # 4) aggregate all “_result.tsv” files and pick significant
  res_files <- list.files(outdir, pattern="_result\\.tsv$", full.names=TRUE)
  all <- do.call(rbind, lapply(res_files, fread))
  sig <- subset(all,
                METHOD %in% c("IVW","ML-cML-DP","IMRP") &
                  P < 0.05/422)  
  dir.create(paste0(outdir,"summstat_sig/"))
  write.table(sig,
              file=file.path(outdir, "summstat_sig/significant_sig_sumstats.tsv"),
              sep="\t", quote=FALSE, row.names=FALSE)
  
  # clear my_list before next outcome
  rm(my_list)
  gc()
}


