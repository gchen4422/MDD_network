library(mr.raps)
library(TwoSampleMR)
library(MRPRESSO)
library(RadialMR)
library(ggplot2)
library(MendelianRandomization)
#library(R2jags)
library(data.table)
#library(MRlap)



################################For depression as outcome#######################################
load("summstat_sig/dep_outcome_updated/dep_outcome_harmonise.Rdata")



for (i in 1:length(my_list)) {
  

  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_dep_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 3){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/dep_outcome_updated/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
  
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  #dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  #a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  #source(file = "mr_horse.R")
  #dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  #a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
  result = as.data.frame(rbind(a1,a2,a3,a4,a5))
  }else{
    cat("not enough SNPs as IVs, skip", name, "\n")
    next
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/dep_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/dep_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,out, file = paste0("summstat_sig/dep_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
  }


  
files = list.files("summstat_sig/dep_outcome_updated/", pattern = "result$")

results = data.frame()

for (i in files){
  dat = fread(paste0("summstat_sig/dep_outcome_updated/",i))
  results = rbind(results,dat)
  }

results_sub = results %>% filter(METHOD %in% c("ivw","ML-cML-DP")) %>% filter(P < 0.05/(408)) ## 408 is number of non-zeros genetic correlation, expect by itself

test = results %>% filter(exposure %in% results_sub$exposure)

dir.create("summstat_sig/dep_outcome_updated/significant/")
write.table(test,file = paste0("summstat_sig/dep_outcome_updated/significant/sig_sumstats"),quote=F,row.names=F,col.names=T,sep="\t")

################################For abpain as outcome#######################################

load("summstat_sig/abpain_outcome_updated/abpain_outcome_harmonise.Rdata")


for (i in 13:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_abpain_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 3){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/abpain_outcome/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  #dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  #a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  #source(file = "mr_horse.R")
  #dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  #a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5))
  }else{
    cat("not enough SNPs as IVs, skip", name, "\n")
    next
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/abpain_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/abpain_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/abpain_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}



files = list.files("summstat_sig/abpain_outcome_updated/", pattern = "result$")

results = data.frame()

for (i in files){
  dat = fread(paste0("summstat_sig/abpain_outcome_updated/",i))
  results = rbind(results,dat)
}

results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/abpain_outcome_updated/significant/sig_sumstats"),quote=F,row.names=F,col.names=F,sep="\t")

rm(list = ls())
################################For alcohol_dis as outcome#######################################



load("summstat_sig/alcohol_dis_outcome_updated/alcohol_dis_outcome_harmonise.Rdata")


for (i in 1:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_alcohol_dis_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 3){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/alcohol_dis_outcome_updated/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  source(file = "mr_horse.R")
  dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5,a6,a7))
  }else{
    result = as.data.frame(rbind(a2,a5,a6,a7))
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/alcohol_dis_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/alcohol_dis_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/alcohol_dis_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}



files = list.files("summstat_sig/alcohol_dis_outcome_updated/", pattern = "result$")

results = data.frame()

for (i in files){
  dat = fread(paste0("summstat_sig/alcohol_dis_outcome_updated/",i))
  results = rbind(results,dat)
}

results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/alcohol_dis_outcome_updated/significant/sig_sumstats"),quote=F,row.names=F,col.names=T,sep="\t")


rm(list = ls())
################################For Alcoholism as outcome#######################################



load("summstat_sig/alcohol_outcome_update/alcohol_outcome_harmonise.Rdata")


for (i in 2:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_alcohol_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  if (nrow(harmonise_keep) > 3){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/alcohol_outcome_update/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }

  
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  source(file = "mr_horse.R")
  dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5,a6,a7))
  }else{
    result = as.data.frame(rbind(a2,a5,a6,a7))
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/alcohol_outcome_update/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/alcohol_outcome_update/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/alcohol_outcome_update/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}



files = list.files("summstat_sig/alcohol_outcome_update/", pattern = "result$")

results = data.frame()

for (i in files){
  dat = fread(paste0("summstat_sig/alcohol_outcome_update/",i))
  results = rbind(results,dat)
}

results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse","wald ratio")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/alcohol_outcome_update/significant/sig_sumstats"),quote=F,row.names=F,col.names=T,sep="\t")

rm(list =ls())



################################For anxiety as outcome#######################################


load("summstat_sig/anxiety_outcome_update/anxiety_outcome_harmonise.Rdata")


for (i in 12:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_anxiety_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 3){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/anxiety_outcome_update/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  source(file = "mr_horse.R")
  dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5,a6,a7))
  }else{
    result = as.data.frame(rbind(a2,a5,a6,a7))
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/anxiety_outcome_update/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/anxiety_outcome_update/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/anxiety_outcome_update/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}



files = list.files("summstat_sig/anxiety_outcome_update/", pattern = "result$")

results = data.frame()

for (i in files){
  dat = fread(paste0("summstat_sig/anxiety_outcome_update/",i))
  results = rbind(results,dat)
}

results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/anxiety_outcome_update/significant/sig_sumstats"),quote=F,row.names=F,col.names=F,sep="\t")

rm(list = ls())
################################For asthma as outcome#######################################


load("summstat_sig/asthma_outcome_updated/asthma_outcome_harmonise.Rdata")


for (i in 12:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_asthma_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 3){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/asthma_outcome_updated/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  source(file = "mr_horse.R")
  dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5,a6,a7))
  }else{
    result = as.data.frame(rbind(a2,a5,a6,a7))
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/asthma_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/asthma_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/asthma_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}



files = list.files("summstat_sig/asthma_outcome_updated/", pattern = "result$")

results = data.frame()

for (i in files){
  dat = fread(paste0("summstat_sig/asthma_outcome_updated/",i))
  results = rbind(results,dat)
}

results$outcome = "Asthma"
results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/asthma_outcome_updated/significant/sig_sumstats"),quote=F,row.names=F,col.names=F,sep="\t")

################################For backpain as outcome#######################################


load("summstat_sig/backpain_outcome_updated/backpain_outcome_harmonise.Rdata")


for (i in 13:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_backpain_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 3){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/backpain_outcome_updated/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  source(file = "mr_horse.R")
  dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5,a6,a7))
  }else{
    result = as.data.frame(rbind(a2,a5,a6,a7))
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/backpain_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/backpain_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/backpain_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}



files = list.files("summstat_sig/backpain_outcome_updated/", pattern = "result$")

results = data.frame()

for (i in files){
  dat = fread(paste0("summstat_sig/backpain_outcome_updated/",i))
  results = rbind(results,dat)
}

results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/backpain_outcome_updated/significant/sig_sumstats"),quote=F,row.names=F,col.names=F,sep="\t")

rm(list = ls())
################################For bmi as outcome#######################################


load("summstat_sig/bmi_outcome_updated/bmi_outcome_harmonise.Rdata")


for (i in 12:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_bmi_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 5){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/bmi_outcome_updated/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  source(file = "mr_horse.R")
  dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5,a6,a7))
  }else{
    result = as.data.frame(rbind(a2,a5,a6,a7))
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/bmi_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/bmi_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/bmi_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}



files = list.files("summstat_sig/bmi_outcome_updated/", pattern = "result$")

results = data.frame()

for (i in files){
  dat = fread(paste0("summstat_sig/bmi_outcome_updated/",i))
  results = rbind(results,dat)
}

results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/bmi_outcome_updated/significant/sig_sumstats"),quote=F,row.names=F,col.names=T,sep="\t")

rm(list = ls())
################################For chestpain as outcome  check!!!!!#######################################


load("summstat_sig/chestpain_outcome_updated/chestpain_outcome_harmonise.Rdata")


for (i in 1:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_chestpain_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 3){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/chestpain_outcome_updated/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  source(file = "mr_horse.R")
  dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5,a6,a7))
  }else{
    result = as.data.frame(rbind(a2,a5,a6,a7))
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/chestpain_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/chestpain_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/chestpain_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}



files = list.files("summstat_sig/chestpain_outcome_updated/", pattern = "result$")

results = data.frame()

for (i in files){
  dat = fread(paste0("summstat_sig/chestpain_outcome_updated/",i))
  results = rbind(results,dat)
}

results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/chestpain_outcome_updated/significant/sig_sumstats"),quote=F,row.names=F,col.names=T,sep="\t")


################################For chronicpain as outcome#######################################


load("summstat_sig/chronicpain_outcome_updated/chronicpain_outcome_harmonise.Rdata")


for (i in 2:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_chronicpain_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 5){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/chronicpain_outcome_updated/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  source(file = "mr_horse.R")
  dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5,a6,a7))
  }else{
    result = as.data.frame(rbind(a2,a5,a6,a7))
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/chronicpain_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/chronicpain_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/chronicpain_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}



files = list.files("summstat_sig/chronicpain_outcome_updated/", pattern = "result$")

results = data.frame()

for (i in files){
  dat = fread(paste0("summstat_sig/chronicpain_outcome_updated/",i))
  results = rbind(results,dat)
}

results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/chronicpain_outcome_updated/significant/sig_sumstats"),quote=F,row.names=F,col.names=T,sep="\t")

rm(list = ls())
################################For constipationpain as outcome#######################################


load("summstat_sig/constipationpain_outcomea_updated/constipationpain_outcome_harmonise.Rdata")


for (i in 2:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_constipationpain_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 5){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/constipationpain_outcome_updated/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  source(file = "mr_horse.R")
  dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5,a6,a7))
  }else{
    result = as.data.frame(rbind(a2,a5,a6,a7))
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/constipationpain_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/constipationpain_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/constipationpain_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}



files = list.files("summstat_sig/constipationpain_outcome_updated/", pattern = "result$")

results = data.frame()

for (i in files){
  dat = fread(paste0("summstat_sig/constipationpain_outcome_updated/",i))
  results = rbind(results,dat)
}

results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/constipationpain_outcome_updated/significant/sig_sumstats"),quote=F,row.names=F,col.names=F,sep="\t")

rm(list = ls())
################################For GERD as outcome#######################################


load("summstat_sig/GERD_outcome_updated/GERD_outcome_harmonise.Rdata")


for (i in 1:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_GERD_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 5){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/GERD_outcome_updated/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  source(file = "mr_horse.R")
  dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5,a6,a7))
  }else{
    result = as.data.frame(rbind(a2,a5,a6,a7))
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/GERD_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/GERD_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/GERD_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}



files = list.files("summstat_sig/GERD_outcome_updated/", pattern = "result$")

results = data.frame()

for (i in files){
  dat = fread(paste0("summstat_sig/GERD_outcome_updated/",i))
  results = rbind(results,dat)
}

results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/GERD_outcome_updated/significant/sig_sumstats"),quote=F,row.names=F,col.names=T,sep="\t")

rm(list = ls())

################################For headachepain as outcome#######################################


load("summstat_sig/headachepain_outcome_updated/headachepain_outcome_harmonise.Rdata")


for (i in 1:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_headachepain_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 5){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/headachepain_outcome_updated/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  source(file = "mr_horse.R")
  dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5,a6,a7))
  }else{
    result = as.data.frame(rbind(a2,a5,a6,a7))
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/headachepain_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/headachepain_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/headachepain_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}



files = list.files("summstat_sig/headachepain_outcome_updated/", pattern = "result$")

results = data.frame()

for (i in files){
  dat = fread(paste0("summstat_sig/headachepain_outcome_updated/",i))
  results = rbind(results,dat)
}

results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/headachepain_outcome_updated/significant/sig_sumstats"),quote=F,row.names=F,col.names=T,sep="\t")

rm(list = ls())
################################For sleepapno as outcome#######################################


load("summstat_sig/sleepapno_outcome_updated/sleepapno_outcome_harmonise.Rdata")


for (i in 1:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_sleepapno_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 5){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/sleepapno_outcome_updated/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  source(file = "mr_horse.R")
  dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5,a6,a7))
  }else{
    result = as.data.frame(rbind(a2,a5,a6,a7))
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/sleepapno_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/sleepapno_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/sleepapno_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}



files = list.files("summstat_sig/sleepapno_outcome_updated/", pattern = "result$")

results = data.frame()

for (i in files){
  dat = fread(paste0("summstat_sig/sleepapno_outcome_updated/",i))
  results = rbind(results,dat)
}

results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/sleepapno_outcome_updated/significant/sig_sumstats"),quote=F,row.names=F,col.names=T,sep="\t")

rm(list = ls())
################################For spondylosis as outcome#######################################


load("summstat_sig/spondylosis_outcome_updated/spondylosis_outcome_harmonise.Rdata")


for (i in 1:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_spondylosis_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 5){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/spondylosis_outcome_updated/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  if(nrow(harmonise_keep) == 0){
    next
  }
  
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  source(file = "mr_horse.R")
  dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5,a6,a7))
  }else{
    result = as.data.frame(rbind(a2,a5,a6,a7))
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/spondylosis_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/spondylosis_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/spondylosis_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}



files = list.files("summstat_sig/spondylosis_outcome_updated/", pattern = "result$")

results = data.frame()

for (i in files){
  dat = fread(paste0("summstat_sig/spondylosis_outcome_updated/",i))
  results = rbind(results,dat)
}

results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/spondylosis_outcome_updated/significant/sig_sumstats"),quote=F,row.names=F,col.names=T,sep="\t")

rm(list = ls())
################################For suicide as outcome#######################################


load("summstat_sig/suicide_outcome_updated/suicide_outcome_harmonise.Rdata")


for (i in 1:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_suicide_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 5){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/suicide_outcome_updated/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  if(nrow(harmonise_keep) == 0){
    next
  }
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  source(file = "mr_horse.R")
  dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5,a6,a7))
  }else{
    result = as.data.frame(rbind(a2,a5,a6,a7))
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/suicide_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/suicide_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/suicide_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}



files = list.files("summstat_sig/suicide_outcome_updated/", pattern = "result$")

results = data.frame()

for (i in files){
  dat = fread(paste0("summstat_sig/suicide_outcome_updated/",i))
  results = rbind(results,dat)
}

results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/suicide_outcome_updated/significant/sig_sumstats"),quote=F,row.names=F,col.names=T,sep="\t")


rm(list = ls())

################################For tobacco as outcome#######################################


load("summstat_sig/tobacco_outcome_updated/tobacco_outcome_harmonise.Rdata")


for (i in 1:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_tobacco_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 5){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/tobacco_outcome_updated/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  if(nrow(harmonise_keep) == 0){
    next
  }
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  source(file = "mr_horse.R")
  dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5,a6,a7))
  }else{
    result = as.data.frame(rbind(a2,a5,a6,a7))
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/tobacco_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/tobacco_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/tobacco_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}



files = list.files("summstat_sig/tobacco_outcome_updated/", pattern = "result$")

results = data.frame()

for (i in files){
  dat = fread(paste0("summstat_sig/tobacco_outcome_updated/",i))
  results = rbind(results,dat)
}

results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/tobacco_outcome_updated/significant/sig_sumstats"),quote=F,row.names=F,col.names=T,sep="\t")

rm(list =ls())
################################For vomitting as outcome#######################################


load("summstat_sig/vomitting_outcome_updated/vomitting_outcome_harmonise.Rdata")


for (i in 1:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_vomitting_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 3){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/vomitting_outcome_updated/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  if(nrow(harmonise_keep) == 0){
    next
  }
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  source(file = "mr_horse.R")
  dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5,a6,a7))
  }else{
    result = as.data.frame(rbind(a2,a5,a6,a7))
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/vomitting_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/vomitting_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/vomitting_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}



files = list.files("summstat_sig/vomitting_outcome_updated/", pattern = "result$")

results = data.frame()

for (i in files){
  dat = fread(paste0("summstat_sig/vomitting_outcome_updated/",i))
  results = rbind(results,dat)
}

results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/vomitting_outcome_updated/significant/sig_sumstats"),quote=F,row.names=F,col.names=F,sep="\t")

rm(list = ls())
################################For bipolar as outcome#######################################


load("summstat_sig/bipolar_outcome_updated/bipolar_outcome_harmonise.Rdata")


for (i in 1:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_bipolar_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 5){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/bipolar_outcome_updated/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  if(nrow(harmonise_keep) == 0){
    next
  }
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  source(file = "mr_horse.R")
  dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5,a6,a7))
  }else{
    result = as.data.frame(rbind(a2,a5,a6,a7))
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/bipolar_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/bipolar_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/bipolar_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}



files = list.files("summstat_sig/bipolar_outcome_updated/", pattern = "result$")

results = data.frame()

for (i in files){
  
  dat = fread(paste0("summstat_sig/bipolar_outcome_updated/",i))
  
  results = rbind(results,dat)

  
  }

results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/bipolar_outcome_updated/significant/sig_sumstats"),quote=F,row.names=F,col.names=T,sep="\t")

################################For anemias as outcome#######################################


load("summstat_sig/anemia_outcome_updated/anemia_outcome_harmonise.Rdata")

for (i in 1:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_anemias_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 5){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/anemias_outcome_updated/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  if(nrow(harmonise_keep) == 0){
    next
  }
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  source(file = "mr_horse.R")
  dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5,a6,a7))
  }else{
    result = as.data.frame(rbind(a2,a5,a6,a7))
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/anemias_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/anemias_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/anemias_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}




files = list.files("summstat_sig/anemias_outcome_updated/", pattern = "result$")

results = data.frame()

for (i in files){
  
  dat = fread(paste0("summstat_sig/anemias_outcome_updated/",i))
  
  results = rbind(results,dat)
  
  
}


################################For fibromyalgia as outcome#######################################


load("summstat_sig/fibromyalgia_outcome_updated/fibromyalgia_outcome_harmonise.Rdata")


for (i in 1:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_fibromyalgia_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 5){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/fibromyalgia_outcome_updated/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  if(nrow(harmonise_keep) == 0){
    next
  }
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  source(file = "mr_horse.R")
  dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5,a6,a7))
  }else{
    result = as.data.frame(rbind(a2,a5,a6,a7))
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/fibromyalgia_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/fibromyalgia_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/fibromyalgia_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}




files = list.files("summstat_sig/fibromyalgia_outcome_updated/", pattern = "result$")

results = data.frame()

for (i in files){
  
  dat = fread(paste0("summstat_sig/fibromyalgia_outcome_updated/",i))
  
  results = rbind(results,dat)
  
  
}

results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/fibromyalgia_outcome_updated/significant/sig_sumstats"),quote=F,row.names=F,col.names=T,sep="\t")


results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/anemias_outcome_updated/significant/sig_sumstats"),quote=F,row.names=F,col.names=T,sep="\t")

################################For hypovolemia as outcome#######################################


load("summstat_sig/hypovolemia_outcome_updated/hypovolemia_outcome_harmonise.Rdata")


for (i in 1:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_hypovolemia_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 5){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/hypovolemia_outcome_updated/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  if(nrow(harmonise_keep) == 0){
    next
  }
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  source(file = "mr_horse.R")
  dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5,a6,a7))
  }else{
    result = as.data.frame(rbind(a2,a5,a6,a7))
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/hypovolemia_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/hypovolemia_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/hypovolemia_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}




files = list.files("summstat_sig/hypovolemia_outcome_updated/", pattern = "result$")

results = data.frame()

for (i in files){
  
  dat = fread(paste0("summstat_sig/hypovolemia_outcome_updated/",i))
  
  results = rbind(results,dat)
  
  
}

results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/hypovolemia_outcome_updated/significant/sig_sumstats"),quote=F,row.names=F,col.names=T,sep="\t")





################################For mental as outcome#######################################


load("summstat_sig/mental_outcome_updated/mental_outcome_harmonise.Rdata")


for (i in 1:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_mental_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 5){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/mental_outcome_updated/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  if(nrow(harmonise_keep) == 0){
    next
  }
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  source(file = "mr_horse.R")
  dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5,a6,a7))
  }else{
    result = as.data.frame(rbind(a2,a5,a6,a7))
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/mental_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/mental_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/mental_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}




files = list.files("summstat_sig/mental_outcome_updated/", pattern = "result$")

results = data.frame()

for (i in files){
  
  dat = fread(paste0("summstat_sig/mental_outcome_updated/",i))
  
  results = rbind(results,dat)
  
  
}

results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/mental_outcome_updated/significant/sig_sumstats"),quote=F,row.names=F,col.names=T,sep="\t")

################################For mental as outcome#######################################


load("summstat_sig/mental_outcome_updated/mental_outcome_harmonise.Rdata")


for (i in 1:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_mental_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 5){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/mental_outcome_updated/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  if(nrow(harmonise_keep) == 0){
    next
  }
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  source(file = "mr_horse.R")
  dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5,a6,a7))
  }else{
    result = as.data.frame(rbind(a2,a5,a6,a7))
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/mental_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/mental_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/mental_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}




files = list.files("summstat_sig/mental_outcome_updated/", pattern = "result$")

results = data.frame()

for (i in files){
  
  dat = fread(paste0("summstat_sig/mental_outcome_updated/",i))
  
  results = rbind(results,dat)
  
  
}

results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/mental_outcome_updated/significant/sig_sumstats"),quote=F,row.names=F,col.names=T,sep="\t")
################################For osteoarthrosis as outcome#######################################


load("summstat_sig/osteoarthrosis_outcome_updated/osteoarthrosis_outcome_harmonise.Rdata")


for (i in 1:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_osteoarthrosis_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 5){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/osteoarthrosis_outcome_updated/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  if(nrow(harmonise_keep) == 0){
    next
  }
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  source(file = "mr_horse.R")
  dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5,a6,a7))
  }else{
    result = as.data.frame(rbind(a2,a5,a6,a7))
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/osteoarthrosis_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/osteoarthrosis_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/osteoarthrosis_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}




files = list.files("summstat_sig/osteoarthrosis_outcome_updated/", pattern = "result$")

results = data.frame()

for (i in files){
  
  dat = fread(paste0("summstat_sig/osteoarthrosis_outcome_updated/",i))
  
  results = rbind(results,dat)
  
  
}

results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/osteoarthrosis_outcome_updated/significant/sig_sumstats"),quote=F,row.names=F,col.names=T,sep="\t")

################################For panic as outcome#######################################


load("summstat_sig/panic_outcome_updated/panic_outcome_harmonise.Rdata")


for (i in 1:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_panic_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 5){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/panic_outcome_updated/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  if(nrow(harmonise_keep) == 0){
    next
  }
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  source(file = "mr_horse.R")
  dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5,a6,a7))
  }else{
    result = as.data.frame(rbind(a2,a5,a6,a7))
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/panic_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/panic_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/panic_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}




files = list.files("summstat_sig/panic_outcome_updated/", pattern = "result$")

results = data.frame()

for (i in files){
  
  dat = fread(paste0("summstat_sig/panic_outcome_updated/",i))
  
  results = rbind(results,dat)
  
  
}

results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/panic_outcome_updated/significant/sig_sumstats"),quote=F,row.names=F,col.names=T,sep="\t")

################################For urinary as outcome#######################################


load("summstat_sig/urinary_outcome_updated/urinary_outcome_harmonise.Rdata")


for (i in 1:length(my_list)) {
  
  
  #Start for IV QC
  harmonise_keep = my_list[[i]][which(my_list[[i]]$mr_keep == T),]
  
  ##Calculating the F-statistic
  name = gsub("_urinary_harmonise","_sig",names(my_list[i]))
  exp_sig = fread(paste0("summstat_sig/",name))
  exp_sig$r2 <- exp_sig$beta*exp_sig$beta/(exp_sig$beta*exp_sig$beta+exp_sig$se*exp_sig$se*exp_sig$samplesize)
  F_exp_sig <- merge(harmonise_keep, exp_sig, by = "SNP")
  k <- nrow(F_exp_sig)		# the number of instruments
  F_exp_sig$f <- (sum(F_exp_sig$r2)*(exp_sig$samplesize[1]-k-1))/(k*(1-sum(F_exp_sig$r2)))
  print(F_exp_sig$f[1])
  
  if (nrow(harmonise_keep) > 5){
    # test outliers by using ivw_radial
    res1<-ivw_radial(harmonise_keep,0.05,1,0.0001)
    res2<-egger_radial(harmonise_keep,0.05,1)
    
    d1<-res1$data
    d2<-res2$data
    d1<-as.data.frame(d1)
    d2<-as.data.frame(d2)
    a1<-cbind(res1$outliers[1])
    a2<-cbind(res2$outliers[1])
    a1<-as.matrix(a1)
    a2<-as.matrix(a2)
    a3<-rbind(a1,a2)
    a3<-as.data.frame(a3)
    a3<-unique(a3)
    output = paste0("summstat_sig/urinary_outcome_updated/exp-out.outliers_",names(my_list[i]))
    write.table(a3,output,quote=F,row.names=F,col.names=F,sep="\t")
    
    ##Removing heterogeneous IVs by RadialMR
    harmonise_keep = harmonise_keep[which(!(harmonise_keep$SNP %in% a3$SNP)),]
    
  }
  ##Removing SNPs directly associated with outcome
  harmonise_keep =harmonise_keep[which(harmonise_keep$pval.outcome > 5e-6),]
  
  if(nrow(harmonise_keep) == 0){
    next
  }
  #Run MR analysis
  tsmr1<-mr(harmonise_keep, method_list=c("mr_weighted_median"))
  tsmr2<-mr(harmonise_keep, method_list=c("mr_ivw"))
  tsmr3<-mr(harmonise_keep, method_list=c("mr_egger_regression"))
  tsmr4<-mr(harmonise_keep, method_list=c("mr_weighted_mode"))
  
  a1<-cbind(tsmr1$nsnp,tsmr1$b,(tsmr1$b-1.96*tsmr1$se),(tsmr1$b+1.96*tsmr1$se),tsmr1$pval,"weight median") 
  a2<-cbind(tsmr2$nsnp,tsmr2$b,(tsmr2$b-1.96*tsmr2$se),(tsmr2$b+1.96*tsmr2$se),tsmr2$pval,"ivw")
  CI <- 0.95
  lowerCI <- function(beta,df,SE){
    return(beta - (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  upperCI <- function(beta,df,SE){
    return(beta + (qt((1-CI)/2, df, lower.tail = FALSE) * SE))
  }
  a3 <- cbind(tsmr3$nsnp,tsmr3$b, mapply(lowerCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), mapply(upperCI, tsmr3$b, tsmr3$nsnp - 2, tsmr3$se), tsmr3$pval,"MR-egger") # slope
  a4 <- cbind(tsmr4$nsnp,tsmr4$b, mapply(lowerCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), mapply(upperCI, tsmr4$b, tsmr4$nsnp - 1, tsmr4$se), tsmr4$pval,"weight mode") #
  
  
  dat = harmonise_keep[,c("SNP","beta.exposure","se.exposure","beta.outcome","se.outcome")]
  dat_obj = mr_input(bx = dat$beta.exposure, bxse = dat$se.exposure, by = dat$beta.outcome, byse = dat$se.outcome)
  
  #MR-cML-DP estimates
  dat_cml = mr_cML(dat_obj, n = exp_sig$samplesize[1])
  a5<-cbind(dat_cml$SNPs,dat_cml$Estimate,(dat_cml$Estimate-1.96*dat_cml$StdError),(dat_cml$Estimate+1.96*dat_cml$StdError),dat_cml$Pvalue,"ML-cML-DP")
  ##MR-cML estimates
  dat_cml0 = mr_cML(dat_obj, n = exp_sig$samplesize[1], DP = FALSE)
  a6<-cbind(dat_cml0$SNPs,dat_cml0$Estimate,(dat_cml0$Estimate-1.96*dat_cml0$StdError),(dat_cml0$Estimate+1.96*dat_cml0$StdError),dat_cml0$Pvalue,"ML-cML")
  ##MR-Horse estimates
  source(file = "mr_horse.R")
  dat_horse = mr_horse(dat_obj, no_ini = 3, variable.names = "theta")
  a7<-cbind(nrow(dat),dat_horse$MR_Estimate$Estimate,(dat_horse$MR_Estimate$`2.5% quantile`),(dat_horse$MR_Estimate$`97.5% quantile`),2*pnorm(abs(dat_horse$MR_Estimate$Estimate/dat_horse$MR_Estimate$SD),lower.tail = F),"MR-horse")
  if (nrow(harmonise_keep) > 3){
    result = as.data.frame(rbind(a1,a2,a3,a4,a5,a6,a7))
  }else{
    result = as.data.frame(rbind(a2,a5,a6,a7))
  }
  colnames(result) = c("NUM_SNP","BETA","BETA_L95","BETA_U95","P","METHOD")
  result$F = F_exp_sig$f[1]
  result$exposure = harmonise_keep$exposure[1]
  result$outcome = harmonise_keep$outcome[1]
  
  write.table(result,file = paste0("summstat_sig/urinary_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result"),quote=F,row.names=F,col.names=T,sep="\t")
  write.table(harmonise_keep$SNP,file = paste0("summstat_sig/urinary_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_snplist"),quote=F,row.names=F,col.names=F,sep="\t")
  
  
  #Sensitivity analysis
  het <- mr_heterogeneity(harmonise_keep)		#heterogeneity test
  pleio <- mr_pleiotropy_test(harmonise_keep)
  
  ##Leave one out analysis
  loo <- mr_leaveoneout(harmonise_keep)
  plot <- mr_leaveoneout_plot(loo)
  b <- data.frame(loo$SNP,loo$b,loo$se,loo$p)
  
  
  res_single <- mr_singlesnp(harmonise_keep, all_method = "mr_two_sample_ml")
  plot2 <- mr_forest_plot(res_single)
  
  ##Horizontal pleiotropy test using MR-egger intercept
  Inter <- mr_egger_regression(harmonise_keep$beta.exposure, harmonise_keep$beta.outcome,harmonise_keep$se.exposure,harmonise_keep$se.outcome)
  out <- cbind(Inter$ b_i, Inter$ se_i, Inter$ pval_i) #Egger intercept for horizontal pleiotropy test
  
  save(het,pleio,plot,plot2,b,out, file = paste0("summstat_sig/urinary_outcome_updated/",harmonise_keep$outcome[1],"_",harmonise_keep$exposure[1],"_result.Rdata"))
  
  #MR-PRESSO (take long)
  #Horizontal_pleiotropy <- mr_presso(BetaOutcome="beta.outcome", BetaExposure="beta.exposure",
  #                                   SdOutcome="se.outcome", SdExposure="se.exposure",OUTLIERtest = TRUE, DISTORTIONtest= TRUE, data = harmonise_keep, NbDistribution = 2000, SignifThreshold = 0.05)
  
  
  #a1<-Horizontal_pleiotropy$`MR-PRESSO results`$`Distortion Test` #testing of significant distortion in the causal estimates before and after outlier removal
  #a2<-Horizontal_pleiotropy$`Main MR results`
  #a3<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$Pvalue #detection of horizontal pleiotropy
  #a4<-Horizontal_pleiotropy$`MR-PRESSO results`$`Global Test`$RSSobs
  #a5<-Horizontal_pleiotropy$`MR-PRESSO results`$`Outlier Test` #correction of horizontal pleiotropy via outlier removal
  #b2<-cbind(a4,a3)
  #a2A<-cbind(a2[2],a2[3],a2[4],a2[5],a2[6]) 
}




files = list.files("summstat_sig/urinary_outcome_updated/", pattern = "result$")

results = data.frame()

for (i in files){
  
  dat = fread(paste0("summstat_sig/urinary_outcome_updated/",i))
  
  results = rbind(results,dat)
  
  
}

results_sub = results %>% filter(METHOD %in% c("ivw", "ML-cML","ML-cML-DP","MR-horse")) %>% filter(P < 0.05/(26*14))

test = results %>% filter(exposure %in% results_sub$exposure)


write.table(test,file = paste0("summstat_sig/urinary_outcome_updated/significant/sig_sumstats"),quote=F,row.names=F,col.names=T,sep="\t")
