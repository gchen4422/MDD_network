library(data.table)
library(tidyverse)
library(TwoSampleMR)
library(igraph)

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

bonfer_p_thred = (2*0.05)/(30*29)


gcor[pval > bonfer_p_thred  ] = 0

pval[pval > bonfer_p_thred  ] = 0

colnames(gcor) = c("abpain","alcohol","anemia","anxiety","asthma","backpain","bipolar","bmi","chestpain","chronicpain","constipationpain","depression","fibromyalgia","GERD","headachepain","hypovolemia","mental","ost","sleepapno","spondylosis","suicide","tobacco","urinary_tract_infection","vomitting","acute_renal_failure","essential_hypertension","hyperlipidemia","IBS","symptoms_nevous_system","T2D","urinary_incontinence")
#colnames(gcor) = c("Abdominal pain","Alcoholism", "Anemia","Anxiety disorder","Asthma","Back pain","Bipolar","BMI","Chest pain" ,"Chronic airway obstruction","Constipation","Major depressive disorder","Fibromyalgia","GERD","Headache","Hypovolemia","Mental status","Osteoarthrosis","Sleep apnea","Spondylosis","Suicidal attempt","Tobacco use disorder","Urinary tract infection","Vomitting","Acute renal failure","Essential hypertension","Hyperlipidemia","Irritable Bowel Syndrome","Symptoms mulitple systems","Type 2 diabetes","Urinary incontinence")
rownames(gcor) = colnames(gcor)

exclude <- c("mental", "hypovolemia") ## "symptoms_nevous_system" and "urinary_incontinence" have small sig snps to serve as IVs
gcor <- gcor[!rownames(gcor) %in% exclude,
             !colnames(gcor) %in% exclude]

##do MR on only genetically correlated traits
#gcor = gcor[-c(4,14,17,18,19,20,25),-c(4,14,17,18,19,20,25)]



#Further remove trait with less than 3 snps after clumping
#gcor = gcor[-c(1,4,7,10,14,17,19,20,23,25,26),-c(1,4,7,10,14,17,19,20,23,25,26)]
diag(gcor) = 0


#cor<- graph_from_adjacency_matrix(gcor, mode='undirected', weighted = 'correlation')
#cor_edge_list <- as_data_frame(cor, 'edges')
#plot(cor,rescale=T,vertex.label.cex = 1.2, vertex.size=10)
################################For depression as outcome#######################################
depression = fread("depression_pgc_format_eaf.csv")

depression_extract =  depression %>% mutate(samplesize = 4/(1/NCASE + 1/NCONTROL))  %>% select(c(1,5:6,15,9,10,16)) 
depression_extract$Trait = "Depression"
#depression_extract$samplesize = depression$NCASE +  depression$NCONTROL
colnames(depression_extract) =  c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize","Phenotype")


ls = names(which(gcor[12,] != 0))

my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,depression_extract$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = depression_extract[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}

my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)


#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/dep_outcome_updated/")
save(my_list,file = "summstat_sig/dep_outcome_updated/dep_outcome_harmonise.Rdata")

rm(depression)

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)

################################For abpain as outcome#######################################


abpain = fread("abdominal_pain.txt.gz")
#abpain$A1 = toupper(abpain$A1)
#abpain$A2 = toupper(abpain$A2)

ab_sub_useful = abpain[,c(2,4,5,6,8,9,12)]

colnames(ab_sub_useful) = c("SNP","other_allele","effect_allele","eaf","beta","se","samplesize")

ab_sub_useful$Phenotype = "Abpain"

ls = names(which(gcor[1,] != 0))

#ls = setdiff(colnames(gcor),"abpain")

my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,ab_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = ab_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)

#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/abpain_outcome_updated/")
save(my_list,file = "summstat_sig/abpain_outcome_updated/abpain_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()


################################For alcohol_dis as outcome#######################################


alcohol_dis = fread("alcohol_related_disorders.txt.gz")
alcohol_dis = alcohol_dis[,c(2,3,4,6,7,8,15)]
alcohol_dis$Trait = "alcohol_dis"
colnames(alcohol_dis) =  c("SNP","other_allele","effect_allele","beta","se","pval","samplesize","Phenotype")

#ls = names(which(gcor[1,] != 1))

ls = setdiff(colnames(gcor),"alcohol_dis")


my_list = list()



for (i in 1:length(ls)) {
  nam <- fread(paste0("summstat_sig/",ls[i],"_sig"))
  exposure_dat = format_data(nam,type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,alcohol_dis$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = alcohol_dis[idx,] %>% drop_na()
  dep_fm = format_data(dep_sub,type = "outcome")
  nam_clump = nam_clump[!is.na(idx),]
  if (all(is.na(dep_fm$eaf.outcome))){
    dep_fm$eaf.outcome = nam_clump$eaf.exposure
  }
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_alcohol_dis_harmonise")
}


my_list[sapply(my_list, is.null)] <- NULL


#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
save(my_list,file = "summstat_sig/alcohol_dis_outcome_updated/alcohol_dis_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()

################################For Alcoholism as outcome#######################################


alcohol = fread("alcoholism.txt.gz")
#alcohol$A1 = toupper(alcohol$A1)
#alcohol$A2 = toupper(alcohol$A2)

alcohol_sub_useful = alcohol[,c(3,4,5,6,9,10,11)]

colnames(alcohol_sub_useful) = c("SNP","other_allele","effect_allele","eaf","beta","se","samplesize")

alcohol_sub_useful$Phenotype = "Alcoholism"

ls = names(which(gcor[2,] != 0))

#ls = setdiff(colnames(gcor),"alcohol")


my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,alcohol_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = alcohol_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)


#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/alcohol_outcome_update/")
save(my_list,file = "summstat_sig/alcohol_outcome_update/alcohol_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()


################################For anemia as outcome#######################################


anemia = fread("anemia.gz")

anemia_sub_useful = anemia[,c(5,3,4,9,10)]

head(anemia_sub_useful)

colnames(anemia_sub_useful) = c("SNP","other_allele","effect_allele","beta","se")

anemia_sub_useful$Phenotype = "anemia"

anemia_sub_useful$samplesize = 375919

ls = names(which(gcor[3,] != 0))

#ls = setdiff(colnames(gcor),"anemia")


my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,anemia_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = anemia_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)


#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/anemia_outcome_update/")
save(my_list,file = "summstat_sig/anemia_outcome_update/anemia_outcome_harmonise.Rdata")


all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()



################################For anxiety as outcome#######################################


anxiety = fread("anxiety_disorders.gz")

anxiety_sub_useful = anxiety[,c(3,4,5,7,9)]

anxiety_sub_useful$OR = log(anxiety_sub_useful$OR)

anxiety_sub_useful$samplesize = 475216

colnames(anxiety_sub_useful)[1:5] = c("SNP","effect_allele","other_allele","P","beta")

anxiety_sub_useful$Phenotype = "anxiety"

anxiety_sub_useful$se = abs(anxiety_sub_useful$beta/qnorm(anxiety_sub_useful$P/2, lower.tail = F))

ls = names(which(gcor[4,] != 0))

#ls = setdiff(colnames(gcor),"anxiety")


my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,anxiety_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = anxiety_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)


#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/anxiety_outcome_updated/")
save(my_list,file = "summstat_sig/anxiety_outcome_updated/anxiety_outcome_harmonise_updated.Rdata")


all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()


################################For asthma as outcome#######################################


asthma = fread("asthma.txt")
#asthma$A1 = toupper(asthma$A1)
#asthma$A2 = toupper(asthma$A2)

asthma_sub_useful = asthma[,c(2,4,5,15,16)]
head(asthma_sub_useful)
colnames(asthma_sub_useful) = c("SNP","other_allele","effect_allele","beta","se")

asthma_sub_useful$samplesize = 127699

asthma_sub_useful$Phenotype = "Asthma"


ls = names(which(gcor[5,] != 0))

#ls = setdiff(colnames(gcor),"asthma")

my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  nam <- fread(paste0("summstat_sig/",ls[i],"_sig"))
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,asthma_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = asthma_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  nam_clump = nam_clump[!is.na(idx),]
  if (all(is.na(dep_fm$eaf.outcome))){
    dep_fm$eaf.outcome = nam_clump$eaf.exposure
  }
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_asthma_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)

#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/asthma_outcome_updated/")

save(my_list,file = "summstat_sig/asthma_outcome_updated/asthma_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()

################################For backpain as outcome#######################################


backpain = fread("backpain.gz")


backpain_sub_useful = backpain[,c(2,4,5,6,10,11,17)]
head(backpain_sub_useful)

colnames(backpain_sub_useful) = c("SNP","other_allele","effect_allele","eaf","beta","se","samplesize")

backpain_sub_useful$Phenotype = "backpain"

ls = names(which(gcor[6,] != 0))

#ls = setdiff(colnames(gcor),"backpain")


my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,backpain_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = backpain_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)


#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/backpain_outcome_update/")
save(my_list,file = "summstat_sig/backpain_outcome_update/backpain_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()


################################For bipolar as outcome#######################################!!!!


bipolar = fread("bipolar_useful.txt",fill=TRUE)

bipolar_sub = bipolar

bipolar_sub$N = 4/(1/bipolar_sub$Nca + 1/bipolar_sub$Nco)

bipolar_sub$eaf = (bipolar_sub$FRQ_A_40463*bipolar_sub$Nca + bipolar_sub$FRQ_U_313436*bipolar_sub$Nco)/(bipolar_sub$N)

bipolar_sub$OR = log(bipolar_sub$OR)

head(bipolar_sub)

bipolar_sub_useful = bipolar_sub[,c(1,2,3,6,7,10,11)]

head(bipolar_sub_useful)

colnames(bipolar_sub_useful) = c("SNP","effect_allele","other_allele","beta","se","samplesize","eaf")

bipolar_sub_useful$Phenotype = "Bipolar"

ls = names(which(gcor[7,] != 0))



#colnames(gcor)
#ls = setdiff(colnames(gcor),"bipolar")

my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,bipolar_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = bipolar_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)


#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/bipolar_outcome_updated/")
save(my_list,file = "summstat_sig/bipolar_outcome_updated/bipolar_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()

################################For bmi as outcome#######################################


bmi = fread("bmi.txt.gz")
#bmi$A1 = toupper(bmi$A1)
#bmi$A2 = toupper(bmi$A2)

bmi$SNP = gsub("\\:.*", "", bmi$SNP)

bmi_sub_useful = bmi[,c(3,4,5,6,7,8,10)]

colnames(bmi_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")

bmi_sub_useful$Phenotype = "BMI"

ls = names(which(gcor[8,] != 0))

#colnames(gcor)
#ls = setdiff(colnames(gcor),"bmi")

my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,bmi_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = bmi_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)


#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/bmi_outcome_updated/")
save(my_list,file = "summstat_sig/bmi_outcome_updated/bmi_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()


################################For chestpain as outcome#######################################


chestpain = fread("chest_pain.txt.gz")

chestpain_sub_useful = chestpain[,c(16,4,13,14,7,8,6)]

chestpain_sub_useful$OR = log(chestpain_sub_useful$OR)

colnames(chestpain_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")

chestpain_sub_useful$Phenotype = "Chestpain"

ls = names(which(gcor[9,] != 0))

#colnames(gcor)
#ls = setdiff(colnames(gcor),"chestpain")

my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,chestpain_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = chestpain_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)




#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/chestpain_outcome_updated/")
save(my_list,file = "summstat_sig/chestpain_outcome_updated/chestpain_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()


################################For chronicpain as outcome#######################################


chronicpain = fread("chronic_airway_obstruction.txt.gz")
#chronicpain$A1 = toupper(chronicpain$A1)
#chronicpain$A2 = toupper(chronicpain$A2)

chronicpain_sub_useful = chronicpain[,c(1,4,5,6,7,8,9)]

head(chronicpain_sub_useful)

colnames(chronicpain_sub_useful) = c("SNP","effect_allele","other_allele","samplesize","eaf","beta","se")

chronicpain_sub_useful$Phenotype = "Chronic airway obstruction"

ls = names(which(gcor[10,] != 0))

#colnames(gcor)
#ls = setdiff(colnames(gcor),"chronicpain")

my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,chronicpain_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = chronicpain_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)



#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/chronicpain_outcome_updated/")
save(my_list,file = "summstat_sig/chronicpain_outcome_updated/chronicpain_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()


################################For constipationpain as outcome#######################################


constipationpain = fread("constipation.tsv.gz")

constipationpain_sub_useful = constipationpain[,c(1,5,6,7,8,9)]

head(constipationpain_sub_useful)

constipationpain_sub_useful$samplesize = 167875

colnames(constipationpain_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")

constipationpain_sub_useful$Phenotype = "Constipation"

ls = names(which(gcor[11,] != 0))

#colnames(gcor)
#ls = setdiff(colnames(gcor),"constipationpain")

my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,constipationpain_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = constipationpain_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)




#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/constipationpain_outcomea_updated/")
save(my_list,file = "summstat_sig/constipationpain_outcomea_updated/constipationpain_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()

################################For GERD as outcome#######################################


GERD = fread("GERD.gz")
#GERD$A1 = toupper(GERD$A1)
#GERD$A2 = toupper(GERD$A2)

GERD_sub_useful = GERD[,c(1,2,3,4,5)]

head(GERD_sub_useful)


colnames(GERD_sub_useful) = c("SNP","effect_allele","other_allele","beta","se")

GERD_sub_useful$Phenotype = "GERD"

GERD_sub_useful$samplesize = 385276


GERD_sub_useful$effect_allele = toupper(GERD_sub_useful$effect_allele)
GERD_sub_useful$other_allele = toupper(GERD_sub_useful$other_allele)

ls = names(which(gcor[14,] != 0))

#colnames(gcor)
#ls = setdiff(colnames(gcor),"GERD")


my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,GERD_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = GERD_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)


#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/GERD_outcome_updated/")
save(my_list,file = "summstat_sig/GERD_outcome_updated/GERD_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()

################################For headachepain as outcome#######################################


headachepain = fread("headache.gz")

headachepain$pval = 10^(-(headachepain$`headache2_f6159-log10p`))


headachepain_sub_useful = headachepain[,c(2,4,5,6,8,9)]

head(headachepain_sub_useful)


colnames(headachepain_sub_useful) = c("SNP","other_allele","effect_allele","eaf","beta","se")

headachepain_sub_useful$samplesize = 224073

headachepain_sub_useful$Phenotype = "Headache"

ls = names(which(gcor[15,] != 0))

#colnames(gcor)
#ls = setdiff(colnames(gcor),"headachepain")

my_list = list()





for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,headachepain_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = headachepain_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)



#my_list[[14]] = NULL

#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/headachepain_outcome_updated/")
save(my_list,file = "summstat_sig/headachepain_outcome_updated/headachepain_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()
################################For sleepapno as outcome#######################################


sleepapno = fread("sleepapno.gz")


sleepapno_sub_useful = sleepapno[,c(3,4,5,9,10,11)]

head(sleepapno_sub_useful)
colnames(sleepapno_sub_useful) = c("other_allele","effect_allele","SNP","beta","se","eaf")

sleepapno_sub_useful$samplesize = 375657

sleepapno_sub_useful$Phenotype = "Sleep apnea"

ls = names(which(gcor[17,] != 0))

#colnames(gcor)
#ls = setdiff(colnames(gcor),"sleepapno")

my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,sleepapno_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = sleepapno_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)




#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/sleepapno_outcome_updated/")
save(my_list,file = "summstat_sig/sleepapno_outcome_updated/sleepapno_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()

################################For spondylosis as outcome#######################################


spondylosis = fread("spondylosis.gz")

spondylosis_sub_useful = spondylosis[,c(3,4,5,9,10,11)]
head(spondylosis_sub_useful)
colnames(spondylosis_sub_useful) = c("other_allele","effect_allele","SNP","beta","se","eaf")

spondylosis_sub_useful$samplesize = 290856

spondylosis_sub_useful$Phenotype = "Spondylosis"

ls = names(which(gcor[18,] != 0))

#colnames(gcor)
#ls = setdiff(colnames(gcor),"spondylosis")

my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,spondylosis_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = spondylosis_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)


#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/spondylosis_outcome_updated/")
save(my_list,file = "summstat_sig/spondylosis_outcome_updated/spondylosis_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()

################################For suicide as outcome#######################################


suicide = fread("suicide_attempt.EUR.sumstats.MACfilt.txt")


suicide_sub_useful = suicide[,c(4,6,7,8,13,14,16)]
head(suicide_sub_useful)
colnames(suicide_sub_useful) = c("effect_allele","samplesize","beta","se","other_allele","eaf","SNP")

suicide_sub_useful$Phenotype = "suicide"

ls = names(which(gcor[19,] != 0))


#colnames(gcor)
#ls = setdiff(colnames(gcor),"suicide")

my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,suicide_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = suicide_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)




#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/suicide_outcome_updated/")
save(my_list,file = "summstat_sig/suicide_outcome_updated/suicide_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()


################################For tobacco as outcome#######################################


tobacco = fread("tobacco_use.txt.gz")
#tobacco$A1 = toupper(tobacco$A1)
#tobacco$A2 = toupper(tobacco$A2)

tobacco_sub_useful = tobacco[,c(3,4,5,6,7,8,10)]
head(tobacco_sub_useful)
colnames(tobacco_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")

tobacco_sub_useful$Phenotype = "tobacco"

ls = names(which(gcor[20,] != 0))

#colnames(gcor)
#ls = setdiff(colnames(gcor),"tobacco")

my_list = list()


for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,tobacco_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = tobacco_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)


#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/tobacco_outcome_updated/")
save(my_list,file = "summstat_sig/tobacco_outcome_updated/tobacco_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()


################################For vomitting as outcome#######################################


vomitting = fread("vomitting.gz")

vomitting_sub_useful = vomitting[,c(3,4,5,9,10,11)]
head(vomitting_sub_useful)
colnames(vomitting_sub_useful) = c("other_allele","effect_allele","SNP","beta","se","eaf")

vomitting_sub_useful$samplesize = 182260

vomitting_sub_useful$Phenotype = "Vomitting"

ls = names(which(gcor[22,] != 0))

#colnames(gcor)
#ls = setdiff(colnames(gcor),"vomitting")

my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,vomitting_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = vomitting_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)


#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/vomitting_outcome_updated/")
save(my_list,file = "summstat_sig/vomitting_outcome_updated/vomitting_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()




################################For osteoarthrosis as outcome#######################################

osteoarthrosis = fread("osteoarthrosis.txt.gz")

osteoarthrosis_sub_useful = osteoarthrosis[,c(3,6,7,8,14,15,17)]

osteoarthrosis_sub_useful$Phenotype = "osteoarthrosis"
head(osteoarthrosis_sub_useful)

colnames(osteoarthrosis_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize","Phenotype")



ls = names(which(gcor[16,] != 0))

#colnames(gcor)
#ls = setdiff(colnames(gcor),"osteoarthrosis")

my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,osteoarthrosis_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = osteoarthrosis_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)




#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/osteoarthrosis_outcome_updated/")
save(my_list,file = "summstat_sig/osteoarthrosis_outcome_updated/osteoarthrosis_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()



################################For urinaryas outcome#######################################

#urinary
urinary= fread("./urinary_tract_infection.gz")
head(urinary)
urinary_sub_useful = urinary[,c(3,4,5,9,10,11)]
head(urinary_sub_useful)

urinary_sub_useful$samplesize = 392427

colnames(urinary_sub_useful) = c("other_allele","effect_allele","SNP","beta","se","eaf","samplesize")

urinary_sub_useful$Phenotype = "urinary"



ls = names(which(gcor[21,] != 0))

#colnames(gcor)
#ls = setdiff(colnames(gcor),"urinary")

my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,urinary_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = urinary_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)




#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/urinary_outcome_updated/")
save(my_list,file = "summstat_sig/urinary_outcome_updated/urinary_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()

################################For Acute renal failure as outcome#######################################

acute_renal_failure = fread("Acute_renal_failure_format_noMHC.csv.gz")


acute_renal_failure_sub_useful = acute_renal_failure[,c(1,5,6,10,8,9,11)]
head(acute_renal_failure_sub_useful)

colnames(acute_renal_failure_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")

acute_renal_failure_sub_useful$Phenotype = "Acute renal failure"

ls = names(which(gcor[23,] != 0))

#ls = setdiff(colnames(gcor),"acute_renal_failure")


my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,acute_renal_failure_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = acute_renal_failure_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)


#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/acute_renal_failure_outcome_update/")
save(my_list,file = "summstat_sig/acute_renal_failure_outcome_update/acute_renal_failure_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()


################################For Essential hypertension as outcome#######################################

essential_hypertension = fread("Essential_hypertension_format_noMHC.csv.gz")


essential_hypertension_sub_useful = essential_hypertension[,c(1,5,6,10,8,9,11)]
head(essential_hypertension_sub_useful)

colnames(essential_hypertension_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")

essential_hypertension_sub_useful$Phenotype = "Essential hypertension"

ls = names(which(gcor[24,] != 0))

#ls = setdiff(colnames(gcor),"essential_hypertension")


my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,essential_hypertension_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = essential_hypertension_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)


#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/essential_hypertension_outcome_update/")
save(my_list,file = "summstat_sig/essential_hypertension_outcome_update/essential_hypertension_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()

################################For Hyperlipidemia as outcome#######################################

hyperlipidemia = fread("Hyperlipidemia_format_noMHC.csv.gz")


hyperlipidemia_sub_useful = hyperlipidemia[,c(1,5,6,10,8,9,11)]
head(hyperlipidemia_sub_useful)

colnames(hyperlipidemia_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")

hyperlipidemia_sub_useful$Phenotype = "Hyperlipidemia"

ls = names(which(gcor[25,] != 0))

#ls = setdiff(colnames(gcor),"hyperlipidemia")


my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,hyperlipidemia_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = hyperlipidemia_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)


#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/hyperlipidemia_outcome_update/")
save(my_list,file = "summstat_sig/hyperlipidemia_outcome_update/hyperlipidemia_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()


################################For IBS as outcome#######################################


IBS = fread("IBS_format_noMHC.csv.gz")


IBS_sub_useful = IBS[,c(1,5,6,10,8,9,11)]
head(IBS_sub_useful)

colnames(IBS_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")

IBS_sub_useful$Phenotype = "IBS"

ls = names(which(gcor[26,] != 0))

#ls = setdiff(colnames(gcor),"IBS")


my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,IBS_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = IBS_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)


#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/IBS_outcome_update/")
save(my_list,file = "summstat_sig/IBS_outcome_update/IBS_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()

################################For T2D as outcome#######################################
symptoms_nevous_system = fread("Symptoms_nevous_system_format_noMHC.csv.gz")


symptoms_nevous_system_sub_useful = symptoms_nevous_system[,c(1,5,6,10,8,9,11)]
head(symptoms_nevous_system_sub_useful)

colnames(symptoms_nevous_system_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")

symptoms_nevous_system_sub_useful$Phenotype = "Symptoms nevous system"

ls = names(which(gcor[27,] != 0))

#ls = setdiff(colnames(gcor),"symptoms_nevous_system")


my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,symptoms_nevous_system_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = symptoms_nevous_system_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)


#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/symptoms_nevous_system_outcome_update/")
save(my_list,file = "summstat_sig/symptoms_nevous_system_outcome_update/symptoms_nevous_system_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()


################################For T2D as outcome#######################################

T2D = fread("T2D_format_noMHC.csv.gz")


T2D_sub_useful = T2D[,c(1,5,6,11,9,10,7)]
head(T2D_sub_useful)

colnames(T2D_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")

T2D_sub_useful$Phenotype = "T2D"

ls = names(which(gcor[28,] != 0))

#ls = setdiff(colnames(gcor),"T2D")


my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,T2D_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = T2D_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)


#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/T2D_outcome_update/")
save(my_list,file = "summstat_sig/T2D_outcome_update/T2D_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()

################################For Urinary incontinence as outcome#######################################

urinary_incontinence = fread("Urinary_incontinence_format_noMHC.csv.gz")


urinary_incontinence_sub_useful = urinary_incontinence[,c(1,5,6,10,8,9,11)]
head(urinary_incontinence_sub_useful)

colnames(urinary_incontinence_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")

urinary_incontinence_sub_useful$Phenotype = "Urinary incontinence"

ls = names(which(gcor[29,] != 0))

#ls = setdiff(colnames(gcor),"urinary_incontinence")


my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,urinary_incontinence_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = urinary_incontinence_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)


#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/urinary_incontinence_outcome_update/")
save(my_list,file = "summstat_sig/urinary_incontinence_outcome_update/urinary_incontinence_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()





################################For fibromyalgia as outcome#######################################

fibromyalgia = fread("fibromyalgia.gz")
head(fibromyalgia)

fibromyalgia_sub_useful = fibromyalgia[,c(3,4,5,9,10,11)]
head(fibromyalgia_sub_useful)

colnames(fibromyalgia_sub_useful) = c("other_allele","effect_allele","SNP","beta","se","eaf")

fibromyalgia_sub_useful$samplesize = 277526

fibromyalgia_sub_useful$Phenotype = "fibromyalgia"

ls = names(which(gcor[13,] != 0))

#ls = setdiff(colnames(gcor),"fibromyalgia")


my_list = list()



for (i in 1:length(ls)) {
  file <- paste0("summstat_sig/", ls[i], "_sig")
  if (file.size(file) == 0) next
  nam <- fread(file)
  
  exposure_dat = format_data(as.data.frame(nam),type="exposure")
  nam_clump = clump_data(exposure_dat)
  idx = match(nam_clump$SNP,fibromyalgia_sub_useful$SNP)
  if(all(is.na(idx))){
    next
  }
  dep_sub = fibromyalgia_sub_useful[idx,] %>% drop_na()
  dep_fm = format_data(as.data.frame(dep_sub),type = "outcome")
  #assign(paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise"), harmonise_data(exposure_dat = format_data(nam,type="exposure"), outcome_dat = dep_fm, action = 2))
  my_list[[i]] = harmonise_data(exposure_dat, outcome_dat = dep_fm, action = 2)
  names(my_list)[i] = paste0(gsub("\\$_.*", "",ls[i] ),"_dep_harmonise")
}


my_list <- Filter(function(el) {
  nr <- nrow(el)
  if (is.null(nr)) nr <- length(el)
  nr >= 3
}, my_list)


#save(list = ls(pattern = "_harmonise"), file = "dep_outcome_harmonise.Rdata")
dir.create("summstat_sig/fibromyalgia_outcome_update/")
save(my_list,file = "summstat_sig/fibromyalgia_outcome_update/fibromyalgia_outcome_harmonise.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()
