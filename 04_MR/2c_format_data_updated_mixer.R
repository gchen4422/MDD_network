library(data.table)
library(tidyverse)
library(TwoSampleMR)
library(igraph)


#We have some new genetic overlapped traits after new p-value threshold used
load("Mixer_to_MR.Rdata")
gcor =test_filtered

colnames(gcor) = c("alcohol","anxiety","bipolar","bmi","chronicpain","headachepain","sleepapno","T2D","essential_hypertension","hyperlipidemia","IBS")
rownames(gcor) = colnames(gcor)

sum(gcor == "Yes")


#42 pairs from Mixer



################################For Alcoholism as outcome#######################################


alcohol = fread("alcoholism.txt.gz")
#alcohol$A1 = toupper(alcohol$A1)
#alcohol$A2 = toupper(alcohol$A2)

alcohol_sub_useful = alcohol[,c(3,4,5,6,9,10,11)]

colnames(alcohol_sub_useful) = c("SNP","other_allele","effect_allele","eaf","beta","se","samplesize")

alcohol_sub_useful$Phenotype = "Alcoholism"

ls = names(which(gcor[1,] == "Yes"))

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
dir.create("summstat_sig/alcohol_outcome_updated/")
save(my_list,file = "summstat_sig/alcohol_outcome_updated/alcohol_outcome_harmonise_mixer.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()



################################For anxiety as outcome#######################################


anxiety = fread("anxiety_disorders.gz")

anxiety_sub_useful = anxiety[,c(3,4,5,7,9)]

anxiety_sub_useful$OR = log(anxiety_sub_useful$OR)

anxiety_sub_useful$samplesize = 475216

colnames(anxiety_sub_useful)[1:5] = c("SNP","other_allele","effect_allele","P","beta")

anxiety_sub_useful$Phenotype = "anxiety"

anxiety_sub_useful$se = abs(anxiety_sub_useful$beta/qnorm(anxiety_sub_useful$P/2, lower.tail = F))

ls = names(which(gcor[2,] == "Yes"))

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
save(my_list,file = "summstat_sig/anxiety_outcome_updated/anxiety_outcome_harmonise_mixer.Rdata")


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

ls = names(which(gcor[3,] == "Yes"))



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
save(my_list,file = "summstat_sig/bipolar_outcome_updated/bipolar_outcome_harmonise_mixer.Rdata")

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

ls = names(which(gcor[4,] == "Yes"))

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
save(my_list,file = "summstat_sig/bmi_outcome_updated/bmi_outcome_harmonise_mixer.Rdata")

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

ls = names(which(gcor[5,] == "Yes"))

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
save(my_list,file = "summstat_sig/chronicpain_outcome_updated/chronicpain_outcome_harmonise_mixer.Rdata")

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

ls = names(which(gcor[6,] == "Yes"))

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
save(my_list,file = "summstat_sig/headachepain_outcome_updated/headachepain_outcome_harmonise_mixer.Rdata")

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

ls = names(which(gcor[7,] == "Yes"))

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
save(my_list,file = "summstat_sig/sleepapno_outcome_updated/sleepapno_outcome_harmonise_mixer.Rdata")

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

ls = names(which(gcor[8,] == "Yes"))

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
dir.create("summstat_sig/T2D_outcome_updated/")
save(my_list,file = "summstat_sig/T2D_outcome_updated/T2D_outcome_harmonise_mixer.Rdata")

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

ls = names(which(gcor[9,] == "Yes"))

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
dir.create("summstat_sig/essential_hypertension_outcome_updated/")
save(my_list,file = "summstat_sig/essential_hypertension_outcome_updated/essential_hypertension_outcome_harmonise_mixer.Rdata")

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

ls = names(which(gcor[10,] == "Yes"))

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
dir.create("summstat_sig/hyperlipidemia_outcome_updated/")
save(my_list,file = "summstat_sig/hyperlipidemia_outcome_updated/hyperlipidemia_outcome_harmonise_mixer.Rdata")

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

ls = names(which(gcor[11,] == "Yes"))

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
dir.create("summstat_sig/IBS_outcome_updated/")
save(my_list,file = "summstat_sig/IBS_outcome_updated/IBS_outcome_harmonise_mixer.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()


