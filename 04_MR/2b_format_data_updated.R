library(data.table)
library(tidyverse)
library(TwoSampleMR)
library(igraph)


#We have some new genetic overlapped traits after new p-value threshold used
load("new_pairs.Rdata")
gcor =test

colnames(gcor) = c("abpain","alcohol","anemia","anxiety","asthma","backpain","bipolar","bmi","chestpain","chronicpain","constipationpain","depression","fibromyalgia","GERD","headachepain","ost","sleepapno","spondylosis","suicide","tobacco","urinary_tract_infection","vomitting","acute_renal_failure","essential_hypertension","hyperlipidemia","IBS","symptoms_nevous_system","T2D","urinary_incontinence")
rownames(gcor) = colnames(gcor)

rows_to_keep <- rowSums(gcor != 0) > 0
cols_to_keep <- colSums(gcor != 0) > 0

# remove columns and rows with all 0
gcor_filtered <- gcor[rows_to_keep, cols_to_keep]
sort(colnames(gcor_filtered))
gcor = gcor_filtered


################################For depression as outcome#######################################
depression = fread("depression_pgc_format_eaf.csv")

depression_extract =  depression %>% mutate(samplesize = 4/(1/NCASE + 1/NCONTROL))  %>% select(c(1,5:6,15,9,10,16)) 
depression_extract$Trait = "Depression"
#depression_extract$samplesize = depression$NCASE +  depression$NCONTROL
colnames(depression_extract) =  c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize","Phenotype")


ls = names(which(gcor[4,] != 0))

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




################################For Alcoholism as outcome#######################################


alcohol = fread("alcoholism.txt.gz")
#alcohol$A1 = toupper(alcohol$A1)
#alcohol$A2 = toupper(alcohol$A2)

alcohol_sub_useful = alcohol[,c(3,4,5,6,9,10,11)]

colnames(alcohol_sub_useful) = c("SNP","other_allele","effect_allele","eaf","beta","se","samplesize")

alcohol_sub_useful$Phenotype = "Alcoholism"

ls = names(which(gcor[1,] != 0))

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
save(my_list,file = "summstat_sig/alcohol_outcome_updated/alcohol_outcome_harmonise_updated.Rdata")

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

ls = names(which(gcor[2,] != 0))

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
dir.create("summstat_sig/backpain_outcome_updated/")
save(my_list,file = "summstat_sig/backpain_outcome_updated/backpain_outcome_harmonise_updated.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()



################################For bmi as outcome, no exposures#######################################


bmi = fread("bmi.txt.gz")
#bmi$A1 = toupper(bmi$A1)
#bmi$A2 = toupper(bmi$A2)

bmi$SNP = gsub("\\:.*", "", bmi$SNP)

bmi_sub_useful = bmi[,c(3,4,5,6,7,8,10)]

colnames(bmi_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")

bmi_sub_useful$Phenotype = "BMI"

ls = names(which(gcor[3,] != 0))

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



################################For sleepapno as outcome, no results#######################################


sleepapno = fread("sleepapno.gz")


sleepapno_sub_useful = sleepapno[,c(3,4,5,9,10,11)]

head(sleepapno_sub_useful)
colnames(sleepapno_sub_useful) = c("other_allele","effect_allele","SNP","beta","se","eaf")

sleepapno_sub_useful$samplesize = 375657

sleepapno_sub_useful$Phenotype = "Sleep apnea"

ls = names(which(gcor[5,] != 0))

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



################################For tobacco as outcome#######################################


tobacco = fread("tobacco_use.txt.gz")
#tobacco$A1 = toupper(tobacco$A1)
#tobacco$A2 = toupper(tobacco$A2)

tobacco_sub_useful = tobacco[,c(3,4,5,6,7,8,10)]
head(tobacco_sub_useful)
colnames(tobacco_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")

tobacco_sub_useful$Phenotype = "tobacco"

ls = names(which(gcor[6,] != 0))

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
save(my_list,file = "summstat_sig/tobacco_outcome_updated/tobacco_outcome_harmonise_updated.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()





################################For Urinary tract infection outcome#######################################

#urinary
urinary= fread("./urinary_tract_infection.gz")
head(urinary)
urinary_sub_useful = urinary[,c(3,4,5,9,10,11)]
head(urinary_sub_useful)

urinary_sub_useful$samplesize = 392427

colnames(urinary_sub_useful) = c("other_allele","effect_allele","SNP","beta","se","eaf","samplesize")

urinary_sub_useful$Phenotype = "urinary"



ls = names(which(gcor[7,] != 0))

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
save(my_list,file = "summstat_sig/urinary_outcome_updated/urinary_outcome_harmonise_updated.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()


################################For Hyperlipidemia as outcome, no results#######################################

hyperlipidemia = fread("Hyperlipidemia_format_noMHC.csv.gz")


hyperlipidemia_sub_useful = hyperlipidemia[,c(1,5,6,10,8,9,11)]
head(hyperlipidemia_sub_useful)

colnames(hyperlipidemia_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")

hyperlipidemia_sub_useful$Phenotype = "Hyperlipidemia"

ls = names(which(gcor[8,] != 0))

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
save(my_list,file = "summstat_sig/hyperlipidemia_outcome_update/hyperlipidemia_outcome_harmonise_updated.Rdata")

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

ls = names(which(gcor[9,] != 0))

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
save(my_list,file = "summstat_sig/IBS_outcome_updated/IBS_outcome_harmonise_updated.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()

################################For Symptoms mulitple systems as outcome#######################################
symptoms_nevous_system = fread("Symptoms_nevous_system_format_noMHC.csv.gz")


symptoms_nevous_system_sub_useful = symptoms_nevous_system[,c(1,5,6,10,8,9,11)]
head(symptoms_nevous_system_sub_useful)

colnames(symptoms_nevous_system_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")

symptoms_nevous_system_sub_useful$Phenotype = "Symptoms nevous system"

ls = names(which(gcor[10,] != 0))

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
dir.create("summstat_sig/symptoms_nevous_system_outcome_updated/")
save(my_list,file = "summstat_sig/symptoms_nevous_system_outcome_updated/symptoms_nevous_system_outcome_harmonise_updated.Rdata")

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

ls = names(which(gcor[11,] != 0))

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
save(my_list,file = "summstat_sig/T2D_outcome_updated/T2D_outcome_harmonise_updated.Rdata")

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

ls = names(which(gcor[12,] != 0))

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
dir.create("summstat_sig/urinary_incontinence_outcome_updated/")
save(my_list,file = "summstat_sig/urinary_incontinence_outcome_updated/urinary_incontinence_outcome_harmonise_updated.Rdata")

all_objects <- ls()
rm(list = setdiff(all_objects, "gcor"))
rm(all_objects)
gc()





