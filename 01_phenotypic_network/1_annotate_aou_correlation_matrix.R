library(data.table)
library(tidyverse)

load("cormat_uncombined_aou.Rdata")

icd = fread("../phecode_icd9_rolled.csv")


id = match(colnames(cormat),as.character(icd$PheCode))

which(is.na(id) == T)

names = icd$Phenotype[id]

icd_add = fread("../Phecode_map_v1_2_icd10cm_beta.csv")

colnames(cormat)[which(is.na(id))]

id_add = match(colnames(cormat)[which(is.na(id))], icd_add$phecode)

names[which(is.na(names))] = icd_add$phecode_str[id_add]

colnames(cormat) = rownames(cormat) = names

save(cormat,file = paste0("cormat_uncombined_aou.Rdata") )
