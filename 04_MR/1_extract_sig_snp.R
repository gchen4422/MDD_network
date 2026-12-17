library(TwoSampleMR)
library(tidyverse)
library(data.table)

#abpain
ab = fread("abdominal_pain.txt.gz")

ab_sub = ab[ab$p < 5e-8,]

ab_sub_useful = ab_sub[,c(2,4,5,6,8,9,12)]

colnames(ab_sub_useful) = c("SNP","other_allele","effect_allele","eaf","beta","se","samplesize")

ab_sub_useful$Phenotype = "Abpain"

fwrite(ab_sub_useful,file = "summstat_sig/abpain_sig",col.names = T,row.names = F,quote=F,sep="\t")


#t2d_fm = format_data(ab_sub_useful,type = "exposure")

#alcoholism

alcohol = fread("alcoholism.txt.gz")

alcohol_sub_useful = alcohol_sub[,c(3,4,5,6,9,10,11)]

colnames(alcohol_sub_useful) = c("SNP","other_allele","effect_allele","eaf","beta","se","samplesize")

alcohol_sub_useful$Phenotype = "Alcoholism"

fwrite(alcohol_sub_useful,file = "summstat_sig/alcohol_sig",col.names = T,row.names = F,quote=F,sep="\t")

t2d_fm = format_data(alcohol_sub_useful,type = "exposure")


#anemia
anemia = fread("anemia.gz")

anemia_sub = anemia[anemia$pval < 5e-8,]

anemia_sub_useful = anemia_sub[,c(3,4,5,9,10)]

colnames(anemia_sub_useful) = c("other_allele","effect_allele","SNP","beta","se")

anemia_sub_useful$Phenotype = "anemia"

anemia_sub_useful$samplesize = 375919

fwrite(anemia_sub_useful,file = "summstat_sig/anemia_sig",col.names = T,row.names = F,quote=F,sep="\t")


t2d_fm = format_data(anemia_sub_useful,type = "exposure")

#anxiety
anxiety = fread("anxiety_disorders.gz")

anxiety_sub = anxiety[anxiety$P < 5e-8,]

anxiety_sub_useful = anxiety_sub[,c(3,4,5,7,9)]

anxiety_sub_useful$OR = log(anxiety_sub_useful$OR)

anxiety_sub_useful$samplesize = 475216

colnames(anxiety_sub_useful)[1:5] = c("SNP","effect_allele","other_allele","P","beta")

anxiety_sub_useful$Phenotype = "anxiety"

anxiety_sub_useful$se = abs(anxiety_sub_useful$beta/qnorm(anxiety_sub_useful$P/2, lower.tail = F))

fwrite(anxiety_sub_useful,file = "summstat_sig/anxiety_sig",col.names = T,row.names = F,quote=F,sep="\t")


t2d_fm = format_data(anxiety_sub_useful,type = "exposure")

#astma
astma = fread("asthma.txt")

astma_sub = astma[astma$European_ancestry_pval_fix < 5e-8,]

astma_sub_useful = astma_sub[,c(2,4,5,15,16)]

colnames(astma_sub_useful) = c("SNP","other_allele","effect_allele","beta","se")

astma_sub_useful$samplesize = 127699

astma_sub_useful$Phenotype = "Asthma"


fwrite(astma_sub_useful,file = "summstat_sig/astma_sig",col.names = T,row.names = F,quote=F,sep="\t")


t2d_fm = format_data(astma_sub_useful,type = "exposure")

#backpain

back = fread("backpain.gz")

back_sub = back[back$p < 5e-8,]

back_sub_useful = back_sub[,c(2,4,5,6,10,11,17)]

colnames(back_sub_useful) = c("SNP","other_allele","effect_allele","eaf","beta","se","samplesize")

back_sub_useful$Phenotype = "Backpain"

fwrite(back_sub_useful,file = "summstat_sig/backpain_sig",col.names = T,row.names = F,quote=F,sep="\t")

#bipolar!!!!!!!!!!!!!!!!check again
bipolar = fread("bipolar.gz")

bipolar_sub = bipolar[bipolar$p < 5e-8,]

bipolar_sub_useful = bipolar_sub[,c(2,4,5,6,8,9,12)]

colnames(bipolar_sub_useful) = c("SNP","other_allele","effect_allele","eaf","beta","se","samplesize")

bipolar_sub_useful$Phenotype = "bipolarpain"

fwrite(bipolar_sub_useful,file = "summstat_sig/bipolarpain_sig",col.names = T,row.names = F,quote=F,sep="\t")

#bmi
bmi = fread("bmi.txt.gz")

bmi_sub = bmi[bmi$P < 5e-8,]

bmi_sub$SNP = gsub("\\:.*", "", bmi_sub$SNP)

bmi_sub_useful = bmi_sub[,c(3,4,5,6,7,8,10)]

colnames(bmi_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")

bmi_sub_useful$Phenotype = "BMI"

fwrite(bmi_sub_useful,file = "summstat_sig/bmipain_sig",col.names = T,row.names = F,quote=F,sep="\t")

#chest
chest = fread("chest_pain.txt.gz")

chest_sub = chest[chest$P < 5e-8,]

chest_sub_useful = chest_sub[,c(16,4,13,14,7,8,6)]

chest_sub_useful$OR = log(chest_sub_useful$OR)

colnames(chest_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")

chest_sub_useful$Phenotype = "Chestpain"

fwrite(chest_sub_useful,file = "summstat_sig/chestpain_sig",col.names = T,row.names = F,quote=F,sep="\t")

#chronic
chronic = fread("chronic_airway_obstruction.txt.gz")

chronic_sub = chronic[chronic$P < 5e-8,]

chronic_sub_useful = chronic_sub[,c(1,4,5,6,7,8,9)]

head(chronic_sub_useful)

colnames(chronic_sub_useful) = c("SNP","effect_allele","other_allele","samplesize","eaf","beta","se")

chronic_sub_useful$Phenotype = "Chronic airway obstruction"


fwrite(chronic_sub_useful,file = "summstat_sig/chronicpain_sig",col.names = T,row.names = F,quote=F,sep="\t")

#constipation
constipation = fread("constipation.tsv.gz")

constipation_sub = constipation[constipation$p_value < 5e-8,]

constipation_sub_useful = constipation_sub[,c(1,5,6,7,8,9)]

head(constipation_sub_useful)

constipation_sub_useful$samplesize = 167875

colnames(constipation_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")

constipation_sub_useful$Phenotype = "Constipation"

fwrite(constipation_sub_useful,file = "summstat_sig/constipationpain_sig",col.names = T,row.names = F,quote=F,sep="\t")

#depression
depression = fread("depression.txt")

depression_sub = depression[depression$P < 5e-7,]

depression_sub_useful = depression_sub

head(depression_sub_useful)


colnames(depression_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","pval")

depression_sub_useful$samplesize = 500199

depression_sub_useful$Phenotype = "Depression"

fwrite(depression_sub_useful,file = "summstat_sig/depression_sig",col.names = T,row.names = F,quote=F,sep="\t")

#fibromyalgia
fibromyalgia = fread("fibromyalgia.gz")

fibromyalgia_sub = fibromyalgia[fibromyalgia$pval < 5e-8,]

fibromyalgia_sub_useful = fibromyalgia_sub[,c(3,4,5,9,10)]

head(fibromyalgia_sub_useful)


colnames(fibromyalgia_sub_useful) = c("SNP","other_allele","effect_allele","eaf","beta","se","samplesize")

fibromyalgia_sub_useful$Phenotype = "fibromyalgiapain"

fwrite(fibromyalgia_sub_useful,file = "summstat_sig/fibromyalgiapain_sig",col.names = T,row.names = F,quote=F,sep="\t")

#GERD
GERD = fread("GERD.gz")

GERD_sub = GERD[GERD$`P-value` < 5e-7,]

GERD_sub_useful = GERD_sub[,c(1,2,3,4,5)]

head(GERD_sub_useful)


colnames(GERD_sub_useful) = c("SNP","effect_allele","other_allele","beta","se")

GERD_sub_useful$Phenotype = "GERD"

GERD_sub_useful$samplesize = 385276

GERD_sub_useful$effect_allele = toupper(GERD_sub_useful$effect_allele)
GERD_sub_useful$other_allele = toupper(GERD_sub_useful$other_allele)


fwrite(GERD_sub_useful,file = "summstat_sig/GERD_sig",col.names = T,row.names = F,quote=F,sep="\t")

#headache
headache = fread("headache.gz")

headache$pval = 10^(-(headache$`headache2_f6159-log10p`))

headache_sub = headache[headache$pval < 5e-8,]

headache_sub_useful = headache_sub[,c(2,4,5,6,8,9)]

head(headache_sub_useful)


colnames(headache_sub_useful) = c("SNP","other_allele","effect_allele","eaf","beta","se")

headache_sub_useful$samplesize = 224073

headache_sub_useful$Phenotype = "Headache"

fwrite(headache_sub_useful,file = "summstat_sig/headachepain_sig",col.names = T,row.names = F,quote=F,sep="\t")


chest = fread("summstat_sig/chestpain_sig")
chest$beta = log(chest$beta)

fwrite(chest,file = "summstat_sig/chestpain_sig",col.names = T,row.names = F,quote=F,sep="\t")


dep = fread("summstat_sig/depression_sig")

dep$effect_allele = toupper(dep$effect_allele)
dep$other_allele = toupper(dep$other_allele)

fwrite(dep,file = "summstat_sig/depression_sig",col.names = T,row.names = F,quote=F,sep="\t")




#mental
mental = fread("mental_status.gz")

mental_sub = mental[mental$pval < 5e-8,]

mental_sub_useful = mental_sub[,c(3,4,5,9,10,11)]

colnames(mental_sub_useful) = c("other_allele","effect_allele","SNP","beta","se","eaf")

mental_sub_useful$samplesize = 360321

mental_sub_useful$Phenotype = "Mental status"

fwrite(mental_sub_useful,file = "summstat_sig/mental_sig",col.names = T,row.names = F,quote=F,sep="\t")


#sleepapno
sleepapno = fread("sleepapno.gz")

sleepapno_sub = sleepapno[sleepapno$pval < 5e-8,]

sleepapno_sub_useful = sleepapno_sub[,c(3,4,5,9,10,11)]

colnames(sleepapno_sub_useful) = c("other_allele","effect_allele","SNP","beta","se","eaf")

sleepapno_sub_useful$samplesize = 375657

sleepapno_sub_useful$Phenotype = "Sleep apnea"

fwrite(sleepapno_sub_useful,file = "summstat_sig/sleepapno_sig",col.names = T,row.names = F,quote=F,sep="\t")


#vomitting
vomitting = fread("vomitting.gz")

vomitting_sub = vomitting[vomitting$pval < 5e-8,]

vomitting_sub_useful = vomitting_sub[,c(3,4,5,9,10,11)]

colnames(vomitting_sub_useful) = c("other_allele","effect_allele","SNP","beta","se","eaf")

vomitting_sub_useful$samplesize = 182260

vomitting_sub_useful$Phenotype = "Vomitting"

fwrite(vomitting_sub_useful,file = "summstat_sig/vomitting_sig",col.names = T,row.names = F,quote=F,sep="\t")

#spondylosis
spondylosis = fread("spondylosis.gz")

spondylosis = fread("summstat_sig/spondylosis_sig")

spondylosis$samplesize = 290856

spondylosis_sub = spondylosis[spondylosis$pval < 5e-8,]

spondylosis_sub_useful = spondylosis_sub[,c(3,4,5,9,10,11)]

colnames(spondylosis_sub_useful) = c("other_allele","effect_allele","SNP","beta","se","eaf")

spondylosis_sub_useful$samplesize = 290856

spondylosis_sub_useful$Phenotype = "Spondylosis"

fwrite(spondylosis_sub_useful,file = "summstat_sig/spondylosis_sig",col.names = T,row.names = F,quote=F,sep="\t")

fwrite(spondylosis,file = "summstat_sig/spondylosis_sig",col.names = T,row.names = F,quote=F,sep="\t")



#vomitting_relatedorders
vomitting = fread("../vomitting.gz")

vomitting_sub = vomitting[vomitting$pval < 5e-8,]

vomitting_sub_useful = vomitting_sub[,c(3,4,5,9,10)]

vomitting_sub_useful$samplesize = 182260

colnames(vomitting_sub_useful) = c("other_allele","effect_allele","SNP","beta","se","samplesize","Phenotype")

vomitting_sub_useful$Phenotype = "vomitting"

t2d_fm = format_data(vomitting_sub_useful,type = "exposure")

fwrite(vomitting_sub_useful,file = "../MR-analysis/vomitting_sig",col.names = T,row.names = F,quote=F,sep="\t")


t2d_fm = format_data(vomitting_sub_useful,type = "exposure")

#urinary_relatedorders, no sig snp for 5e-8
urinary = fread("../urinary_tract_infection.tsv.gz")

urinary_sub = urinary[urinary$pval < 5e-8,]

urinary_sub_useful = urinary_sub[,c(3,4,5,9,10)]

urinary_sub_useful$samplesize = 182260


#tobacco_relatedorders
tobacco = fread("../tobacco_use.txt.gz")

tobacco_sub = tobacco[tobacco$P < 5e-8,]

tobacco_sub_useful = tobacco_sub[,c(3,4,5,6,7,8,10)]

tobacco_sub_useful$samplesize = 182260

colnames(tobacco_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")

tobacco_sub_useful$Phenotype = "Tobacco"

fwrite(tobacco_sub_useful,file = "../MR-analysis/tobacco_sig",col.names = T,row.names = F,quote=F,sep="\t")


t2d_fm = format_data(tobacco_sub_useful,type = "exposure")

#suicide_relatedorders
suicide = fread("../suicide_attempt.EUR.sumstats.MACfilt.txt")

suicide_sub = suicide[suicide$P < 5e-8,]

suicide_sub_useful = suicide_sub[,c(16,4,13,14,7,8,6)]

suicide_sub_useful$samplesize = 182260

head(suicide_sub_useful)

colnames(suicide_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")

suicide_sub_useful$Phenotype = "Suicide"

fwrite(suicide_sub_useful,file = "../MR-analysis/suicide_sig",col.names = T,row.names = F,quote=F,sep="\t")


t2d_fm = format_data(suicide_sub_useful,type = "exposure")

#spondylosis
spondylosis = fread("../spondylosis.gz")

spondylosis_sub = spondylosis[spondylosis$pval < 5e-8,]

spondylosis_sub_useful = spondylosis_sub[,c(3,4,5,9,10)]

spondylosis_sub_useful$samplesize = 290856

colnames(spondylosis_sub_useful) = c("other_allele","effect_allele","SNP","beta","se","samplesize")

spondylosis_sub_useful$Phenotype = "Spondylosis"

fwrite(spondylosis_sub_useful,file = "../MR-analysis/spondylosis_sig",col.names = T,row.names = F,quote=F,sep="\t")


t2d_fm = format_data(spondylosis_sub_useful,type = "exposure")

#sleepapno_relatedorders
sleepapno = fread("../sleepapno.gz")

sleepapno_sub = sleepapno[sleepapno$pval < 5e-8,]

sleepapno_sub_useful = sleepapno_sub[,c(3,4,5,9,10)]

sleepapno_sub_useful$samplesize = 375657

colnames(sleepapno_sub_useful) = c("other_allele","effect_allele","SNP","beta","se","samplesize")

sleepapno_sub_useful$Phenotype = "Sleepapno"

fwrite(sleepapno_sub_useful,file = "../MR-analysis/sleepapno_sig",col.names = T,row.names = F,quote=F,sep="\t")


t2d_fm = format_data(sleepapno_sub_useful,type = "exposure")


#panic_relatedorders no
panic = fread("../panic_disorder.vcf.tsv.gz")

panic_sub = panic[panic$PVAL < 5e-8,]

panic_sub_useful = panic_sub[,c(3,4,5,9,10)]

panic_sub_useful$samplesize = 182260

colnames(panic_sub_useful) = c("other_allele","effect_allele","SNP","beta","se","samplesize","Phenotype")

panic_sub_useful$Phenotype = "panic"

fwrite(panic_sub_useful,file = "../MR-analysis/panic_sig",col.names = T,row.names = F,quote=F,sep="\t")

#osteoarthrosis_relatedorders
osteoarthrosis = fread("osteoarthrosis.txt.gz")

osteoarthrosis_sub = osteoarthrosis[osteoarthrosis$pval < 5e-8,]

osteoarthrosis_sub_useful = osteoarthrosis_sub[,c(3,4,5,9,10)]

osteoarthrosis_sub_useful$samplesize = 182260

colnames(osteoarthrosis_sub_useful) = c("other_allele","effect_allele","SNP","beta","se","samplesize","Phenotype")

osteoarthrosis_sub_useful$Phenotype = "osteoarthrosis"

fwrite(osteoarthrosis_sub_useful,file = "/MR-analysis/osteoarthrosis_sig",col.names = T,row.names = F,quote=F,sep="\t")

#mental
mental = fread("../mental_status.gz")

mental_sub = mental[mental$pval < 5e-8,]

mental_sub_useful = mental_sub[,c(3,4,5,9,10)]

head(mental_sub_useful)

mental_sub_useful$samplesize = 360321

colnames(mental_sub_useful) = c("other_allele","effect_allele","SNP","beta","se","samplesize")

mental_sub_useful$Phenotype = "Mental status"

fwrite(mental_sub_useful,file = "../MR-analysis/mental_sig",col.names = T,row.names = F,quote=F,sep="\t")

#hypovolemia_relatedorders
hypovolemia = fread("../hypovolemia.gz")

hypovolemia_sub = hypovolemia[hypovolemia$pval < 5e-8,]

hypovolemia_sub_useful = hypovolemia_sub[,c(3,4,5,9,10)]

hypovolemia_sub_useful$samplesize = 182260

colnames(hypovolemia_sub_useful) = c("other_allele","effect_allele","SNP","beta","se","samplesize","Phenotype")

hypovolemia_sub_useful$Phenotype = "hypovolemia"

fwrite(hypovolemia_sub_useful,file = "../MR-analysis/hypovolemia_sig",col.names = T,row.names = F,quote=F,sep="\t")


#alcoholism

alcohol = fread("alcohol_related_disorders.txt.gz")

alcohol_sub = alcohol[alcohol$p_T < 5e-8]

alcohol_sub_useful = alcohol_sub[,c(2,3,4,6,7,15)]

colnames(alcohol_sub_useful) = c("SNP","other_allele","effect_allele","beta","se","samplesize")

alcohol_sub_useful$Phenotype = "Alcohol_dis"

fwrite(alcohol_sub_useful,file = "summstat_sig/alcohol_dis_sig",col.names = T,row.names = F,quote=F,sep="\t")



#depression -- updated
depression = fread("depression_pgc_format_eaf.csv")

depression_sub = depression[depression$P < 5e-8,]%>% mutate(samplesize = NCASE + NCONTROL)  %>% select(c(1,5:6,15,9,10,16)) 

depression_sub_useful = depression_sub

head(depression_sub_useful)


colnames(depression_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")

#depression_sub_useful$samplesize = 500199

depression_sub_useful$Phenotype = "Depression"

fwrite(depression_sub_useful,file = "summstat_sig/depression_sig",col.names = T,row.names = F,quote=F,sep="\t")






#Type 2 diabetes -- updated
T2D = fread("T2D_format_noMHC.csv.gz")

T2D_sub = T2D[T2D$P < 5e-8,]  %>% select(c(1,5:6,11,9,10,7)) 

T2D_sub_useful = T2D_sub

head(T2D_sub_useful)


colnames(T2D_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")


T2D_sub_useful$Phenotype = "T2D"

fwrite(T2D_sub_useful,file = "summstat_sig/T2D_sig",col.names = T,row.names = F,quote=F,sep="\t")

#Urinary incontinence -- updated

urinary_incontinence = fread("Urinary_incontinence_format_noMHC.csv.gz")

urinary_incontinence_sub = urinary_incontinence[urinary_incontinence$P < 5e-8,]  %>% select(c("SNP","A1","A2","FRQ","BETA","SE","N")) 

urinary_incontinence_sub_useful = urinary_incontinence_sub

head(urinary_incontinence_sub_useful)


colnames(urinary_incontinence_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")


urinary_incontinence_sub_useful$Phenotype = "urinary_incontinence"

head(urinary_incontinence_sub_useful)


fwrite(urinary_incontinence_sub_useful,file = "summstat_sig/urinary_incontinence_sig",col.names = T,row.names = F,quote=F,sep="\t")
rm(list = ls())



#Symptoms involving nervous and musculoskeletal systems -- updated


symptoms_nevous_system = fread("Symptoms_nevous_system_format_noMHC.csv.gz")

symptoms_nevous_system_sub = symptoms_nevous_system[symptoms_nevous_system$P < 5e-8,]  %>% select(c("SNP","A1","A2","FRQ","BETA","SE","N")) 

symptoms_nevous_system_sub_useful = symptoms_nevous_system_sub

head(symptoms_nevous_system_sub_useful)


colnames(symptoms_nevous_system_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")


symptoms_nevous_system_sub_useful$Phenotype = "symptoms_nevous_system"

head(symptoms_nevous_system_sub_useful)


fwrite(symptoms_nevous_system_sub_useful,file = "summstat_sig/symptoms_nevous_system_sig",col.names = T,row.names = F,quote=F,sep="\t")
rm(list = ls())




#Acute renal failure -- updated

acute_renal_failure = fread("Acute_renal_failure_format_noMHC.csv.gz")

acute_renal_failure_sub = acute_renal_failure[acute_renal_failure$PVAL  < 5e-8,]  %>% select(c("SNP","A1","A2","FRQ","BETA","SE","N")) 

acute_renal_failure_sub_useful = acute_renal_failure_sub

head(acute_renal_failure_sub_useful)


colnames(acute_renal_failure_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")


acute_renal_failure_sub_useful$Phenotype = "acute_renal_failure"

head(acute_renal_failure_sub_useful)


fwrite(acute_renal_failure_sub_useful,file = "summstat_sig/acute_renal_failure_sig",col.names = T,row.names = F,quote=F,sep="\t")
rm(list = ls())




#Essential hypertension -- updated

essential_hypertension = fread("Essential_hypertension_format_noMHC.csv.gz")

essential_hypertension_sub = essential_hypertension[essential_hypertension$P < 5e-8,]  %>% select(c("SNP","A1","A2","FRQ","BETA","SE","N")) 

essential_hypertension_sub_useful = essential_hypertension_sub

head(essential_hypertension_sub_useful)


colnames(essential_hypertension_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")


essential_hypertension_sub_useful$Phenotype = "essential_hypertension"

fwrite(essential_hypertension_sub_useful,file = "summstat_sig/essential_hypertension_sig",col.names = T,row.names = F,quote=F,sep="\t")
rm(list = ls())




#Hyperlipidemia -- updated

hyperlipidemia = fread("hyperlipidemia_format_noMHC.csv.gz")

hyperlipidemia_sub = hyperlipidemia[hyperlipidemia$P < 5e-8,]  %>% select(c("SNP","A1","A2","FRQ","BETA","SE","N")) 

hyperlipidemia_sub_useful = hyperlipidemia_sub

head(hyperlipidemia_sub_useful)


colnames(hyperlipidemia_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")


hyperlipidemia_sub_useful$Phenotype = "hyperlipidemia"

fwrite(hyperlipidemia_sub_useful,file = "summstat_sig/hyperlipidemia_sig",col.names = T,row.names = F,quote=F,sep="\t")
rm(list = ls())




#Irritable Bowel Syndrome -- updated

IBS = fread("IBS_format_noMHC.csv.gz")

IBS_sub = IBS[IBS$P < 5e-8,]  %>% select(c("SNP","A1","A2","FRQ","BETA","SE","N")) 

IBS_sub_useful = IBS_sub

head(IBS_sub_useful)


colnames(IBS_sub_useful) = c("SNP","effect_allele","other_allele","eaf","beta","se","samplesize")


IBS_sub_useful$Phenotype = "IBS"

fwrite(IBS_sub_useful,file = "summstat_sig/IBS_sig",col.names = T,row.names = F,quote=F,sep="\t")
rm(list = ls())

