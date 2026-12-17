all_of_us_top1 = fread("dep_network_aou_1")
ukb_top1 = fread("dep_network_ukb_1")

# thred_aou = 0.1285216    #upper 5% of sig correlation with depression in all of us
# thred_ukb = 0.06554601   #upper 5% of sig correlation with depression in ukb


thred_aou = 0.1248841     #upper 1% of all sig correlation in all of us
thred_ukb = 0.07501239    #upper 1% of all sig correlation in ukb



all_of_us_top1_filtered = all_of_us_top1 %>% filter(correlation >= thred_aou)
ukb_top1_filtered = ukb_top1 %>% filter(correlation >= thred_ukb)


ref_phecode = fread("ref_icd10_phecode")

all_of_us_top1_filtered$phecode = round(ref_phecode$phecode[match(all_of_us_top1_filtered$Trait2,ref_phecode$description)],digits = 1)
ukb_top1_filtered$phecode = round(ref_phecode$phecode[match(ukb_top1_filtered$Trait2,ref_phecode$description)],digits = 1)



sort(intersect(all_of_us_top1_filtered$phecode,ukb_top1_filtered$phecode))
test_aou =all_of_us_top1_filtered %>% filter(phecode %in% sort(intersect(all_of_us_top1_filtered$phecode,ukb_top1_filtered$phecode)))
test_ukb =ukb_top1_filtered %>% filter(phecode %in% sort(intersect(all_of_us_top1_filtered$phecode,ukb_top1_filtered$phecode)))

test_aou = test_aou[!duplicated(test_aou$phecode)] %>% arrange(Trait2)
test_ukb = test_ukb[!duplicated(test_ukb$phecode)] %>% arrange(Trait2)


fwrite(test_aou,file = "dep_network_aou_updated_all",col.names = T,row.names = F,quote=F,sep="\t")

fwrite(test_ukb,file = "dep_network_ukb_updated_all",col.names = T,row.names = F,quote=F,sep="\t")






























