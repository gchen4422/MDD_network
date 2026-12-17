library(igraph)


#Remove phecodes in the group: infectious diseases, pregnancy complications, injuries & poisonings
rm_phecode_name = pheinfo$description[which(pheinfo$groupnum %in% c(1,12,18))]
#Remove phecodes larger than 1000
ref = fread("ref_icd10_phecode")
rm_phecode = ref$description[ref$phecode >999]

rm_phecode_name = c(rm_phecode,rm_phecode_name,"")
###extract network from AoU###
#dep = sort(cormat["296.22",],decreasing = T)
#dep = as.data.frame(sort(cormat["296.22",],decreasing = T))
#dep$name = rownames(dep) 
#test = as.data.frame(t(check))
#check  = test %>% select(!contains("Poisoning"))
#test = as.data.frame(t(check))

load("cormat_uncombined_aou.Rdata")
colnames(cormat)


names <- setdiff(colnames(cormat), rm_phecode_name)
ids = match(names,ref$description)
phecodes = ref$phecode[ids]
sum(phecodes %% 1 == 0,na.rm = T)
sum(phecodes %% 1 != 0,na.rm = T)


cor_g <- graph_from_adjacency_matrix(cormat, mode='undirected', weighted = 'correlation')
cor_edge_list <- as_data_frame(cor_g, 'edges')
colnames(cor_edge_list) = c("Trait1","Trait2","correlation")


#write.table(cor_edge_list,file = "dep_network",quote = FALSE, row.names=F, col.names = T, sep = "\t")
#top_net = function(phecode,input,percent){
#  phenetwork = fread(input, header = T, sep = "\t")
#  extract_phe = phenetwork[which(phenetwork$Trait1 == paste0("ph",phecode) |phenetwork$Trait2 == paste0("ph",phecode) ),]
#  top_network = extract_phe[extract_phe$CosTheta > quantile(extract_phe$CosTheta,prob=1-percent/100),]
#  #top_network = phenetwork[phenetwork$CosTheta > quantile(phenetwork$CosTheta,prob=1-10/100),]
#  #extract = top_network[which(top_network$Trait1 == "ph1090" |top_network$Trait2 == "ph1090" ),]
#  return(top_network)
#}

cor_edge_list$correlation = abs(cor_edge_list$correlation)
cor_edge_list = cor_edge_list %>% filter(correlation < 0.9)  %>% filter(correlation > 1e-5)
cor_edge_list_refine = cor_edge_list %>%  filter(!(Trait1 %in% rm_phecode_name)) %>% filter(!(Trait2 %in% rm_phecode_name))
top_network = cor_edge_list_refine[cor_edge_list_refine$correlation > quantile(cor_edge_list_refine$correlation,prob=1-0.5/100),]
phecode = "Major depressive disorder"

extract_phe = top_network[which(top_network$Trait1 == phecode |top_network$Trait2 == phecode ),]
extract_phe_re = extract_phe %>% filter(Trait1 != phecode ) %>% select(Trait2,Trait1,correlation)
colnames(extract_phe_re) = c("Trait1","Trait2","correlation")
extract_phe_sub = extract_phe %>% filter(Trait1 == phecode)
extract_phe_tidy = rbind(extract_phe_re,extract_phe_sub) %>% arrange(desc(correlation))
fwrite(extract_phe_tidy,file = "dep_network_aou_1_ncase100",col.names = T,row.names = F,quote=F,sep="\t")
save(top_network,file = paste0("top_network_aou_0.5.Rdata") )



###extract network from ukbb###
load("cormat_uncombined_ukb.Rdata")
cor_g <- graph_from_adjacency_matrix(cormat, mode='undirected', weighted = 'correlation')
cor_edge_list <- as_data_frame(cor_g, 'edges')
colnames(cor_edge_list) = c("Trait1","Trait2","correlation")


cor_edge_list$correlation = abs(cor_edge_list$correlation)
cor_edge_list = cor_edge_list %>% filter(correlation < 0.9)  %>% filter(correlation > 1e-5)
cor_edge_list_refine = cor_edge_list %>%  filter(!(Trait1 %in% rm_phecode_name)) %>% filter(!(Trait2 %in% rm_phecode_name))
top_network = cor_edge_list_refine[cor_edge_list_refine$correlation > quantile(cor_edge_list_refine$correlation,prob=1-5/100),]
phecode = "Major depressive disorder"

extract_phe = top_network[which(top_network$Trait1 == phecode |top_network$Trait2 == phecode ),]
extract_phe_re = extract_phe %>% filter(Trait1 != phecode ) %>% select(Trait2,Trait1,correlation)
colnames(extract_phe_re) = c("Trait1","Trait2","correlation")
extract_phe_sub = extract_phe %>% filter(Trait1 == phecode)
extract_phe_tidy = rbind(extract_phe_re,extract_phe_sub) %>% arrange(desc(correlation))
fwrite(extract_phe_tidy,file = "dep_network_ukb_1_ncase100",col.names = T,row.names = F,quote=F,sep="\t")
save(top_network,file = paste0("top_network_ukb_0.5.Rdata") )


fwrite(extract_phe_tidy,file = "dep_network_ukb_5",col.names = T,row.names = F,quote=F,sep="\t")





