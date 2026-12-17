library(corrplot)
library(igraph)


#add phecode numbers
ref = fread("ref_icd10_phecode")
dep_aou = fread("dep_network_aou_0.5")
dep_ukb = fread("dep_network_ukb_0.5")

idx_aou = match(dep_aou$Trait2,ref$description)
idx_ukb = match(dep_ukb$Trait2,ref$description)

dep_aou$phecode = ref$phecode[idx_aou]
dep_ukb$phecode = ref$phecode[idx_ukb]

dep_aou$source = "aou"
dep_ukb$source = "ukb"

dep_network = rbind(dep_aou,dep_ukb)

test = dep_network %>% distinct(Trait1,Trait2,phecode, .keep_all=TRUE)
#Find common diseases found in both ukb and aou, up to a parent phecode
dep_network_common = dep_network[dep_network$Trait2 %in% intersect(dep_aou$Trait2,dep_ukb$Trait2)]

vec1 = dep_network[dep_network$phecode %in% c(297.1,297.2),]
dep_network_common = rbind(dep_network_common,vec1) %>% arrange(source)

fwrite(dep_network_common %>% arrange(Trait2) %>% filter(source == "aou"),file = "aou_dep_phecode_common.csv",col.names = T,row.names = F,quote=F,sep=",")
fwrite(dep_network_common %>% arrange(Trait2) %>% filter(source == "ukb") ,file = "ukb_dep_phecode_common.csv",col.names = T,row.names = F,quote=F,sep=",")




#Plot network for the common phecodes between ukb and aou

#plot(network,rescale=T,vertex.size=7,margin = 0.1,layout=layout.circle)
#plot(network,vertex.size=5,margin = 0.001,vertex.label.dist=1)



load("cormat_uncombined_aou.Rdata")
cormat_aou_sub = cormat[rownames(cormat) %in% c("Major depressive disorder",dep_network_common$Trait2[dep_network_common$source == "aou"]),colnames(cormat) %in% c("Major depressive disorder",dep_network_common$Trait2[dep_network_common$source == "aou"])]
diag(cormat_aou_sub)=0
cormat_aou_sub[cormat_aou_sub < 0.1447027] = 0
cor_aou <- graph_from_adjacency_matrix(cormat_aou_sub, mode='undirected', weighted = 'correlation')
##plot network##
plot(cor_aou,rescale=T,vertex.size=7,margin = 0.1)
##plot correlation matrix##

colnames(cormat_aou_sub)[15] = rownames(cormat_aou_sub)[15] = "Panic disorder"

corrplot(cormat_aou_sub, method = 'square',diag = F,order = 'AOE', tl.cex = 1)



load("cormat_uncombined_ukb.Rdata")

cormat_ukb_sub = cormat[rownames(cormat) %in% c("Major depressive disorder",dep_network_common$Trait2[dep_network_common$source == "ukb"]),colnames(cormat) %in% c("Major depressive disorder",dep_network_common$Trait2[dep_network_common$source == "ukb"])]
diag(cormat_ukb_sub)=0
cormat_ukb_sub[cormat_ukb_sub < 0.07619220] = 0
cor_ukb <- graph_from_adjacency_matrix(cormat_ukb_sub, mode='undirected', weighted = 'correlation')
##plot network##
plot(cor_ukb,rescale=T,vertex.size=15)



corrplot(cormat_ukb_sub, method = 'square',diag = F,order = 'hclust', tl.cex = 0.8)

#cormat_ukb_sub = cormat[rownames(cormat) %in% c("Major depressive disorder",dep_ukb$Trait2),colnames(cormat) %in% c("Major depressive disorder",dep_ukb$Trait2)]
#diag(cormat_ukb_sub)=0
#cormat_ukb_sub[cormat_ukb_sub < 0.07619220] = 0
#cor_ukb <- graph_from_adjacency_matrix(cormat_ukb_sub, mode='undirected', weighted = 'correlation')
##plot network##
#plot(cor_ukb,rescale=T,vertex.size=15)

#colnames(cormat_ukb_sub) = rownames(cormat_ukb_sub) = gsub("\\ .*", "", colnames(cormat_ukb_sub))

#colnames(cormat_ukb_sub)[5] = rownames(cormat_ukb_sub)[5] = "DEP"
#colnames(cormat_ukb_sub)[6] = rownames(cormat_ukb_sub)[6]="Agorophobia"

#corrplot(cormat_ukb_sub, method = 'square',diag = F,order = 'AOE', tl.cex = 1.1)










