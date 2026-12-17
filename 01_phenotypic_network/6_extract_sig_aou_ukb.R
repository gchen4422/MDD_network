library(data.table)
library(ggplot2)
library(PheWAS)
library(dplyr)
library(igraph)



calculate_p_value <- function(r, N) {
  if (N <= 2) {
    stop("Sample size (N) must be greater than 2")
  }
  # Calculate the t statistic
  t_stat <- r * sqrt((N - 2) / (1 - r**2))
  # Degrees of freedom
  df <- N - 2
  1
  # Calculate the two-tailed p-value
  p_value <- 2 * pt(-abs(t_stat), df)
  return(p_value)
}

# Function to calculate r from p-value and sample size
calculate_r_from_p <- function(p_value, N) {
  # Degrees of freedom
  df <- N - 2
  # Calculate the t-statistic from the p-value
  t_stat <- qt(1 - p_value / 2, df)
  # Calculate the correlation coefficient r
  r <- t_stat / sqrt(t_stat**2 + df)
  return(r)
}



#Remove phecodes in the group: infectious diseases, pregnancy complications, injuries & poisonings
rm_phecode_name = pheinfo$description[which(pheinfo$groupnum %in% c(1,12,18))]
#Remove phecodes larger than 1000
ref = fread("ref_icd10_phecode")
rm_phecode = ref$description[ref$phecode >999]
rm_phecode_name = c(rm_phecode,rm_phecode_name,"")
#rm_phecode_name_aou = c(rm_phecode,rm_phecode_name,aou_index_filtered,"")
rm_phecode_name_aou = c(rm_phecode,rm_phecode_name,"")

head(rm_phecode_name)


##############################################################

                        #For AOU

##############################################################



load("cormat_uncombined_aou.Rdata")
#Check dimension, should be 1718*1718
dim(cormat)
#Change the matrix to an edge list
#Found out all the correlation with depression
cor_g <- graph_from_adjacency_matrix(cormat, mode='undirected', weighted = 'correlation')
cor_edge_list <- igraph::as_data_frame(cor_g, 'edges')
colnames(cor_edge_list) = c("Trait1","Trait2","correlation")


cor_edge_list = cor_edge_list %>% filter(correlation < 0.99)  

#Filter out the correlation with only depression
cor_edge_list_refine = cor_edge_list %>%  filter(!(Trait1 %in% rm_phecode_name_aou)) %>% filter(!(Trait2 %in% rm_phecode_name_aou))
length(unique(c(cor_edge_list_refine$Trait1,cor_edge_list_refine$Trait2)))
# 1,486

phecode = "Major depressive disorder"
extract_phe = cor_edge_list_refine[which(cor_edge_list_refine$Trait1 == phecode |cor_edge_list_refine$Trait2 == phecode ),]  %>% arrange(desc(correlation))
print(head(extract_phe))



#extract_phe = extract_phe %>% filter(Trait2 %in% aou_index_filtered$name)

##Plot the distribution of Pearson coefficient for depression
ggplot(extract_phe, aes(x = correlation)) +
  geom_density(fill = "blue", alpha = 0.5) + # Adds the density plot
  labs(title = "Density of Correlation for All of Us",
       x = "Pearson Correlation with Depression",
       y = "Density") +
  theme_minimal()

summary(extract_phe$correlation)









#Calculate p-value for All of Us
extract_phe$p_value = calculate_p_value(extract_phe$correlation,133899)


#Find p-value threshold for All of Us, with a original significance p-value 0.05
#We have 1486 phecodes in total, we calculating the correlation matrix, number of test is: (1485*1486)/2

# Calculate p-value threshold
p_thre = 0.05 / ((1485*1486)/2)

# Print the result
cat("P-value threshold for significance in All of Us is:", p_thre, "\n")

#Find corresponding value of r given the p-value threshold

r_thre = calculate_r_from_p(p_thre,133899)

cat("r threshold for significance in All of Us is:", r_thre, "\n")



##Plot the distribution of Pearson coefficient for depression
ggplot(extract_phe, aes(x = correlation)) +
  geom_density(fill = "blue", alpha = 0.5) + # Adds the density plot
  geom_vline(xintercept = r_thre, color = "red", linetype = "dashed", size = 1) + # Adds the vertical line
  geom_vline(xintercept = -r_thre, color = "red", linetype = "dashed", size = 1) + # Adds the first vertical line
  annotate("text", x = max(extract_phe$correlation) - 0.05, y = 20.8, 
           label = paste("r for p-value significance\nthreshold =", round(r_thre, 5)), 
           color = "red", hjust = 1, size = 4) + # Adds annotation on the side
  labs(title = "Density of Correlation for All of Us",
       x = "Pearson Correlation with Depression",
       y = "Density") +
  theme_minimal()



all_sig_correlation = cor_edge_list_refine%>% filter(correlation >= p_thre) %>% pull(correlation)
extract_phe_sig_correlation = extract_phe%>% filter(correlation >= p_thre) %>% pull(correlation)
sig_network_aou = extract_phe%>% filter(correlation >= p_thre)

cat("99% quantile in all significant correlation", quantile(all_sig_correlation,prob=1-1/100), "\n")


##############################################################

                            #For UKB

##############################################################


rm_phecode_name_ukb = c(rm_phecode,rm_phecode_name,"")
load("cormat_uncombined_ukb.Rdata")
#Check dimension, should be 1570*1570
dim(cormat)
#Change the matrix to an edge list
#Found out all the correlation with depression
cor_g <- graph_from_adjacency_matrix(cormat, mode='undirected', weighted = 'correlation')
cor_edge_list <- igraph::as_data_frame(cor_g, 'edges')
colnames(cor_edge_list) = c("Trait1","Trait2","correlation")


cor_edge_list = cor_edge_list %>% filter(correlation < 0.99)  

#Filter out the correlation with only depression
cor_edge_list_refine = cor_edge_list %>%  filter(!(Trait1 %in% rm_phecode_name_ukb)) %>% filter(!(Trait2 %in% rm_phecode_name_ukb))
length(unique(c(cor_edge_list_refine$Trait1,cor_edge_list_refine$Trait2)))
# [1] 1361

phecode = "Major depressive disorder"
extract_phe = cor_edge_list_refine[which(cor_edge_list_refine$Trait1 == phecode |cor_edge_list_refine$Trait2 == phecode ),]  %>% arrange(desc(correlation))
print(head(extract_phe))



##Plot the distribution of Pearson coefficient for depression
ggplot(extract_phe, aes(x = correlation)) +
  geom_density(fill = "blue", alpha = 0.5) + # Adds the density plot
  labs(title = "Density of Correlation for UKB",
       x = "Pearson Correlation with Depression",
       y = "Density") +
  theme_minimal()

summary(extract_phe$correlation)

#Calculate p-value for UKB
extract_phe$p_value = calculate_p_value(extract_phe$correlation,284460)


#Find p-value threshold for UKB, with a original significance p-value 0.05
#We have 1361 phecodes in total, we calculating the correlation matrix, number of test is: (1360* 1361) / 2
# Calculate p-value threshold
p_thre = 0.05 / ((1360 * 1361) / 2)
# Print the result
cat("P-value threshold for significance in UKB is:", p_thre, "\n")
#Find corresponding value of r given the p-value threshold
r_thre = calculate_r_from_p(p_thre,284460)
cat("r threshold for significance in UKB is:", r_thre, "\n")




all_sig_correlation = cor_edge_list_refine%>% filter(correlation >= p_thre) %>% pull(correlation)
extract_phe_sig_correlation = extract_phe%>% filter(correlation >= p_thre) %>% pull(correlation)
sig_network_ukb = extract_phe%>% filter(correlation >= p_thre)


cat("99% quantile in all significant correlation", quantile(all_sig_correlation,prob=1-1/100), "\n")


thred_aou = 0.1248841    #upper 1% of sig correlation in all of us 
thred_ukb = 0.0750123   #upper 1% of sig correlation in ukb 
  


ref_phecode = fread("ref_icd10_phecode")

sig_network_aou_sub1 = sig_network_aou %>% filter(Trait2 == "Major depressive disorder") %>% mutate(tmp = Trait1, Trait1 = Trait2, Trait2 = tmp) %>% select(-tmp)
sig_network_aou_sub2 = sig_network_aou %>% filter(Trait2 != "Major depressive disorder")
sig_network_aou <- 
  bind_rows(sig_network_aou_sub1, sig_network_aou_sub2) %>% 
  arrange(desc(correlation))



sig_network_ukb_sub1 = sig_network_ukb %>% filter(Trait2 == "Major depressive disorder") %>% mutate(tmp = Trait1, Trait1 = Trait2, Trait2 = tmp) %>% select(-tmp)
sig_network_ukb_sub2 = sig_network_ukb %>% filter(Trait2 != "Major depressive disorder")
sig_network_ukb <- 
  bind_rows(sig_network_ukb_sub1, sig_network_ukb_sub2) %>% 
  arrange(desc(correlation))

sig_network_aou$phecode = round(ref_phecode$phecode[match(sig_network_aou$Trait2,ref_phecode$description)],digits = 1)
sig_network_ukb$phecode = round(ref_phecode$phecode[match(sig_network_ukb$Trait2,ref_phecode$description)],digits = 1)

sig_network_aou = sig_network_aou %>% filter(correlation >= thred_aou)
sig_network_ukb = sig_network_ukb %>% filter(correlation >= thred_ukb)



sort(intersect(sig_network_aou$phecode,sig_network_ukb$phecode))
test_aou =sig_network_aou %>% filter(phecode %in% sort(intersect(sig_network_aou$phecode,sig_network_ukb$phecode)))
test_ukb =sig_network_ukb %>% filter(phecode %in% sort(intersect(sig_network_aou$phecode,sig_network_ukb$phecode)))

test_aou = test_aou[!duplicated(test_aou$phecode),] %>% arrange(Trait2)
test_ukb = test_ukb[!duplicated(test_ukb$phecode),] %>% arrange(Trait2)

fwrite(test_aou,file = "dep_network_aou_sig_all",col.names = T,row.names = F,quote=F,sep="\t")
fwrite(test_ukb,file = "dep_network_ukb_sig_all",col.names = T,row.names = F,quote=F,sep="\t")

