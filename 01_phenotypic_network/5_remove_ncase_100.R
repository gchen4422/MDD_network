library(data.table)
library(ggplot2)
library(PheWAS)
library(dplyr)
library(igraph)


load("cormat_uncombined_aou.Rdata")
ref_part1 = fread("All_by_All_phenotypes_excluded.csv") %>% filter(ancestry == "eur") %>% filter(category == "phecode")
ref_part2 = fread("All_by_All_phenotypes_included.csv")%>% filter(ancestry == "eur") %>% filter(category == "phecode") %>% select(1:9)
ref = rbind(ref_part2,ref_part1) %>% arrange(phenoname)
ref_phecode = fread("ref_icd10_phecode")


aou_index = data.frame(name = colnames(cormat),phecode = ref_phecode$phecode[match(colnames(cormat),ref_phecode$description)],ncase = ref$n_cases[match(colnames(cormat),ref$description)]) %>% drop_na(ncase)
hist(aou_index$ncase) 
aou_index_filtered = aou_index %>% filter(ncase < 100) %>% pull(name)
 
  
# Plot density of aou_index$ncase
density_plot <- ggplot(aou_index, aes(x = ncase)) +
  geom_density(fill = "steelblue", color = "black", alpha = 0.8) +
  labs(
    title = "Density Plot of Cases in All of Us",
    x     = "Number of Cases",
    y     = "Density"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(hjust = 0.5, face = "bold", size = 16),
    axis.title       = element_text(face = "bold")
  ) +
  scale_x_continuous(breaks = scales::pretty_breaks(n = 10)) +
  geom_vline(xintercept = 100, linetype = "dashed", color = "green", size = 1) +
  geom_vline(xintercept = 500, linetype = "dashed", color = "red",   size = 1) +
  annotate(
    "text", 
    x      = max(aou_index$ncase) - 30000, 
    y      = 1e-3, 
    label  = "Cutoff at ncase = 100, with 565 phecodes", 
    color  = "green", 
    hjust  = -0.5, 
    size   = 5
  ) +
  annotate(
    "text", 
    x      = max(aou_index$ncase) - 30000, 
    y      = 8e-4, 
    label  = "Cutoff at ncase = 500, with 1085 phecodes", 
    color  = "red", 
    hjust  = -0.5, 
    size   = 5
  )


density_plot


#Remove phecodes in the group: infectious diseases, pregnancy complications, injuries & poisonings
rm_phecode_name = pheinfo$description[which(pheinfo$groupnum %in% c(1,12,18))]
#Remove phecodes larger than 1000
ref = fread("ref_icd10_phecode")
rm_phecode = ref$description[ref$phecode >999]
rm_phecode_name = c(rm_phecode,rm_phecode_name,"")
rm_phecode_name_aou = c(rm_phecode,rm_phecode_name,aou_index_filtered,"")
#rm_phecode_name_aou = c(rm_phecode,rm_phecode_name,"")

head(rm_phecode_name)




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
# 1,018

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



#Calculate p-value for All of Us
extract_phe$p_value = calculate_p_value(extract_phe$correlation,133899)


#Find p-value threshold for All of Us, with a original significance p-value 0.05
#We have 1,018 phecodes in total, we calculating the correlation matrix, number of test is: (1017*1018)/2

# Calculate p-value threshold
p_thre = 0.05 / ((1017*1018)/2)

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




#This is the minimal value of r after apply the top 0.5% threshold
r_top_5 = 0.177523



# Density plot with two vertical lines and annotations
ggplot(extract_phe, aes(x = correlation)) +
  geom_density(fill = "blue", alpha = 0.5) + # Adds the density plot
  geom_vline(xintercept = r_thre, color = "red", linetype = "dashed", size = 1) + # Adds the first vertical line
  geom_vline(xintercept = -r_thre, color = "red", linetype = "dashed", size = 1) + # Adds the first vertical line
  geom_vline(xintercept = r_top_5, color = "green", linetype = "dashed", size = 1) + # Adds the second vertical line
  annotate("text", x = max(extract_phe$correlation) - 0.05, y = 20.8, 
           label = paste("r for p-value significance\nthreshold =", round(r_thre, 5)), 
           color = "red", hjust = 1, size = 4) + # Adds annotation for r_thre
  annotate("text", x = max(extract_phe$correlation) - 0.05, y = 15.8, 
           label = paste("r for top 0.5%\nthreshold =", round(r_top_5, 5)), 
           color = "green", hjust = 1, size = 4) + # Adds annotation for r_top_5
  labs(title = "Density of Correlation for All of Us",
       x = "Pearson Correlation with Depression",
       y = "Density") +
  theme_minimal()




all_correlation = cor_edge_list_refine %>% pull(correlation)
all_sig_correlation = cor_edge_list_refine%>% filter(correlation >= p_thre) %>% pull(correlation)


extract_phe_correlation = extract_phe %>% pull(correlation)
extract_phe_sig_correlation = extract_phe%>% filter(correlation >= p_thre) %>% pull(correlation)
#sig_network_aou = extract_phe%>% filter(correlation >= p_thre)
sig_network_aou = extract_phe


cat("99% quantile in all correlation", quantile(all_correlation,prob=1-1/100), "\n")
cat("95% quantile in all correlation", quantile(all_correlation,prob=1-5/100), "\n")


cat("99% quantile in all significant correlation", quantile(all_sig_correlation,prob=1-1/100), "\n")
cat("95% quantile in all significant correlation", quantile(all_sig_correlation,prob=1-5/100), "\n")

cat("99% quantile in all significant correlation of MDD", quantile(extract_phe_sig_correlation,prob=1-1/100), "\n")
cat("95% quantile in all significant correlation of MDD", quantile(extract_phe_sig_correlation,prob=1-5/100), "\n")

cat("99% quantile in all correlation of MDD", quantile(extract_phe_correlation,prob=1-1/100), "\n")
cat("95% quantile in all correlation of MDD", quantile(extract_phe_correlation,prob=1-5/100), "\n")



all_sig_correlation = cor_edge_list_refine%>% filter(correlation >= p_thre) %>% pull(correlation)
extract_phe_sig_correlation = extract_phe%>% filter(correlation >= p_thre) %>% pull(correlation)
r_top_5 = 0.177523


cat("95% quantile in all significant correlation", quantile(all_sig_correlation,prob=1-5/100), "\n")
cat("99% quantile in all significant correlation", quantile(all_sig_correlation,prob=1-1/100), "\n")

cat("95% quantile in all significant correlation with depression", quantile(extract_phe_sig_correlation,prob=1-5/100), "\n")
cat("99% quantile in all significant correlation with depression", quantile(extract_phe_sig_correlation,prob=1-1/100), "\n")

quantile_r_top_5 <- ecdf(all_sig_correlation)(r_top_5)
cat("Quantile of r_top_5 in all significant correlation:", quantile_r_top_5, "\n")
quantile_r_top_5 <- ecdf(extract_phe_sig_correlation)(r_top_5)
cat("Quantile of r_top_5 in all significant correlation with depression:", quantile_r_top_5, "\n")









load("ncase_ukb.Rdata")
ncase = data.frame(ncase)
ncase_100 = ncase %>% filter(ncase < 100)
ncase_500 = ncase %>% filter(ncase > 500)

# Plot density of aou_index$ncase
density_plot <- ggplot(ncase, aes(x = ncase)) +
  geom_density(fill = "steelblue", color = "black", alpha = 0.8) +
  labs(title = "Density Plot of Cases in UKB",
       x = "Number of Cases",
       y = "Density") +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_line(color = "grey80"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    axis.title = element_text(face = "bold")
  ) +
  scale_x_continuous(breaks = scales::pretty_breaks(n = 10)) +
  geom_vline(xintercept = 100, linetype = "dashed", color = "green", size = 1)+
  geom_vline(xintercept = 500, linetype = "dashed", color = "red", size = 1) +
  annotate("text", x = max(ncase$ncase) - 70000, y = 1e-3, label = "Cutoff at ncase = 100, with 379 phecodes", color = "green", angle = 360, hjust = -0.5) +
  annotate("text", x = max(ncase$ncase) - 70000,y = 8e-4, label = "Cutoff at ncase = 500, with 848 phecodes", color = "red", angle = 360, hjust = -0.5)

density_plot


ncase = ref$description[match(rownames(ncase)[ncase < 100],ref$phecode)]

rm_phecode_name_ukb = c(rm_phecode,rm_phecode_name,ncase,"")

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
# [1] 1041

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
#We have 1,041 phecodes in total, we calculating the correlation matrix, number of test is: (1040 * 1041) / 2

# Calculate p-value threshold
p_thre = 0.05 / ((1040 * 1041) / 2)

# Print the result
cat("P-value threshold for significance in UKB is:", p_thre, "\n")

#Find corresponding value of r given the p-value threshold

r_thre = calculate_r_from_p(p_thre,284460)

cat("r threshold for significance in UKB is:", r_thre, "\n")



##Plot the distribution of Pearson coefficient for depression
ggplot(extract_phe, aes(x = correlation)) +
  geom_density(fill = "blue", alpha = 0.5) + # Adds the density plot
  geom_vline(xintercept = r_thre, color = "red", linetype = "dashed", size = 1) + # Adds the vertical line
  geom_vline(xintercept = -r_thre, color = "red", linetype = "dashed", size = 1) + # Adds the first vertical line
  annotate("text", x = max(extract_phe$correlation) - 0.05, y = 40.8, 
           label = paste("r for p-value significance\nthreshold =", round(r_thre, 5)), 
           color = "red", hjust = 1, size = 4) + # Adds annotation on the side
  labs(title = "Density of Correlation for UKB",
       x = "Pearson Correlation with Depression",
       y = "Density") +
  theme_minimal()




#This is the minimal value of r after apply the top 0.5% threshold
r_top_5 = 0.09468069


# Density plot with two vertical lines and annotations
ggplot(extract_phe, aes(x = correlation)) +
  geom_density(fill = "blue", alpha = 0.5) + # Adds the density plot
  geom_vline(xintercept = r_thre, color = "red", linetype = "dashed", size = 1) + # Adds the first vertical line
  geom_vline(xintercept = -r_thre, color = "red", linetype = "dashed", size = 1) + # Adds the first vertical line
  geom_vline(xintercept = r_top_5, color = "green", linetype = "dashed", size = 1) + # Adds the second vertical line
  annotate("text", x = max(extract_phe$correlation) - 0.05, y = 40.8, 
           label = paste("r for p-value significance\nthreshold =", round(r_thre, 5)), 
           color = "red", hjust = 1, size = 4) + # Adds annotation for r_thre
  annotate("text", x = max(extract_phe$correlation) - 0.05, y = 30.8, 
           label = paste("r for top 0.5%\nthreshold =", round(r_top_5, 5)), 
           color = "green", hjust = 1, size = 4) + # Adds annotation for r_top_5
  labs(title = "Density of Correlation for UKB",
       x = "Pearson Correlation with Depression",
       y = "Density") +
  theme_minimal()





all_correlation = cor_edge_list_refine %>% pull(correlation)
all_sig_correlation = cor_edge_list_refine%>% filter(correlation >= p_thre) %>% pull(correlation)

extract_phe_correlation = extract_phe %>% pull(correlation)
extract_phe_sig_correlation = extract_phe%>% filter(correlation >= p_thre) %>% pull(correlation)
#sig_network_ukb = extract_phe%>% filter(correlation >= p_thre)
sig_network_ukb = extract_phe


cat("99% quantile in all correlation", quantile(all_correlation,prob=1-1/100), "\n")
cat("95% quantile in all correlation", quantile(all_correlation,prob=1-5/100), "\n")


cat("99% quantile in all significant correlation", quantile(all_sig_correlation,prob=1-1/100), "\n")
cat("95% quantile in all significant correlation", quantile(all_sig_correlation,prob=1-5/100), "\n")

cat("99% quantile in all significant correlation of MDD", quantile(extract_phe_sig_correlation,prob=1-1/100), "\n")
cat("95% quantile in all significant correlation of MDD", quantile(extract_phe_sig_correlation,prob=1-5/100), "\n")

cat("99% quantile in all correlation of MDD", quantile(extract_phe_correlation,prob=1-1/100), "\n")
cat("95% quantile in all correlation of MDD", quantile(extract_phe_correlation,prob=1-5/100), "\n")




all_sig_correlation = cor_edge_list_refine%>% filter(correlation >= p_thre) %>% pull(correlation)
extract_phe_sig_correlation = extract_phe%>% filter(correlation >= p_thre) %>% pull(correlation)
r_top_5 = 0.09468069
cat("95% quantile in all significant correlation", quantile(all_sig_correlation,prob=1-5/100), "\n")
cat("99% quantile in all significant correlation", quantile(all_sig_correlation,prob=1-1/100), "\n")

cat("95% quantile in all significant correlation with depression", quantile(extract_phe_sig_correlation,prob=1-5/100), "\n")
cat("99% quantile in all significant correlation with depression", quantile(extract_phe_sig_correlation,prob=1-1/100), "\n")

quantile_r_top_5 <- ecdf(all_sig_correlation)(r_top_5)
cat("Quantile of r_top_5 in all significant correlation:", quantile_r_top_5, "\n")
quantile_r_top_5 <- ecdf(extract_phe_sig_correlation)(r_top_5)
cat("Quantile of r_top_5 in all significant correlation with depression:", quantile_r_top_5, "\n")


# all_of_us_top1 = fread("dep_network_aou_1_ncase100")
# ukb_top1 = fread("dep_network_ukb_1_ncase100")


all_of_us_top1 = fread("dep_network_aou_5_ncase100")
ukb_top1 = fread("dep_network_ukb_5_ncase100")

thred_aou = 0.08083095    #upper 5% of sig correlation in all of us ncase >= 100 
thred_ukb = 0.03428644   #upper 5% of sig correlation in ukb ncase >= 100 



# thred_aou = 0.06381151   #upper 5% of sig correlation in all of us
# thred_ukb = 0.03084334   #upper 5% of sig correlation in ukb 

# thred_aou = 0.1285216    #upper 5% of sig correlation with depression in all of us ncase >= 100 
# thred_ukb = 0.06554601   #upper 5% of sig correlation with depression in ukb ncase >= 100 


# thred_aou = 0.1491523     #upper 1% of all sig correlation in all of us with ncase >= 100 
# thred_ukb = 0.08135484    #upper 1% of all sig correlation in ukb with ncase >= 100 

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

fwrite(test_aou,file = "dep_network_aou_5_sig_with_dep_ncase100",col.names = T,row.names = F,quote=F,sep="\t")
fwrite(test_ukb,file = "dep_network_ukb_5_sig_with_dep_ncase100",col.names = T,row.names = F,quote=F,sep="\t")





























################Updated version###########################


library(data.table)
library(ggplot2)
library(PheWAS)
library(dplyr)
library(igraph)


load("cormat_uncombined_aou.Rdata")
ref_part1 = fread("All_by_All_phenotypes_excluded.csv") %>% filter(ancestry == "eur") %>% filter(category == "phecode")
ref_part2 = fread("All_by_All_phenotypes_included.csv")%>% filter(ancestry == "eur") %>% filter(category == "phecode") %>% select(1:9)
ref = rbind(ref_part2,ref_part1) %>% arrange(phenoname)
ref_phecode = fread("ref_icd10_phecode")


aou_index = data.frame(name = colnames(cormat),phecode = ref_phecode$phecode[match(colnames(cormat),ref_phecode$description)],ncase = ref$n_cases[match(colnames(cormat),ref$description)]) %>% drop_na(ncase)
hist(aou_index$ncase) 
aou_index_filtered = aou_index %>% filter(ncase < 100) %>% pull(name)


# Plot density of aou_index$ncase
density_plot <- ggplot(aou_index, aes(x = ncase)) +
  geom_density(fill = "steelblue", color = "black", alpha = 0.8) +
  labs(
    title = "Density Plot of Cases in All of Us",
    x     = "Number of Cases",
    y     = "Density"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(hjust = 0.5, face = "bold", size = 16),
    axis.title       = element_text(face = "bold")
  ) +
  scale_x_continuous(breaks = scales::pretty_breaks(n = 10)) +
  geom_vline(xintercept = 100, linetype = "dashed", color = "green", size = 1) +
  geom_vline(xintercept = 500, linetype = "dashed", color = "red",   size = 1) +
  annotate(
    "text", 
    x      = max(aou_index$ncase) - 30000, 
    y      = 1e-3, 
    label  = "Cutoff at ncase = 100, with 565 phecodes", 
    color  = "green", 
    hjust  = -0.5, 
    size   = 5
  ) +
  annotate(
    "text", 
    x      = max(aou_index$ncase) - 30000, 
    y      = 8e-4, 
    label  = "Cutoff at ncase = 500, with 1085 phecodes", 
    color  = "red", 
    hjust  = -0.5, 
    size   = 5
  )


density_plot


#Remove phecodes in the group: infectious diseases, pregnancy complications, injuries & poisonings
rm_phecode_name = pheinfo$description[which(pheinfo$groupnum %in% c(1,12,18))]
#Remove phecodes larger than 1000
ref = fread("ref_icd10_phecode")
rm_phecode = ref$description[ref$phecode >999]
rm_phecode_name = c(rm_phecode,rm_phecode_name,"")
rm_phecode_name_aou = c(rm_phecode,rm_phecode_name,aou_index_filtered,"")
#rm_phecode_name_aou = c(rm_phecode,rm_phecode_name,"")

head(rm_phecode_name)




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
# 1,018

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



#Calculate p-value for All of Us
extract_phe$p_value = calculate_p_value(extract_phe$correlation,133899)


#Find p-value threshold for All of Us, with a original significance p-value 0.05
#We have 1,018 phecodes in total, we calculating the correlation matrix, number of test is: (1017*1018)/2

# Calculate p-value threshold
p_thre = 0.05 / ((1017*1018)/2)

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




#This is the minimal value of r after apply the top 0.5% threshold
r_top_5 = 0.177523



# Density plot with two vertical lines and annotations
ggplot(extract_phe, aes(x = correlation)) +
  geom_density(fill = "blue", alpha = 0.5) + # Adds the density plot
  geom_vline(xintercept = r_thre, color = "red", linetype = "dashed", size = 1) + # Adds the first vertical line
  geom_vline(xintercept = -r_thre, color = "red", linetype = "dashed", size = 1) + # Adds the first vertical line
  geom_vline(xintercept = r_top_5, color = "green", linetype = "dashed", size = 1) + # Adds the second vertical line
  annotate("text", x = max(extract_phe$correlation) - 0.05, y = 20.8, 
           label = paste("r for p-value significance\nthreshold =", round(r_thre, 5)), 
           color = "red", hjust = 1, size = 4) + # Adds annotation for r_thre
  annotate("text", x = max(extract_phe$correlation) - 0.05, y = 15.8, 
           label = paste("r for top 0.5%\nthreshold =", round(r_top_5, 5)), 
           color = "green", hjust = 1, size = 4) + # Adds annotation for r_top_5
  labs(title = "Density of Correlation for All of Us",
       x = "Pearson Correlation with Depression",
       y = "Density") +
  theme_minimal()




all_correlation = cor_edge_list_refine %>% pull(correlation)
all_sig_correlation = cor_edge_list_refine%>% filter(correlation >= p_thre) %>% pull(correlation)


extract_phe_correlation = extract_phe %>% pull(correlation)
extract_phe_sig_correlation = extract_phe%>% filter(correlation >= p_thre) %>% pull(correlation)
sig_network_aou = extract_phe%>% filter(correlation >= p_thre)
#sig_network_aou = extract_phe


cat("99% quantile in all correlation", quantile(all_correlation,prob=1-1/100), "\n")
cat("95% quantile in all correlation", quantile(all_correlation,prob=1-5/100), "\n")


cat("99% quantile in all significant correlation", quantile(all_sig_correlation,prob=1-1/100), "\n")
cat("95% quantile in all significant correlation", quantile(all_sig_correlation,prob=1-5/100), "\n")

cat("99% quantile in all significant correlation of MDD", quantile(extract_phe_sig_correlation,prob=1-1/100), "\n")
cat("95% quantile in all significant correlation of MDD", quantile(extract_phe_sig_correlation,prob=1-5/100), "\n")

cat("99% quantile in all correlation of MDD", quantile(extract_phe_correlation,prob=1-1/100), "\n")
cat("95% quantile in all correlation of MDD", quantile(extract_phe_correlation,prob=1-5/100), "\n")









load("ncase_ukb.Rdata")
ncase = data.frame(ncase)
ncase_100 = ncase %>% filter(ncase < 100)
ncase_500 = ncase %>% filter(ncase > 500)

# Plot density of aou_index$ncase
density_plot <- ggplot(ncase, aes(x = ncase)) +
  geom_density(fill = "steelblue", color = "black", alpha = 0.8) +
  labs(title = "Density Plot of Cases in UKB",
       x = "Number of Cases",
       y = "Density") +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.major = element_line(color = "grey80"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    axis.title = element_text(face = "bold")
  ) +
  scale_x_continuous(breaks = scales::pretty_breaks(n = 10)) +
  geom_vline(xintercept = 100, linetype = "dashed", color = "green", size = 1)+
  geom_vline(xintercept = 500, linetype = "dashed", color = "red", size = 1) +
  annotate("text", x = max(ncase$ncase) - 70000, y = 1e-3, label = "Cutoff at ncase = 100, with 379 phecodes", color = "green", angle = 360, hjust = -0.5) +
  annotate("text", x = max(ncase$ncase) - 70000,y = 8e-4, label = "Cutoff at ncase = 500, with 848 phecodes", color = "red", angle = 360, hjust = -0.5)

density_plot


ncase = ref$description[match(rownames(ncase)[ncase < 100],ref$phecode)]

rm_phecode_name_ukb = c(rm_phecode,rm_phecode_name,ncase,"")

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
# [1] 1041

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
#We have 1,041 phecodes in total, we calculating the correlation matrix, number of test is: (1040 * 1041) / 2

# Calculate p-value threshold
p_thre = 0.05 / ((1040 * 1041) / 2)

# Print the result
cat("P-value threshold for significance in UKB is:", p_thre, "\n")

#Find corresponding value of r given the p-value threshold

r_thre = calculate_r_from_p(p_thre,284460)

cat("r threshold for significance in UKB is:", r_thre, "\n")



##Plot the distribution of Pearson coefficient for depression
ggplot(extract_phe, aes(x = correlation)) +
  geom_density(fill = "blue", alpha = 0.5) + # Adds the density plot
  geom_vline(xintercept = r_thre, color = "red", linetype = "dashed", size = 1) + # Adds the vertical line
  geom_vline(xintercept = -r_thre, color = "red", linetype = "dashed", size = 1) + # Adds the first vertical line
  annotate("text", x = max(extract_phe$correlation) - 0.05, y = 40.8, 
           label = paste("r for p-value significance\nthreshold =", round(r_thre, 5)), 
           color = "red", hjust = 1, size = 4) + # Adds annotation on the side
  labs(title = "Density of Correlation for UKB",
       x = "Pearson Correlation with Depression",
       y = "Density") +
  theme_minimal()




#This is the minimal value of r after apply the top 0.5% threshold
r_top_5 = 0.09468069


# Density plot with two vertical lines and annotations
ggplot(extract_phe, aes(x = correlation)) +
  geom_density(fill = "blue", alpha = 0.5) + # Adds the density plot
  geom_vline(xintercept = r_thre, color = "red", linetype = "dashed", size = 1) + # Adds the first vertical line
  geom_vline(xintercept = -r_thre, color = "red", linetype = "dashed", size = 1) + # Adds the first vertical line
  geom_vline(xintercept = r_top_5, color = "green", linetype = "dashed", size = 1) + # Adds the second vertical line
  annotate("text", x = max(extract_phe$correlation) - 0.05, y = 40.8, 
           label = paste("r for p-value significance\nthreshold =", round(r_thre, 5)), 
           color = "red", hjust = 1, size = 4) + # Adds annotation for r_thre
  annotate("text", x = max(extract_phe$correlation) - 0.05, y = 30.8, 
           label = paste("r for top 0.5%\nthreshold =", round(r_top_5, 5)), 
           color = "green", hjust = 1, size = 4) + # Adds annotation for r_top_5
  labs(title = "Density of Correlation for UKB",
       x = "Pearson Correlation with Depression",
       y = "Density") +
  theme_minimal()





all_correlation = cor_edge_list_refine %>% pull(correlation)
all_sig_correlation = cor_edge_list_refine%>% filter(correlation >= p_thre) %>% pull(correlation)

extract_phe_correlation = extract_phe %>% pull(correlation)
extract_phe_sig_correlation = extract_phe%>% filter(correlation >= p_thre) %>% pull(correlation)
sig_network_ukb = extract_phe%>% filter(correlation >= p_thre)
#sig_network_ukb = extract_phe


cat("99% quantile in all correlation", quantile(all_correlation,prob=1-1/100), "\n")
cat("95% quantile in all correlation", quantile(all_correlation,prob=1-5/100), "\n")


cat("99% quantile in all significant correlation", quantile(all_sig_correlation,prob=1-1/100), "\n")
cat("95% quantile in all significant correlation", quantile(all_sig_correlation,prob=1-5/100), "\n")

cat("99% quantile in all significant correlation of MDD", quantile(extract_phe_sig_correlation,prob=1-1/100), "\n")
cat("95% quantile in all significant correlation of MDD", quantile(extract_phe_sig_correlation,prob=1-5/100), "\n")

cat("99% quantile in all correlation of MDD", quantile(extract_phe_correlation,prob=1-1/100), "\n")
cat("95% quantile in all correlation of MDD", quantile(extract_phe_correlation,prob=1-5/100), "\n")





thred_aou = 0.2175166    #upper 5% of sig correlation in all of us ncase >= 100 
thred_ukb = 0.103242   #upper 5% of sig correlation in ukb ncase >= 100 



thred_aou = 0.2167697    #upper 1% of sig correlation in all of us 
thred_ukb = 0.1025187   #upper 1% of sig correlation in ukb 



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

