library(tidyverse)
library(GenomicSEM)
library(data.table)
library(corrplot)
library(igraph)
library(ggcorrplot)
library(meta)

# Use a tab-separated manifest with name (file path) and trait_code.
summ <- fread("list.txt")
stopifnot(all(c("name","trait_code") %in% names(summ)), nrow(summ)==30,
          !anyDuplicated(summ$trait_code),all(file.exists(summ$name)))
summname <- summ$name
ldsc.covstruct <- ldsc(traits=summname, sample.prev=rep(NA,length(summname)),
  population.prev=rep(NA,length(summname)), ld="eur_w_ld_chr/",
  wld="eur_w_ld_chr/",trait.names=summ$trait_code,stand=TRUE)
save(ldsc.covstruct,file = paste0("ldsc_result_updated_30traits.Rdata") )



#load("ldsc_result_updated.Rdata")

load("ldsc_result_updated_30traits.Rdata")


gcor = ldsc.covstruct$S_Stand

rownames(gcor)= colnames(gcor)

rownames(gcor) = colnames(gcor) = c("Abdominal pain","Alcohol-related disorders", "Anemia","Anxiety disorder","Asthma","Back pain","Bipolar","BMI","Chest pain" ,"Chronic airway obstruction","Constipation","Major depressive disorder","Fibromyalgia","GERD","Headache","Hypovolemia","Mental status","Osteoarthrosis","Sleep apnea","Spondylosis","Suicidal attempt","Tobacco use disorder","Urinary tract infection","Vomitting","Acute renal failure","Essential hypertension","Hyperlipidemia","Irritable Bowel Syndrome","Symptoms mulitple systems","Type 2 diabetes","Urinary incontinence")  

SE = matrix(0,nrow(ldsc.covstruct$S),nrow(ldsc.covstruct$S))

SE[lower.tri(SE, diag = T)] = sqrt(diag(ldsc.covstruct$V_Stand))

SE = SE + t(SE)

diag(SE) = 1

pval = 2*pnorm(abs(gcor/SE), lower.tail = F)

rownames(pval)= colnames(pval)

diag(pval) = 1


# 1. Get the row and column indices for the lower triangle (excluding the diagonal)
idx <- which(lower.tri(gcor, diag = FALSE), arr.ind = TRUE)

# 2. Extract the trait names for each pair
trait1 <- rownames(gcor)[idx[, 1]]
trait2 <- colnames(gcor)[idx[, 2]]

# 3. Extract the genetic correlations (rg) and standard errors (se)
rg_vals <- gcor[idx]
se_vals <- SE[idx]

# 4. Calculate Z-scores and P-values
# Z = rg / se
z_scores <- rg_vals / se_vals
# Two-tailed P-value from the standard normal distribution
p_values <- 2 * pnorm(-abs(z_scores))

# 5. Combine everything into a clean data frame
rg_df <- data.frame(
  Trait1  = trait1,
  Trait2  = trait2,
  rg      = rg_vals,
  se      = se_vals,
  Z       = z_scores,
  P_value = p_values
)

rg_df <- rg_df %>%
  filter(Trait1 != "Suicidal attempt",
         Trait2 != "Suicidal attempt")
# Load package
library(writexl)

# Save to Excel
write_xlsx(rg_df, "genetic_correlation_to_supp.xlsx")

#bonfer_p_thred = (2*0.05)/(30*31)
#bonfer_p_thred = 0.05/229
bonfer_p_thred = (2*0.05)/(29*30)


gcor[pval > bonfer_p_thred  ] = 0

pval[pval > bonfer_p_thred  ] = 0

colnames(gcor) = c("Abdominal pain","Alcoholism", "Anemia","Anxiety disorder","Asthma","Back pain","Bipolar","BMI","Chest pain" ,"Chronic airway obstruction","Constipation","Major depressive disorder","Fibromyalgia","GERD","Headache","Hypovolemia","Mental status","Osteoarthrosis","Sleep apnea","Spondylosis","Suicidal attempt","Tobacco use disorder","Urinary tract infection","Vomitting","Acute renal failure","Essential hypertension","Hyperlipidemia","Irritable Bowel Syndrome","Symptoms mulitple systems","Type 2 diabetes","Urinary incontinence")  

#colnames(gcor) = c("Abdominal pain","Alcohol-related disorders", "Anemia","Anxiety disorder","Asthma","Back pain","Bipolar","BMI","Chest pain" ,"Chronic airway obstruction","Constipation","Major depressive disorder","Fibromyalgia","GERD","Headache","Hypovolemia","Mental status","Osteoarthrosis","Sleep apnea","Spondylosis","Suicidal attempt","Tobacco use disorder","Urinary tract infection","Vomitting","Acute renal failure","Essential hypertension","Hyperlipidemia","Irritable Bowel Syndrome","Symptoms mulitple systems","Type 2 diabetes","Urinary incontinence")  
rownames(gcor) = colnames(gcor)

colnames(pval) = c("Abdominal pain","Alcohol-related disorders", "Anemia","Anxiety disorder","Asthma","Back pain","Bipolar","BMI","Chest pain" ,"Chronic airway obstruction","Constipation","Major depressive disorder","Fibromyalgia","GERD","Headache","Hypovolemia","Mental status","Osteoarthrosis","Sleep apnea","Spondylosis","Suicidal attempt","Tobacco use disorder","Urinary tract infection","Vomitting","Acute renal failure","Essential hypertension","Hyperlipidemia","Irritable Bowel Syndrome","Symptoms mulitple systems","Type 2 diabetes","Urinary incontinence")  
rownames(pval) = colnames(pval)

# names to remove
exclude <- c("Mental status", "Hypovolemia")

exclude <- c("Mental status", "Hypovolemia","Suicidal attempt")

# Option 1: logical indexing
gcor <- gcor[!rownames(gcor) %in% exclude,
              !colnames(gcor) %in% exclude]

pval <- pval[!rownames(pval) %in% exclude,
             !colnames(pval) %in% exclude]


rownames(pval)[2] = colnames(pval)[2] = "Alcoholism"
all(colnames(pval) == colnames(gcor))
all(rownames(pval) == rownames(gcor))

#correlation matrix plot
corrplot(gcor, method = 'square',diag = F,order = 'hclust', tl.cex = 1.1,addrect = 1)
#network plot


# Compute correlation matrix & p-values

custom_theme <- function() {
  theme(
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),  
    strip.text.x = element_text(size = 5),
    strip.text.y = element_text(size = 5),
    strip.background = element_blank(),
    legend.text = element_text(size=12),
    legend.title = element_text(size=12, face="bold"),
    plot.title = element_text(size=12, hjust = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank()  )
}

ggcorrplot(
  gcor,
  hc.order      = TRUE,            # ← turn on hierarchical clustering
  hc.method     = "average",      # ← optional: "complete", "average", "ward.D2", etc.
  type          = "upper",
  lab           = TRUE,
  lab_size      = 3,
  method        = "square",
  colors        = c("navy", "white", "firebrick3"),
  outline.color = "grey80",
  ggtheme       = theme_minimal(base_size = 12),
  title         = "Genetic Correlation Heatmap",
  legend.title  = "Correlation"
) + 
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid  = element_blank()
  )


pval[gcor == 0] <- 1  # a p=1 will always be > sig.level

ggcorrplot(
  gcor,
  hc.order      = TRUE,
  hc.method  = "ward.D2",   
  type          = "upper",
  lab           = TRUE,
  lab_size      = 3,
  method        = "square",
  colors        = c("navy", "white", "firebrick3"),
  outline.color = "grey80",
  ggtheme       = theme_minimal(base_size = 12),
  title         = "Genetic Correlation Heatmap",
  legend.title  = "Correlation",
  p.mat         = pval,
  insig         = "blank"  # blanks any cell with p.mat > sig.level (default 0.05)
) +custom_theme()+
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid  = element_blank()
  )


ggsave("genetic_correlation_plot.pdf", width=12, height=12,  units  = "in", dpi=300)




load("cor_mat_pheno.Rdata")


gcor_names <- sort(colnames(gcor))
pheno_names <- colnames(cor_mat_full)

name_map <- c(
  "Myalgia and myositis unspecified" = "Fibromyalgia",
  "Nausea and vomiting" = "Vomitting",
  "Nonspecific chest pain" = "Chest pain",
  "Obesity" = "BMI",
  "Obstructive sleep apnea" = "Sleep apnea",
  "Osteoarthrosis NOS" = "Osteoarthrosis",
  "Other anemias" = "Anemia",
  "Other headache syndromes" = "Headache",
  "Spondylosis without myelopathy" = "Spondylosis",
  "Symptoms involving nervous and musculoskeletal systems" = "Symptoms mulitple systems"
)


pheno_names_modified <- ifelse(pheno_names %in% names(name_map),
                               name_map[pheno_names],
                               pheno_names)

colnames(gcor)

rownames(cor_mat_full) = colnames(cor_mat_full) = pheno_names_modified

ggcorrplot(
  cor_mat_full,
  hc.order      = TRUE,            # ← turn on hierarchical clustering
  hc.method     = "average",      # ← optional: "complete", "average", "ward.D2", etc.
  type          = "lower",
  lab           = TRUE,
  lab_size      = 3,
  method        = "square",
  colors        = c("navy", "white", "firebrick3"),
  outline.color = "grey80",
  ggtheme       = theme_minimal(base_size = 12),
  title         = "Phenotypic Correlation Heatmap",
  legend.title  = "Correlation"
) + 
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid  = element_blank()
  )




# 0) Make sure both matrices share identical order of rows/cols
stopifnot(identical(sort(colnames(gcor)), sort(colnames(cor_mat_full))))
ord <- colnames(gcor)              # choose your preferred order
gcor_ordered         <- gcor[ord, ord]
cor_mat_full_ordered <- cor_mat_full[ord, ord]
pval_ordered         <- pval[ord, ord]     # p-values for gcor

n <- nrow(gcor_ordered)



mask_upper <- upper.tri(gcor_ordered, diag = FALSE)   # above main diagonal
mask_lower <- lower.tri(gcor_ordered, diag = FALSE)   # below main diagonal

# 2) Build combined matrix: top-right = GENETIC, bottom-left = PHENOTYPIC
combined_matrix <- matrix(NA_real_, n, n, dimnames = dimnames(gcor_ordered))
combined_matrix[mask_lower]  <- gcor_ordered[mask_lower]
combined_matrix[mask_upper] <- cor_mat_full_ordered[mask_upper]
diag(combined_matrix) <- 1


# 3) p-value matrix: only blank in the top-right (genetic) region
pval_combined <- ifelse(combined_matrix == 0, 1, 0)
dimnames(pval_combined) <- dimnames(gcor_ordered)

ggcorrplot(
  gcor_ordered,
  hc.order      = FALSE,            # ← turn on hierarchical clustering
  hc.method     = "average",      # ← optional: "complete", "average", "ward.D2", etc.
  type          = "lower",
  lab           = TRUE,
  lab_size      = 3,
  method        = "square",
  colors        = c("navy", "white", "firebrick3"),
  outline.color = "grey80",
  ggtheme       = theme_minimal(base_size = 12),
  title         = "Phenotypic Correlation Heatmap",
  legend.title  = "Correlation"
) + 
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid  = element_blank()
  )

ggcorrplot(
  cor_mat_full_ordered,
  hc.order      = FALSE,            # ← turn on hierarchical clustering
  hc.method     = "average",      # ← optional: "complete", "average", "ward.D2", etc.
  type          = "upper",
  lab           = TRUE,
  lab_size      = 3,
  method        = "square",
  colors        = c("navy", "white", "firebrick3"),
  outline.color = "grey80",
  ggtheme       = theme_minimal(base_size = 12),
  title         = "Phenotypic Correlation Heatmap",
  legend.title  = "Correlation"
) + 
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid  = element_blank()
  )

combined_matrix <- combined_matrix[nrow(combined_matrix):1, ncol(combined_matrix):1]
pval_combined <- ifelse(combined_matrix == 0, 1, 0)
dimnames(pval_combined) <- dimnames(gcor_ordered)

# 4) Plot a single heatmap
p = ggcorrplot(
  combined_matrix,
  hc.order      = FALSE,
  hc.method     = "ward.D2",   
  type          = "full",    # Changed from "upper" to "full"
  lab           = TRUE,
  show.diag	    = FALSE, # Hide diagonal labels
  lab_size      = 3,
  method        = "square",
  colors        = c("navy", "white", "firebrick3"),
  outline.color = "grey80",
  ggtheme       = theme_minimal(base_size = 12),
  title         = "Genetic (Lower) vs Phenotypic (Upper) Correlations",
  legend.title  = "Correlation",
  p.mat         = pval_combined,
  insig         = "blank"  # blanks any cell with p.mat > sig.level (default 0.05)
) + custom_theme()

p +
  # Diagonal separating line
annotate("segment", 
         x = n + 0.5, y = n + 0.5,   # top-right corner
         xend = 0.5,  yend = 0.5,    # bottom-left corner
         colour = "red", size = 0.8)+

annotate("segment", 
         x = n + 0.25, y = n + 0.25, 
         xend = 0.5 + 0.1,  yend = 0.5, 
         colour = "blue", size = 0.8)+

  # Bottom triangle outline (Phenotypic)

  annotate("segment", x = 0.5, y = 0.5, xend = n + 0.5, yend = 0.5,
           colour = "blue", size = 1) +
  annotate("segment", x = n + 0.5, y = 0.5, xend = n + 0.5, yend = n + 0.5,
           colour = "blue", size = 1) +

  # Top triangle outline (Genetic)
  annotate("segment", x = 0.5, y = 0.5, xend = 0.5, yend = n + 0.5,
           colour = "red", size = 1) +
  annotate("segment", x = 0.5, y = n + 0.5, xend = n + 0.5, yend = n + 0.5,
           colour = "red", size = 1)


ggsave("genetic_correlation_plot_combined.pdf", width=12, height=12,  units  = "in", dpi=300)








#cor<- graph_from_adjacency_matrix(gcor[-c(4,17,18),-c(4,17,18)], mode='undirected', weighted = 'correlation')
cor<- graph_from_adjacency_matrix(gcor, mode='undirected', weighted = 'correlation')

cor_edge_list <- as_data_frame(cor, 'edges')
plot(cor,rescale=T,vertex.label.cex = 1.2, vertex.size=10)

fwrite(cor_edge_list,file = "gcor_edge_list_updated_30",col.names = T,row.names = F,quote=F,sep="\t")



effective_sample_size <- function(Ncase, Ncontrol) {
  if (any(Ncase <= 0 | Ncontrol <= 0)) {
    stop("Both Ncase and Ncontrol must be positive numbers.")
  }
  Neff <- 4 / ((1 / Ncase) + (1 / Ncontrol))
  return(Neff)
}


#T2D
effective_sample_size(62892,596424)*0.126912792 
#Urinary incontinence
effective_sample_size(8856,384930)*0.1330553526 
#Essential hypertension
effective_sample_size(92462,265626)*0.118172412	
#Hyperlipidemia
effective_sample_size(35844,373034)*0.0978813490	
#Irritable Bowel Syndrome
effective_sample_size(53400,433201)*0.064795705		


test = gcor[c(2,4,7,8,10,15,17,28,24,25,26,12),c(2,4,7,8,10,15,17,28,24,25,26,12)]


diag(test) = 1

# Plug in Mixer results


test[2,1] = "Yes"
test[4,1] = "Yes"
test[5,1] = "Yes"
test[7,1] = "Yes"
test[12,1] = "Yes"
test[4,3] = "Yes"
test[5,3] = "Yes"
test[7,4] = "Yes"
test[6,5] = "Yes"
test[7,5] = "Yes"


idx <- list(
  c(2,1), c(4,1), c(5,1), c(7,1), c(12,1),
  c(4,3), c(5,3), c(7,4), c(6,5), c(7,5)
)

for (i in idx) {
  r <- i[1]; c <- i[2]
  cat("Row:", rownames(test)[r], 
      " Col:", colnames(test)[c], "\n")
}

test[upper.tri(test)] <- t(test)[upper.tri(test)]

test


# get indices of non-zero entries
nz_idx <- which(test == 0, arr.ind = TRUE)

# keep only off-diagonal and one direction (row < col)
nz_unique <- nz_idx[nz_idx[, "row"] < nz_idx[, "col"], ]

# build a data.frame of the results
zero_pairs <- data.frame(
  row   = rownames(test)[nz_unique[, "row"]],
  col   = colnames(test)[nz_unique[, "col"]],
  value = test[nz_unique]
)



# 23 significant pairs from mixer results

zero_pairs_current <- data.frame(
  row = c("Alcoholism", "Bipolar", "Headache", "Alcoholism", "Bipolar", 
          "Headache", "Alcoholism", "Bipolar", "Alcoholism", "BMI", 
          "Chronic airway obstruction", "Type 2 diabetes", "Essential hypertension"),
  col = c("Type 2 diabetes", "Type 2 diabetes", "Type 2 diabetes", 
          "Essential hypertension", "Essential hypertension", "Essential hypertension",
          "Hyperlipidemia", "Hyperlipidemia", "Irritable Bowel Syndrome",
          "Irritable Bowel Syndrome", "Irritable Bowel Syndrome", 
          "Irritable Bowel Syndrome", "Irritable Bowel Syndrome"),
  value = rep(0, 13)
)

# Additional 10 pairs you specified
additional_pairs <- data.frame(
  row = c("Anxiety disorder", "BMI", "Chronic airway obstruction", "Sleep apnea",
          "Major depressive disorder", "BMI", "Chronic airway obstruction", 
          "Sleep apnea", "Headache", "Sleep apnea"),
  col = c("Alcoholism", "Alcoholism", "Alcoholism", "Alcoholism", "Alcoholism",
          "Bipolar", "Bipolar", "BMI", "Chronic airway obstruction", 
          "Chronic airway obstruction"),
  value = rep("Yes", 10)
)

# Combine to get all 23 pairs
all_23_pairs <- rbind(zero_pairs_current, additional_pairs)
all_23_pairs$pair_id <- 1:23

print("Complete list of 23 trait pairs:")
print(all_23_pairs)
