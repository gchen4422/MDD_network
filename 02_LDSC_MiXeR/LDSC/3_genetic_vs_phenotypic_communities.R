# ============================================================
# Compare genetic correlation-based clustering to phenotypic
# communities (C1–C4) as sensitivity analysis.
#
# Input:  ldsc_result_updated_30traits.Rdata (read-only)
# Output: lava_results/figures/fig_genetic_vs_phenotypic_communities.png
#         lava_results/tables/genetic_vs_phenotypic_community_comparison.csv
# ============================================================

library(data.table)
library(ggplot2)
library(pheatmap)
library(igraph)
library(RColorBrewer)

# ----------------------------------------------------------
# 1. Load LDSC rg matrix
# ----------------------------------------------------------

load(file.path(
  "../LDSC/ldsc_result_updated_30traits.Rdata"
))

rg <- ldsc.covstruct$S_Stand
colnames(rg) <- colnames(ldsc.covstruct$S)
rownames(rg) <- colnames(rg)

# ----------------------------------------------------------
# 2. Map trait codes to formal names & subset to 29 comorbid traits
# ----------------------------------------------------------

name_map <- c(
  abpain                  = "Abdominal pain",
  alcoholism              = "Alcoholism",
  anemia                  = "Anemia",
  anx                     = "Anxiety disorder",
  asthma                  = "Asthma",
  backpain                = "Back pain",
  bipolar                 = "Bipolar",
  bmi                     = "BMI",
  chestpain               = "Chest pain",
  chronic                 = "Chronic airway obstruction",
  constipation            = "Constipation",
  dep                     = "Major depressive disorder",
  fibromyalgia            = "Fibromyalgia",
  gerd                    = "GERD",
  headache                = "Headache",
  hypovolemia             = "Hypovolemia",
  mental_status           = "Altered mental status",
  ost                     = "Osteoarthrosis",
  sleepapno_useful        = "Sleep apnea",
  spondylosis_useful      = "Spondylosis",
  sud                     = "Suicidal attempt",
  tobacco                 = "Tobacco use disorder",
  urinary_tract_infection = "Urinary tract infection",
  vomitting               = "Vomitting",
  Acute_renal_failure     = "Acute renal failure",
  Essential_hypertension  = "Essential hypertension",
  Hyperlipidemia          = "Hyperlipidemia",
  IBS                     = "Irritable Bowel Syndrome",
  Symptoms_nevous_system  = "Symptoms mulitple systems",
  T2D                     = "Type 2 diabetes",
  Urinary_incontinence    = "Urinary incontinence"
)

# Exclude MDD and Suicidal attempt — keep the 29 comorbid traits
drop <- c("dep", "sud")
keep <- setdiff(colnames(rg), drop)
rg29 <- rg[keep, keep]

# Rename to formal names
rownames(rg29) <- name_map[rownames(rg29)]
colnames(rg29) <- name_map[colnames(rg29)]

cat("Traits in rg matrix:", nrow(rg29), "\n")

# ----------------------------------------------------------
# 3. Phenotypic community assignments (C1–C4)
# ----------------------------------------------------------

pheno_community <- data.table(
  trait = c(
    # C1: Gut-brain axis (9)
    "Back pain", "GERD", "Abdominal pain", "Vomitting",
    "Constipation", "Headache", "Fibromyalgia",
    "Spondylosis", "Irritable Bowel Syndrome",
    # C2: Uremic-brain axis (7)
    "Symptoms mulitple systems", "Urinary tract infection",
    "Anemia", "Hypovolemia", "Urinary incontinence",
    "Altered mental status", "Acute renal failure",
    # C3: Affective-addictive (4)
    "Anxiety disorder", "Tobacco use disorder",
    "Bipolar", "Alcoholism",
    # C4: Cardiometabolic-respiratory (9)
    "BMI", "Osteoarthrosis", "Chest pain", "Sleep apnea",
    "Chronic airway obstruction", "Asthma",
    "Essential hypertension", "Hyperlipidemia", "Type 2 diabetes"
  ),
  pheno_community = c(
    rep("C1", 9), rep("C2", 7), rep("C3", 4), rep("C4", 9)
  )
)

# ----------------------------------------------------------
# 4. Hierarchical clustering on 1 - |rg| distance
# ----------------------------------------------------------

# Use 1 - rg as distance (not 1 - |rg|) to respect sign
# Clamp values: some rg can be slightly > 1 due to estimation
rg29_clamped <- pmin(pmax(rg29, -1), 1)
dist_mat <- as.dist(1 - rg29_clamped)

hc <- hclust(dist_mat, method = "ward.D2")

# Cut into 4 clusters to match phenotypic C1–C4
hc_k4 <- cutree(hc, k = 4)

# ----------------------------------------------------------
# 5. Community detection on rg network (Louvain)
# ----------------------------------------------------------

# Build weighted graph from rg matrix (use only positive rg as weights)
rg_pos <- rg29_clamped
rg_pos[rg_pos < 0] <- 0
diag(rg_pos) <- 0

g <- graph_from_adjacency_matrix(rg_pos, mode = "undirected",
                                  weighted = TRUE, diag = FALSE)
set.seed(42)
louv <- cluster_louvain(g)
louv_membership <- membership(louv)

cat("\nLouvain detected", max(louv_membership), "communities\n")

# ----------------------------------------------------------
# 6. Build comparison table
# ----------------------------------------------------------

compare_dt <- data.table(
  trait           = rownames(rg29),
  pheno_community = pheno_community$pheno_community[
    match(rownames(rg29), pheno_community$trait)
  ],
  hclust_k4       = paste0("H", hc_k4),
  louvain         = paste0("L", louv_membership)
)

# Label the hierarchical clusters by their dominant phenotypic community
hc_label_map <- compare_dt[, .(
  dominant_pheno = names(sort(table(pheno_community), decreasing = TRUE))[1],
  n = .N
), by = hclust_k4]
cat("\nHierarchical cluster composition:\n")
for (h in sort(unique(compare_dt$hclust_k4))) {
  cat("\n", h, ":\n")
  sub <- compare_dt[hclust_k4 == h]
  print(table(sub$pheno_community))
  cat("  Traits:", paste(sub$trait, collapse = ", "), "\n")
}

# Same for Louvain
cat("\nLouvain cluster composition:\n")
for (l in sort(unique(compare_dt$louvain))) {
  cat("\n", l, ":\n")
  sub <- compare_dt[louvain == l]
  print(table(sub$pheno_community))
  cat("  Traits:", paste(sub$trait, collapse = ", "), "\n")
}

# ----------------------------------------------------------
# 7. Concordance metrics
# ----------------------------------------------------------

# Adjusted Rand Index
ari_hclust <- function(a, b) {
  tab <- table(a, b)
  n <- sum(tab)
  sum_comb_row <- sum(choose(rowSums(tab), 2))
  sum_comb_col <- sum(choose(colSums(tab), 2))
  sum_comb_cell <- sum(choose(tab, 2))
  expected <- sum_comb_row * sum_comb_col / choose(n, 2)
  max_index <- 0.5 * (sum_comb_row + sum_comb_col)
  if (max_index == expected) return(1)
  (sum_comb_cell - expected) / (max_index - expected)
}

ari_hc <- ari_hclust(compare_dt$pheno_community, compare_dt$hclust_k4)
ari_lv <- ari_hclust(compare_dt$pheno_community, compare_dt$louvain)

cat("\n========================================\n")
cat("Adjusted Rand Index (phenotypic vs hierarchical k=4):", round(ari_hc, 3), "\n")
cat("Adjusted Rand Index (phenotypic vs Louvain):", round(ari_lv, 3), "\n")
cat("========================================\n")

# Interpretation guide
cat("\nARI interpretation: 0 = random, 1 = perfect agreement\n")
cat("  > 0.65 = substantial concordance\n")
cat("  0.25–0.65 = moderate concordance\n")
cat("  < 0.25 = weak concordance\n")

# ----------------------------------------------------------
# 8. Output figures
# ----------------------------------------------------------

fig_dir <- "lava_results/figures"
tab_dir <- "lava_results/tables"

# --- Panel A: Heatmap with phenotypic communities ---

# Order traits by phenotypic community then by hierarchical clustering within
trait_order <- compare_dt[order(pheno_community, hclust_k4, trait), trait]
rg_ordered <- rg29_clamped[trait_order, trait_order]

# Annotation
ann_row <- data.frame(
  `Phenotypic\ncommunity` = compare_dt$pheno_community[match(trait_order, compare_dt$trait)],
  `Hierarchical\ncluster`  = compare_dt$hclust_k4[match(trait_order, compare_dt$trait)],
  check.names = FALSE
)
rownames(ann_row) <- trait_order

comm_colors <- c(C1 = "#E41A1C", C2 = "#FF7F00", C3 = "#377EB8", C4 = "#4DAF4A")
hc_colors   <- c(H1 = "#FBB4AE", H2 = "#FED9A6", H3 = "#B3CDE3", H4 = "#CCEBC5")

ann_colors <- list(
  `Phenotypic\ncommunity` = comm_colors,
  `Hierarchical\ncluster`  = hc_colors
)

png(file.path(fig_dir, "fig_genetic_vs_phenotypic_communities_heatmap.png"),
    width = 10, height = 9, units = "in", res = 300)
pheatmap(
  rg_ordered,
  color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  breaks = seq(-1, 1, length.out = 101),
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  annotation_row = ann_row,
  annotation_colors = ann_colors,
  fontsize = 7,
  fontsize_row = 6.5,
  fontsize_col = 6.5,
  main = "Genetic correlation matrix (LDSC rg)\nordered by phenotypic community",
  border_color = NA
)
dev.off()
cat("Saved: heatmap\n")

# --- Panel B: Dendrogram colored by phenotypic community ---

png(file.path(fig_dir, "fig_genetic_vs_phenotypic_communities_dendrogram.png"),
    width = 12, height = 6, units = "in", res = 300)

# Color labels by phenotypic community
label_colors <- comm_colors[compare_dt$pheno_community[match(hc$labels, compare_dt$trait)]]

dend <- as.dendrogram(hc)

# Custom label coloring function
color_labels <- function(n) {
  if (is.leaf(n)) {
    a <- attributes(n)
    labCol <- label_colors[which(hc$labels == a$label)]
    attr(n, "nodePar") <- c(a$nodePar, list(lab.col = labCol, lab.cex = 0.7, pch = NA))
  }
  n
}
dend <- dendrapply(dend, color_labels)

par(mar = c(8, 4, 3, 1))
plot(dend, main = "Hierarchical clustering of 29 traits by genetic correlation (Ward.D2)",
     ylab = "1 - rg distance")

# Add legend
legend("topright",
       legend = c("C1: Gut-brain axis",
                   "C2: Uremic-brain axis",
                   "C3: Affective-addictive",
                   "C4: Cardiometabolic-respiratory"),
       col = comm_colors, pch = 15, cex = 0.8, bty = "n",
       title = "Phenotypic community")

dev.off()
cat("Saved: dendrogram\n")

# --- Panel C: Alluvial / comparison barplot ---

# Simple cross-tabulation visualization
cross_tab <- table(
  Phenotypic = compare_dt$pheno_community,
  Genetic    = compare_dt$hclust_k4
)

png(file.path(fig_dir, "fig_genetic_vs_phenotypic_communities_crosstab.png"),
    width = 7, height = 5, units = "in", res = 300)

# Mosaic-like grouped barplot
cross_df <- as.data.frame(cross_tab)
ggplot(cross_df, aes(x = Phenotypic, y = Freq, fill = Genetic)) +
  geom_bar(stat = "identity", position = "stack", color = "white", linewidth = 0.3) +
  scale_fill_manual(values = hc_colors,
                    name = "Genetic cluster\n(hierarchical k=4)") +
  labs(x = "Phenotypic community",
       y = "Number of traits",
       title = "Concordance: phenotypic vs genetic communities",
       subtitle = sprintf("Adjusted Rand Index = %.3f", ari_hc)) +
  theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank())

dev.off()
cat("Saved: crosstab barplot\n")

# ----------------------------------------------------------
# 9. Save comparison table
# ----------------------------------------------------------

fwrite(compare_dt, file.path(tab_dir, "genetic_vs_phenotypic_community_comparison.csv"))
cat("\nSaved:", file.path(tab_dir, "genetic_vs_phenotypic_community_comparison.csv"), "\n")

cat("\n===== Done =====\n")
