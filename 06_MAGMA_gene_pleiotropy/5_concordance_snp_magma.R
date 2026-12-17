# ----------------------------------------------------------
# 0. Input / output paths
# ----------------------------------------------------------

BASE_DIR <- "."

IN_FILE <- file.path(
  BASE_DIR,
  "pleiotropy_pathway_enrichment_full500_community_icd_entrez/integrated_all/community_group_gene_membership.csv"
)

OUT_DIR <- file.path(
  BASE_DIR,
  "pleiotropy_pathway_enrichment_full500_concordance_number"
)

# Set TRUE to remove previous outputs
CLEAN_OUT_DIR <- FALSE

if (CLEAN_OUT_DIR && dir.exists(OUT_DIR)) {
  unlink(OUT_DIR, recursive = TRUE, force = TRUE)
}

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ----------------------------------------------------------
# 1. Load packages and data
# ----------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(stringr)
})

pleio_gene_full <- fread(IN_FILE)

# ----------------------------------------------------------
# 2. Basic checks and formatting
# ----------------------------------------------------------

required_cols <- c(
  "group", "Trait", "ENTREZID", "SYMBOL",
  "in_pleio", "in_magma", "tier_gene"
)

missing_cols <- setdiff(required_cols, names(pleio_gene_full))

if (length(missing_cols) > 0) {
  stop(
    "Missing required columns: ",
    paste(missing_cols, collapse = ", ")
  )
}

pleio_gene_full <- pleio_gene_full %>%
  mutate(
    group = as.character(group),
    Trait = as.character(Trait),
    ENTREZID = as.character(ENTREZID),
    SYMBOL = as.character(SYMBOL),
    in_pleio = case_when(
      in_pleio %in% c(TRUE, "TRUE", "True", "true", "1", 1) ~ TRUE,
      in_pleio %in% c(FALSE, "FALSE", "False", "false", "0", 0) ~ FALSE,
      TRUE ~ NA
    ),
    in_magma = case_when(
      in_magma %in% c(TRUE, "TRUE", "True", "true", "1", 1) ~ TRUE,
      in_magma %in% c(FALSE, "FALSE", "False", "false", "0", 0) ~ FALSE,
      TRUE ~ NA
    ),
    tier_gene = as.integer(tier_gene)
  )


# Remove rows without Entrez ID if any
pleio_gene_full_valid <- pleio_gene_full %>%
  filter(!is.na(ENTREZID), ENTREZID != "")

# Save cleaned input
fwrite(
  pleio_gene_full_valid,
  file.path(OUT_DIR, "cleaned_integrated_pleiotropic_gene_table.csv")
)

# ----------------------------------------------------------
# 3. Define concordance categories
# ----------------------------------------------------------
# tier_gene definition used here:
# tier 0 = same trait-pair SNP-MAGMA concordance + novel MDD-comorbidity pleiotropic locus
# tier 1 = same trait-pair SNP-MAGMA concordance, non-novel / previously implicated locus
# tier 2 = gene appears in both SNP-level and MAGMA analyses, but not for the same trait pair
# tier 3 = gene appears in only one analytical layer

pleio_gene_full_valid <- pleio_gene_full_valid %>%
  mutate(
    concordance_class = case_when(
      tier_gene == 0 ~ "same_pair_concordant_novel",
      tier_gene == 1 ~ "same_pair_concordant_non_novel",
      tier_gene == 2 ~ "overlap_any_trait_not_same_pair",
      tier_gene == 3 ~ "single_layer_only",
      TRUE ~ "unknown"
    ),
    same_pair_concordant = tier_gene %in% c(0, 1),
    novel_same_pair_concordant = tier_gene == 0,
    nonnovel_same_pair_concordant = tier_gene == 1,
    overlap_any_trait = tier_gene %in% c(0, 1, 2)
  )

# ----------------------------------------------------------
# 4. Overall manuscript numbers
# ----------------------------------------------------------

overall_summary <- pleio_gene_full_valid %>%
  summarise(
    total_trait_gene_rows = n(),
    unique_entrez_genes = n_distinct(ENTREZID),
    unique_gene_symbols = n_distinct(SYMBOL),
    snp_level_trait_gene_rows = sum(in_pleio, na.rm = TRUE),
    snp_level_unique_entrez_genes = n_distinct(ENTREZID[in_pleio]),
    magma_trait_gene_rows = sum(in_magma, na.rm = TRUE),
    magma_unique_entrez_genes = n_distinct(ENTREZID[in_magma]),
    same_pair_concordant_trait_gene_rows = sum(same_pair_concordant, na.rm = TRUE),
    same_pair_concordant_unique_entrez_genes = n_distinct(ENTREZID[same_pair_concordant]),
    novel_same_pair_concordant_trait_gene_rows = sum(novel_same_pair_concordant, na.rm = TRUE),
    novel_same_pair_concordant_unique_entrez_genes = n_distinct(ENTREZID[novel_same_pair_concordant]),
    nonnovel_same_pair_concordant_trait_gene_rows = sum(nonnovel_same_pair_concordant, na.rm = TRUE),
    nonnovel_same_pair_concordant_unique_entrez_genes = n_distinct(ENTREZID[nonnovel_same_pair_concordant]),
    overlap_any_trait_rows = sum(overlap_any_trait, na.rm = TRUE),
    overlap_any_trait_unique_entrez_genes = n_distinct(ENTREZID[overlap_any_trait])
  )

fwrite(
  overall_summary,
  file.path(OUT_DIR, "summary_overall_integrated_gene_concordance.csv")
)

# ----------------------------------------------------------
# 5. Concordance by tier
# ----------------------------------------------------------

summary_by_tier <- pleio_gene_full_valid %>%
  group_by(tier_gene, concordance_class) %>%
  summarise(
    trait_gene_rows = n(),
    unique_entrez_genes = n_distinct(ENTREZID),
    unique_gene_symbols = n_distinct(SYMBOL),
    .groups = "drop"
  ) %>%
  arrange(tier_gene)

fwrite(
  summary_by_tier,
  file.path(OUT_DIR, "summary_by_tier_gene.csv")
)

# ----------------------------------------------------------
# 6. Same-pair SNP-MAGMA concordant table
# ----------------------------------------------------------

concordant_same_pair <- pleio_gene_full_valid %>%
  filter(same_pair_concordant) %>%
  arrange(tier_gene, group, Trait, SYMBOL)

fwrite(
  concordant_same_pair,
  file.path(OUT_DIR, "snp_magma_same_pair_concordant_trait_gene_rows.csv")
)

concordant_unique_genes <- concordant_same_pair %>%
  distinct(ENTREZID, SYMBOL) %>%
  arrange(SYMBOL)

fwrite(
  concordant_unique_genes,
  file.path(OUT_DIR, "snp_magma_same_pair_concordant_unique_genes.csv")
)

# ----------------------------------------------------------
# 7. Novel vs non-novel same-pair concordance
# ----------------------------------------------------------

concordance_by_novel_status <- concordant_same_pair %>%
  mutate(
    locus_status = case_when(
      tier_gene == 0 ~ "novel_MDD_comorbidity_pleiotropic_locus",
      tier_gene == 1 ~ "non_novel_or_previously_implicated_locus",
      TRUE ~ "other"
    )
  ) %>%
  group_by(locus_status) %>%
  summarise(
    trait_gene_rows = n(),
    unique_entrez_genes = n_distinct(ENTREZID),
    unique_gene_symbols = n_distinct(SYMBOL),
    gene_symbols = paste(sort(unique(SYMBOL)), collapse = "; "),
    .groups = "drop"
  ) %>%
  arrange(locus_status)

fwrite(
  concordance_by_novel_status,
  file.path(OUT_DIR, "summary_concordance_by_novel_status.csv")
)

novel_concordant_genes <- concordant_same_pair %>%
  filter(tier_gene == 0) %>%
  select(group, Trait, ENTREZID, SYMBOL, in_pleio, in_magma, tier_gene, concordance_class) %>%
  arrange(group, Trait, SYMBOL)

fwrite(
  novel_concordant_genes,
  file.path(OUT_DIR, "novel_snp_magma_same_pair_concordant_genes.csv")
)

# ----------------------------------------------------------
# 8. Concordance by community
# ----------------------------------------------------------

summary_by_community <- pleio_gene_full_valid %>%
  group_by(group) %>%
  summarise(
    total_trait_gene_rows = n(),
    unique_entrez_genes = n_distinct(ENTREZID),
    snp_level_unique_entrez_genes = n_distinct(ENTREZID[in_pleio]),
    magma_unique_entrez_genes = n_distinct(ENTREZID[in_magma]),
    same_pair_concordant_trait_gene_rows = sum(same_pair_concordant, na.rm = TRUE),
    same_pair_concordant_unique_entrez_genes = n_distinct(ENTREZID[same_pair_concordant]),
    novel_same_pair_concordant_trait_gene_rows = sum(novel_same_pair_concordant, na.rm = TRUE),
    novel_same_pair_concordant_unique_entrez_genes = n_distinct(ENTREZID[novel_same_pair_concordant]),
    overlap_any_trait_unique_entrez_genes = n_distinct(ENTREZID[overlap_any_trait]),
    .groups = "drop"
  ) %>%
  arrange(group)

fwrite(
  summary_by_community,
  file.path(OUT_DIR, "summary_concordance_by_community.csv")
)

# ----------------------------------------------------------
# 9. Concordance by trait
# ----------------------------------------------------------

summary_by_trait <- pleio_gene_full_valid %>%
  group_by(group, Trait) %>%
  summarise(
    total_trait_gene_rows = n(),
    unique_entrez_genes = n_distinct(ENTREZID),
    snp_level_unique_entrez_genes = n_distinct(ENTREZID[in_pleio]),
    magma_unique_entrez_genes = n_distinct(ENTREZID[in_magma]),
    same_pair_concordant_trait_gene_rows = sum(same_pair_concordant, na.rm = TRUE),
    same_pair_concordant_unique_entrez_genes = n_distinct(ENTREZID[same_pair_concordant]),
    novel_same_pair_concordant_trait_gene_rows = sum(novel_same_pair_concordant, na.rm = TRUE),
    novel_same_pair_concordant_unique_entrez_genes = n_distinct(ENTREZID[novel_same_pair_concordant]),
    same_pair_concordant_symbols = paste(sort(unique(SYMBOL[same_pair_concordant])), collapse = "; "),
    .groups = "drop"
  ) %>%
  arrange(group, desc(same_pair_concordant_unique_entrez_genes), Trait)

fwrite(
  summary_by_trait,
  file.path(OUT_DIR, "summary_concordance_by_trait.csv")
)

# ----------------------------------------------------------
# 10. Check whether C2 has any integrated pleiotropic genes
# ----------------------------------------------------------

community_presence <- pleio_gene_full_valid %>%
  count(group, name = "trait_gene_rows") %>%
  arrange(group)

fwrite(
  community_presence,
  file.path(OUT_DIR, "community_presence_check.csv")
)

c2_rows <- pleio_gene_full_valid %>%
  filter(str_detect(group, "^C2|C2_"))

c2_check <- data.frame(
  c2_present = nrow(c2_rows) > 0,
  c2_trait_gene_rows = nrow(c2_rows),
  c2_unique_entrez_genes = ifelse(nrow(c2_rows) > 0, n_distinct(c2_rows$ENTREZID), 0)
)

fwrite(
  c2_check,
  file.path(OUT_DIR, "C2_integrated_gene_check.csv")
)

# ----------------------------------------------------------
# 11. Manuscript-ready text summary
# ----------------------------------------------------------

get_scalar <- function(df, col) {
  as.character(df[[col]][1])
}

manuscript_lines <- c(
  "Integrated pleiotropic gene concordance summary",
  "--------------------------------------------------",
  paste0(
    "The integrated pleiotropic gene set contained ",
    get_scalar(overall_summary, "total_trait_gene_rows"),
    " trait-gene rows corresponding to ",
    get_scalar(overall_summary, "unique_entrez_genes"),
    " unique Entrez genes."
  ),
  paste0(
    "SNP-level pleiotropy mapped to ",
    get_scalar(overall_summary, "snp_level_unique_entrez_genes"),
    " unique Entrez genes, while MAGMA gene-level pleiotropy identified ",
    get_scalar(overall_summary, "magma_unique_entrez_genes"),
    " unique Entrez genes."
  ),
  paste0(
    "Same-pair SNP-MAGMA concordance was observed for ",
    get_scalar(overall_summary, "same_pair_concordant_trait_gene_rows"),
    " trait-gene rows corresponding to ",
    get_scalar(overall_summary, "same_pair_concordant_unique_entrez_genes"),
    " unique Entrez genes."
  ),
  paste0(
    "Novel same-pair concordance was observed for ",
    get_scalar(overall_summary, "novel_same_pair_concordant_trait_gene_rows"),
    " trait-gene rows corresponding to ",
    get_scalar(overall_summary, "novel_same_pair_concordant_unique_entrez_genes"),
    " unique Entrez genes."
  ),
  paste0(
    "Non-novel or previously implicated same-pair concordance was observed for ",
    get_scalar(overall_summary, "nonnovel_same_pair_concordant_trait_gene_rows"),
    " trait-gene rows corresponding to ",
    get_scalar(overall_summary, "nonnovel_same_pair_concordant_unique_entrez_genes"),
    " unique Entrez genes."
  ),
  paste0(
    "C2 present in integrated pleiotropic gene table: ",
    c2_check$c2_present[1],
    "; C2 trait-gene rows: ",
    c2_check$c2_trait_gene_rows[1],
    "; C2 unique Entrez genes: ",
    c2_check$c2_unique_entrez_genes[1],
    "."
  ),
  "",
  "Novel same-pair concordant genes:",
  paste(sort(unique(novel_concordant_genes$SYMBOL)), collapse = ", ")
)

writeLines(
  manuscript_lines,
  con = file.path(OUT_DIR, "manuscript_ready_concordance_summary.txt")
)

# ----------------------------------------------------------
# 12. Print key outputs to console
# ----------------------------------------------------------

cat("\n============================================================\n")
cat("Overall integrated gene concordance summary\n")
cat("============================================================\n")
print(overall_summary)

cat("\n============================================================\n")
cat("Summary by tier_gene\n")
cat("============================================================\n")
print(summary_by_tier)

cat("\n============================================================\n")
cat("Novel vs non-novel same-pair concordance\n")
cat("============================================================\n")
print(concordance_by_novel_status)

cat("\n============================================================\n")
cat("Summary by community\n")
cat("============================================================\n")
print(summary_by_community)

cat("\n============================================================\n")
cat("C2 check\n")
cat("============================================================\n")
print(c2_check)

cat("\n============================================================\n")
cat("Novel concordant genes\n")
cat("============================================================\n")
print(novel_concordant_genes)

cat("\nDone. Outputs written to:\n")
cat(OUT_DIR, "\n")