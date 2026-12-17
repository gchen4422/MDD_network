############################################################
# Pathway and tissue enrichment using full integrated
# pleiotropy gene set -- ENTREZID-based ORA
#
# Input:
#   tier_gene_step8_magma_updated.csv
#
# Required input columns:
#   Trait, ENTREZID, SYMBOL, in_pleio, in_magma, tier_gene
#
# Primary analysis:
#   integrated_all = genes supported by either:
#       1. SNP-level horizontal pleiotropy mapping
#       2. MAGMA gene-level pleiotropy
#
# Sensitivity analyses:
#   magma_supported        = MAGMA-supported genes only
#   concordant_same_trait  = SNP + MAGMA support for same trait-gene pair
#   gene_overlap_any_trait = genes appearing in both analyses, even if not
#                            for the same trait
#
# Grouping analyses:
#   1. network community
#   2. ICD category
#
# Supplementary:
#   per-trait pathway and tissue/cell-type enrichment for integrated_all
#
# Important:
#   - ORA uses ENTREZID, not gene symbols.
#   - Output tables also include SYMBOL for readability.
#   - evcodes = TRUE is used so overlapping genes are returned.
#   - quote = "auto" is used for all CSV outputs to avoid corrupted rows
#     when pathway names contain commas.
############################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(data.table)
  library(tibble)
  library(purrr)
  library(ggplot2)
  library(forcats)
  library(gprofiler2)
})

# ----------------------------------------------------------
# 0. Input / output paths
# ----------------------------------------------------------

BASE_DIR <- "."

IN_FILE <- file.path(
  BASE_DIR,
  "tier_gene_step8_magma_updated.csv"
)

OUT_DIR <- file.path(
  BASE_DIR,
  "pleiotropy_pathway_enrichment_full500_community_icd_entrez"
)

# Set TRUE to remove previous outputs
CLEAN_OUT_DIR <- FALSE

if (CLEAN_OUT_DIR && dir.exists(OUT_DIR)) {
  unlink(OUT_DIR, recursive = TRUE, force = TRUE)
}

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

pleio_gene_full <- fread(IN_FILE)

# ----------------------------------------------------------
# 1. Helper functions for I/O and cleaning
# ----------------------------------------------------------

to_logical <- function(x) {
  if (is.logical(x)) {
    return(ifelse(is.na(x), FALSE, x))
  }
  
  x_chr <- tolower(trimws(as.character(x)))
  x_chr %in% c("true", "t", "1", "yes", "y")
}

prepare_for_csv <- function(df) {
  if (is.null(df) || nrow(df) == 0) {
    return(data.table())
  }
  
  df <- as.data.frame(df)
  
  for (nm in names(df)) {
    if (is.list(df[[nm]])) {
      df[[nm]] <- vapply(
        df[[nm]],
        function(z) {
          z <- unlist(z)
          z <- as.character(z)
          z <- z[!is.na(z)]
          paste(z, collapse = "|")
        },
        character(1)
      )
    }
  }
  
  as.data.table(df)
}

safe_fwrite <- function(df, path) {
  if (is.null(df) || nrow(df) == 0) {
    fwrite(
      data.table(note = "no results"),
      path,
      sep = ",",
      quote = "auto"
    )
  } else {
    fwrite(
      prepare_for_csv(df),
      path,
      sep = ",",
      quote = "auto"
    )
  }
}

read_result <- function(path) {
  if (!file.exists(path)) {
    return(tibble(note = "file does not exist"))
  }
  
  x <- fread(path) %>% as_tibble()
  
  if ("note" %in% names(x)) {
    return(x)
  }
  
  x
}

has_required_cols <- function(df, cols) {
  !is.null(df) &&
    nrow(df) > 0 &&
    !("note" %in% names(df)) &&
    all(cols %in% names(df))
}

# ----------------------------------------------------------
# 2. Clean full integrated pleiotropic gene table
# ----------------------------------------------------------

pleio_genes_annot <- as_tibble(pleio_gene_full) %>%
  mutate(
    Trait     = as.character(Trait),
    ENTREZID  = as.character(ENTREZID),
    SYMBOL    = trimws(as.character(SYMBOL)),
    in_pleio  = to_logical(in_pleio),
    in_magma  = to_logical(in_magma),
    tier_gene = as.integer(tier_gene)
  ) %>%
  filter(
    !is.na(Trait),
    !is.na(SYMBOL),
    SYMBOL != "",
    !is.na(ENTREZID),
    ENTREZID != ""
  ) %>%
  distinct(Trait, ENTREZID, SYMBOL, in_pleio, in_magma, tier_gene)

cat("\n========== Input gene table ==========\n")
cat(sprintf("Total trait-gene rows: %d\n", nrow(pleio_genes_annot)))
cat(sprintf("Unique Entrez genes overall: %d\n", n_distinct(pleio_genes_annot$ENTREZID)))
cat(sprintf("Unique gene symbols overall: %d\n", n_distinct(pleio_genes_annot$SYMBOL)))
cat(sprintf("Unique traits: %d\n", n_distinct(pleio_genes_annot$Trait)))
cat("======================================\n\n")

# ----------------------------------------------------------
# 3. Trait -> network community / ICD category lookup
# ----------------------------------------------------------

trait_lookup <- tribble(
  ~trait,                         ~community, ~community_group,                             ~icd_category,

  # C1: Gut-brain axis (9 traits)
  "Back pain",                    "C1",       "C1_gut_brain_axis",          "symptoms",
  "GERD",                         "C1",       "C1_gut_brain_axis",          "digestive",
  "Abdominal pain",               "C1",       "C1_gut_brain_axis",          "symptoms",
  "Vomitting",                    "C1",       "C1_gut_brain_axis",          "symptoms",
  "Constipation",                 "C1",       "C1_gut_brain_axis",          "digestive",
  "Headache",                     "C1",       "C1_gut_brain_axis",          "neurological",
  "Fibromyalgia",                 "C1",       "C1_gut_brain_axis",          "symptoms",
  "Spondylosis",                  "C1",       "C1_gut_brain_axis",          "musculoskeletal",
  "IBS",                          "C1",       "C1_gut_brain_axis",          "digestive",
  "Irritable Bowel Syndrome",     "C1",       "C1_gut_brain_axis",          "digestive",

  # C2: Uremic-brain axis (7 traits)
  "Symptoms mulitple systems",    "C2",       "C2_uremic_brain_axis",               "symptoms",
  "Symptoms multiple systems",    "C2",       "C2_uremic_brain_axis",               "symptoms",
  "Urinary tract infection",      "C2",       "C2_uremic_brain_axis",               "genitourinary",
  "Anemia",                       "C2",       "C2_uremic_brain_axis",               "hematopoietic",
  "Hypovolemia",                  "C2",       "C2_uremic_brain_axis",               "endocrine/metabolic",
  "Urinary incontinence",         "C2",       "C2_uremic_brain_axis",               "genitourinary",
  "Altered mental status",        "C2",       "C2_uremic_brain_axis",               "mental disorders",
  "Acute renal failure",          "C2",       "C2_uremic_brain_axis",               "genitourinary",

  # C3: Affective-addictive (4 traits, excl MDD)
  "Anxiety",                      "C3",       "C3_affective_addictive",          "mental disorders",
  "Anxiety disorder",             "C3",       "C3_affective_addictive",          "mental disorders",
  "Bipolar",                      "C3",       "C3_affective_addictive",          "mental disorders",
  "Bipolar disorder",             "C3",       "C3_affective_addictive",          "mental disorders",
  "Alcoholism",                   "C3",       "C3_affective_addictive",          "mental disorders",
  "Alcohol-related disorders",    "C3",       "C3_affective_addictive",          "mental disorders",
  "Tobacco use disorder",         "C3",       "C3_affective_addictive",          "mental disorders",

  # C4: Cardiometabolic-respiratory (9 traits)
  "BMI",                          "C4",       "C4_cardiometabolic_respiratory",             "endocrine/metabolic",
  "Obesity",                      "C4",       "C4_cardiometabolic_respiratory",             "endocrine/metabolic",
  "Osteoarthrosis",               "C4",       "C4_cardiometabolic_respiratory",             "musculoskeletal",
  "Chest pain",                   "C4",       "C4_cardiometabolic_respiratory",             "circulatory system",
  "Sleep apnea",                  "C4",       "C4_cardiometabolic_respiratory",             "neurological",
  "Obstructive sleep apnea",      "C4",       "C4_cardiometabolic_respiratory",             "neurological",
  "Chronic airway obstruction",   "C4",       "C4_cardiometabolic_respiratory",             "respiratory",
  "Asthma",                       "C4",       "C4_cardiometabolic_respiratory",             "respiratory",
  "Essential hypertension",       "C4",       "C4_cardiometabolic_respiratory",             "circulatory system",
  "Hyperlipidemia",               "C4",       "C4_cardiometabolic_respiratory",             "endocrine/metabolic",
  "Type 2 diabetes",              "C4",       "C4_cardiometabolic_respiratory",             "endocrine/metabolic"
)

norm_trait <- function(x) {
  x <- as.character(x)
  x <- gsub("([a-z])([A-Z])", "\\1 \\2", x)
  x <- tolower(x)
  x <- gsub("_useful$", "", x)
  x <- gsub("[^a-z0-9]+", " ", x)
  x <- gsub("\\s+", " ", x)
  trimws(x)
}

trait_lookup_norm <- trait_lookup %>%
  mutate(trait_norm = norm_trait(trait)) %>%
  distinct(trait_norm, .keep_all = TRUE) %>%
  dplyr::select(-trait)

pleio_with_grp <- pleio_genes_annot %>%
  mutate(trait_norm = norm_trait(Trait)) %>%
  left_join(trait_lookup_norm, by = "trait_norm") %>%
  dplyr::select(-trait_norm)

# ----------------------------------------------------------
# 4. Trait mapping diagnostic
# ----------------------------------------------------------

all_traits_in_data <- sort(unique(pleio_genes_annot$Trait))
lookup_norm <- trait_lookup_norm$trait_norm
unmapped_raw <- all_traits_in_data[!norm_trait(all_traits_in_data) %in% lookup_norm]

cat("\n========== Trait mapping diagnostic ==========\n")
cat(sprintf("Unique traits in data: %d\n", length(all_traits_in_data)))
cat(sprintf("Unmapped traits: %d\n\n", length(unmapped_raw)))

if (length(unmapped_raw) > 0) {
  cat("UNMAPPED traits:\n")
  print(unmapped_raw)
} else {
  cat("All traits mapped.\n")
}

mapping_status <- pleio_with_grp %>%
  group_by(Trait) %>%
  summarise(
    n_gene_rows = n(),
    n_entrez_genes = n_distinct(ENTREZID),
    n_gene_symbols = n_distinct(SYMBOL),
    community = first(community),
    community_group = first(community_group),
    icd_category = first(icd_category),
    mapped = !is.na(first(community_group)) & !is.na(first(icd_category)),
    .groups = "drop"
  ) %>%
  arrange(community_group, icd_category, Trait)

cat("\nPer-trait mapping status:\n")
print(mapping_status, n = Inf)
cat("==============================================\n\n")

safe_fwrite(
  mapping_status,
  file.path(OUT_DIR, "trait_mapping_status.csv")
)

if (any(!mapping_status$mapped)) {
  stop("Some traits were not mapped. Please update trait_lookup before running enrichment.")
}

# ----------------------------------------------------------
# 5. Gene count summaries
# ----------------------------------------------------------

cat("\nGene counts per network community:\n")

community_counts <- pleio_with_grp %>%
  filter(!is.na(community_group)) %>%
  group_by(community, community_group) %>%
  summarise(
    n_traits = n_distinct(Trait),
    n_gene_rows = n(),
    n_entrez_genes = n_distinct(ENTREZID),
    n_gene_symbols = n_distinct(SYMBOL),
    .groups = "drop"
  ) %>%
  arrange(community)

print(community_counts)

safe_fwrite(
  community_counts,
  file.path(OUT_DIR, "community_gene_counts_integrated_all.csv")
)

cat("\nGene counts per ICD category:\n")

icd_counts <- pleio_with_grp %>%
  filter(!is.na(icd_category)) %>%
  group_by(icd_category) %>%
  summarise(
    n_traits = n_distinct(Trait),
    n_gene_rows = n(),
    n_entrez_genes = n_distinct(ENTREZID),
    n_gene_symbols = n_distinct(SYMBOL),
    .groups = "drop"
  ) %>%
  arrange(desc(n_entrez_genes))

print(icd_counts)

safe_fwrite(
  icd_counts,
  file.path(OUT_DIR, "icd_category_gene_counts_integrated_all.csv")
)

# ----------------------------------------------------------
# 6. Entrez -> symbol lookup and intersection annotation
# ----------------------------------------------------------

entrez_symbol_map <- pleio_with_grp %>%
  distinct(ENTREZID, SYMBOL) %>%
  mutate(
    ENTREZID = as.character(ENTREZID),
    SYMBOL = as.character(SYMBOL)
  ) %>%
  arrange(ENTREZID, SYMBOL)

safe_fwrite(
  entrez_symbol_map,
  file.path(OUT_DIR, "entrez_symbol_map_from_input.csv")
)

parse_intersection_ids <- function(x) {
  if (is.null(x) || length(x) == 0 || all(is.na(x))) {
    return(character(0))
  }
  
  x <- unlist(x)
  x <- as.character(x)
  x <- x[!is.na(x)]
  
  out <- unlist(strsplit(x, split = "[,|;[:space:]]+"))
  out <- trimws(out)
  out <- gsub("^ENTREZGENE_ACC:", "", out)
  out <- out[out != ""]
  unique(out)
}

add_intersection_symbols <- function(df, id_map = entrez_symbol_map) {
  if (is.null(df) || nrow(df) == 0) {
    return(df)
  }
  
  if (!("intersection" %in% names(df))) {
    return(df)
  }
  
  df %>%
    rowwise() %>%
    mutate(
      intersection_entrez = {
        ids <- parse_intersection_ids(intersection)
        ids_from_symbol <- id_map$ENTREZID[match(ids, id_map$SYMBOL)]
        ids_final <- ifelse(ids %in% id_map$ENTREZID, ids, ids_from_symbol)
        ids_final <- ids_final[!is.na(ids_final)]
        paste(unique(ids_final), collapse = "|")
      },
      intersection_symbols = {
        ids <- parse_intersection_ids(intersection)
        
        syms_from_entrez <- id_map$SYMBOL[match(ids, id_map$ENTREZID)]
        syms_from_symbol <- id_map$SYMBOL[match(ids, id_map$SYMBOL)]
        
        syms <- ifelse(!is.na(syms_from_entrez), syms_from_entrez, syms_from_symbol)
        syms <- syms[!is.na(syms)]
        paste(unique(syms), collapse = "|")
      }
    ) %>%
    ungroup()
}

# ----------------------------------------------------------
# 7. Enrichment helper functions
# ----------------------------------------------------------

pathway_sources <- c("GO:BP", "GO:CC", "GO:MF", "REAC", "KEGG", "WP")
tissue_sources  <- c("HPA", "GTEx")

run_gost <- function(genes,
                     label,
                     sources = pathway_sources,
                     min_genes = 5,
                     significant = FALSE,
                     exclude_iea = TRUE,
                     custom_bg = NULL) {
  
  # IMPORTANT: genes should be ENTREZ IDs
  genes <- unique(as.character(genes))
  genes <- genes[!is.na(genes) & genes != ""]
  
  if (length(genes) < min_genes) {
    message(sprintf("  [skip] %s: only %d genes (< %d)", label, length(genes), min_genes))
    return(NULL)
  }
  
  domain_scope_value <- if (is.null(custom_bg)) "annotated" else "custom"
  
  res <- tryCatch(
    gost(
      query             = genes,
      organism          = "hsapiens",
      ordered_query     = FALSE,
      significant       = significant,
      correction_method = "g_SCS",
      domain_scope      = domain_scope_value,
      exclude_iea       = exclude_iea,
      sources           = sources,
      custom_bg         = custom_bg,
      numeric_ns        = "ENTREZGENE_ACC",
      evcodes           = TRUE
    ),
    error = function(e) {
      message("  [error] ", label, ": ", e$message)
      NULL
    }
  )
  
  if (is.null(res) || is.null(res$result)) {
    return(NULL)
  }
  
  res$result %>%
    mutate(
      query_label = label,
      input_gene_n = length(genes)
    ) %>%
    relocate(query_label, input_gene_n) %>%
    add_intersection_symbols()
}

filter_pathway_hits <- function(df,
                                alpha = 0.05,
                                min_term_size = 20,
                                max_term_size = 3000,
                                min_intersection = 3) {
  
  required <- c("p_value", "term_size", "intersection_size", "source")
  
  if (!has_required_cols(df, required)) {
    return(tibble())
  }
  
  df %>%
    filter(
      p_value < alpha,
      term_size >= min_term_size,
      term_size <= max_term_size,
      intersection_size >= min_intersection,
      !grepl("^MIRNA:", source),
      !source %in% c("HPA", "GTEx")
    )
}

filter_tissue_hits <- function(df,
                               alpha = 0.05,
                               min_intersection = 5,
                               max_term_size = 3000) {
  
  required <- c("p_value", "intersection_size", "source", "term_size")
  
  if (!has_required_cols(df, required)) {
    return(tibble())
  }
  
  df %>%
    filter(
      p_value < alpha,
      intersection_size >= min_intersection,
      term_size <= max_term_size,
      source %in% c("HPA", "GTEx")
    )
}

pool_and_enrich <- function(df,
                            group_col,
                            sources = pathway_sources,
                            label_prefix = "",
                            min_genes = 5,
                            custom_bg = NULL) {
  
  pooled <- df %>%
    filter(
      !is.na(.data[[group_col]]),
      !is.na(ENTREZID),
      ENTREZID != ""
    ) %>%
    group_by(.group = .data[[group_col]]) %>%
    summarise(
      genes = list(sort(unique(as.character(ENTREZID)))),
      symbols = list(sort(unique(as.character(SYMBOL)))),
      n_traits = n_distinct(Trait),
      n_gene_rows = n(),
      .groups = "drop"
    ) %>%
    mutate(
      n_entrez_genes = lengths(genes),
      n_gene_symbols = lengths(symbols),
      symbol_list = vapply(symbols, paste, collapse = "|", FUN.VALUE = character(1))
    ) %>%
    rename(!!group_col := .group)
  
  results <- map2(
    pooled$genes,
    pooled[[group_col]],
    ~ run_gost(
      genes = .x,
      label = paste0(label_prefix, .y),
      sources = sources,
      min_genes = min_genes,
      custom_bg = custom_bg
    )
  ) %>%
    set_names(pooled[[group_col]]) %>%
    compact()
  
  list(
    pooled = pooled,
    pooled_summary = pooled %>% dplyr::select(-genes, -symbols),
    results = results,
    df = bind_rows(results)
  )
}

write_gene_membership <- function(df, group_col, out_file) {
  membership <- df %>%
    filter(!is.na(.data[[group_col]])) %>%
    distinct(
      group = .data[[group_col]],
      Trait,
      ENTREZID,
      SYMBOL,
      in_pleio,
      in_magma,
      tier_gene
    ) %>%
    arrange(group, Trait, SYMBOL)
  
  safe_fwrite(membership, out_file)
}

# ----------------------------------------------------------
# 8. Define primary and sensitivity gene sets
# ----------------------------------------------------------

analysis_sets <- list(
  integrated_all = pleio_with_grp %>%
    filter(in_pleio == TRUE | in_magma == TRUE),
  
  magma_supported = pleio_with_grp %>%
    filter(in_magma == TRUE),
  
  concordant_same_trait = pleio_with_grp %>%
    filter(tier_gene %in% c(0L, 1L)),
  
  gene_overlap_any_trait = pleio_with_grp %>%
    filter(tier_gene %in% c(0L, 1L, 2L))
)

grouping_vars <- c("community_group", "icd_category")

# Optional custom background.
# IMPORTANT: if used, provide ENTREZ IDs, not gene symbols.
# Example:
# CUSTOM_BG <- all_magma_tested_entrez_ids
CUSTOM_BG <- NULL

# ----------------------------------------------------------
# 9. Run pathway and tissue enrichment
# ----------------------------------------------------------

for (set_name in names(analysis_sets)) {
  
  cat("\n====================================================\n")
  cat("Running enrichment for analysis set:", set_name, "\n")
  cat("====================================================\n")
  
  df_set <- analysis_sets[[set_name]]
  
  set_dir <- file.path(OUT_DIR, set_name)
  dir.create(set_dir, recursive = TRUE, showWarnings = FALSE)
  
  safe_fwrite(
    df_set %>% arrange(Trait, SYMBOL),
    file.path(set_dir, paste0(set_name, "_input_trait_gene_table.csv"))
  )
  
  for (grp in grouping_vars) {
    
    cat("\n--- Grouping variable:", grp, "---\n")
    
    write_gene_membership(
      df_set,
      group_col = grp,
      out_file = file.path(set_dir, paste0(grp, "_gene_membership.csv"))
    )
    
    # Pathway enrichment
    path_res <- pool_and_enrich(
      df = df_set,
      group_col = grp,
      sources = pathway_sources,
      label_prefix = paste0(set_name, "__"),
      min_genes = 5,
      custom_bg = CUSTOM_BG
    )
    
    safe_fwrite(
      path_res$pooled_summary,
      file.path(set_dir, paste0(grp, "_gene_set_counts.csv"))
    )
    
    safe_fwrite(
      path_res$df,
      file.path(set_dir, paste0(grp, "_gost_pathway_full.csv"))
    )
    
    path_sig <- filter_pathway_hits(path_res$df)
    
    safe_fwrite(
      path_sig,
      file.path(set_dir, paste0(grp, "_gost_pathway_significant.csv"))
    )
    
    # Tissue / cell-type enrichment
    tissue_res <- pool_and_enrich(
      df = df_set,
      group_col = grp,
      sources = tissue_sources,
      label_prefix = paste0(set_name, "__"),
      min_genes = 5,
      custom_bg = CUSTOM_BG
    )
    
    safe_fwrite(
      tissue_res$df,
      file.path(set_dir, paste0(grp, "_gost_tissue_full.csv"))
    )
    
    tissue_sig <- filter_tissue_hits(tissue_res$df)
    
    safe_fwrite(
      tissue_sig,
      file.path(set_dir, paste0(grp, "_gost_tissue_significant.csv"))
    )
  }
}

# ----------------------------------------------------------
# 10. Per-trait enrichment for integrated_all only
#     Supplementary analysis: pathway + tissue/cell-type
# ----------------------------------------------------------

cat("\n--- Per-trait enrichment: integrated_all ---\n")

per_trait_gene_sets <- pleio_with_grp %>%
  filter(in_pleio == TRUE | in_magma == TRUE) %>%
  group_by(Trait) %>%
  summarise(
    genes = list(sort(unique(as.character(ENTREZID)))),
    symbols = list(sort(unique(as.character(SYMBOL)))),
    n_entrez_genes = n_distinct(ENTREZID),
    n_gene_symbols = n_distinct(SYMBOL),
    n_gene_rows = n(),
    .groups = "drop"
  ) %>%
  mutate(
    symbol_list = vapply(symbols, paste, collapse = "|", FUN.VALUE = character(1))
  ) %>%
  arrange(desc(n_entrez_genes))

safe_fwrite(
  per_trait_gene_sets %>% dplyr::select(-genes, -symbols),
  file.path(OUT_DIR, "per_trait_gene_counts_integrated_all.csv")
)

# ------------------------------
# 10a. Per-trait pathway enrichment
# ------------------------------

cat("\n--- Per-trait pathway enrichment: integrated_all ---\n")

per_trait_pathway_results <- map2(
  per_trait_gene_sets$genes,
  per_trait_gene_sets$Trait,
  ~ run_gost(
    genes = .x,
    label = .y,
    sources = pathway_sources,
    min_genes = 5,
    custom_bg = CUSTOM_BG
  )
) %>%
  set_names(per_trait_gene_sets$Trait) %>%
  compact()

per_trait_pathway_df <- bind_rows(per_trait_pathway_results)

safe_fwrite(
  per_trait_pathway_df,
  file.path(OUT_DIR, "per_trait_gost_pathway_full_integrated_all.csv")
)

safe_fwrite(
  filter_pathway_hits(per_trait_pathway_df),
  file.path(OUT_DIR, "per_trait_gost_pathway_significant_integrated_all.csv")
)

# ------------------------------
# 10b. Per-trait tissue/cell-type enrichment
# ------------------------------

cat("\n--- Per-trait tissue/cell-type enrichment: integrated_all ---\n")

per_trait_tissue_results <- map2(
  per_trait_gene_sets$genes,
  per_trait_gene_sets$Trait,
  ~ run_gost(
    genes = .x,
    label = .y,
    sources = tissue_sources,
    min_genes = 5,
    custom_bg = CUSTOM_BG
  )
) %>%
  set_names(per_trait_gene_sets$Trait) %>%
  compact()

per_trait_tissue_df <- bind_rows(per_trait_tissue_results)

safe_fwrite(
  per_trait_tissue_df,
  file.path(OUT_DIR, "per_trait_gost_tissue_full_integrated_all.csv")
)

safe_fwrite(
  filter_tissue_hits(per_trait_tissue_df),
  file.path(OUT_DIR, "per_trait_gost_tissue_significant_integrated_all.csv")
)

# ----------------------------------------------------------
# 11. Heatmap functions
# ----------------------------------------------------------

make_heatmap <- function(full_df,
                         sig_df,
                         group_col,
                         top_n = 10,
                         fill_high = "#b2182b",
                         title = "",
                         subtitle = "") {
  
  required <- c("query_label", "term_id", "term_name", "source", "p_value")
  
  if (!has_required_cols(full_df, required) ||
      !has_required_cols(sig_df, required)) {
    message(sprintf("  [skip heatmap] no significant hits for %s", group_col))
    return(NULL)
  }
  
  candidate_terms <- sig_df %>%
    group_by(query_label) %>%
    arrange(p_value, .by_group = TRUE) %>%
    slice_head(n = top_n) %>%
    pull(term_id) %>%
    unique()
  
  if (length(candidate_terms) == 0) {
    return(NULL)
  }
  
  long <- full_df %>%
    filter(term_id %in% candidate_terms) %>%
    mutate(
      neg_log_p = -log10(p_value),
      group = gsub("^.*__", "", query_label)
    ) %>%
    dplyr::select(group, term_id, term_name, source, neg_log_p)
  
  term_order <- long %>%
    group_by(term_id, term_name) %>%
    summarise(max_nlp = max(neg_log_p, na.rm = TRUE), .groups = "drop") %>%
    arrange(max_nlp) %>%
    pull(term_name)
  
  long <- long %>%
    mutate(term_name = factor(term_name, levels = term_order))
  
  ggplot(long, aes(x = group, y = term_name, fill = neg_log_p)) +
    geom_tile(color = "white", linewidth = 0.3) +
    scale_fill_gradient(
      low = "white",
      high = fill_high,
      name = expression(-log[10]~p)
    ) +
    facet_grid(source ~ ., scales = "free_y", space = "free_y") +
    labs(
      x = group_col,
      y = NULL,
      title = title,
      subtitle = subtitle
    ) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid = element_blank(),
      strip.text.y = element_text(angle = 0, hjust = 0),
      axis.text.x = element_text(angle = 30, hjust = 1),
      plot.title.position = "plot"
    )
}

make_tissue_heatmap <- function(full_df,
                                sig_df,
                                group_col,
                                top_n = 8,
                                title = "",
                                subtitle = "") {
  
  make_heatmap(
    full_df = full_df,
    sig_df = sig_df,
    group_col = group_col,
    top_n = top_n,
    fill_high = "#2166ac",
    title = title,
    subtitle = subtitle
  )
}

# ----------------------------------------------------------
# 12. Main heatmaps for primary integrated_all analysis
# ----------------------------------------------------------

primary_dir <- file.path(OUT_DIR, "integrated_all")

# Community pathway heatmap
comm_full <- read_result(file.path(primary_dir, "community_group_gost_pathway_full.csv"))
comm_sig  <- read_result(file.path(primary_dir, "community_group_gost_pathway_significant.csv"))

p_comm <- make_heatmap(
  full_df = comm_full,
  sig_df = comm_sig,
  group_col = "network community",
  top_n = 10,
  title = "Top pleiotropic pathway enrichments by network community",
  subtitle = "Primary integrated gene set: SNP-level mapped genes union MAGMA pleiotropic genes"
)

if (!is.null(p_comm)) {
  ggsave(
    file.path(primary_dir, "community_pathway_heatmap_integrated_all.png"),
    p_comm,
    width = 9,
    height = max(6, 0.25 * length(unique(p_comm$data$term_name))),
    dpi = 300,
    bg = "white"
  )
}

# ICD-category pathway heatmap
icd_full <- read_result(file.path(primary_dir, "icd_category_gost_pathway_full.csv"))
icd_sig  <- read_result(file.path(primary_dir, "icd_category_gost_pathway_significant.csv"))

p_icd <- make_heatmap(
  full_df = icd_full,
  sig_df = icd_sig,
  group_col = "ICD category",
  top_n = 10,
  title = "Top pleiotropic pathway enrichments by ICD category",
  subtitle = "Primary integrated gene set: SNP-level mapped genes union MAGMA pleiotropic genes"
)

if (!is.null(p_icd)) {
  ggsave(
    file.path(primary_dir, "icd_category_pathway_heatmap_integrated_all.png"),
    p_icd,
    width = 10,
    height = max(6, 0.25 * length(unique(p_icd$data$term_name))),
    dpi = 300,
    bg = "white"
  )
}

# Community tissue heatmap
comm_tissue_full <- read_result(file.path(primary_dir, "community_group_gost_tissue_full.csv"))
comm_tissue_sig  <- read_result(file.path(primary_dir, "community_group_gost_tissue_significant.csv"))

p_comm_tissue <- make_tissue_heatmap(
  full_df = comm_tissue_full,
  sig_df = comm_tissue_sig,
  group_col = "network community",
  top_n = 8,
  title = "Tissue and cell-type enrichments by network community",
  subtitle = "Primary integrated gene set"
)

if (!is.null(p_comm_tissue)) {
  ggsave(
    file.path(primary_dir, "community_tissue_heatmap_integrated_all.png"),
    p_comm_tissue,
    width = 9,
    height = max(5, 0.25 * length(unique(p_comm_tissue$data$term_name))),
    dpi = 300,
    bg = "white"
  )
}

# ICD-category tissue heatmap
icd_tissue_full <- read_result(file.path(primary_dir, "icd_category_gost_tissue_full.csv"))
icd_tissue_sig  <- read_result(file.path(primary_dir, "icd_category_gost_tissue_significant.csv"))

p_icd_tissue <- make_tissue_heatmap(
  full_df = icd_tissue_full,
  sig_df = icd_tissue_sig,
  group_col = "ICD category",
  top_n = 8,
  title = "Tissue and cell-type enrichments by ICD category",
  subtitle = "Primary integrated gene set"
)

if (!is.null(p_icd_tissue)) {
  ggsave(
    file.path(primary_dir, "icd_category_tissue_heatmap_integrated_all.png"),
    p_icd_tissue,
    width = 10,
    height = max(5, 0.25 * length(unique(p_icd_tissue$data$term_name))),
    dpi = 300,
    bg = "white"
  )
}

# ----------------------------------------------------------
# 13. Optional bar plots for top pathways per primary group
# ----------------------------------------------------------

sanitize_filename <- function(x) {
  x <- gsub("[^A-Za-z0-9_]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

make_top_barplots <- function(full_df,
                              out_dir,
                              prefix,
                              top_n = 15) {
  
  sig_df <- filter_pathway_hits(full_df)
  
  if (is.null(sig_df) || nrow(sig_df) == 0) {
    message(sprintf("  [skip barplots] no significant pathway hits for %s", prefix))
    return(NULL)
  }
  
  groups <- sort(unique(sig_df$query_label))
  
  for (grp_label in groups) {
    
    this <- sig_df %>%
      filter(query_label == grp_label) %>%
      arrange(p_value) %>%
      slice_head(n = top_n) %>%
      mutate(term_name = fct_reorder(term_name, -log10(p_value)))
    
    if (nrow(this) == 0) next
    
    clean_group <- gsub("^.*__", "", grp_label)
    
    p <- ggplot(this, aes(x = -log10(p_value), y = term_name, fill = source)) +
      geom_col() +
      labs(
        x = expression(-log[10]~"(adjusted p)"),
        y = NULL,
        title = sprintf("Top pathways — %s", clean_group)
      ) +
      theme_minimal(base_size = 10)
    
    ggsave(
      file.path(
        out_dir,
        sprintf("%s_%s_top_pathways.png", prefix, sanitize_filename(clean_group))
      ),
      p,
      width = 7,
      height = 5,
      dpi = 300,
      bg = "white"
    )
  }
}

make_top_barplots(
  full_df = comm_full,
  out_dir = primary_dir,
  prefix = "community"
)

make_top_barplots(
  full_df = icd_full,
  out_dir = primary_dir,
  prefix = "icd_category"
)

# ----------------------------------------------------------
# 14. Collect significant pathway results across all sets
# ----------------------------------------------------------

collect_significant_results <- function(out_dir, analysis_sets, grouping_vars) {
  
  all_results <- list()
  
  for (set_name in names(analysis_sets)) {
    set_dir <- file.path(out_dir, set_name)
    
    for (grp in grouping_vars) {
      f <- file.path(set_dir, paste0(grp, "_gost_pathway_significant.csv"))
      
      if (!file.exists(f)) next
      
      x <- read_result(f)
      
      if ("note" %in% names(x) || nrow(x) == 0) next
      
      x <- x %>%
        mutate(
          analysis_set = set_name,
          grouping_var = grp
        ) %>%
        relocate(analysis_set, grouping_var)
      
      all_results[[paste(set_name, grp, sep = "__")]] <- x
    }
  }
  
  bind_rows(all_results)
}

all_sig_pathways <- collect_significant_results(
  out_dir = OUT_DIR,
  analysis_sets = analysis_sets,
  grouping_vars = grouping_vars
)

safe_fwrite(
  all_sig_pathways,
  file.path(OUT_DIR, "all_significant_pathways_all_sets_community_icd.csv")
)

# ----------------------------------------------------------
# 15. Save session info
# ----------------------------------------------------------

writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "sessionInfo.txt")
)

cat("\nDone. Outputs in:", OUT_DIR, "\n")

cat("\nKey output folders:\n")
cat("  integrated_all/              Primary analysis using all integrated trait-gene rows\n")
cat("  magma_supported/             Sensitivity using MAGMA-supported genes\n")
cat("  concordant_same_trait/       Sensitivity using SNP+MAGMA same-trait concordant genes\n")
cat("  gene_overlap_any_trait/      Optional sensitivity using genes appearing in both analyses\n")

cat("\nKey primary output files:\n")
cat("  integrated_all/community_group_gost_pathway_significant.csv\n")
cat("  integrated_all/icd_category_gost_pathway_significant.csv\n")
cat("  integrated_all/community_pathway_heatmap_integrated_all.png\n")
cat("  integrated_all/icd_category_pathway_heatmap_integrated_all.png\n")
cat("  integrated_all/community_group_gost_tissue_significant.csv\n")
cat("  integrated_all/icd_category_gost_tissue_significant.csv\n")

cat("\nSupplementary per-trait outputs:\n")
cat("  per_trait_gene_counts_integrated_all.csv\n")
cat("  per_trait_gost_pathway_full_integrated_all.csv\n")
cat("  per_trait_gost_pathway_significant_integrated_all.csv\n")
cat("  per_trait_gost_tissue_full_integrated_all.csv\n")
cat("  per_trait_gost_tissue_significant_integrated_all.csv\n")

cat("\nUseful overlap-gene columns in enrichment outputs:\n")
cat("  intersection\n")
cat("  intersection_entrez\n")
cat("  intersection_symbols\n")

cat("\nCombined summary:\n")
cat("  all_significant_pathways_all_sets_community_icd.csv\n")





fread(file.path(
  OUT_DIR,
  "integrated_all",
  "community_group_gost_pathway_significant.csv"
)) %>%
  dplyr::select(
    query_label,
    term_id,
    source,
    term_name,
    p_value,
    term_size,
    query_size,
    intersection_size,
    dplyr::any_of(c("intersection_entrez", "intersection_symbols"))
  ) %>%
  arrange(query_label, p_value)


