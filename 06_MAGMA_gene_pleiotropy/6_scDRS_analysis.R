# ============================================================
# 6_scDRS_analysis.R
# Single-cell Disease Relevance Score (scDRS) analysis
# Zhang et al. 2022 (Nat Genet)
#
# Uses the shared pleiotropic gene set (union of SNP-level and
# MAGMA gene-level pleiotropy) from script 4 to identify
# disease-relevant cell types in reference single-cell data.
#
# Reference datasets:
#   A) Human brain cortex (Siletti et al. 2023, Science)
#      — for MDD / psychiatric relevance
#   B) Tabula Sapiens (2022, Science)
#      — for multi-system comorbidity relevance
#
# Python environment:
#   Uses ./libreco_env
#   (scdrs 1.0.2, scanpy 1.11.5, anndata 0.11.4)
#
# Dependencies (R):
#   install.packages(c("reticulate", "data.table", "ggplot2",
#                       "ggrepel", "patchwork", "viridis"))
# ============================================================

library(data.table)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(viridis)
library(reticulate)

# --- 0. Configuration ----------------------------------------

# Conda environment with scdrs installed
CONDA_ENV <- "./libreco_env"

# Paths
base_dir <- "."
tier_file <- file.path(base_dir, "tier_gene_step8_magma_updated.csv")
out_dir <- file.path(base_dir, "scDRS_results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Which reference dataset to use: "brain" or "multitissue"
# Accepts command-line argument: Rscript 6_scDRS_analysis.R multitissue
args <- commandArgs(trailingOnly = TRUE)
REFERENCE <- if (length(args) >= 1) args[1] else "brain"

# Reference data directory
ref_dir <- file.path(out_dir, "reference_data")
dir.create(ref_dir, recursive = TRUE, showWarnings = FALSE)


# ============================================================
# PART 1: Prepare gene sets
# ============================================================
message("=== PART 1: Preparing gene sets ===")

tier_genes <- fread(tier_file)

# Primary gene set: union of SNP + gene pleiotropy (integrated_all)
integrated_all <- tier_genes[in_pleio == TRUE | in_magma == TRUE]
gene_symbols_all <- unique(integrated_all$SYMBOL)
message("Integrated gene set (union): ", length(gene_symbols_all), " unique genes")

# Community assignments (from script 4)
# Trait names must match tier_gene_step8_magma_updated.csv exactly.
# 16 of 29 traits have pleiotropic genes in the tier file;
# no C2 (Uremic-brain axis) traits appear.
community_lookup <- data.table(
  Trait = c(
    # C1: Gut-brain axis (5 traits in file)
    "GERD", "Constipation", "Headache", "Spondylosis", "IBS",
    # C3: Affective-addictive (4 traits)
    "Anxiety", "Tobacco use disorder", "Bipolar", "Alcoholism",
    # C4: Cardiometabolic-respiratory (7 traits)
    "BMI", "Asthma", "Chronic airway obstruction", "Sleep apnea",
    "Essential hypertension", "Hyperlipidemia", "Type 2 diabetes"
  ),
  community = c(
    rep("C1_gut_brain_axis", 5),
    rep("C3_affective_addictive", 4),
    rep("C4_cardiometabolic_respiratory", 7)
  )
)

# Merge community info
integrated_comm <- merge(integrated_all, community_lookup,
                         by = "Trait", all.x = TRUE)

# Community-specific gene sets
comm_genes <- integrated_comm[,
  .(genes = list(unique(SYMBOL))),
  by = community
]

# Sensitivity gene sets
concordant_genes <- unique(tier_genes[tier_gene %in% c(0L, 1L), SYMBOL])
magma_only_genes <- unique(tier_genes[in_magma == TRUE, SYMBOL])

message("Community gene set sizes:")
for (i in seq_len(nrow(comm_genes))) {
  message("  ", comm_genes$community[i], ": ",
          length(comm_genes$genes[[i]]), " genes")
}
message("Concordant (tier 0+1): ", length(concordant_genes), " genes")
message("MAGMA-supported: ", length(magma_only_genes), " genes")


# --- Update outdated gene symbols to current HGNC names ------
# Several symbols in the tier file use legacy names that have been
# officially renamed by HGNC.  Renames verified against NCBI Gene
# (queried 2026-06-16) and cross-checked against Tabula Sapiens
# h5ad feature_name column (Gencode v41).
gene_rename <- c(
  # Verified correct via NCBI
  "C10orf11" = "LRMDA",
  "FAM212A"  = "INKA1",
  "FAM196B"  = "INSYN2B",
  # NCBI current differs from h5ad; use h5ad symbol (Gencode v41)
  "C3orf84"  = "CIMIP7",
  "SMIM4"    = "UQCC5",
  "SPATA5"   = "AFG2A",
  # NCBI-verified renames (duplicates removed by unique() in rename_genes)
  "QARS"     = "QARS1",
  "TMEM110"  = "STIMATE",
  "TMEM110-MUSTN1" = "STIMATE-MUSTN1"
  # CCDC36 -> IHO1 in NCBI, but IHO1 already in all affected gene sets; skip
  # CIR1 -> CIRSR in NCBI, but CIR1 is in h5ad and CIRSR is not; keep CIR1
  # C2orf16 -> SPATA31H1 in NCBI, but SPATA31H1 is not in h5ad; skip
)

rename_genes <- function(genes) {
  idx <- match(genes, names(gene_rename))
  genes[!is.na(idx)] <- gene_rename[genes[!is.na(idx)]]
  unique(genes)
}

gene_symbols_all <- rename_genes(gene_symbols_all)
concordant_genes <- rename_genes(concordant_genes)
magma_only_genes <- rename_genes(magma_only_genes)
for (i in seq_len(nrow(comm_genes))) {
  comm_genes$genes[[i]] <- rename_genes(comm_genes$genes[[i]])
}
message("Updated ", length(gene_rename), " outdated gene symbols to current HGNC names")


# --- Write scDRS .gs file ------------------------------------
# scdrs format: two tab-separated columns (TRAIT, GENESET).
# GENESET is comma-separated: "gene1,gene2,gene3" (unweighted)
# or "gene1:weight1,gene2:weight2" (weighted, colon-separated).

gs_file <- file.path(out_dir, "MDD_pleiotropy_genesets.gs")

write_gs_line <- function(name, genes) {
  # Unweighted format: gene1,gene2,gene3
  geneset <- paste(genes, collapse = ",")
  paste0(name, "\t", geneset)
}

gs_lines <- c(
  write_gs_line("MDD_pleiotropy_all", gene_symbols_all),
  write_gs_line("MDD_concordant_tier01", concordant_genes),
  write_gs_line("MDD_magma_supported", magma_only_genes)
)

# Add community-specific gene sets
for (i in seq_len(nrow(comm_genes))) {
  gs_lines <- c(gs_lines,
    write_gs_line(
      paste0("MDD_", comm_genes$community[i]),
      comm_genes$genes[[i]]
    )
  )
}

# scdrs load_gs uses pd.read_csv, so first line must be a header
writeLines(c("TRAIT\tGENESET", gs_lines), gs_file)
message("Gene set file written: ", gs_file)
message("  Gene sets: ", length(gs_lines))


# ============================================================
# PART 2: Download reference single-cell data
# ============================================================
message("\n=== PART 2: Acquiring reference scRNA-seq data ===")

# Activate conda environment
# NOTE: R must be launched with the conda env's libstdc++ preloaded
# to avoid CXXABI version mismatch errors from matplotlib:
#   LD_PRELOAD=./libreco_env/lib/libstdc++.so.6 R
if (!grepl("libreco_env", Sys.getenv("LD_PRELOAD", ""))) {
  warning(
    "LD_PRELOAD not set. If scanpy import fails, restart R with:\n",
    "  LD_PRELOAD=", file.path(CONDA_ENV, "lib", "libstdc++.so.6"), " R"
  )
}
use_condaenv(CONDA_ENV, required = TRUE)

# Import Python modules
sc <- import("scanpy")
ad <- import("anndata")

# ---------------------------------------------------------
# Direct h5ad download from CellxGene data portal.
# No cellxgene-census package needed.
#
# Brain: Siletti et al. 2023 (Science) — human brain atlas
#   Supercluster: cortical (cerebral cortex neurons + glia)
#   ~100K–300K nuclei, snRNA-seq
#   CellxGene collection: "Siletti et al. (2023) Science"
#
# Multi-tissue: Tabula Sapiens (2022, Science)
#   24 tissues, ~480K cells, 10x scRNA-seq
#   CellxGene collection: "Tabula Sapiens"
# ---------------------------------------------------------

# CellxGene dataset IDs and collection IDs.
# The script queries the CellxGene API to resolve the correct
# (versioned) download URL, so this keeps working even when
# dataset versions are updated.
CELLXGENE <- list(
  brain = list(
    collection_id = "283d65eb-dd53-496d-adb7-7570c7caa443",
    # Siletti et al. 2023 (Science) — Human Brain Cell Atlas v1.0
    # We use the Middle Temporal Gyrus (MTG) dissection:
    # ~107K nuclei, commonly used in psychiatric genetics
    dataset_title_pattern = "Middle Temporal Gyrus"
  ),
  multitissue = list(
    collection_id = "e5f58829-1a66-40b5-a624-9046778e74f5",
    # Tabula Sapiens (2022, Science) — 24 tissues, ~480K cells
    dataset_title_pattern = "Tabula Sapiens - All Cells"
  )
)

# Resolve download URL via CellxGene API
requests <- import("requests")
cx_api <- "https://api.cellxgene.cziscience.com/curation/v1"
cx_cfg <- CELLXGENE[[REFERENCE]]

h5ad_file <- file.path(ref_dir, paste0("human_", REFERENCE, ".h5ad"))

if (!file.exists(h5ad_file)) {
  message("Querying CellxGene API for ", REFERENCE, " dataset ...")
  resp <- requests$get(
    paste0(cx_api, "/collections/", cx_cfg$collection_id),
    timeout = 30L
  )
  coll <- resp$json()
  datasets <- coll[["datasets"]]

  # Find the matching dataset by title
  target_url <- NULL
  target_title <- NULL
  for (d in datasets) {
    title <- d[["title"]]
    if (grepl(cx_cfg$dataset_title_pattern, title, fixed = TRUE)) {
      assets <- d[["assets"]]
      for (a in assets) {
        if (a[["filetype"]] == "H5AD") {
          target_url <- a[["url"]]
          target_title <- title
          break
        }
      }
      if (!is.null(target_url)) break
    }
  }

  if (is.null(target_url)) {
    stop("Could not find dataset matching '",
         cx_cfg$dataset_title_pattern, "' in CellxGene collection.")
  }

  message("Dataset: ", target_title)
  message("URL: ", target_url)
  message("Downloading (this may take 10-30 min) ...")
  download.file(target_url, destfile = h5ad_file,
                mode = "wb", method = "wget")
  message("Saved: ", h5ad_file)
} else {
  message("Reference data already exists: ", h5ad_file)
}
message("Data file: ", h5ad_file)
# NOTE: Data is loaded in the Python script (Part 3) to avoid
# holding two copies in memory (R + Python subprocess).


# ============================================================
# PART 3: Run scDRS
# ============================================================
message("\n=== PART 3: Running scDRS ===")

# --- Run scDRS scoring + group analysis as standalone Python script ---
# This avoids all R/reticulate + NumPy 2.0 compatibility issues.
score_dir <- file.path(out_dir, "scores", REFERENCE)
group_dir <- file.path(out_dir, "group_analysis", REFERENCE)

py_script <- file.path(base_dir, "6_scDRS_run.py")
conda_python <- file.path(CONDA_ENV, "bin", "python")

cmd <- sprintf("%s -u %s %s", conda_python, py_script, REFERENCE)
message("Running: ", cmd)
ret <- system(cmd)
if (ret != 0) stop("Python scDRS script failed with exit code ", ret)

# Read gene set names from the .gs file
gs_header <- fread(gs_file, nrows = 0)
gs_data <- fread(gs_file, header = TRUE, select = 1)
gs_names <- gs_data[[1]]

# Read group results back into R via CSV files
group_results <- list()
for (gs_name in gs_names) {
  group_file <- file.path(group_dir, paste0(gs_name, ".cell_type.tsv"))
  group_results[[gs_name]] <- fread(group_file)
  setnames(group_results[[gs_name]], 1, "cell_type")
}


# ============================================================
# PART 4: Visualisation
# ============================================================
message("\n=== PART 4: Generating figures ===")

fig_dir <- file.path(out_dir, "figures", REFERENCE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)


# --- Fig A: Cell-type enrichment (primary gene set) ----------
message("Figure A: Cell-type enrichment dot plot ...")

ct_primary <- copy(group_results[["MDD_pleiotropy_all"]])
ct_primary[, neglog10p := -log10(assoc_mcp)]
ct_primary[, sig := ifelse(is.na(assoc_fdr), FALSE, assoc_fdr < 0.05)]
ct_primary <- ct_primary[order(neglog10p, decreasing = TRUE)]
ct_primary[, cell_type := factor(cell_type, levels = rev(cell_type))]

# Show top 30 cell types
n_show <- min(30L, nrow(ct_primary))
ct_top <- ct_primary[1:n_show]

figA <- ggplot(ct_top, aes(x = assoc_mcz, y = cell_type)) +
  geom_point(aes(size = neglog10p, colour = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  scale_colour_manual(
    values = c("TRUE" = "#D73027", "FALSE" = "grey60"),
    labels = c("TRUE" = "FDR < 0.05", "FALSE" = "NS"),
    name   = "Significance"
  ) +
  scale_size_continuous(
    name = expression(-log[10](p)),
    range = c(1, 6)
  ) +
  labs(
    x     = "Mean control-normalised z-score (MC-z)",
    y     = NULL,
    title = "scDRS cell-type enrichment: MDD pleiotropy gene set"
  ) +
  theme_classic(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    axis.text.y = element_text(size = 8),
    legend.position = "right"
  )

ggsave(file.path(fig_dir, "figA_celltype_enrichment.pdf"),
       figA, width = 9, height = 7)
ggsave(file.path(fig_dir, "figA_celltype_enrichment.png"),
       figA, width = 9, height = 7, dpi = 300)


# --- Fig B: Community-specific cell-type enrichment ----------
message("Figure B: Community-level enrichment comparison ...")

comm_names <- grep("^MDD_C[1-4]", gs_names, value = TRUE)

comm_ct_list <- lapply(comm_names, function(gs) {
  dt <- group_results[[gs]]
  dt$gene_set <- gsub("^MDD_", "", gs)
  dt
})
comm_ct <- rbindlist(comm_ct_list)
comm_ct[, neglog10p := -log10(assoc_mcp)]
comm_ct[, sig := ifelse(is.na(assoc_fdr), FALSE, assoc_fdr < 0.05)]

# Identify cell types significant in any community
sig_types <- unique(comm_ct[sig == TRUE, cell_type])
if (length(sig_types) == 0) {
  # Fallback: top 10 per community by p-value
  sig_types <- unique(comm_ct[, .SD[order(assoc_mcp)][1:5], by = gene_set]$cell_type)
}

comm_ct_sig <- comm_ct[cell_type %in% sig_types]

# Replace NA assoc_mcz with 0 for plotting
comm_ct_sig[is.na(assoc_mcz), assoc_mcz := 0]

# Pretty labels
comm_ct_sig[, gene_set_label := gsub("_", " / ", gene_set)]

figB <- ggplot(comm_ct_sig,
               aes(x = gene_set, y = cell_type, fill = assoc_mcz)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(
    aes(label = ifelse(sig, sprintf("%.1f", assoc_mcz), "")),
    size = 2.5
  ) +
  scale_fill_gradient2(
    low = "#4575B4", mid = "white", high = "#D73027",
    midpoint = 0,
    name = "MC-z"
  ) +
  labs(
    x     = NULL,
    y     = NULL,
    title = "Cell-type enrichment by pleiotropic community"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    plot.title  = element_text(face = "bold", size = 12),
    axis.text.x = element_text(angle = 30, hjust = 1),
    panel.grid  = element_blank()
  )

ggsave(file.path(fig_dir, "figB_community_celltype_heatmap.pdf"),
       figB, width = 8, height = 6)
ggsave(file.path(fig_dir, "figB_community_celltype_heatmap.png"),
       figB, width = 8, height = 6, dpi = 300)


# --- Fig C: UMAP coloured by scDRS score --------------------
# Compute UMAP and extract data via Python script
message("Figure C: UMAP with scDRS scores ...")

umap_csv <- file.path(out_dir, paste0("umap_data_", REFERENCE, ".csv"))
conda_python <- file.path(CONDA_ENV, "bin", "python")

py_umap_cmd <- sprintf("%s -c \"
import numpy as np
if not hasattr(np, 'float_'): np.float_ = np.float64
if not hasattr(np, 'int_'): np.int_ = np.int64
import scanpy as sc
import pandas as pd

adata = sc.read_h5ad('%s')
# Load scDRS scores
scores = pd.read_csv('%s/MDD_pleiotropy_all.score.gz', sep='\\\\t', compression='gzip', index_col=0)

# Compute UMAP if not present
if 'X_umap' not in adata.obsm:
    print('Computing UMAP ...')
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=2000)
    sc.tl.pca(adata, n_comps=50)
    sc.pp.neighbors(adata, n_neighbors=15, n_pcs=50)
    sc.tl.umap(adata)

umap = adata.obsm['X_umap']
df = pd.DataFrame({
    'UMAP1': umap[:, 0],
    'UMAP2': umap[:, 1],
    'cell_type': adata.obs['cell_type'].values,
})
# Align scores by index (keep only cells present in score file, since QC filter may have removed some)
df.index = adata.obs.index
common = df.index.intersection(scores.index)
df = df.loc[common]
df['score'] = scores.loc[common, 'norm_score'].values
df['pval'] = scores.loc[common, 'pval'].values
df.to_csv('%s', index=False)
print('UMAP data saved.')
\"", conda_python, h5ad_file, score_dir, umap_csv)

ret <- system(py_umap_cmd)
if (ret != 0) {
  message("  WARNING: UMAP computation failed, skipping Fig C.")
} else {
  umap_df <- fread(umap_csv)
  score_cap <- quantile(umap_df$score, 0.99, na.rm = TRUE)
  umap_df[, score_clipped := pmin(score, score_cap)]

  figC_score <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, colour = score_clipped)) +
    geom_point(size = 0.1, alpha = 0.3) +
    scale_colour_viridis(option = "magma", name = "scDRS\nscore") +
    labs(title = "scDRS disease relevance score") +
    theme_void(base_size = 10) +
    theme(plot.title = element_text(face = "bold", size = 12))

  figC_celltype <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, colour = cell_type)) +
    geom_point(size = 0.1, alpha = 0.3) +
    labs(title = "Cell type annotation") +
    theme_void(base_size = 10) +
    theme(
      plot.title = element_text(face = "bold", size = 12),
      legend.text = element_text(size = 6),
      legend.key.size = unit(0.3, "cm")
    ) +
    guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1),
                                  ncol = 2))

  figC <- figC_celltype + figC_score +
    plot_layout(widths = c(1.3, 1))

  ggsave(file.path(fig_dir, "figC_umap_scdrs.pdf"),
         figC, width = 16, height = 6)
  ggsave(file.path(fig_dir, "figC_umap_scdrs.png"),
         figC, width = 16, height = 6, dpi = 300)
}


# --- Fig D: Primary vs sensitivity gene sets comparison ------
message("Figure D: Gene set comparison ...")

comparison_sets <- c("MDD_pleiotropy_all", "MDD_concordant_tier01",
                     "MDD_magma_supported")
comp_list <- lapply(comparison_sets, function(gs) {
  dt <- group_results[[gs]]
  dt$gene_set <- gs
  dt
})
comp_df <- rbindlist(comp_list, fill = TRUE)
comp_df[is.na(assoc_mcz), assoc_mcz := 0]
comp_df[, neglog10p := -log10(assoc_mcp)]

# Top cell types from primary analysis
top_types <- ct_primary[1:min(15L, nrow(ct_primary)), cell_type]
comp_df_top <- comp_df[cell_type %in% as.character(top_types)]
comp_df_top[, gene_set := factor(gene_set, levels = comparison_sets)]
comp_df_top[, cell_type := factor(cell_type, levels = rev(levels(top_types)))]

figD <- ggplot(comp_df_top,
               aes(x = gene_set, y = cell_type, size = neglog10p,
                   colour = assoc_mcz)) +
  geom_point() +
  scale_size_continuous(name = expression(-log[10](p)), range = c(1, 8)) +
  scale_colour_gradient2(
    low = "#4575B4", mid = "white", high = "#D73027",
    midpoint = 0, name = "MC-z"
  ) +
  scale_x_discrete(labels = c(
    "MDD_pleiotropy_all"    = "Union\n(primary)",
    "MDD_concordant_tier01" = "Concordant\n(tier 0+1)",
    "MDD_magma_supported"   = "MAGMA\nsupported"
  )) +
  labs(
    x     = NULL,
    y     = NULL,
    title = "Cell-type enrichment: primary vs sensitivity gene sets"
  ) +
  theme_classic(base_size = 10) +
  theme(
    plot.title  = element_text(face = "bold", size = 12),
    axis.text.x = element_text(size = 9),
    axis.text.y = element_text(size = 8)
  )

ggsave(file.path(fig_dir, "figD_geneset_comparison.pdf"),
       figD, width = 7, height = 6)
ggsave(file.path(fig_dir, "figD_geneset_comparison.png"),
       figD, width = 7, height = 6, dpi = 300)


# ============================================================
# PART 5: Write summary tables
# ============================================================
message("\n=== PART 5: Writing summary tables ===")

tab_dir <- file.path(out_dir, "tables", REFERENCE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

# Full cell-type results for all gene sets
all_ct <- rbindlist(lapply(names(group_results), function(gs) {
  dt <- copy(group_results[[gs]])
  dt$gene_set <- gs
  dt
}), fill = TRUE)
fwrite(all_ct[order(gene_set, assoc_mcp)],
       file.path(tab_dir, "scDRS_celltype_all_genesets.tsv"),
       sep = "\t")

# Significant cell types across ALL gene sets (FDR < 0.05)
all_ct[, sig := !is.na(assoc_fdr) & assoc_fdr < 0.05]
sig_table <- all_ct[sig == TRUE][order(gene_set, assoc_mcp)]
fwrite(sig_table,
       file.path(tab_dir, "scDRS_significant_celltypes.tsv"),
       sep = "\t")

# Gene set summary (gene counts from the .gs file)
gs_data_raw <- readLines(gs_file)[-1]  # skip header
gs_gene_counts <- sapply(gs_data_raw, function(line) {
  parts <- strsplit(line, "\t")[[1]]
  length(strsplit(parts[2], ",")[[1]])
})
names(gs_gene_counts) <- sapply(gs_data_raw, function(line) {
  strsplit(line, "\t")[[1]][1]
})

gs_summary <- data.table(
  gene_set   = gs_names,
  n_genes    = gs_gene_counts[gs_names],
  n_sig_ct   = sapply(gs_names, function(gs) {
    sum(group_results[[gs]]$assoc_fdr < 0.05, na.rm = TRUE)
  }),
  top_ct     = sapply(gs_names, function(gs) {
    dt <- group_results[[gs]][n_cell >= 50]
    if (nrow(dt) == 0) return(NA_character_)
    dt$cell_type[which.min(dt$assoc_mcp)]
  }),
  top_ct_mcz = sapply(gs_names, function(gs) {
    dt <- group_results[[gs]][n_cell >= 50]
    if (nrow(dt) == 0) return(NA_real_)
    mcz <- dt$assoc_mcz[which.min(dt$assoc_mcp)]
    round(ifelse(is.na(mcz), 0, mcz), 3)
  })
)
fwrite(gs_summary, file.path(tab_dir, "scDRS_geneset_summary.tsv"),
       sep = "\t")

message("  Tables saved to: ", tab_dir)


# ============================================================
# Summary
# ============================================================
message("\n========== scDRS ANALYSIS SUMMARY ==========")
message("Reference data: ", REFERENCE)
message("Gene sets tested: ", length(gs_names))
message("Primary gene set (union): ", length(gene_symbols_all), " genes")
message("Significant cell types (FDR < 0.05): ",
        sum(ct_primary$sig, na.rm = TRUE))
if (sum(ct_primary$sig, na.rm = TRUE) > 0) {
  message("Top enriched cell types:")
  top_sig <- ct_primary[sig == TRUE][order(assoc_mcp)][1:min(5, sum(ct_primary$sig))]
  for (i in seq_len(nrow(top_sig))) {
    message("  ", top_sig$cell_type[i],
            " (MC-z = ", round(top_sig$assoc_mcz[i], 2),
            ", FDR = ", signif(top_sig$assoc_fdr[i], 3), ")")
  }
}
message("Results saved to: ", out_dir)
message("Figures saved to: ", fig_dir)
message("============================================")
