# ============================================================
# 4_summary_lava_output.R
# Summarise & visualise LAVA local rg results (MDD vs 29 traits)
# Produces publication-ready figures for the main paper.
#
# Outputs (in lava_results/figures/):
#   Fig A – Per-trait bar chart of significant loci (pos/neg)
#   Fig B – Miami-style genome-wide plot across all trait pairs
#   Fig C – Heatmap of significant loci x traits (pleiotropic loci)
#   Fig D – Forest plot of top loci (rho + CI)
#   Supplementary table written to lava_results/
# ============================================================

library(data.table)
library(ggplot2)
library(ggrepel)
library(scales)
library(patchwork)
library(viridis)
library(RColorBrewer)
library(cowplot)

# --- 0. Setup ------------------------------------------------
res_dir <- file.path(
  "./lava_results"
)
fig_dir <- file.path(res_dir, "figures")
tab_dir <- file.path(res_dir, "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

dat <- fread(file.path(res_dir, "lava_local_rg_MDD_vs_29traits.tsv"))

# Trait categories for colour-coding
trait_cats <- data.frame(
  trait2_formal = c(
    "Anxiety disorder", "Bipolar", "Alcoholism",
    "Tobacco use disorder", "Altered mental status",
    "BMI", "Type 2 diabetes", "Hyperlipidemia",
    "Essential hypertension",
    "GERD", "Irritable Bowel Syndrome", "Constipation",
    "Abdominal pain", "Vomitting",
    "Headache", "Back pain", "Chest pain", "Fibromyalgia",
    "Osteoarthrosis", "Spondylosis",
    "Chronic airway obstruction", "Asthma", "Sleep apnea",
    "Anemia", "Acute renal failure", "Hypovolemia",
    "Urinary incontinence", "Urinary tract infection",
    "Symptoms mulitple systems"
  ),
  category = c(
    rep("Psychiatric", 3),
    rep("Behavioural/Substance", 2),
    rep("Cardiometabolic", 3),
    "Cardiometabolic",
    rep("Gastrointestinal", 4),
    "Gastrointestinal",
    rep("Pain/Musculoskeletal", 6),
    rep("Respiratory", 3),
    rep("Other", 6)
  ),
  stringsAsFactors = FALSE
)
dat <- merge(dat, trait_cats, by = "trait2_formal", all.x = TRUE)

# Ordered palette for categories
cat_cols <- c(
  "Psychiatric"           = "#E41A1C",
  "Behavioural/Substance" = "#FF7F00",
  "Cardiometabolic"       = "#377EB8",
  "Gastrointestinal"      = "#4DAF4A",
  "Pain/Musculoskeletal"  = "#984EA3",
  "Respiratory"           = "#A65628",
  "Other"                 = "#999999"
)

# ============================================================
# FIGURE A: Per-trait bar chart of significant loci
# ============================================================
message("Generating Figure A: Per-trait bar chart ...")

sig_dat <- dat[sig_bonferroni == TRUE]

# Count positive & negative per trait
bar_df <- sig_dat[, .(
  n_positive = sum(rho > 0),
  n_negative = sum(rho < 0)
), by = .(trait2_formal, category)]

# Long format for stacked bars
bar_long <- melt(bar_df,
  id.vars       = c("trait2_formal", "category"),
  measure.vars  = c("n_positive", "n_negative"),
  variable.name = "direction",
  value.name    = "count"
)
bar_long[, direction := factor(
  direction,
  levels = c("n_positive", "n_negative"),
  labels = c("Positive rg", "Negative rg")
)]

# Make negative counts negative for diverging bar chart
bar_long[direction == "Negative rg", count := -count]

# Order traits by total significant loci
trait_order <- bar_df[, .(total = n_positive + n_negative),
                      by = trait2_formal][order(total)]
bar_long[, trait2_formal := factor(trait2_formal,
                                    levels = trait_order$trait2_formal)]

# Merge category for fill border
bar_long <- merge(bar_long, trait_cats, by = "trait2_formal", all.x = TRUE)
bar_long[, category := category.x]
bar_long[, c("category.x", "category.y") := NULL]

figA <- ggplot(bar_long, aes(x = trait2_formal, y = count, fill = direction)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  coord_flip() +
  scale_fill_manual(
    values = c("Positive rg" = "#D73027", "Negative rg" = "#4575B4"),
    name   = "Direction"
  ) +
  scale_y_continuous(
    labels = function(x) abs(x),
    breaks = pretty
  ) +
  labs(
    x = NULL,
    y = "Number of significant loci (overall Bonferroni)",
    title = "Local genetic correlations with MDD"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title    = element_text(face = "bold", size = 13),
    legend.position = "top"
  )

ggsave(file.path(fig_dir, "figA_pertrait_barchart.pdf"),
       figA, width = 7, height = 7.5)
ggsave(file.path(fig_dir, "figA_pertrait_barchart.png"),
       figA, width = 7, height = 7.5, dpi = 300)
message("  Saved figA_pertrait_barchart.pdf/png")


# ============================================================
# FIGURE B: Miami-style genome-wide plot
# ============================================================
message("Generating Figure B: Miami plot ...")

# Compute locus midpoint for x-axis
dat[, mid := (start + stop) / 2]

# Cumulative chromosome positions
chr_info <- dat[, .(chr_min = min(start), chr_max = max(stop)), by = chr]
chr_info <- chr_info[order(chr)]
chr_info[, offset := cumsum(as.numeric(shift(chr_max, fill = 0)))]
chr_info[, chr_mid := offset + (chr_max - chr_min) / 2]

dat <- merge(dat, chr_info[, .(chr, offset)], by = "chr")
dat[, x_pos := mid + offset]

# Signed -log10(p): positive rho goes up, negative goes down
dat[, signed_logp := ifelse(rho >= 0, -log10(p), log10(p))]

# Overall Bonferroni threshold (single correction across all tests)
bonf_thresh <- 0.05 / nrow(dat)

figB <- ggplot(dat, aes(x = x_pos, y = signed_logp)) +
  # Non-significant points
  geom_point(
    data = dat[sig_bonferroni == FALSE],
    aes(colour = factor(chr %% 2)),
    size = 0.4, alpha = 0.3
  ) +
  # Significant points
  geom_point(
    data = dat[sig_bonferroni == TRUE],
    aes(colour = category),
    size = 1.5, alpha = 0.85
  ) +
  # Threshold lines
  geom_hline(yintercept =  -log10(bonf_thresh),
             linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_hline(yintercept =   log10(bonf_thresh),
             linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  # Chromosome labels
  scale_x_continuous(
    breaks = chr_info$chr_mid + chr_info$offset,
    labels = chr_info$chr,
    expand = c(0.01, 0)
  ) +
  scale_colour_manual(
    values = c("0" = "grey70", "1" = "grey50",
               cat_cols),
    guide  = guide_legend(override.aes = list(size = 3, alpha = 1))
  ) +
  labs(
    x      = "Chromosome",
    y      = expression(paste("Signed ", -log[10], "(p)")),
    colour = "Trait category",
    title  = "Genome-wide local genetic correlations with MDD"
  ) +
  annotate("text", x = min(dat$x_pos), y = max(dat$signed_logp) * 0.95,
           label = "Positive rg \u2191", hjust = 0, size = 3, colour = "grey30") +
  annotate("text", x = min(dat$x_pos), y = min(dat$signed_logp) * 0.95,
           label = "Negative rg \u2193", hjust = 0, size = 3, colour = "grey30") +
  theme_classic(base_size = 11) +
  theme(
    plot.title      = element_text(face = "bold", size = 13),
    legend.position = "bottom",
    legend.title    = element_text(size = 9),
    panel.grid      = element_blank(),
    axis.text.x     = element_text(size = 7)
  ) +
  guides(colour = guide_legend(
    override.aes = list(size = 3, alpha = 1),
    nrow = 1
  ))

ggsave(file.path(fig_dir, "figB_miami_plot.pdf"),
       figB, width = 12, height = 5)
ggsave(file.path(fig_dir, "figB_miami_plot.png"),
       figB, width = 12, height = 5, dpi = 300)
message("  Saved figB_miami_plot.pdf/png")


# ============================================================
# FIGURE C: Heatmap of pleiotropic loci (loci significant for
#           2+ traits) — rho values, loci as rows, traits as cols
# ============================================================
message("Generating Figure C: Pleiotropic loci heatmap ...")

# Find loci significant for >= 2 traits
sig_loci_count <- sig_dat[, .N, by = locus][N >= 2]
pleio_dat <- dat[locus %in% sig_loci_count$locus & sig_bonferroni == TRUE]

# Build locus label: chr:start-stop
pleio_dat[, locus_label := paste0("chr", chr, ":",
                                   formatC(start, format = "d", big.mark = ","),
                                   "-",
                                   formatC(stop, format = "d", big.mark = ","))]

# Create a matrix-style data for heatmap
heat_df <- dcast(pleio_dat, locus_label ~ trait2_formal, value.var = "rho")
# Keep only traits that appear in pleiotropic loci
traits_in_pleio <- pleio_dat[, unique(trait2_formal)]

# Long format for ggplot tile heatmap
heat_long <- pleio_dat[, .(locus_label, trait2_formal, rho, p_bonferroni)]

# Order loci by chromosome position
locus_order <- pleio_dat[, .(chr = chr[1], start = start[1]),
                          by = locus_label][order(chr, start)]
heat_long[, locus_label := factor(locus_label, levels = locus_order$locus_label)]

# Order traits by total significant loci
trait_order_heat <- pleio_dat[, .N, by = trait2_formal][order(-N)]
heat_long[, trait2_formal := factor(trait2_formal,
                                     levels = trait_order_heat$trait2_formal)]

figC <- ggplot(heat_long, aes(x = trait2_formal, y = locus_label, fill = rho)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.2f", rho)), size = 2.2) +
  scale_fill_gradient2(
    low      = "#4575B4",
    mid      = "white",
    high     = "#D73027",
    midpoint = 0,
    limits   = c(-1, 1),
    name     = expression(rho)
  ) +
  labs(
    x     = NULL,
    y     = "Genomic locus",
    title = "Pleiotropic loci with local rg to MDD in 2+ traits"
  ) +
  theme_minimal(base_size = 10) +
  theme(
    plot.title       = element_text(face = "bold", size = 12),
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 8),
    axis.text.y      = element_text(size = 7),
    panel.grid       = element_blank(),
    legend.position  = "right"
  )

figC_height <- max(5, nrow(locus_order) * 0.35 + 2)
figC_width  <- max(6, nrow(trait_order_heat) * 0.6 + 3)

ggsave(file.path(fig_dir, "figC_pleiotropic_heatmap.pdf"),
       figC, width = figC_width, height = figC_height)
ggsave(file.path(fig_dir, "figC_pleiotropic_heatmap.png"),
       figC, width = figC_width, height = figC_height, dpi = 300)
message("  Saved figC_pleiotropic_heatmap.pdf/png")


# ============================================================
# FIGURE D: Forest plot of top 20 most significant loci
# ============================================================
message("Generating Figure D: Forest plot of top loci ...")

top_n <- 20
top_dat <- dat[sig_bonferroni == TRUE][order(p)][1:min(top_n, .N)]

# Label: trait + locus
top_dat[, label := paste0(trait2_formal, " — chr", chr, ":",
                           formatC(start, format = "d", big.mark = ","))]
top_dat[, label := factor(label, levels = rev(label))]

# Handle NA in CI bounds (boundary cases where rho hit +/-1)
top_dat[is.na(rho_lower), rho_lower := rho]
top_dat[is.na(rho_upper), rho_upper := rho]

figD <- ggplot(top_dat, aes(x = rho, y = label, colour = category)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_errorbarh(aes(xmin = rho_lower, xmax = rho_upper),
                 height = 0.25, linewidth = 0.5) +
  geom_point(size = 2.5) +
  scale_colour_manual(values = cat_cols, name = "Category") +
  scale_x_continuous(limits = c(-1, 1)) +
  labs(
    x     = expression(paste("Local genetic correlation (", rho, ")")),
    y     = NULL,
    title = paste0("Top ", nrow(top_dat), " most significant local rg with MDD")
  ) +
  theme_classic(base_size = 10) +
  theme(
    plot.title      = element_text(face = "bold", size = 12),
    axis.text.y     = element_text(size = 8),
    legend.position = "bottom"
  )

ggsave(file.path(fig_dir, "figD_forest_top_loci.pdf"),
       figD, width = 8, height = 6)
ggsave(file.path(fig_dir, "figD_forest_top_loci.png"),
       figD, width = 8, height = 6, dpi = 300)
message("  Saved figD_forest_top_loci.pdf/png")


# ============================================================
# FIGURE E: Proportion of variance explained (r2) by category
# ============================================================
message("Generating Figure E: r2 distribution by category ...")

figE <- ggplot(sig_dat, aes(x = reorder(category, r2, FUN = median),
                             y = r2, fill = category)) +
  geom_boxplot(width = 0.6, outlier.size = 0.8, alpha = 0.8) +
  scale_fill_manual(values = cat_cols, guide = "none") +
  coord_flip() +
  labs(
    x     = NULL,
    y     = expression(paste("Local ", r^2, " (proportion of variance explained)")),
    title = "Shared local variance between MDD and comorbid traits"
  ) +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12))

ggsave(file.path(fig_dir, "figE_r2_by_category.pdf"),
       figE, width = 7, height = 4.5)
ggsave(file.path(fig_dir, "figE_r2_by_category.png"),
       figE, width = 7, height = 4.5, dpi = 300)
message("  Saved figE_r2_by_category.pdf/png")


# ============================================================
# Supplementary Table: full significant results
# ============================================================
message("Writing supplementary table ...")

supp_table <- dat[sig_bonferroni == TRUE,
  .(trait2_formal, category, chr, start, stop, locus,
    rho, rho_lower, rho_upper, r2, p, p_bonferroni,
    h2_dep, h2_dep_p, h2_other, h2_other_p, n_snps)
][order(trait2_formal, p)]

setnames(supp_table, c(
  "Trait", "Category", "Chr", "Start", "Stop", "Locus_ID",
  "rho", "rho_lower", "rho_upper", "r2",
  "p_raw", "p_bonferroni",
  "h2_MDD", "h2_MDD_p", "h2_trait", "h2_trait_p", "n_SNPs"
))

fwrite(supp_table,
       file.path(tab_dir, "lava_supplementary_table_significant.tsv"),
       sep = "\t")
message("  Saved tables/lava_supplementary_table_significant.tsv")


# ============================================================
# Print summary to console
# ============================================================
message("\n========== LAVA RESULTS SUMMARY ==========")
message("Total bivariate tests: ", nrow(dat))
message("Significant (overall Bonferroni p < ",
        signif(bonf_thresh, 3), "): ", sum(dat$sig_bonferroni))
message("  Positive rg: ", sum(dat$sig_bonferroni & dat$rho > 0))
message("  Negative rg: ", sum(dat$sig_bonferroni & dat$rho < 0))
message("Traits with >= 1 significant locus: ",
        length(unique(sig_dat$trait2_formal)), " / 29")
message("Pleiotropic loci (sig for 2+ traits): ", nrow(sig_loci_count))
message("Chromosomes with significant hits: ",
        length(unique(sig_dat$chr)))

# Top pleiotropic loci
message("\nTop pleiotropic loci:")
pleio_summary <- pleio_dat[, .(
  n_traits = uniqueN(trait2_formal),
  traits   = paste(unique(trait2_formal), collapse = ", "),
  mean_rho = round(mean(rho), 3)
), by = .(locus, chr, start, stop)][order(-n_traits)]
print(pleio_summary)

message("\nAll figures saved to: ", fig_dir)
message("==========================================")


# ============================================================
# PART 2: Community-based analysis, gene mapping, MAGMA overlap
# ============================================================

# --- Community assignments (from network analysis in script 7) --
# Community assignments from LDSC genetic correlation network analysis
# (see pheSVD trait-correlation table for derivation)
community_lookup <- data.table(
  trait2_formal = c(
    # C1: Gut-brain axis (9 traits)
    "Back pain", "GERD", "Abdominal pain", "Vomitting",
    "Constipation", "Headache", "Fibromyalgia",
    "Spondylosis", "Irritable Bowel Syndrome",
    # C2: Uremic-brain axis (7 traits)
    "Symptoms mulitple systems", "Urinary tract infection",
    "Anemia", "Hypovolemia", "Urinary incontinence",
    "Altered mental status", "Acute renal failure",
    # C3: Affective-addictive (4 traits, excl MDD)
    "Anxiety disorder", "Tobacco use disorder",
    "Bipolar", "Alcoholism",
    # C4: Cardiometabolic-respiratory (9 traits)
    "BMI", "Osteoarthrosis", "Chest pain", "Sleep apnea",
    "Chronic airway obstruction", "Asthma",
    "Essential hypertension", "Hyperlipidemia", "Type 2 diabetes"
  ),
  community = c(
    rep("C1", 9), rep("C2", 7), rep("C3", 4), rep("C4", 9)
  ),
  community_label = c(
    rep("C1: Gut-brain axis", 9),
    rep("C2: Uremic-brain axis", 7),
    rep("C3: Affective-addictive", 4),
    rep("C4: Cardiometabolic-respiratory", 9)
  )
)

dat <- merge(dat, community_lookup, by = "trait2_formal", all.x = TRUE)
stopifnot(sum(is.na(dat$community)) == 0)  # all 29 traits must be assigned

sig_dat <- dat[sig_bonferroni == TRUE]

comm_cols <- c(
  "C1: Gut-brain axis"  = "#4DAF4A",
  "C2: Uremic-brain axis"      = "#FF7F00",
  "C3: Affective-addictive"  = "#E41A1C",
  "C4: Cardiometabolic-respiratory"     = "#377EB8"
)


# ============================================================
# FIGURE F: Community-level summary bar chart
# ============================================================
message("Generating Figure F: Community bar chart ...")

comm_summary <- sig_dat[, .(
  n_sig      = .N,
  n_positive = sum(rho > 0),
  n_negative = sum(rho < 0),
  n_traits   = uniqueN(trait2_formal),
  n_loci     = uniqueN(locus),
  median_rho = round(median(rho), 3)
), by = community_label]

# Long format for grouped bars
comm_bar <- melt(comm_summary,
  id.vars       = "community_label",
  measure.vars  = c("n_positive", "n_negative"),
  variable.name = "direction",
  value.name    = "count"
)
comm_bar[, direction := factor(direction,
  levels = c("n_positive", "n_negative"),
  labels = c("Positive rg", "Negative rg")
)]
comm_bar[direction == "Negative rg", count := -count]

figF <- ggplot(comm_bar, aes(x = community_label, y = count, fill = direction)) +
  geom_col(width = 0.6) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  coord_flip() +
  scale_fill_manual(
    values = c("Positive rg" = "#D73027", "Negative rg" = "#4575B4"),
    name   = "Direction"
  ) +
  scale_y_continuous(labels = function(x) abs(x)) +
  labs(
    x     = NULL,
    y     = "Number of significant loci",
    title = "LAVA significant loci by network community"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title      = element_text(face = "bold", size = 13),
    legend.position = "top"
  )

ggsave(file.path(fig_dir, "figF_community_barchart.pdf"),
       figF, width = 7, height = 4)
ggsave(file.path(fig_dir, "figF_community_barchart.png"),
       figF, width = 7, height = 4, dpi = 300)
message("  Saved figF_community_barchart.pdf/png")


# ============================================================
# FIGURE G: Community rho distribution (violin + box)
# ============================================================
message("Generating Figure G: Community rho distributions ...")

figG <- ggplot(sig_dat,
               aes(x = community_label, y = rho, fill = community_label)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_violin(alpha = 0.3, colour = NA) +
  geom_boxplot(width = 0.2, outlier.size = 0.8, alpha = 0.8) +
  scale_fill_manual(values = comm_cols, guide = "none") +
  labs(
    x     = NULL,
    y     = expression(paste("Local genetic correlation (", rho, ")")),
    title = "Distribution of significant local rg by community"
  ) +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12))

ggsave(file.path(fig_dir, "figG_community_rho_violin.pdf"),
       figG, width = 7, height = 5)
ggsave(file.path(fig_dir, "figG_community_rho_violin.png"),
       figG, width = 7, height = 5, dpi = 300)
message("  Saved figG_community_rho_violin.pdf/png")


# ============================================================
# FIGURE H: Community-level per-trait detail
# ============================================================
message("Generating Figure H: Per-trait within community ...")

comm_traits <- sig_dat

comm_trait_count <- comm_traits[, .(
  n_positive = sum(rho > 0),
  n_negative = sum(rho < 0)
), by = .(trait2_formal, community_label)]

comm_trait_long <- melt(comm_trait_count,
  id.vars       = c("trait2_formal", "community_label"),
  measure.vars  = c("n_positive", "n_negative"),
  variable.name = "direction",
  value.name    = "count"
)
comm_trait_long[, direction := factor(direction,
  levels = c("n_positive", "n_negative"),
  labels = c("Positive rg", "Negative rg")
)]
comm_trait_long[direction == "Negative rg", count := -count]

# Order within each community
ord <- comm_trait_count[, .(total = n_positive + n_negative),
                         by = trait2_formal][order(total)]
comm_trait_long[, trait2_formal := factor(trait2_formal, levels = ord$trait2_formal)]

figH <- ggplot(comm_trait_long,
               aes(x = trait2_formal, y = count, fill = direction)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  coord_flip() +
  facet_wrap(~ community_label, scales = "free_y", ncol = 1) +
  scale_fill_manual(
    values = c("Positive rg" = "#D73027", "Negative rg" = "#4575B4"),
    name   = "Direction"
  ) +
  scale_y_continuous(labels = function(x) abs(x)) +
  labs(
    x     = NULL,
    y     = "Number of significant loci",
    title = "LAVA significant loci by trait within each community"
  ) +
  theme_classic(base_size = 10) +
  theme(
    plot.title      = element_text(face = "bold", size = 12),
    strip.text      = element_text(face = "bold", size = 9),
    legend.position = "top"
  )

ggsave(file.path(fig_dir, "figH_community_pertrait.pdf"),
       figH, width = 7, height = 8)
ggsave(file.path(fig_dir, "figH_community_pertrait.png"),
       figH, width = 7, height = 8, dpi = 300)
message("  Saved figH_community_pertrait.pdf/png")


# ============================================================
# GENE MAPPING: Map significant LAVA loci to genes
# ============================================================
message("\n--- Gene mapping ---")

gene_loc <- fread(
  "~/gwas_software/magma/NCBI37.3.gene.loc",
  header = FALSE,
  col.names = c("ENTREZID", "CHR", "START", "STOP", "STRAND", "SYMBOL")
)
# Clean chromosome (remove non-numeric)
gene_loc <- gene_loc[grepl("^[0-9]+$", CHR)]
gene_loc[, CHR := as.integer(CHR)]
gene_loc[, START := as.integer(START)]
gene_loc[, STOP := as.integer(STOP)]

# Get unique significant loci
sig_loci <- unique(sig_dat[, .(locus, chr, start, stop)])

# Map genes overlapping each locus (gene overlaps locus if gene_start < locus_stop
# AND gene_stop > locus_start)
locus_genes_list <- lapply(seq_len(nrow(sig_loci)), function(i) {
  loc <- sig_loci[i]
  genes <- gene_loc[CHR == loc$chr &
                    START < loc$stop &
                    STOP  > loc$start]
  if (nrow(genes) == 0) return(NULL)
  data.table(
    locus  = loc$locus,
    chr    = loc$chr,
    start  = loc$start,
    stop   = loc$stop,
    ENTREZID = genes$ENTREZID,
    SYMBOL   = genes$SYMBOL
  )
})
locus_genes <- rbindlist(locus_genes_list)

message("Mapped ", uniqueN(locus_genes$SYMBOL), " unique genes across ",
        uniqueN(locus_genes$locus), " significant loci")

# Merge gene info with significant results
sig_with_genes <- merge(
  sig_dat[, .(locus, chr, start, stop, trait2_formal, community,
              community_label, rho, p, p_bonferroni)],
  locus_genes[, .(locus, ENTREZID, SYMBOL)],
  by = "locus", allow.cartesian = TRUE
)

# Write gene-annotated supplementary table
gene_supp <- sig_with_genes[order(trait2_formal, p, SYMBOL),
  .(trait2_formal, community, chr, start, stop, locus,
    SYMBOL, ENTREZID, rho, p, p_bonferroni)]
setnames(gene_supp, c(
  "Trait", "Community", "Chr", "Start", "Stop", "Locus_ID",
  "Gene", "Entrez_ID", "rho", "p_raw", "p_bonferroni"
))
fwrite(gene_supp,
       file.path(tab_dir, "lava_significant_loci_genes.tsv"),
       sep = "\t")
message("  Saved tables/lava_significant_loci_genes.tsv")


# ============================================================
# COMPARISON: LAVA genes vs MAGMA/SNP pleiotropy genes
# ============================================================
message("\n--- Comparing LAVA genes to MAGMA/SNP pleiotropy genes ---")

base_dir <- "."

# Load tier gene list from 06_MAGMA_gene_pleiotropy/3_overlap_snp_gene.R
tier_file <- file.path(base_dir, "tier_gene_step8_magma_updated.csv")
tier_genes <- fread(tier_file)

# Unique gene sets
lava_genes_all  <- unique(locus_genes$SYMBOL)
magma_genes     <- unique(tier_genes[in_magma == TRUE, SYMBOL])
pleio_snp_genes <- unique(tier_genes[in_pleio == TRUE, SYMBOL])
tier0_genes     <- unique(tier_genes[tier_gene == 0, SYMBOL])
tier1_genes     <- unique(tier_genes[tier_gene <= 1, SYMBOL])
all_prior_genes <- unique(tier_genes$SYMBOL)

# Overlaps
lava_in_magma <- intersect(lava_genes_all, magma_genes)
lava_in_pleio <- intersect(lava_genes_all, pleio_snp_genes)
lava_in_any   <- intersect(lava_genes_all, all_prior_genes)
lava_novel    <- setdiff(lava_genes_all, all_prior_genes)

message("LAVA unique genes in sig loci: ", length(lava_genes_all))
message("MAGMA significant genes:       ", length(magma_genes))
message("SNP pleiotropy genes:           ", length(pleio_snp_genes))
message("LAVA genes also in MAGMA:       ", length(lava_in_magma))
message("LAVA genes also in SNP-pleio:   ", length(lava_in_pleio))
message("LAVA genes in any prior list:   ", length(lava_in_any))
message("LAVA-novel genes:               ", length(lava_novel))


# ============================================================
# FIGURE I: Venn-style upset of LAVA vs MAGMA vs SNP-pleio
# ============================================================
message("Generating Figure I: Gene overlap bar chart ...")

overlap_df <- data.table(
  category = c(
    "LAVA only",
    "MAGMA only",
    "SNP-pleio only",
    "LAVA + MAGMA",
    "LAVA + SNP-pleio",
    "MAGMA + SNP-pleio",
    "All three"
  ),
  count = c(
    length(setdiff(lava_genes_all, union(magma_genes, pleio_snp_genes))),
    length(setdiff(magma_genes, union(lava_genes_all, pleio_snp_genes))),
    length(setdiff(pleio_snp_genes, union(lava_genes_all, magma_genes))),
    length(setdiff(intersect(lava_genes_all, magma_genes), pleio_snp_genes)),
    length(setdiff(intersect(lava_genes_all, pleio_snp_genes), magma_genes)),
    length(setdiff(intersect(magma_genes, pleio_snp_genes), lava_genes_all)),
    length(Reduce(intersect, list(lava_genes_all, magma_genes, pleio_snp_genes)))
  )
)

# Colour by involvement of LAVA
overlap_df[, has_lava := grepl("LAVA|All", category)]
overlap_df[, category := factor(category, levels = rev(category))]

figI <- ggplot(overlap_df, aes(x = category, y = count, fill = has_lava)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = count), hjust = -0.2, size = 3.5) +
  coord_flip() +
  scale_fill_manual(values = c("TRUE" = "#D73027", "FALSE" = "#BDBDBD"),
                    guide = "none") +
  labs(
    x     = NULL,
    y     = "Number of genes",
    title = "Gene overlap: LAVA local rg vs MAGMA vs SNP pleiotropy"
  ) +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 12)) +
  expand_limits(y = max(overlap_df$count) * 1.15)

ggsave(file.path(fig_dir, "figI_gene_overlap_barchart.pdf"),
       figI, width = 8, height = 4.5)
ggsave(file.path(fig_dir, "figI_gene_overlap_barchart.png"),
       figI, width = 8, height = 4.5, dpi = 300)
message("  Saved figI_gene_overlap_barchart.pdf/png")


# ============================================================
# FIGURE J: Per-community gene overlap with MAGMA/SNP-pleio
# ============================================================
message("Generating Figure J: Per-community gene overlap ...")

comm_gene_overlap <- sig_with_genes[,
  .(genes = list(unique(SYMBOL))),
  by = community_label
]

comm_overlap_list <- lapply(seq_len(nrow(comm_gene_overlap)), function(i) {
  cl <- comm_gene_overlap$community_label[i]
  g  <- comm_gene_overlap$genes[[i]]
  data.table(
    community_label = cl,
    source = c("LAVA genes", "In MAGMA", "In SNP-pleio", "In either", "Novel"),
    count  = c(
      length(g),
      length(intersect(g, magma_genes)),
      length(intersect(g, pleio_snp_genes)),
      length(intersect(g, all_prior_genes)),
      length(setdiff(g, all_prior_genes))
    )
  )
})
comm_overlap_df <- rbindlist(comm_overlap_list)
comm_overlap_df[, source := factor(source,
  levels = c("LAVA genes", "In MAGMA", "In SNP-pleio", "In either", "Novel")
)]

figJ <- ggplot(comm_overlap_df,
               aes(x = source, y = count, fill = community_label)) +
  geom_col(position = "dodge", width = 0.7) +
  geom_text(aes(label = count), position = position_dodge(0.7),
            vjust = -0.3, size = 3) +
  scale_fill_manual(values = comm_cols, name = "Community") +
  labs(
    x     = NULL,
    y     = "Number of genes",
    title = "LAVA genes per community: overlap with MAGMA/SNP pleiotropy"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title      = element_text(face = "bold", size = 12),
    axis.text.x     = element_text(angle = 30, hjust = 1),
    legend.position = "top"
  ) +
  expand_limits(y = max(comm_overlap_df$count) * 1.15)

ggsave(file.path(fig_dir, "figJ_community_gene_overlap.pdf"),
       figJ, width = 8, height = 5)
ggsave(file.path(fig_dir, "figJ_community_gene_overlap.png"),
       figJ, width = 8, height = 5, dpi = 300)
message("  Saved figJ_community_gene_overlap.pdf/png")


# ============================================================
# Write converging-evidence gene table
# ============================================================
message("\nWriting converging evidence gene table ...")

# For each LAVA gene, annotate with MAGMA/SNP-pleio status
gene_evidence <- unique(sig_with_genes[, .(SYMBOL, ENTREZID, locus, chr,
                                            trait2_formal, community, rho, p)])

gene_evidence[, in_magma   := SYMBOL %in% magma_genes]
gene_evidence[, in_pleio   := SYMBOL %in% pleio_snp_genes]
gene_evidence[, in_tier0   := SYMBOL %in% tier0_genes]

# Summarise per gene
gene_summary <- gene_evidence[, .(
  n_lava_traits = uniqueN(trait2_formal),
  lava_traits   = paste(sort(unique(trait2_formal)), collapse = "; "),
  communities   = paste(sort(unique(community)), collapse = "; "),
  mean_rho      = round(mean(rho), 3),
  min_p         = min(p),
  in_magma      = any(in_magma),
  in_snp_pleio  = any(in_pleio),
  in_tier0      = any(in_tier0)
), by = .(SYMBOL, ENTREZID)]

# Converging evidence score: count how many layers support this gene
gene_summary[, n_evidence := 1L + as.integer(in_magma) + as.integer(in_snp_pleio)]
gene_summary <- gene_summary[order(-n_evidence, -n_lava_traits, min_p)]

fwrite(gene_summary,
       file.path(tab_dir, "lava_gene_converging_evidence.tsv"),
       sep = "\t")
message("  Saved tables/lava_gene_converging_evidence.tsv")

# Print top converging-evidence genes
message("\nTop converging-evidence genes (in LAVA + MAGMA + SNP-pleio):")
top_conv <- gene_summary[n_evidence == 3][order(-n_lava_traits, min_p)]
if (nrow(top_conv) > 0) {
  print(top_conv[, .(SYMBOL, n_lava_traits, lava_traits, communities,
                      mean_rho, in_tier0)])
} else {
  message("  (no genes found in all three layers)")
  message("  Top genes in LAVA + MAGMA:")
  print(gene_summary[in_magma == TRUE][1:min(20, .N),
    .(SYMBOL, n_lava_traits, lava_traits, communities, mean_rho)])
}


# ============================================================
# Community summary table
# ============================================================
message("\nCommunity summary:")
comm_full <- dat[, .(
  n_traits   = uniqueN(trait2_formal),
  n_tested   = .N,
  n_sig      = sum(sig_bonferroni),
  n_positive = sum(sig_bonferroni & rho > 0),
  n_negative = sum(sig_bonferroni & rho < 0),
  n_loci     = uniqueN(locus[sig_bonferroni == TRUE]),
  median_rho = round(median(rho[sig_bonferroni == TRUE]), 3)
), by = .(community, community_label)]
print(comm_full)

fwrite(comm_full,
       file.path(tab_dir, "lava_community_summary.tsv"),
       sep = "\t")
message("  Saved tables/lava_community_summary.tsv")

message("\nAll figures saved to: ", fig_dir)
message("All tables saved to: ", tab_dir)
message("==========================================")
