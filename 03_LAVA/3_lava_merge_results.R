# ============================================================
# Merge LAVA per-trait results & apply multiple testing correction
# Run after all 29 SLURM array jobs complete.
# ============================================================

library(data.table)

out_dir <- file.path(
  "./lava_results"
)
load(file.path(out_dir, "lava_prep.RData"))

# Read all per-trait result files
result_files <- list.files(
  out_dir, pattern = "^lava_dep_vs_.*\\.tsv$",
  full.names = TRUE
)
message("Found ", length(result_files), " / 29 trait result files")

all_results <- rbindlist(lapply(result_files, fread))

if (nrow(all_results) == 0) {
  stop("No results found — check SLURM logs.")
}

# --- Multiple testing correction (overall Bonferroni) ----------
# Following Grotzinger et al. 2025 (Nature): apply a single
# Bonferroni correction across ALL bivariate tests (all loci x
# all trait pairs), i.e. threshold = 0.05 / total_tests.
n_tests <- nrow(all_results)
message("Total bivariate tests: ", n_tests)
bonf_threshold <- 0.05 / n_tests
message("Overall Bonferroni threshold: ", signif(bonf_threshold, 3))

all_results$p_bonferroni <- pmin(all_results$p * n_tests, 1)
all_results$sig_bonferroni <- all_results$p < bonf_threshold

# Sign of local rg
all_results$rho_sign <- ifelse(
  all_results$rho > 0, "positive", "negative"
)

# Add formal trait names
name_map <- setNames(mapping_df$formal_name,
                     mapping_df$trait_code)
all_results$trait2_formal <- name_map[all_results$trait2]

# Sort by p-value
all_results <- all_results[order(p)]

# --- Write combined output -----------------------------------
out_file <- file.path(
  out_dir, "lava_local_rg_MDD_vs_29traits.tsv"
)
fwrite(all_results, file = out_file, sep = "\t")
message("Combined results: ", out_file)

# Summary
n_sig_bonf <- sum(all_results$sig_bonferroni)
message("Significant (overall Bonferroni p < ", signif(bonf_threshold, 3), "): ",
        n_sig_bonf, " / ", n_tests)

# Per-trait summary
trait_summary <- all_results[, .(
  n_tested   = .N,
  n_sig_bonf = sum(sig_bonferroni),
  n_positive = sum(rho > 0 & sig_bonferroni),
  n_negative = sum(rho < 0 & sig_bonferroni)
), by = trait2_formal][order(-n_sig_bonf)]

summary_file <- file.path(
  out_dir, "lava_per_trait_summary.tsv"
)
fwrite(trait_summary, file = summary_file, sep = "\t")
message("Per-trait summary: ", summary_file)
