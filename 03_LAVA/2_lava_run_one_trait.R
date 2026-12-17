# ============================================================
# Each task runs its own process.input() with only 2 phenotypes
# (dep + other) to maximize pairwise SNP overlap, rather than
# using the all-30 intersection which loses ~80% of SNPs.
# ============================================================

library(LAVA)
library(data.table)

args <- commandArgs(trailingOnly = TRUE)
task_id <- as.integer(args[1])

# --- Paths ----------------------------------------------------
out_dir <- file.path(
  "./lava_results"
)

# Load mapping_df and shared config from prep step
load(file.path(out_dir, "lava_prep.RData"))

# Which trait does this array task handle?
other <- other_traits[task_id]
message("Task ", task_id, ": dep vs ", other)

# --- Pairwise process.input() --------------------------------
# Only dep + this trait → maximizes shared SNPs for this pair
ref_prefix <- paste0(
  "./",
  "MAGMA_INPUT/magma_pleio/g1000_eur"
)

sample_overlap_file <- file.path(out_dir, "sample_overlap_30traits.txt")
input_info_file     <- file.path(out_dir, "lava_input_info.tsv")

locus_file <- file.path(
  "../30_trait_summstats",
  "blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile"
)

message("Running pairwise process.input for dep + ", other, " ...")
pair_input <- process.input(
  input.info.file     = input_info_file,
  sample.overlap.file = sample_overlap_file,
  ref.prefix          = ref_prefix,
  phenos              = c("dep", other)
)

loci <- read.loci(locus_file)
n_loci <- nrow(loci)
univ_p_threshold <- 0.05 / n_loci

message("SNPs retained: ", length(pair_input$analysis.snps),
        " | Loci: ", n_loci)

# --- Run across all loci -------------------------------------
pair_results <- list()

for (k in seq_len(n_loci)) {

  # Process locus — extract SNPs in this LD block
  locus_obj <- tryCatch(
    process.locus(
      locus  = loci[k, ],
      input  = pair_input,
      phenos = c("dep", other)
    ),
    error = function(e) NULL
  )
  if (is.null(locus_obj)) next

  # Check both phenotypes survived processing
  # (process.locus drops phenotypes with negative variance)
  if (!all(c("dep", other) %in% locus_obj$phenos)) next

  # Univariate local h2 for both traits
  univ <- tryCatch(
    run.univ(locus_obj),
    error = function(e) NULL
  )
  if (is.null(univ)) next

  dep_row   <- univ[univ$phen == "dep", ]
  other_row <- univ[univ$phen == other, ]

  if (nrow(dep_row) == 0 || nrow(other_row) == 0) next
  # Univariate filter: both traits must be significant
  if (dep_row$p >= univ_p_threshold ||
      other_row$p >= univ_p_threshold) next

  # Bivariate local rg
  bivar <- tryCatch(
    run.bivar(locus_obj),
    error = function(e) NULL
  )
  if (is.null(bivar) || nrow(bivar) == 0) next

  # Build result row
  # run.bivar returns: phen1, phen2, rho, rho.lower, rho.upper,
  #                    r2, r2.lower, r2.upper, p
  # n.snps and K (n_pcs) come from locus_obj
  res <- data.frame(
    locus      = loci$LOC[k],
    chr        = loci$CHR[k],
    start      = loci$START[k],
    stop       = loci$STOP[k],
    n_snps     = locus_obj$n.snps,
    n_pcs      = locus_obj$K,
    trait1     = "dep",
    trait2     = other,
    h2_dep     = dep_row$h2.obs,
    h2_dep_p   = dep_row$p,
    h2_other   = other_row$h2.obs,
    h2_other_p = other_row$p,
    rho        = bivar$rho[1],
    rho_lower  = bivar$rho.lower[1],
    rho_upper  = bivar$rho.upper[1],
    r2         = bivar$r2[1],
    p          = bivar$p[1],
    stringsAsFactors = FALSE
  )
  pair_results[[length(pair_results) + 1]] <- res

  # Progress every 500 loci
  if (k %% 500 == 0) {
    message("  locus ", k, "/", n_loci,
            " | ", length(pair_results), " bivariate tests so far")
  }
}

# --- Write per-trait result file -----------------------------
if (length(pair_results) > 0) {
  result_df <- do.call(rbind, pair_results)
  out_file <- file.path(
    out_dir, paste0("lava_dep_vs_", other, ".tsv")
  )
  fwrite(result_df, file = out_file, sep = "\t")
  message("Done: ", nrow(result_df), " bivariate tests -> ",
          out_file)
} else {
  message("Done: 0 loci passed univariate filter for ",
          "dep vs ", other)
}
