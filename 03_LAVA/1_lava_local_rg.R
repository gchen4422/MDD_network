# 1) Your existing mapping of trait codes to file names
mapping_df <- data.frame(
  trait_code = c(
    "abpain","alcoholism","anemia","anx","asthma",
    "backpain","bipolar","bmi","chestpain","chronic",
    "constipation","dep","fibromyalgia","gerd","headache","hypovolemia","mental_status",
    "ost","sleepapno_useful","spondylosis_useful","tobacco",
    "urinary_tract_infection","vomitting","Acute_renal_failure",
    "Essential_hypertension","Hyperlipidemia","IBS",
    "Symptoms_nevous_system","T2D","Urinary_incontinence"
  ),
  summary_stats_file = c(
    "abdominal_pain_format_noMHC.csv.gz",
    "alcoholism_format_noMHC.csv.gz",
    "anemia_format_noMHC.csv.gz",
    "anxiety_format_noMHC.csv.gz",
    "asthma_format_noMHC.csv.gz",
    "backpain_format_noMHC.csv.gz",
    "bipolar_format_noMHC.csv.gz",
    "bmi_format_noMHC.csv.gz",
    "chest_pain_format_noMHC.csv.gz",
    "chronic_airway_obstruction_format_noMHC.csv.gz",
    "constipation_format_noMHC.csv.gz",
    "depression_pgc_format_eaf_noMHC.csv.gz",
    "fibromyalgia_format_noMHC.csv.gz",
    "GERD_format_noMHC.csv.gz",
    "headache_format_noMHC.csv.gz",
    "hypovolemia_format_noMHC_BP37.csv.gz",
    "mental_status_format_noMHC_BP37.csv.gz",
    "osteoarthrosis_format_noMHC.csv.gz",
    "sleepapno_format_noMHC_BP37.csv.gz",
    "spondylosis_format_noMHC_BP37.csv.gz",
    "tobacco_use_format_noMHC_BP37.csv.gz",
    "urinary_tract_infection_format_noMHC.csv.gz",
    "vomitting_format_noMHC.csv.gz",
    "Acute_renal_failure_format_noMHC.csv.gz",
    "Essential_hypertension_format_noMHC_BP37.csv.gz",
    "Hyperlipidemia_format_noMHC.csv.gz",
    "IBS_format_noMHC.csv.gz",
    "Symptoms_nevous_system_format_noMHC.csv.gz",
    "T2D_format_noMHC.csv.gz",
    "Urinary_incontinence_format_noMHC.csv.gz"
  ),
  
  stringsAsFactors = FALSE
)


mapping_df$N =  c(
  abpain                     = 157529,
  alcoholism                 = 537349,
  anemia                     = 375919,   # “Other anemias”
  anx                        = 475216,   # Anxiety disorder
  asthma                     = 127669,
  backpain                   = 193303,
  bipolar                    = 413466,
  bmi                        = 694649,       # not provided
  chestpain                  = 382525,   # Nonspecific chest pain
  chronic                    = 321047,   # Chronic airway obstruction
  constipation               = 167875,
  dep                        = 1639572,  # Major depressive disorder
  fibromyalgia               = 277526,   # Myalgia & myositis unspecified
  gerd                       = 385276,
  headache                   = 224073,   # Other headache syndromes
  hypovolemia                = 326826,
  mental_status              = 360321,
  ost                        = 50508,    # Osteoarthrosis NOS
  sleepapno_useful           = 375657,
  spondylosis_useful         = 290856,
  tobacco                    = 183196,
  urinary_tract_infection    = 392427,
  vomitting                  = 182260,
  Acute_renal_failure        = 5908  + 363177,  # = 369085
  Essential_hypertension     = 92462 + 265626,  # = 358088
  Hyperlipidemia             = 35844 + 373034,  # = 408878
  IBS                        = 53400 + 433201,  # = 486601
  Symptoms_nevous_system     = 1886  + 407075,  # = 408961
  T2D                        = 62892 + 596424,  # = 659316
  Urinary_incontinence       = 8856  + 384930   # = 393786
)


mapping_df$formal_name = c("Abdominal pain","Alcoholism", "Anemia","Anxiety disorder","Asthma","Back pain","Bipolar","BMI","Chest pain" ,"Chronic airway obstruction","Constipation","Major depressive disorder","Fibromyalgia","GERD","Headache","Hypovolemia","Altered mental status","Osteoarthrosis","Sleep apnea","Spondylosis","Tobacco use disorder","Urinary tract infection","Vomitting","Acute renal failure","Essential hypertension","Hyperlipidemia","Irritable Bowel Syndrome","Symptoms mulitple systems","Type 2 diabetes","Urinary incontinence")

# Case/control counts for binary traits; NA for quantitative proxies
# (alcoholism, chronic airway obstruction, constipation, bmi, tobacco)
mapping_df$Ncases <- c(
  abpain                     = 8217,
  alcoholism                 = NA,      # quantitative proxy
  anemia                     = 13600,
  anx                        = 74973,
  asthma                     = 19954,
  backpain                   = 43991,
  bipolar                    = 41917,
  bmi                        = NA,      # quantitative
  chestpain                  = 60585,
  chronic                    = NA,      # quantitative proxy
  constipation               = NA,      # quantitative proxy
  dep                        = 357636,
  fibromyalgia               = 2314,
  gerd                       = 80265,
  headache                   = 74761,
  hypovolemia                = 2676,
  mental_status              = 2442,
  ost                        = 10083,
  sleepapno_useful           = 38998,
  spondylosis_useful         = 19892,
  tobacco                    = NA,      # quantitative proxy
  urinary_tract_infection    = 12491,
  vomitting                  = 2361,
  Acute_renal_failure        = 5908,
  Essential_hypertension     = 92462,
  Hyperlipidemia             = 35844,
  IBS                        = 53400,
  Symptoms_nevous_system     = 1886,
  T2D                        = 62892,
  Urinary_incontinence       = 8856
)

mapping_df$Ncontrols <- c(
  abpain                     = 149312,
  alcoholism                 = NA,
  anemia                     = 362319,
  anx                        = 400243,
  asthma                     = 107715,
  backpain                   = 149312,
  bipolar                    = 371549,
  bmi                        = NA,
  chestpain                  = 321940,
  chronic                    = NA,
  constipation               = NA,
  dep                        = 1281936,
  fibromyalgia               = 275212,
  gerd                       = 305011,
  headache                   = 149312,
  hypovolemia                = 324150,
  mental_status              = 357879,
  ost                        = 40425,
  sleepapno_useful           = 336659,
  spondylosis_useful         = 270964,
  tobacco                    = NA,
  urinary_tract_infection    = 379936,
  vomitting                  = 179899,
  Acute_renal_failure        = 363177,
  Essential_hypertension     = 265626,
  Hyperlipidemia             = 373034,
  IBS                        = 433201,
  Symptoms_nevous_system     = 407075,
  T2D                        = 596424,
  Urinary_incontinence       = 384930
)

## This is where the summmary stats locate
base_dir <- "../30_trait_summstats/formatted_all"


# ============================================================
# LAVA local genetic correlation: MDD vs 29 comorbid traits
# Werme et al. 2022 (Nat Genet)
# All sumstats are build 37 (hg19)
# ============================================================

# --- 0. Install LAVA if needed --------------------------------
if (!requireNamespace("LAVA", quietly = TRUE)) {
  remotes::install_github("josefin-werme/LAVA")
}

library(LAVA)
library(data.table)
library(parallel)

# --- 1. Paths -------------------------------------------------

# 1kG EUR Phase 3 reference (build 37, 503 samples, already merged).
# From MAGMA website — verified hg19 positions.
ref_prefix <- paste0(
  "./",
  "MAGMA_INPUT/magma_pleio/g1000_eur"
)

# LAVA EUR LD-block partition file (2,495 loci, build 37).
# Downloaded from: https://github.com/josefin-werme/LAVA/blob/main/support_data/
locus_file <- file.path(
  dirname(base_dir),
  "blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile"
)
if (!file.exists(locus_file)) {
  stop(
    "Locus file not found at:\n  ", locus_file, "\n",
    "Download with:\n",
    "  wget -P ", dirname(locus_file), " ",
    "https://raw.githubusercontent.com/josefin-werme/LAVA/",
    "main/support_data/",
    "blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile"
  )
}

# GenomicSEM LDSC results containing the intercept matrix (I)
# for sample-overlap correction — 31 traits (includes 'sud')
ldsc_rdata <- "../02_LDSC_MiXeR/LDSC/ldsc_result_updated_30traits.Rdata"

# Output directory
out_dir <- file.path(
  "lava_results"
)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Working directory for harmonized sumstats (no source files modified)
harmonized_dir <- file.path(out_dir, "harmonized_sumstats")
dir.create(harmonized_dir, recursive = TRUE, showWarnings = FALSE)


# --- 2. Build sample-overlap file from LDSC intercepts -------
# Load the 31x31 intercept matrix, drop 'sud' (position 21),
# keep only our 30 traits in the same order as mapping_df.
load(ldsc_rdata)  # loads ldsc.covstruct
I_full <- ldsc.covstruct$I
trait_names_ldsc <- colnames(ldsc.covstruct$S)

# Remove 'sud' (suicidal attempt) — not in our 30 traits
sud_idx <- which(trait_names_ldsc == "sud")
I_30 <- I_full[-sud_idx, -sud_idx]
trait_names_30 <- trait_names_ldsc[-sud_idx]
rownames(I_30) <- colnames(I_30) <- trait_names_30

# Reorder to match mapping_df$trait_code
stopifnot(all(mapping_df$trait_code %in% trait_names_30))
I_ordered <- I_30[mapping_df$trait_code, mapping_df$trait_code]

# Write sample overlap file (tab-separated matrix, with row/col names)
sample_overlap_file <- file.path(out_dir, "sample_overlap_30traits.txt")
write.table(
  I_ordered,
  file = sample_overlap_file,
  sep = "\t", quote = FALSE,
  row.names = TRUE, col.names = TRUE
)
message("Sample overlap matrix written to: ", sample_overlap_file)


# --- 4. Harmonize sumstats to LAVA format ---------------------
# LAVA needs: SNP, A1, A2, N, Z (minimum).
# Issues across our 30 files:
#   - T2D uses 'POS' instead of 'BP'
#   - Column order varies
#   - All already have Z and N columns
# We write harmonized copies so original files stay untouched.

message("Harmonizing summary statistics ...")

harmonized_paths <- character(nrow(mapping_df))
names(harmonized_paths) <- mapping_df$trait_code

for (i in seq_len(nrow(mapping_df))) {
  orig_file <- file.path(base_dir, mapping_df$summary_stats_file[i])
  out_file  <- file.path(harmonized_dir, paste0(mapping_df$trait_code[i], "_lava.tsv"))
  harmonized_paths[i] <- out_file

  if (file.exists(out_file)) next  # skip if already harmonized

  d <- data.table::fread(orig_file)

  # Standardize position column name
  if ("POS" %in% names(d) && !"BP" %in% names(d)) {
    data.table::setnames(d, "POS", "BP")
  }

  # Keep only LAVA-required columns (+ CHR/BP for reference)
  keep_cols <- intersect(c("SNP", "CHR", "BP", "A1", "A2", "N", "Z"), names(d))
  d <- d[, ..keep_cols]

  # Remove rows with missing essential values
  d <- d[!is.na(SNP) & !is.na(A1) & !is.na(A2) & !is.na(N) & !is.na(Z)]

  data.table::fwrite(d, file = out_file, sep = "\t")
}

message("Harmonized sumstats written to: ", harmonized_dir)


# --- 5. Build LAVA input.info data.frame ----------------------
# phenotype, cases, controls, filename
# Binary traits: cases and controls from mapping_df
# Quantitative proxies (NA in Ncases): cases = N, controls = NA

input_info <- data.frame(
  phenotype = mapping_df$trait_code,
  cases     = ifelse(is.na(mapping_df$Ncases),
                     mapping_df$N,
                     mapping_df$Ncases),
  controls  = mapping_df$Ncontrols,   # NA for quantitative
  filename  = harmonized_paths,
  stringsAsFactors = FALSE
)

# Save input info for reproducibility
input_info_file <- file.path(out_dir, "lava_input_info.tsv")
write.table(input_info, file = input_info_file, sep = "\t",
            quote = FALSE, row.names = FALSE)


# --- 6. Save config for SLURM array jobs ----------------------
# Each SLURM task runs its own pairwise process.input() with
# only dep + one other trait, so we don't need a joint one here.
# Just save mapping_df, trait lists, and paths.

focal_trait  <- "dep"
other_traits <- setdiff(mapping_df$trait_code, focal_trait)

save(
  focal_trait, other_traits, mapping_df, out_dir,
  file = file.path(out_dir, "lava_prep.RData")
)
message(
  "Prep saved to: ", file.path(out_dir, "lava_prep.RData"),
  "\nNow submit the SLURM array job:",
  "\n  sbatch 2_lava_slurm_array.sh"
)

