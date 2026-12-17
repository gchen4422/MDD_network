library(data.table)
library(dplyr)
library(TwoSampleMR)
library(LDlinkR)
library(GenomicRanges)
library(S4Vectors)   # for DataFrame
library(gwasrapidd)
library(purrr)
library(tidyr)



#library(GenomicRanges)


base_dir <- "./"
setwd(base_dir)


#dat_list <- readRDS("all_pleio_dat_list_imrp_updated_14_corrected.rds")

dat_list <- readRDS("all_pleio_dat_list_imrp_updated_14_corrected_completed.rds")

complete_pleio_snp = rbindlist(dat_list, use.names = TRUE)
fwrite(complete_pleio_snp %>% arrange(CHR,BP), "./novel_pleio_loci/all_pleio_mdd_14_complete_corrected.csv", sep = ",", quote = FALSE, col.names = TRUE)

##########################################


# 1) canonical keys with "_and_"
pair_keys <- unique(sapply(names(dat_list), function(x) {
  parts <- strsplit(x, "_vs_")[[1]]
  paste(sort(parts), collapse = "_and_")
}))



# 3) build the candidate‐snps table (any SNP passing correction in either direction)

cand_list <- lapply(pair_keys, function(key) {
  traits <- strsplit(key, "_and_")[[1]]
  d1 <- paste0(traits[1], "_vs_", traits[2])
  d2 <- paste0(traits[2], "_vs_", traits[1])
  if (!all(c(d1, d2) %in% names(dat_list))) return(NULL)
  
  dt1 <- dat_list[[d1]]
  dt2 <- dat_list[[d2]]
  
  thr1 <- 5e-8
  thr2 <- 5e-8
  
  # all SNPs passing threshold in either direction
  cand_snps <- union(
    dt1[p_pleio < thr1, SNP],
    dt2[p_pleio < thr2, SNP]
  )
  
  # keep ALL columns, suffix by direction (except SNP)
  dt1_sub <- copy(dt1)[SNP %in% cand_snps]
  if (nrow(dt1_sub)) {
    cols1 <- setdiff(names(dt1_sub), "SNP")
    setnames(dt1_sub, cols1, paste0(cols1, "_dir1"))
  }
  
  dt2_sub <- copy(dt2)[SNP %in% cand_snps]
  if (nrow(dt2_sub)) {
    cols2 <- setdiff(names(dt2_sub), "SNP")
    setnames(dt2_sub, cols2, paste0(cols2, "_dir2"))
  }
  
  # merge on SNP, keep everything from both sides
  out <- merge(dt1_sub, dt2_sub, by = "SNP", all = TRUE, sort = FALSE)
  out[, pair_key := key]
  
  # optional: put pair_key and SNP first
  setcolorder(out, c("pair_key", "SNP", setdiff(names(out), c("pair_key","SNP"))))
  out
})



#saveRDS(
#  cand_list, 
#  file = file.path("./cand_pleio_dat_list_imrp_updated_14_corrected_completed.rds")
#)


cand_list <- readRDS("./cand_pleio_dat_list_imrp_updated_14_corrected_completed.rds")

# Count row number for each element dataframe in pleio_list
pleio_list_counts <- sapply(cand_list, function(x) {
  if(is.null(x)) {
    return(0)
  } else {
    return(nrow(x))
  }
})


candidate_snps <- rbindlist(cand_list, use.names = TRUE)

cand_list_exp <- lapply(cand_list, function(x) {
  if (is.null(x) || !nrow(x)) return(NULL)
  
  # extract exactly these columns (fill with NA if missing)
  src <- c("SNP", "A1_dir1", "A2_dir1", "BETA.y_dir1", "SE.y_dir1", "pair_key")
  out <- copy(x)[, intersect(src, names(x)), with = FALSE]
  for (nm in setdiff(src, names(out))) out[, (nm) := NA]
  
  # rename to target names and order
  setnames(out, src, c("SNP", "effect_allele", "other_allele", "beta", "se", "Phenotype"))
  setcolorder(out, c("SNP", "effect_allele", "other_allele", "beta", "se", "Phenotype"))
  
  # optional: coerce types for beta/se
  suppressWarnings(out[, `:=`(beta = as.numeric(beta), se = as.numeric(se))])
  
  out
})

format_one <- function(x) {
  if (is.null(x) || !nrow(x)) return(NULL)
  df <- as.data.frame(x)
  
  # TwoSampleMR expects a 'phenotype' column name
  names(df)[names(df) == "Phenotype"] <- "phenotype"
  
  # Make sure numeric columns are numeric
  suppressWarnings({
    df$beta <- as.numeric(df$beta)
    df$se   <- as.numeric(df$se)
  })
  
  # Call format_data with explicit column mappings
  format_data(
    df,
    type = "exposure",
    snp_col = "SNP",
    beta_col = "beta",
    se_col = "se",
    effect_allele_col = "effect_allele",
    other_allele_col  = "other_allele",
    phenotype_col     = "phenotype"
  )
}

cand_list_exp_formatted <- lapply(cand_list_exp, format_one)


test = cand_list_exp_formatted[[1]]
dt <- as.data.table(test)
stopifnot(all(c("SNP","pval.exposure") %in% names(dt)))
setnames(dt, c("SNP","pval.exposure"), c("rsid","pval"))
dt <- dt[!is.na(rsid) & !is.na(pval)]
dt[, pval := as.numeric(pval)]
dt <- dt[pval > 0 & pval <= 1]
dt= dt[,c("rsid","pval")]

exposure_clumped <- ieugwasr::ld_clump_local(
  d = dt,
  bfile = "~/gwas_software/magma/g1000_eur/g1000_eur",
  plink_bin = "~/gwas_software/plink2/plink",
  clump_kb = 10000,
  clump_r2 = 0.1,
  clump_p = 1   # your GW threshold
)





# helper: run ld_clump_local on one formatted element and return nrow()
indep_count_one <- function(df) {
  if (is.null(df) || !nrow(df)) return(NA_integer_)
  
  dt <- as.data.table(df)
  if (!all(c("SNP", "pval.exposure") %in% names(dt))) return(NA_integer_)
  
  # clean + map to required columns
  dt <- dt[!is.na(SNP) & !is.na(pval.exposure)]
  suppressWarnings(dt[, pval.exposure := as.numeric(pval.exposure)])
  dt <- dt[pval.exposure > 0 & pval.exposure <= 1]
  if (!nrow(dt)) return(NA_integer_)
  
  clump_in <- dt[, .(rsid = SNP, pval = pval.exposure)]
  
  res <- ieugwasr::ld_clump_local(
    dat       = clump_in,  # NOTE: use 'dat', not 'd'
    bfile     = "~/gwas_software/magma/g1000_eur/g1000_eur",
    plink_bin = "~/gwas_software/plink2/plink",
    clump_kb  = 10000,
    clump_r2  = 0.1,
    clump_p   = 1
  )
  
  as.integer(nrow(res))
}

indep_counts <- vapply(cand_list_exp_formatted, indep_count_one, integer(1L))

for (i in seq_along(cand_list)) {
  df <- cand_list[[i]]
  if (is.null(df)) next
  
  # match by name if available, else by index
  n <- if (!is.null(names(indep_counts)) && !is.null(names(cand_list))) {
    as.integer(indep_counts[ names(cand_list)[i] ])
  } else {
    as.integer(indep_counts[i])
  }
  
  thr <- if (!is.na(n) && n > 0) 0.05 / n else NA_real_
  
  if (data.table::is.data.table(df)) {
    df[, `:=`(
      n_indep_snps_r2_0.1 = n,
      bonf_0.05_over_nindep = thr
    )]
  } else {
    df[["n_indep_snps_r2_0.1"]] <- n
    df[["bonf_0.05_over_nindep"]] <- thr
  }
  
  cand_list[[i]] <- df
}


saveRDS(
  cand_list, 
  file = file.path("./cand_pleio_dat_list_imrp_updated_14_corrected_completed_p_valued.rds")
)


pleio_counts <- integer(length(cand_list))
names(pleio_counts) <- names(cand_list)

for (i in seq_along(cand_list)) {
  dt <- cand_list[[i]]
  if (is.null(dt) || !nrow(dt)) next
  if (!is.data.table(dt)) setDT(dt)
  
  # per-element Bonferroni threshold (assumes it's a constant within element)
  thr <- suppressWarnings(unique(na.omit(dt$bonf_0.05_over_nindep))[1])
  if (length(thr) == 0) thr <- NA_real_
  
  # ensure p-value columns exist (create NA if missing)
  if (!("p_pleio_dir1" %in% names(dt))) dt[, p_pleio_dir1 := NA_real_]
  if (!("p_pleio_dir2" %in% names(dt))) dt[, p_pleio_dir2 := NA_real_]
  
  # flag pleiotropy:
  # one direction ≤ 5e-8 AND the other ≤ per-element threshold
  dt[, is_pleiotropic :=
       (!is.na(p_pleio_dir1) & p_pleio_dir1 <= 5e-8 & !is.na(p_pleio_dir2) & p_pleio_dir2 <= thr) |
       (!is.na(p_pleio_dir2) & p_pleio_dir2 <= 5e-8 & !is.na(p_pleio_dir1) & p_pleio_dir1 <= thr)
  ]
  
  # save back
  cand_list[[i]] <- dt
  pleio_counts[i] <- sum(dt$is_pleiotropic, na.rm = TRUE)
}

cand_list_pleiotropic <- lapply(cand_list, function(dt) {
  if (is.null(dt) || !nrow(dt)) return(NULL)
  if (!is.data.table(dt)) setDT(dt)
  if (!"is_pleiotropic" %in% names(dt)) return(NULL)
  
  # keep rows where is_pleiotropic == TRUE; NAs are dropped
  dt[is_pleiotropic == TRUE]
})


pleio_list_counts <- sapply(cand_list_pleiotropic, function(x) {
  if(is.null(x)) {
    return(0)
  } else {
    return(nrow(x))
  }
})

saveRDS(
  cand_list_pleiotropic, 
  file = file.path("./cand_pleio_dat_list_imrp_updated_14_corrected_completed_sig.rds")
)







###########################
#
# Can start from here
#
###########################

pleio_list <- readRDS("./cand_pleio_dat_list_imrp_updated_14_corrected_completed_sig.rds")


pleio_list_counts <- sapply(pleio_list, function(x) {
  if(is.null(x)) {
    return(0)
  } else {
    return(nrow(x))
  }
})


pleiotropic_snps_complete <- rbindlist(pleio_list, use.names = TRUE)
#fwrite(pleiotropic_snps_complete %>% arrange(CHR_dir1,BP_dir1), "./novel_pleio_loci/sig_pleio_mdd_14_complete_corrected_sig.csv", sep = ",", quote = FALSE, col.names = TRUE)

# Filter SNPs with duplicated rsid in pleiotropic_snps_complete
pleiotropic_snps_complete_dup <- pleiotropic_snps_complete %>%
  filter(duplicated(SNP) | duplicated(SNP, fromLast = TRUE))

dup_counts <- pleiotropic_snps_complete %>%
  group_by(SNP) %>%
  tally(name = "dup_count") %>%
  arrange(dplyr::desc(dup_count))



pleiotropic_snps = pleiotropic_snps_complete %>% dplyr::select(-CHR_dir2,-BP_dir2,-A1_dir2,-A2_dir2) %>% 
  dplyr::rename(CHR = CHR_dir1,BP = BP_dir1, PVAL1 = p_pleio_dir1, PVAL2 = p_pleio_dir2, Trait1 = exposure_dir1, Trait2 = outcome_dir1,A1 = A1_dir1, A2 = A2_dir1) %>% arrange(CHR,BP)%>% distinct(SNP, .keep_all = TRUE)




##Check if the pleiotropic_snps are sinificant in largest depression summary stats
#depression = fread("../30_trait_summstats/formatted_all/depression_pgc_format_eaf_noMHC.csv.gz")
#3530 SNPs were not detected as genome-wide significant by the recent largest GWAS of MDD
#rsid = depression %>% filter(SNP %in% pleiotropic_snps$SNP) %>% arrange(CHR,BP) %>% filter(PVAL > 5e-8) 




##Check if the pleiotropic_snps are sinificant in largest depression summary stats, use this!!
depression = fread("./novel_pleio_loci/pgc-mdd2025_no23andMe_eur_v3-49-24-11.noheader.tsv")
#3373 SNPs were not detected as genome-wide significant by the recent largest GWAS of MDD
rsid = depression %>% filter(ID %in% pleiotropic_snps$SNP) %>% filter(PVAL > 5e-8) 
novel_snps_results = pleiotropic_snps_complete %>% filter(SNP %in% rsid$ID) %>% arrange(CHR_dir1,BP_dir1)
#fwrite(novel_snps_results, "./novel_pleio_loci/novel_pleio_mdd_14_finallist_completed_corrected_supp8.csv", sep = ",", quote = FALSE, col.names = TRUE)
#rsid_test = depression %>% filter(ID %in% snp_vec) %>% arrange(CHR,BP) 



load("./novel_pleio_loci/LDtrait_res_checkpoint_latest.RData")



rsid_vec <- if ("ID" %in% names(rsid)) unique(rsid$ID) else unique(rsid$SNP)

filtered_res_list <- lapply(res_list, function(df) {
  if (!is.data.frame(df) || !"Query" %in% names(df)) return(NULL)
  out <- df[df$Query %in% rsid_vec, , drop = FALSE]
  if (!nrow(out)) return(NULL)
  out
})


load("./novel_pleio_loci/LDtrait_res_EUR_r2_0.1_grch37_20250924_114353.RData")

combined_all_list <- {
  rl <- res_list
  fl <- filtered_res_list
  # ensure names
  if (is.null(names(rl))) names(rl) <- paste0("full_", seq_along(rl))
  if (is.null(names(fl))) names(fl) <- paste0("filtered_", seq_along(fl)) else
    names(fl) <- paste0(names(fl), "_filtered")
  c(rl, fl)
}

res_list <- combined_all_list


# Return QUERY SNPs for which NONE of their rows have GWAS_Trait containing "dep" (case-insensitive)
get_query_snps_no_dep <- function(df, trait_col = "GWAS_Trait", query_col = "Query", pattern = "depr") {
  if (!is.data.frame(df) || !(trait_col %in% names(df)) || !(query_col %in% names(df))) {
    return(character(0))
  }
  has_dep_row <- grepl(pattern, df[[trait_col]], ignore.case = TRUE)
  any_dep_by_query <- tapply(has_dep_row, df[[query_col]], function(z) any(z, na.rm = TRUE))
  names(any_dep_by_query)[!any_dep_by_query]
}

# Indices of usable elements
non_null_idx <- which(vapply(res_list, function(x) is.data.frame(x) && nrow(x) > 0, logical(1)))

# Per-element (chunk) results: list of character vectors of QUERY SNPs
query_snps_no_dep_by_chunk <- setNames(
  lapply(res_list[non_null_idx], get_query_snps_no_dep),
  non_null_idx
)

# All novel snp without in LD with depression related traits
query_snps_no_dep_all <- sort(unique(unlist(query_snps_no_dep_by_chunk)))

rsids_novel=query_snps_no_dep_all


novel_snps = pleiotropic_snps %>% filter(SNP %in% rsids_novel)
snps = novel_snps
mdd   <- read.csv("novel_pleio_loci/mdd_result.clump.loci.csv",   stringsAsFactors=FALSE, sep = "\t")


##Find SNPs that are 1 Mb away from known MDD loci (based on current largest MDD gwas)

## --- 1) Build GRanges for regions and SNPs ---
## Make sure seqnames are character (e.g., "1","2",...)
chr_reg  <- as.character(mdd$CHR)
chr_snp  <- as.character(snps$CHR)

regions_gr <- GRanges(
  seqnames = chr_reg,
  ranges   = IRanges(start = mdd$MinBP, end = mdd$MaxBP),
  locusnum = mdd$locusnum
)

## Put whatever columns you want to carry along into mcols:
snps_gr <- GRanges(
  seqnames = chr_snp,
  ranges   = IRanges(start = snps$BP, end = snps$BP))


## --- 2) Overlap: is SNP inside ANY region? ---
hits_in <- findOverlaps(snps_gr, regions_gr, ignore.strand = TRUE)
in_region <- logical(length(snps_gr))
in_region[queryHits(hits_in)] <- TRUE

## distance-based (nearest region boundary on same chr)
## distanceToNearest returns 0 for overlaps, otherwise bp distance.
## Note: only pairs with same seqname are considered.
nearest_hits <- suppressWarnings(distanceToNearest(snps_gr, regions_gr, ignore.strand = TRUE))

## Initialize with NA (meaning “no region on that chromosome”)
dist_bp <- rep(NA_integer_, length(snps_gr))
nearest_locus <- rep(NA_integer_, length(snps_gr))

## Fill where we have hits
dist_bp[queryHits(nearest_hits)] <- mcols(nearest_hits)$distance
nearest_locus[queryHits(nearest_hits)] <- mcols(regions_gr)$locusnum[subjectHits(nearest_hits)]

## If there are chromosomes with no regions, treat distance as Inf
dist_bp[is.na(dist_bp)] <- Inf

## Final flag: at least ±1 Mb away from any region?
at_least_1mb_away <- dist_bp >= 1e6  # overlaps get 0, so FALSE

## Bundle results back into a DataFrame you can coerce to data.frame/data.table if you like
resA <- cbind(
  as.data.frame(mcols(snps_gr)),
  SNP = snps$SNP,
  CHR = chr_snp,
  BP  = start(snps_gr),
  in_region = in_region,
  dist_to_region_bp = dist_bp,
  nearest_locusnum = nearest_locus,
  at_least_1mb_away = at_least_1mb_away
)

resA %>% filter(at_least_1mb_away) %>% pull(SNP)
snps <- resA %>% filter(at_least_1mb_away) %>% pull(SNP) %>% unique() %>% na.omit()
novel_snps_results = pleiotropic_snps_complete %>% filter(SNP %in% snps) %>% arrange(CHR_dir1,BP_dir1)


fwrite(novel_snps_results, "./novel_pleio_loci/novel_pleio_mdd_14_finallist_completed_corrected.csv", sep = ",", quote = FALSE, col.names = TRUE)




setdiff(novel_snps_results$SNP, novel_snps_results_old$SNP)
##############################################
#Query from GWAS catalog for novel snps
##############################################


# 1) Flatten res_list safely
ldtrait_df <- res_list %>%
  purrr::keep(~ is.data.frame(.x) && nrow(.x) > 0) %>%
  dplyr::bind_rows()

# 2) Clean/parse p-values; coerce LD metrics
ldtrait_clean <- ldtrait_df %>%
  mutate(
    P_value_clean = gsub("^\\s*<\\s*", "", P_value),                # drop leading "<"
    pval = suppressWarnings(as.numeric(P_value_clean)),             # parse to numeric
    R2_num = suppressWarnings(as.numeric(R2)),
    Dprime_num = suppressWarnings(as.numeric(`D'`))
  )

# 3) Filter to the SNPs of interest and pick top-5 (smallest p) per Query SNP
top1_per_snp <- ldtrait_clean %>%
  filter(Query %in% snps) %>%
  group_by(Query) %>%
  arrange(
    desc(replace_na(R2_num, -Inf)),   # highest R² first; NA treated as worst
    replace_na(pval, Inf),            # then smallest p-value; NA treated as worst
    .by_group = TRUE
  ) %>%
  slice_head(n = 1) %>%
  ungroup()


# 4) Optional: select/rename columns for a clean data.frame
result_df <- top1_per_snp %>%
  transmute(
    query_snp = Query,
    trait = GWAS_Trait,
    pmid = PMID,
    proxy_snp = RS_Number,
    pos_GRCh37 = Position_GRCh37,
    alleles = Alleles,
    R2 = R2_num,
    Dprime = Dprime_num,
    risk_allele = Risk_Allele,
    effect_95CI = Effect_Size_95_CI,
    beta_or_or = Beta_or_OR,
    p_value = pval
  )

novel_key <- novel_snps %>%
  select(SNP, CHR, BP) %>%
  distinct()

result_df <- result_df %>%
  left_join(novel_key, by = c("query_snp" = "SNP")) %>%
  # (optional) make them numeric and place after the SNP column
  mutate(
    CHR = suppressWarnings(as.integer(CHR)),
    BP  = suppressWarnings(as.integer(BP))
  ) %>%
  relocate(CHR, BP, .after = query_snp)

result_df <- result_df %>%
  dplyr::select(query_snp, CHR, BP, trait, pmid, proxy_snp, R2, p_value) %>% arrange(CHR,BP)





library(GenomicRanges)
library(TxDb.Hsapiens.UCSC.hg19.knownGene)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(dplyr)

# 1) Build GRanges for your SNPs (assumes CHR like 1..22/X/Y; add 'chr' prefix)
snps_gr <- GRanges(
  seqnames = paste0("chr", result_df$CHR),
  ranges   = IRanges(start = result_df$BP, end = result_df$BP),
  names    = result_df$query_snp
)

# 2) Gene ranges (hg19 knownGene Entrez IDs)
txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene
genes_gr <- genes(txdb)  # Entrez IDs in 'gene_id'

# 3) Nearest gene + distance
hits <- distanceToNearest(snps_gr, genes_gr, ignore.strand = TRUE)
map_df <- tibble(
  query_snp   = snps_gr$names[queryHits(hits)],
  entrez_id   = mcols(genes_gr)$gene_id[subjectHits(hits)],
  distance_bp = mcols(hits)$distance
)

# 4) Map Entrez -> HGNC symbol
map_df$nearest_gene <- mapIds(
  org.Hs.eg.db, keys = map_df$entrez_id,
  keytype = "ENTREZID", column = "SYMBOL", multiVals = "first"
)

# 5) Join back
result_df <- result_df %>%
  left_join(map_df %>% dplyr::select(query_snp, nearest_gene, distance_bp),
            by = "query_snp")

result_df <- result_df %>% dplyr::select(-distance_bp)

fwrite(result_df, "./novel_pleio_loci/all_pleio_mdd_14_complete_corrected_novel_studies.tsv", sep = "\t", quote = FALSE, col.names = TRUE)

fwrite(result_df %>% dplyr::select(1:3,8), "./novel_pleio_loci/novel_pleio_mdd_14_corrected.csv", sep = "\t", quote = FALSE, col.names = TRUE)


##############################################
#Query for eqtl and sqtl for novel snps
##############################################
library(dplyr)
library(purrr)
library(gtexr)
library(tidyr)
library(rlang)
library(writexl)







# 1) Convenience options: big pages, quiet output
options(gtexr.itemsPerPage = 100000, gtexr.verbose = FALSE)

# 2) Helper to chunk a vector (GTEx API prefers multiple small calls)
chunk_vec <- function(x, size = 200L) split(x, ceiling(seq_along(x)/size))

# 3) Map rsIDs -> GTEx variantIds (chr_pos_ref_alt_b38)
#    get_variant() lets you query by snpId and returns the GTEx variantId
variant_tbl <- chunk_vec(snps, 200) |>
  imap_dfr(~{
    # .x is a chunk of rsIDs
    # gtexr::get_variant() accepts one snpId at a time; loop safely
    map_dfr(.x, ~ tryCatch(get_variant(snpId = .x), error = function(e) NULL))
  }) |>
  distinct(snpId, variantId, chromosome, pos)

# Keep only SNPs that mapped successfully
variant_ids <- variant_tbl$variantId %>% na.omit() %>% unique()

# (Optional) choose tissues; otherwise you get all tissues
# valid names from get_tissue_site_detail()$tissueSiteDetailId, e.g. "Whole_Blood"
tissues_of_interest <- NULL
# tissues_of_interest <- c("Whole_Blood", "Brain_Cortex")

# 4) Query significant single-tissue eQTLs for these variants
eqtl_df <- chunk_vec(variant_ids, 200) |>
  map_dfr(~ get_significant_single_tissue_eqtls(
    variantIds = .x,
    tissueSiteDetailIds = tissues_of_interest,   # NULL = all tissues
    datasetId = "gtex_v8"
  ))

# 5) Query significant single-tissue sQTLs for these variants
sqtl_df <- chunk_vec(variant_ids, 200) |>
  map_dfr(~ get_significant_single_tissue_sqtls(
    variantIds = .x,
    tissueSiteDetailIds = tissues_of_interest,   # NULL = all tissues
    datasetId = "gtex_v8"
  ))

# 6) (Optional) tidy/merge back to your rsIDs
eqtl_df <- eqtl_df %>%
  left_join(variant_tbl %>% dplyr::select(snpId, variantId), by = "variantId") %>% dplyr::rename( snpId = snpId.x)

sqtl_df <- sqtl_df %>%
  left_join(variant_tbl %>% dplyr::select(snpId, variantId), by = "variantId") %>% dplyr::rename( snpId = snpId.x)


# Helper: pick a gene column present in a GTEx result
.pick_gene_col <- function(df) {
  cand <- c("geneSymbol", "gene_name", "gencodeId")
  hit  <- cand[cand %in% names(df)]
  if (length(hit) == 0) stop("No gene column found; expected one of: geneSymbol, gene_name, gencodeId.")
  hit[[1]]
}


# Helper: ensure we have snpId (otherwise fall back to variantId)
.ensure_snp_col <- function(df, variant_tbl = NULL) {
  if ("snpId" %in% names(df)) return(df)
  if (!is.null(variant_tbl) && all(c("variantId","snpId") %in% names(variant_tbl))) {
    df %>% left_join(distinct(variant_tbl, variantId, snpId), by = "variantId")
  } else {
    df %>% mutate(snpId = .data$variantId)
  }
}


eqtl_by_tissue_wide <- (function(eqtl_df, variant_tbl = NULL) {
  eqtl_use <- eqtl_df %>% .ensure_snp_col(variant_tbl)
  gene_col <- .pick_gene_col(eqtl_use)
  
  genes_sum <- eqtl_use %>%
    distinct(snpId, variantId, !!sym(gene_col)) %>%
    group_by(snpId, variantId) %>%
    summarise(genes_eqtl = paste(sort(unique(.data[[gene_col]])), collapse = ", "),
              .groups = "drop")
  
  tissue_mat <- eqtl_use %>%
    distinct(snpId, variantId, tissueSiteDetailId) %>%
    mutate(has_eqtl = TRUE) %>%
    pivot_wider(names_from = tissueSiteDetailId, values_from = has_eqtl, values_fill = FALSE)
  
  tissue_mat %>%
    left_join(genes_sum, by = c("snpId","variantId")) %>%
    relocate(snpId, variantId) %>%
    relocate(genes_eqtl, .after = last_col())
})(eqtl_df, variant_tbl)



# ---------- sQTL wide matrix (independent) ----------
# For sQTLs, GTEx often includes the same gene columns; if not, you can keep phenotype IDs instead.
sqtl_by_tissue_wide <- (function(sqtl_df, variant_tbl = NULL) {
  sqtl_use <- sqtl_df %>% .ensure_snp_col(variant_tbl)
  
  # Prefer a gene column if present; else fall back to phenotypeId summary
  gene_col <- if (any(c("geneSymbol","gene_name","gencodeId") %in% names(sqtl_use))) {
    .pick_gene_col(sqtl_use)
  } else if ("phenotypeId" %in% names(sqtl_use)) {
    "phenotypeId"
  } else {
    stop("sQTL table has neither a gene column nor phenotypeId for summarization.")
  }
  
  genes_sum <- sqtl_use %>%
    distinct(snpId, variantId, !!sym(gene_col)) %>%
    group_by(snpId, variantId) %>%
    summarise(genes_sqtl = paste(sort(unique(.data[[gene_col]])), collapse = ", "),
              .groups = "drop")
  
  tissue_mat <- sqtl_use %>%
    distinct(snpId, variantId, tissueSiteDetailId) %>%
    mutate(has_sqtl = TRUE) %>%
    pivot_wider(names_from = tissueSiteDetailId, values_from = has_sqtl, values_fill = FALSE)
  
  tissue_mat %>%
    left_join(genes_sum, by = c("snpId","variantId")) %>%
    relocate(snpId, variantId) %>%
    relocate(genes_sqtl, .after = last_col())
})(sqtl_df, variant_tbl)



order_tissue_cols <- function(df, genes_col) {
  core <- c("snpId", "variantId")
  cols <- names(df)
  tissue_cols <- setdiff(cols, c(core, genes_col)) |> sort()
  df %>% dplyr::select(any_of(core), all_of(tissue_cols), any_of(genes_col))
}

# Apply to your two outputs:
eqtl_by_tissue_wide <- order_tissue_cols(eqtl_by_tissue_wide, "genes_eqtl")
sqtl_by_tissue_wide <- order_tissue_cols(sqtl_by_tissue_wide, "genes_sqtl")

all_keys <- tibble(variantId = unique(variant_ids)) %>%
  left_join(
    variant_tbl %>% distinct(variantId, snpId),
    by = "variantId"
  ) %>%
  mutate(snpId = if_else(is.na(snpId), variantId, snpId)) %>%
  distinct(snpId, variantId)

fill_missing_variants <- function(wide_df, genes_col) {
  # Determine tissue columns from the current wide table
  core_cols   <- c("snpId", "variantId", genes_col)
  tissue_cols <- setdiff(names(wide_df), core_cols)
  
  # Ensure all keys are present
  out <- all_keys %>%
    left_join(wide_df, by = c("snpId","variantId"))
  
  # Fill tissues with FALSE and genes with ""
  out <- out %>%
    mutate(across(all_of(tissue_cols), ~ replace_na(.x, FALSE))) %>%
    mutate(!!genes_col := replace_na(.data[[genes_col]], ""))
  
  # Alphabetize the tissue columns and keep genes last
  order_tissue_cols(out, genes_col)
}

# Apply to both wide matrices
eqtl_by_tissue_wide <- fill_missing_variants(eqtl_by_tissue_wide, "genes_eqtl")
sqtl_by_tissue_wide <- fill_missing_variants(sqtl_by_tissue_wide, "genes_sqtl")





# Identify tissue columns
tissue_cols <- setdiff(names(sqtl_by_tissue_wide), c("snpId","variantId","genes_sqtl"))

# 1) Add per-SNP count (how many tissues are TRUE)
sqtl_counted <- sqtl_by_tissue_wide %>%
  mutate(n_tissues_TRUE = rowSums(across(all_of(tissue_cols), ~ .x %in% TRUE)))

# 2) Map TRUE->"x", FALSE/NA->"" for tissue columns (leave counts numeric)
export_sqtl <- sqtl_counted %>%
  mutate(across(all_of(tissue_cols), ~ if_else(replace_na(.x, FALSE), "x", ""))) %>%
  # make sure the count is the very last column
  relocate(n_tissues_TRUE, .after = last_col())

# 3) Append a last row with per-tissue totals (how many SNPs are TRUE per tissue)
#    (Keep totals numeric; other non-tissue cells blank/NA)
totals <- colSums(sqtl_by_tissue_wide[, tissue_cols], na.rm = TRUE)

total_row <- tibble(
  snpId = "TOTAL_TRUE_SNPS_PER_TISSUE",
  variantId = NA_character_,
  !!! setNames(as.list(as.numeric(totals)), tissue_cols),
  genes_sqtl = "",
  n_tissues_TRUE = NA_integer_
)

# After step 2, tissue columns are character; coerce totals to character to bind cleanly
total_row[ , tissue_cols] <- lapply(total_row[ , tissue_cols], as.character)

export_sqtl <- bind_rows(export_sqtl, total_row)

tissue_cols_clean <- gsub("_", " ", tissue_cols)
idx <- match(tissue_cols, names(export_sqtl))
names(export_sqtl)[idx] <- tissue_cols_clean

# 4) Write to Excel
write_xlsx(
  list("sQTL by tissue" = export_sqtl),
  path = "./sqtl_by_tissue_wide_updated.xlsx"
)


#library(readxl)
#sqtl_file <- "./sqtl_by_tissue_wide.xlsx"

# Read the sheet
#sqtl_by_tissue <- read_xlsx(sqtl_file, sheet = "sQTL by tissue")







# Identify tissue columns
tissue_cols <- setdiff(names(eqtl_by_tissue_wide), c("snpId","variantId","genes_eqtl"))

# 1) Add per-SNP count (how many tissues are TRUE)
eqtl_counted <- eqtl_by_tissue_wide %>%
  mutate(n_tissues_TRUE = rowSums(across(all_of(tissue_cols), ~ .x %in% TRUE)))

# 2) Map TRUE->"x", FALSE/NA->"" for tissue columns (leave counts numeric)
export_eqtl <- eqtl_counted %>%
  mutate(across(all_of(tissue_cols), ~ if_else(replace_na(.x, FALSE), "x", ""))) %>%
  # make sure the count is the very last column
  relocate(n_tissues_TRUE, .after = last_col())

# 3) Append a last row with per-tissue totals (how many SNPs are TRUE per tissue)
#    (Keep totals numeric; other non-tissue cells blank/NA)
totals <- colSums(eqtl_by_tissue_wide[, tissue_cols], na.rm = TRUE)

total_row <- tibble(
  snpId = "TOTAL_TRUE_SNPS_PER_TISSUE",
  variantId = NA_character_,
  !!! setNames(as.list(as.numeric(totals)), tissue_cols),
  genes_eqtl = "",
  n_tissues_TRUE = NA_integer_
)

# After step 2, tissue columns are character; coerce totals to character to bind cleanly
total_row[ , tissue_cols] <- lapply(total_row[ , tissue_cols], as.character)

export_eqtl <- bind_rows(export_eqtl, total_row)

tissue_cols_clean <- gsub("_", " ", tissue_cols)
idx <- match(tissue_cols, names(export_eqtl))
names(export_eqtl)[idx] <- tissue_cols_clean

# 4) Write to Excel
write_xlsx(
  list("eqtl by tissue" = export_eqtl),
  path = "./eqtl_by_tissue_wide_updated.xlsx"
)









