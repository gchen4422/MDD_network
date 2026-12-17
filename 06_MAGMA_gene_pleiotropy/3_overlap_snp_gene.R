library(GenomicRanges)
library(TxDb.Hsapiens.UCSC.hg19.knownGene)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(dplyr)
library(data.table)


###########################
#
# Can start from here
#
###########################


base_dir <- "./"
setwd(base_dir)


pleio_list <- readRDS("./cand_pleio_dat_list_imrp_updated_14_corrected_completed_sig.rds")


pleio_list_counts <- sapply(pleio_list, function(x) {
  if(is.null(x)) {
    return(0)
  } else {
    return(nrow(x))
  }
})


pleiotropic_snps_complete<- rbindlist(pleio_list, use.names = TRUE)




# 1) Build GRanges for your SNPs (assumes CHR like 1..22/X/Y; add 'chr' prefix)
snps_gr <- GRanges(
  seqnames = paste0("chr", pleiotropic_snps_complete$CHR_dir1),
  ranges   = IRanges(start = pleiotropic_snps_complete$BP_dir1, end = pleiotropic_snps_complete$BP_dir1),
  names    = pleiotropic_snps_complete$SNP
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
#pleiotropic_snps_complete <- pleiotropic_snps_complete %>%
#  left_join(map_df %>% dplyr::select(query_snp, nearest_gene, distance_bp)%>% dplyr::rename(SNP = query_snp),
#            by = "SNP")

#pleiotropic_snps_complete <- pleiotropic_snps_complete %>% dplyr::select(-distance_bp)

pleiotropic_snps_complete_gene <- cbind(pleiotropic_snps_complete, map_df)

fwrite(pleiotropic_snps_complete_gene %>% arrange(CHR_dir1,BP_dir1), "./novel_pleio_loci/sig_pleio_mdd_14_complete_corrected_sig_withgenes.csv", sep = ",", quote = FALSE, col.names = TRUE)













########################################################
#
#Start from here to load the file with genes
#
########################################################





pleiotropic_snps_complete_gene = fread("./novel_pleio_loci/sig_pleio_mdd_14_complete_corrected_sig_withgenes.csv")
pleiotropic_snps_complete_gene = pleiotropic_snps_complete_gene %>% dplyr::select(exposure_dir1,outcome_dir1,entrez_id,nearest_gene) %>% distinct()

# Add a column with the trait that is NOT "Major depressive disorder" for each row
pleiotropic_snps_complete_gene <- pleiotropic_snps_complete_gene %>%
  mutate(non_mdd_trait = case_when(
    exposure_dir1 == "Major depressive disorder" & outcome_dir1 != "Major depressive disorder" ~ outcome_dir1,
    outcome_dir1 == "Major depressive disorder" & exposure_dir1 != "Major depressive disorder" ~ exposure_dir1,
    # If neither is MDD (rare/possible), keep exposure_dir1 (adjust if different behavior desired)
    exposure_dir1 != "Major depressive disorder" & outcome_dir1 != "Major depressive disorder" ~ exposure_dir1,
    TRUE ~ NA_character_
  ))


pleiotropic_snps_complete_gene = pleiotropic_snps_complete_gene %>% dplyr::select(non_mdd_trait,entrez_id,nearest_gene)%>% dplyr::rename(Trait=non_mdd_trait,ENTREZID=entrez_id,SYMBOL=nearest_gene)
pleio_magma_genes <- readRDS("./magma_gene_step_8_sig.rds")

#fwrite(pleio_magma_genes, "./novel_gene_step8_magma.csv", sep = ",", quote = FALSE, col.names = TRUE)



# --- Standardize trait names and build tiered gene table -------------------

# Canonical mapping (keys in lower-case)
trait_map <- c(
  "alcoholism" = "Alcoholism",
  "anx" = "Anxiety",
  "bipolar" = "Bipolar",
  "bmi" = "BMI",
  "chronic" = "Chronic airway obstruction",
  "chronic airway obstruction" = "Chronic airway obstruction",
  "gerd" = "GERD",
  "headache" = "Headache",
  "sleepapno_useful" = "Sleep apnea",
  "sleep apnea" = "Sleep apnea",
  "spondylosis_useful" = "Spondylosis",
  "spondylosis" = "Spondylosis",
  "tobacco" = "Tobacco use disorder",
  "tobacco use disorder" = "Tobacco use disorder",
  "essential_hypertension" = "Essential hypertension",
  "essential hypertension" = "Essential hypertension",
  "hyperlipidemia" = "Hyperlipidemia",
  "t2d" = "Type 2 diabetes",
  "type 2 diabetes" = "Type 2 diabetes",
  "constipation" = "Constipation",
  "asthma" = "Asthma"
)

canonicalize_trait <- function(x) {
  lx <- tolower(x)
  mapped <- trait_map[lx]
  out <- ifelse(is.na(mapped), x, mapped)
  out
}

df1 <- pleiotropic_snps_complete_gene %>%
  mutate(
    Trait_canon = canonicalize_trait(Trait),
    in_pleio = TRUE
  )

df2 <- pleio_magma_genes %>%
  mutate(
    Trait_canon = canonicalize_trait(Trait),
    in_magma = TRUE
  )


magma_only <- df2 %>%
  mutate(gene_key = paste(ENTREZID, SYMBOL)) %>%
  filter(!(gene_key %in% df1$gene_key)) %>%
  dplyr::select(Trait = Trait_canon, ENTREZID, SYMBOL) %>%
  distinct() %>%
  arrange(SYMBOL)

magma_only_genes <- unique(magma_only$SYMBOL)


# Helper
`%nin%` <- function(x, y) !x %in% y

# Gene key
df1 <- df1 %>% mutate(gene_key = paste(ENTREZID, SYMBOL))
df2 <- df2 %>% mutate(gene_key = paste(ENTREZID, SYMBOL))

# Sets
genes_in_both <- intersect(df1$gene_key, df2$gene_key)

# Exact triple (canonical trait + gene)
triple1 <- paste(df1$Trait_canon, df1$gene_key)
triple2 <- paste(df2$Trait_canon, df2$gene_key)
exact_triples <- sort(intersect(triple1, triple2))

# Union on canonical trait + gene
union_tbl <- full_join(
  df1,
  df2,
  by = c("Trait_canon","ENTREZID","SYMBOL","gene_key"),
  suffix = c(".pleio",".magma")
) %>%
  mutate(
    in_pleio = ifelse(is.na(in_pleio), FALSE, TRUE),
    in_magma = ifelse(is.na(in_magma), FALSE, TRUE),
    triple_key = paste(Trait_canon, gene_key),
    tier_gene = case_when(
      triple_key %in% exact_triples ~ 1L,
      triple_key %nin% exact_triples & gene_key %in% genes_in_both ~ 2L,
      TRUE ~ 3L
    )
  ) %>%
  dplyr::select(Trait = Trait_canon, ENTREZID, SYMBOL, tier_gene) %>%
  distinct() %>%
  arrange(tier_gene, Trait, SYMBOL)

pleio_gene_tiers <- union_tbl

pleio_gene_tiers


unique_novel_genes <- c(
  "PAQR7","ST7L","CAPZA1","MOV10","MRPL30","EIF5B","REV1","ACVR2A","TMEM165",
  "CLOCK","PDCL2","FGF10","ELAVL2","PAX2","NCR3LG1","ABCC8","CCDC91","ALG10",
  "TOMM20L","RAD51","SEZ6","BCAS3","RMC1","NPC1"
)

unique_novel_genes <- c(
  "PAQR7", "ST7L", "CAPZA1", "MOV10", "MRPL30", "EIF5B", 
  "REV1", "ACVR2A", "MBD5", "TMEM165", "CLOCK", "PDCL2", 
  "FGF10", "ELAVL2", "PAX2", "NCR3LG1", "ABCC8", "CCDC91", 
  "ALG10", "TOMM20L", "RAD51", "RMDN3", "SEZ6", "BCAS3", 
  "RMC1", "NPC1"
)


pleio_gene_tiers <- pleio_gene_tiers %>%
  mutate(tier_gene = ifelse(tier_gene == 1L & SYMBOL %in% unique_novel_genes, 0L, tier_gene)) %>%
  arrange(tier_gene, Trait, SYMBOL)



pleio_gene_tiers %>%
  filter(tier_gene %in% c(1, "1")) %>%      # handles numeric or character
  count(Trait, name = "n") %>%              # same as group_by + summarise(n = n())
  arrange(desc(n))

  
fwrite(pleio_gene_tiers, "./tier_gene_step8_magma.csv", sep = ",", quote = FALSE, col.names = TRUE)



pleio_gene_tiers <- full_join(
  df1,
  df2,
  by = c("Trait_canon", "ENTREZID", "SYMBOL", "gene_key"),
  suffix = c(".pleio", ".magma")
) %>%
  mutate(
    in_pleio = ifelse(is.na(in_pleio), FALSE, TRUE),
    in_magma = ifelse(is.na(in_magma), FALSE, TRUE),
    triple_key = paste(Trait_canon, gene_key),
    tier_gene = case_when(
      triple_key %in% exact_triples & SYMBOL %in% unique_novel_genes ~ 0L,
      triple_key %in% exact_triples ~ 1L,
      triple_key %nin% exact_triples & gene_key %in% genes_in_both ~ 2L,
      TRUE ~ 3L
    )
  ) %>%
  dplyr::select(
    Trait = Trait_canon,
    ENTREZID,
    SYMBOL,
    in_pleio,
    in_magma,
    tier_gene
  ) %>%
  distinct() %>%
  arrange(tier_gene, Trait, SYMBOL)

fwrite(pleio_gene_tiers, "./tier_gene_step8_magma_updated.csv", sep = ",", quote = FALSE, col.names = TRUE)
