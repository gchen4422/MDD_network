#!/usr/bin/env Rscript
# ================================================================
# 6_mediation_mr.R 
# ================================================================

suppressPackageStartupMessages({library(readxl); library(data.table)})
z975 <- qnorm(0.975); set.seed(42); N <- 2e5
xlsx <- "Supplementary_Tables.xlsx"
out_dir <- "mediation_mr"; dir.create(out_dir, showWarnings = FALSE)

# ── 1. Load complete IMRP edge set from Supp7 ────────────────────
s7 <- as.data.table(suppressMessages(read_excel(xlsx, sheet = "Supp7_MR_results", skip = 1)))
setnames(s7, make.names(names(s7)))
# Excel trait cells use non-breaking spaces (U+00A0) -> normalize to plain spaces
s7[, EXPOSURE := gsub("[^ -~]", " ", EXPOSURE)][, OUTCOME := gsub("[^ -~]", " ", OUTCOME)]
e  <- s7[METHOD == "IMRP", .(EXPOSURE, OUTCOME, beta = BETA,
                             se = (BETA_U95 - BETA_L95)/(2*z975), p = P, nsnp = NUM_SNP)]

# clean display label (strip "(proxy for ...)"; map proxy measures to disorder;
# keep FEV1 explicit as a lung-function label). Vectorized & NA-safe.
lab <- function(raw){
  raw <- trimws(gsub("[^ -~]", " ", raw))
  r <- trimws(sub(" *\\(proxy for [^)]*\\)", "", raw))   # measured trait
  out <- r
  out[r == "Major depressive disorder"] <- "MDD"
  out[r == "Alcohol drinking"]          <- "Alcohol-related disorders"
  out[r == "BMI"]                       <- "BMI/Obesity"
  out[r == "Cigarettes per day"]        <- "Tobacco use disorder"
  out[r == "Stool frequency"]           <- "Constipation"
  out[r == "FEV1"]                      <- "FEV1 (lung function)"
  out
}
e[, `:=`(from = lab(EXPOSURE), to = lab(OUTCOME))]
key <- function(x) gsub("[^a-z0-9]", "", tolower(x))
e[, `:=`(fk = key(from), tk = key(to))]
edges <- e[!is.na(beta) & !is.na(se) & se > 0, .(fk, tk, from, to, beta, se, p, nsnp)]

Npairs <- edges[, uniqueN(paste(fk, tk))]
BONF   <- 0.05 / Npairs
cat(sprintf("Supp7 IMRP: %d directed pairs; Bonferroni edge threshold p < %.2e\n",
            Npairs, BONF))

MDD <- "mdd"
# 14 robust MDD-testable disorders (canonical keys)
core14 <- key(c("Asthma","Alcohol-related disorders","Bipolar disorder","BMI/Obesity",
  "Constipation","FEV1 (lung function)","Essential hypertension","GERD","Headache",
  "Hyperlipidemia","Sleep apnea","Spondylosis","Tobacco use disorder","Type 2 diabetes"))

sig <- edges[p < BONF]                      # significant edges (for the legs)
mdd_tot <- edges[fk == MDD, .(tk, to, bT = beta, seT = se, pT = p)]  # ALL MDD totals

# ── 2. Enumerate MDD -> M -> O (both legs significant; total present) ──
s1 <- sig[fk == MDD, .(M = tk, M_lab = to, b1 = beta, se1 = se)]
s2 <- sig[, .(M = fk, O = tk, O_lab = to, b2 = beta, se2 = se)]
trip <- merge(s1, s2, by = "M", allow.cartesian = TRUE)[M != O]
trip <- merge(trip, mdd_tot, by.x = "O", by.y = "tk")   # attach MDD->O total

# ── 3. Decomposition + Monte-Carlo inference ─────────────────────
res <- trip[, {
  d1 <- rnorm(N,b1,se1); d2 <- rnorm(N,b2,se2); dT <- rnorm(N,bT,seT)
  ind <- d1*d2; dir <- dT-ind; pm <- ind/dT
  qi <- quantile(ind,c(.025,.975)); qp <- quantile(pm,c(.025,.975))
  .(b_MDD_M=round(b1,4), b_M_O=round(b2,4),
    indirect=round(mean(ind),4), ind_lo=round(qi[1],4), ind_hi=round(qi[2],4),
    p_indirect=2*min(mean(ind>0),mean(ind<0)),
    total=round(bT,4), p_total=signif(pT,2), total_sig=ifelse(pT<0.05,"sig","ns"),
    direct=round(mean(dir),4),
    prop_med=round(median(pm),3), pm_lo=round(qp[1],3), pm_hi=round(qp[2],3))
}, by=.(mediator=M_lab, outcome=O_lab)]
res[, pattern := fifelse(sign(indirect)!=sign(total),"suppression/inconsistent",
              fifelse(abs(prop_med)>=0.9,"complete/over(>=90%)",
              fifelse(abs(prop_med)>=0.1,"partial","minimal(<10%)")))]
res[, fdr_indirect := p.adjust(p_indirect,"BH")]
res <- res[order(-abs(indirect))]

# ── 4. Outputs ───────────────────────────────────────────────────
fwrite(edges, file.path(out_dir,"mr_edges_imrp_complete.csv"))     # canonicalized full edge set
fwrite(res,   file.path(out_dir,"mediation_MDD_all_paths.csv"))    # complete testable enumeration
mk <- function(m,o) m %in% core14 & o %in% core14
res14 <- res[mapply(function(m,o) key(m)%in%core14 & key(o)%in%core14, mediator, outcome)]
fwrite(res14, file.path(out_dir,"mediation_MDD_pilot_14traits.csv"))
byout <- trip[, .(n_mediators=.N, mediators=paste(sort(unique(M_lab)),collapse="; "),
                  indirect_sum=round(sum(b1*b2),4), total=round(bT[1],4)),
              by=.(outcome=O_lab)][order(-abs(indirect_sum))]
fwrite(byout, file.path(out_dir,"mediation_MDD_by_outcome.csv"))

# ── 5. Console summary ───────────────────────────────────────────
cat(sprintf("\nTestable MDD->M->O paths: %d (full network) | %d within the 14 robust traits\n",
            nrow(res), nrow(res14)))
cat("pattern (full):\n"); print(res[, .N, by=pattern])
cat("\n=== 14-trait pilot (corrected: anxiety excluded, FEV1 labeled) ===\n")
print(res14[, .(mediator, outcome, indirect, total, total_sig, prop_med, pm_lo, pm_hi, pattern)], nrows=100)
cat("\nOutputs in mediation_mr/: mr_edges_imrp_complete.csv, mediation_MDD_all_paths.csv,",
    "mediation_MDD_pilot_14traits.csv, mediation_MDD_by_outcome.csv\n")
