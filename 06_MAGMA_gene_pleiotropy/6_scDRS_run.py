#!/usr/bin/env python3
"""
scDRS scoring and group analysis — standard pipeline.
Follows Zhang et al. 2022 (Nat Genet) defaults.

Usage:
    ./libreco_env/bin/python 6_scDRS_run.py <reference>
"""

import sys
import os
import gc
import warnings

import numpy as np
# Fix numpy 2.0 compat
if not hasattr(np, 'float_'):
    np.float_ = np.float64
if not hasattr(np, 'int_'):
    np.int_ = np.int64

import pandas as pd
import scanpy as sc
import scdrs

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=RuntimeWarning)

from statsmodels.stats.multitest import multipletests

# --- Configuration ---
REFERENCE = sys.argv[1] if len(sys.argv) > 1 else "brain"
N_CTRL = 5000  # increased for finer p-value resolution (min p = 1/5001)
MIN_CELLS = 50  # Minimum cells per group for reliable group-level testing

base_dir = "."
out_dir = f"{base_dir}/scDRS_results"
gs_file = f"{out_dir}/MDD_pleiotropy_genesets.gs"
ref_dir = f"{out_dir}/reference_data"
score_dir = f"{out_dir}/scores/{REFERENCE}"
group_dir = f"{out_dir}/group_analysis/{REFERENCE}"

os.makedirs(score_dir, exist_ok=True)
os.makedirs(group_dir, exist_ok=True)

# --- Load data ---
h5ad_file = f"{ref_dir}/human_{REFERENCE}.h5ad"
print(f"Loading {h5ad_file} ...")
adata = sc.read_h5ad(h5ad_file)
print(f"Loaded: {adata.n_obs} cells x {adata.n_vars} genes")

# Ensure cell_type column
if "cell_type" not in adata.obs.columns:
    for col in ["CellType", "subclass_label", "supercluster_term"]:
        if col in adata.obs.columns:
            adata.obs["cell_type"] = adata.obs[col]
            break

print(f"Cell types: {adata.obs['cell_type'].nunique()}")

# --- Map Ensembl IDs to gene symbols ---
# Tabula Sapiens (and many CellxGene datasets) use Ensembl IDs as var_names,
# but scDRS gene sets use HGNC gene symbols.  Remap var_names to symbols
# stored in the 'feature_name' column so scDRS can match genes.
symbol_col = None
for col in ["feature_name", "gene_symbol", "gene_symbols", "gene_name", "Symbol"]:
    if col in adata.var.columns:
        symbol_col = col
        break

if symbol_col is not None and adata.var_names[0].startswith("ENSG"):
    symbols = adata.var[symbol_col].astype(str)
    n_before = adata.n_vars

    # Drop genes with missing symbols
    valid = (symbols != "") & (symbols != "nan") & symbols.notna()
    adata = adata[:, valid].copy()
    symbols = symbols[valid]

    # Handle duplicate gene symbols by keeping the one with highest total counts
    if symbols.duplicated().any():
        print(f"  Resolving {symbols.duplicated().sum()} duplicate gene symbols ...")
        # Compute total counts per gene (use raw counts before preprocessing)
        import scipy.sparse as sp
        if sp.issparse(adata.X):
            gene_totals = np.array(adata.X.sum(axis=0)).ravel()
        else:
            gene_totals = np.array(adata.X.sum(axis=0)).ravel()
        adata.var["_total_counts"] = gene_totals
        adata.var["_symbol"] = symbols.values
        # Keep the duplicate with the highest total count
        keep_idx = adata.var.groupby("_symbol")["_total_counts"].idxmax().values
        adata = adata[:, keep_idx].copy()
        symbols = adata.var["_symbol"]
        adata.var.drop(columns=["_total_counts", "_symbol"], inplace=True)

    adata.var_names = pd.Index(symbols.values)
    adata.var_names_make_unique()
    print(f"  Remapped var_names: Ensembl IDs -> gene symbols "
          f"({n_before} -> {adata.n_vars} genes)")
else:
    print(f"  var_names already use gene symbols (first: {adata.var_names[0]})")

# --- QC filtering (matches scdrs.util.load_h5ad flag_filter_data=True) ---
n_before = adata.shape
sc.pp.filter_cells(adata, min_genes=250)
sc.pp.filter_genes(adata, min_cells=50)
print(f"QC filter: {n_before[0]} -> {adata.n_obs} cells, "
      f"{n_before[1]} -> {adata.n_vars} genes")

# --- Normalize and log-transform (required before scdrs.preprocess) ---
# scdrs.preprocess assumes data is size-factor-normalized and log1p-transformed.
# CellxGene h5ad files contain raw counts; replicate what
# scdrs.util.load_h5ad(flag_raw_count=True) does internally.
print("Normalizing (total-count to 1e4) and log1p-transforming ...")
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

# --- Preprocess ---
print("Preprocessing ...")
scdrs.preprocess(adata)

# Compute PCA if not already present (required by sc.pp.neighbors)
if "X_pca" not in adata.obsm:
    print("Computing PCA (not found in h5ad) ...")
    sc.tl.pca(adata, n_comps=50)

# Compute neighbors (required by standard scDRS group analysis for heterogeneity test)
# Recommended parameters from scDRS docs: n_neighbors=15, n_pcs=20
print("Computing neighbors ...")
sc.pp.neighbors(adata, n_neighbors=15, n_pcs=20)
gc.collect()

# --- Load gene sets ---
df_gs = scdrs.util.load_gs(gs_file)
gs_names = list(df_gs.keys())
print(f"Loaded {len(gs_names)} gene sets: {gs_names}")

# --- Score each gene set ---
for gs_name in gs_names:
    print(f"\n=== {gs_name} ===")

    gene_list, gene_weights = df_gs[gs_name]
    n_found = sum(1 for g in gene_list if g in set(adata.var_names))
    print(f"  Genes: {len(gene_list)}, found in adata: {n_found}")

    score_file = f"{score_dir}/{gs_name}.score.gz"
    group_file = f"{group_dir}/{gs_name}.cell_type.tsv"

    # Score cells (skip if scores already exist with correct n_ctrl)
    reload_ok = False
    if os.path.exists(score_file):
        # Check that existing scores have the expected number of ctrl columns
        header = pd.read_csv(score_file, sep="\t", compression="gzip", nrows=0)
        n_ctrl_cols = sum(1 for c in header.columns if c.startswith("ctrl_norm_score"))
        if n_ctrl_cols == N_CTRL:
            print(f"  Loading existing scores ({n_ctrl_cols} ctrl sets) ...")
            df_res = pd.read_csv(score_file, sep="\t", compression="gzip", index_col=0)
            nsig = int((df_res["pval"] < 0.1).sum())
            print(f"  Loaded {len(df_res)} cells, significant (p < 0.1): {nsig}")
            reload_ok = True
        else:
            print(f"  Existing scores have {n_ctrl_cols} ctrl sets, need {N_CTRL}. Re-scoring ...")

    if not reload_ok:
        print(f"  Scoring cells (n_ctrl={N_CTRL}) ...")
        df_res = scdrs.score_cell(
            adata,
            gene_list,
            gene_weight=gene_weights,
            ctrl_match_key="mean_var",
            n_ctrl=N_CTRL,
            weight_opt="vs",
            return_ctrl_raw_score=False,
            return_ctrl_norm_score=True,
        )
        df_res.to_csv(score_file, sep="\t", compression="gzip")
        nsig = int((df_res["pval"] < 0.1).sum())
        print(f"  Significant cells (p < 0.1): {nsig}")

    # Standard scDRS group analysis (Zhang et al. 2022, Nat Genet)
    # - Association: MC permutation on 95th-percentile of norm_scores
    #   against N_CTRL control gene sets
    # - Heterogeneity: Geary's C on the cell-cell connectivity graph
    print("  Group analysis (standard MC permutation) ...")
    dict_ct = scdrs.method.downstream_group_analysis(
        adata, df_res, ["cell_type"]
    )
    ct_results = dict_ct["cell_type"]

    # Filter small groups before FDR correction
    # (Zhang et al. 2022: groups with < 50 cells give unreliable permutation stats)
    # n_cell column already computed by downstream_group_analysis
    n_before_filt = len(ct_results)
    ct_pass = ct_results["n_cell"].astype(int) >= MIN_CELLS

    # BH-FDR only on cell types passing the minimum cell count filter
    valid = ct_results["assoc_mcp"].notna() & ct_pass
    ct_results["assoc_fdr"] = np.nan
    if valid.sum() > 0:
        _, fdr_vals, _, _ = multipletests(
            ct_results.loc[valid, "assoc_mcp"].astype(float).values,
            method="fdr_bh"
        )
        ct_results.loc[valid, "assoc_fdr"] = fdr_vals

    n_excluded = int((~ct_pass).sum())
    print(f"  Cell types: {n_before_filt} total, {n_excluded} excluded (n_cells < {MIN_CELLS})")

    ct_results.to_csv(group_file, sep="\t")
    n_sig_ct = int((ct_results["assoc_fdr"].astype(float) < 0.05).sum())
    print(f"  Tested (FDR-corrected): {int(valid.sum())}, significant (FDR<0.05): {n_sig_ct}")

    # Free memory
    del df_res, ct_results, dict_ct
    gc.collect()

print(f"\n=== All done. ===")
print(f"Scores: {score_dir}")
print(f"Group results: {group_dir}")
