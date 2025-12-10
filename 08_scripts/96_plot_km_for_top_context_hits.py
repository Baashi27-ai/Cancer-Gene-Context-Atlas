#!/usr/bin/env python

"""
96_plot_km_for_top_context_hits.py

Plot Kaplan–Meier curves for the top context-specific hazard hits
from 06_results/CGCA_context_hits_ranked.tsv.

Core logic:
- For each top hit (cancer, gene, context_col, context_value):
  - Load survival_tumor_context.tsv for that cancer
  - Filter to rows with that context_value
  - Load expression_tumor.tsv for that cancer
      * gene_id is Ensembl with version (e.g. ENSG00000147889.16)
      * We strip the version and match on base ID (e.g. ENSG00000147889)
  - Align samples between survival + expression
  - Split into high vs low (median expression) groups
  - Plot KM curve for OS.time / OS and save PNG
"""

import os
import re

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter

# ---------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------

ROOT = "/mnt/d/Cancer Gene Context Atlas"
CONTEXT_HITS_RANKED = os.path.join(ROOT, "06_results", "CGCA_context_hits_ranked.tsv")
OUTDIR = os.path.join(ROOT, "07_figures", "km_context_hits")

os.makedirs(OUTDIR, exist_ok=True)


# ---------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------

def strip_ensembl_version(ensembl_id: str) -> str:
    """Strip version suffix: ENSG00000123456.13 -> ENSG00000123456"""
    return ensembl_id.split(".")[0]


def load_expression(cancer: str) -> pd.DataFrame:
    """
    Load expression_tumor.tsv for a cancer.

    - File has gene_id as first column (with version).
    - Columns are TCGA sample IDs.
    - We strip version from gene_id and set that as index.
    """
    expr_path = os.path.join(ROOT, "03_data_processed", cancer, "expression_tumor.tsv")
    if not os.path.exists(expr_path):
        raise FileNotFoundError(f"[ERR] Expression file not found: {expr_path}")

    df_expr = pd.read_csv(expr_path, sep="\t")
    if "gene_id" not in df_expr.columns:
        raise ValueError(f"[ERR] 'gene_id' column not found in {expr_path}")

    # Strip version from Ensembl IDs
    df_expr["gene_id_stripped"] = df_expr["gene_id"].astype(str).apply(strip_ensembl_version)
    df_expr = df_expr.set_index("gene_id_stripped")

    # Drop the original gene_id column to avoid confusion
    df_expr = df_expr.drop(columns=["gene_id"])

    return df_expr


def load_survival_context(cancer: str) -> pd.DataFrame:
    """
    Load survival_tumor_context.tsv for a cancer.

    Expected columns:
      - sample
      - OS.time
      - OS
      - context columns like age_group, stage_group, histology_group
    """
    surv_path = os.path.join(ROOT, "03_data_processed", cancer, "survival_tumor_context.tsv")
    if not os.path.exists(surv_path):
        raise FileNotFoundError(f"[ERR] Survival context file not found: {surv_path}")
    df_surv = pd.read_csv(surv_path, sep="\t")
    required = {"sample", "OS.time", "OS"}
    missing = required - set(df_surv.columns)
    if missing:
        raise ValueError(f"[ERR] Missing columns {missing} in {surv_path}")
    return df_surv


def sanitize_for_filename(x: str) -> str:
    """Make a safe filename chunk."""
    x = str(x)
    x = x.replace("/", "-").replace("\\", "-")
    x = re.sub(r"\s+", "_", x)
    return x


def plot_km_for_hit(hit_row: pd.Series, rank: int):
    """
    Given a single row from CGCA_context_hits_ranked.tsv,
    plot KM curve for that (cancer, gene, context).
    """
    cancer = hit_row["cancer"]
    gene_symbol = hit_row["gene_symbol"]
    ensembl_id = hit_row["ensembl_id"]
    context_col = hit_row["context_col"]
    context_value = hit_row["context_value"]

    print(f"[KM] ({rank}) {cancer} – {gene_symbol} ({ensembl_id}) – {context_col}={context_value}")

    # -----------------------------------------------------------------
    # Load data
    # -----------------------------------------------------------------
    df_surv = load_survival_context(cancer)
    df_expr = load_expression(cancer)

    base_ensembl = strip_ensembl_version(str(ensembl_id))
    if base_ensembl not in df_expr.index:
        raise ValueError(
            f"[ERR] {ensembl_id} (base {base_ensembl}) not found in "
            f"{os.path.join(ROOT, '03_data_processed', cancer, 'expression_tumor.tsv')}"
        )

    # Filter survival by context
    if context_col not in df_surv.columns:
        raise ValueError(f"[ERR] context_col '{context_col}' not found in survival_tumor_context for {cancer}")

    df_ctx = df_surv[df_surv[context_col] == context_value].copy()
    print(f"    [INFO] After context filter: n={len(df_ctx)}")

    if len(df_ctx) < 30:
        print("    [WARN] <30 samples in this context; KM curve may be noisy.")

    # -----------------------------------------------------------------
    # Align samples between expression and survival
    # -----------------------------------------------------------------
    expr_row = df_expr.loc[base_ensembl]

    # columns of expression = samples
    expr_samples = set(expr_row.index.astype(str))
    surv_samples = set(df_ctx["sample"].astype(str))

    common_samples = sorted(expr_samples & surv_samples)
    print(f"    [INFO] Common samples (expr ∩ surv): n={len(common_samples)}")

    if len(common_samples) < 20:
        print("    [WARN] <20 common samples – skipping KM plot for this hit.")
        return

    # restrict to common samples
    df_ctx = df_ctx[df_ctx["sample"].astype(str).isin(common_samples)].copy()
    expr_common = expr_row[common_samples]

    # attach expression to survival
    df_ctx["expr"] = expr_common.values

    # -----------------------------------------------------------------
    # High vs low groups (median split)
    # -----------------------------------------------------------------
    median_expr = df_ctx["expr"].median()
    df_ctx["group"] = np.where(df_ctx["expr"] >= median_expr, "High", "Low")

    print(
        f"    [INFO] Median expression = {median_expr:.3f}; "
        f"High n={sum(df_ctx['group']=='High')}, Low n={sum(df_ctx['group']=='Low')}"
    )

    # -----------------------------------------------------------------
    # KM fit
    # -----------------------------------------------------------------
    kmf = KaplanMeierFitter()

    plt.figure(figsize=(6, 5))

    for group, color in zip(["High", "Low"], ["C0", "C1"]):
        sub = df_ctx[df_ctx["group"] == group]
        if len(sub) == 0:
            continue
        kmf.fit(durations=sub["OS.time"], event_observed=sub["OS"], label=f"{group} (n={len(sub)})")
        kmf.plot(ci_show=False)

    plt.title(
        f"{cancer} – {gene_symbol} ({ensembl_id})\n"
        f"{context_col}={context_value} – OS by expression"
    )
    plt.xlabel("OS.time (days)")
    plt.ylabel("Survival probability")
    plt.grid(alpha=0.3)

    fname = f"{rank:02d}{cancer}{sanitize_for_filename(gene_symbol)}_" \
            f"{sanitize_for_filename(context_col)}_{sanitize_for_filename(context_value)}_KM.png"
    out_path = os.path.join(OUTDIR, fname)

    plt.tight_layout()
    plt.savefig(out_path, dpi=200)
    plt.close()

    print(f"    [SAVED] {out_path}")


# ---------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------

def main():
    print(f"[LOAD] Context hits (ranked) from: {CONTEXT_HITS_RANKED}")
    df_hits = pd.read_csv(CONTEXT_HITS_RANKED, sep="\t")

    # Just to be safe, ensure we have what we expect
    required_cols = {
        "cancer", "gene_symbol", "ensembl_id",
        "context_col", "context_value", "label",
        "n_samples", "n_events", "hr", "p_value", "log_hr_abs"
    }
    missing = required_cols - set(df_hits.columns)
    if missing:
        raise ValueError(f"[ERR] Missing columns in CGCA_context_hits_ranked.tsv: {missing}")

    # Sort by |log(HR)| desc in case file is not already
    df_hits = df_hits.sort_values("log_hr_abs", ascending=False).reset_index(drop=True)

    top_n = 10
    print(f"[INFO] Plotting KM curves for top {top_n} context hits...")
    for i, (_, row) in enumerate(df_hits.head(top_n).iterrows(), start=1):
        try:
            plot_km_for_hit(row, i)
        except Exception as e:
            print(f"[ERR] Failed for rank {i}: {e}")


if __name__ == "__main__":
    main()
