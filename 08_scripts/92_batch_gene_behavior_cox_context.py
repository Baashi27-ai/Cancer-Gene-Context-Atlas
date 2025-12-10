#!/usr/bin/env python

import os
import pandas as pd
import numpy as np
from lifelines import CoxPHFitter

ROOT = "/mnt/d/Cancer Gene Context Atlas"

CANCERS = ["BRCA", "LUAD", "LUSC", "COAD"]

# Instead of gene_panel.tsv, we reuse the genes from the existing summary
GENE_SOURCE_PATH = os.path.join(ROOT, "06_results", "CGCA_gene_behavior_summary.tsv")

OUT_DIR = os.path.join(ROOT, "05_behavior_calls", "per_cancer")

MIN_SAMPLES = 50  # below this, label RARE and skip model


def classify_behavior(hr: float, p_value: float) -> str:
    """
    ONCOGENIC: HR > 1.1 and p < 0.05
    PROTECTIVE: HR < 0.9 and p < 0.05
    else NEUTRAL
    """
    if np.isnan(hr) or np.isnan(p_value):
        return "NEUTRAL"
    if hr > 1.1 and p_value < 0.05:
        return "ONCOGENIC"
    if hr < 0.9 and p_value < 0.05:
        return "PROTECTIVE"
    return "NEUTRAL"


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    print(f"Loading gene list from summary: {GENE_SOURCE_PATH}")
    df_genes = pd.read_csv(GENE_SOURCE_PATH, sep="\t")[["gene_symbol", "ensembl_id"]].drop_duplicates()
    print(f"Gene list size: {df_genes.shape[0]}")

    for cancer in CANCERS:
        print(f"\n=== {cancer} ===")

        expr_path = os.path.join(ROOT, "03_data_processed", cancer, "expression_tumor.tsv")
        surv_path = os.path.join(ROOT, "03_data_processed", cancer, "survival_tumor_context.tsv")

        if not (os.path.exists(expr_path) and os.path.exists(surv_path)):
            print(f"[WARN] Missing expr/surv for {cancer}, skipping.")
            continue

        print(f"Loading expression: {expr_path}")
        expr = pd.read_csv(expr_path, sep="\t", index_col=0)
        print(f"Expression shape: {expr.shape}")

        print(f"Loading survival context: {surv_path}")
        surv = pd.read_csv(surv_path, sep="\t")
        print(f"Survival shape: {surv.shape}")

        # Normalize gene IDs: strip version from Ensembl IDs in expression
        expr.index = expr.index.astype(str).str.split(".").str[0]

        # Sample IDs must match
        expr_samples = set(expr.columns.astype(str))
        surv_samples = set(surv["sample"].astype(str))
        common_samples = sorted(expr_samples & surv_samples)
        print(f"Common samples (expr ∩ surv): {len(common_samples)}")

        expr = expr[common_samples]
        surv = surv[surv["sample"].isin(common_samples)].copy()

        # Context columns we handle
        context_cols = ["stage_group", "age_group", "histology_group"]
        context_cols = [c for c in context_cols if c in surv.columns]

        out_rows = []

        for _, gene_row in df_genes.iterrows():
            gene_sym = gene_row["gene_symbol"]
            gene_id = str(gene_row["ensembl_id"])

            if gene_id not in expr.index:
                # gene not found in expression
                for ctx_col in context_cols:
                    for ctx_val in surv[ctx_col].dropna().unique():
                        out_rows.append({
                            "cancer": cancer,
                            "gene_symbol": gene_sym,
                            "ensembl_id": gene_id,
                            "context_col": ctx_col,
                            "context_value": ctx_val,
                            "label": "MISSING",
                            "n_samples": 0,
                            "n_events": 0,
                            "hr": np.nan,
                            "p_value": np.nan,
                            "details": "Gene not found in expression matrix"
                        })
                continue

            expr_gene = expr.loc[gene_id].copy()

            for ctx_col in context_cols:
                values = surv[ctx_col].dropna().unique()
                for ctx_val in values:
                    surv_ctx = surv[surv[ctx_col] == ctx_val].copy()
                    ctx_samples = sorted(set(surv_ctx["sample"].astype(str)) & set(expr_gene.index.astype(str)))

                    n_ctx = len(ctx_samples)
                    if n_ctx == 0:
                        out_rows.append({
                            "cancer": cancer,
                            "gene_symbol": gene_sym,
                            "ensembl_id": gene_id,
                            "context_col": ctx_col,
                            "context_value": ctx_val,
                            "label": "MISSING",
                            "n_samples": 0,
                            "n_events": 0,
                            "hr": np.nan,
                            "p_value": np.nan,
                            "details": "No overlapping samples in context"
                        })
                        continue

                    if n_ctx < MIN_SAMPLES:
                        out_rows.append({
                            "cancer": cancer,
                            "gene_symbol": gene_sym,
                            "ensembl_id": gene_id,
                            "context_col": ctx_col,
                            "context_value": ctx_val,
                            "label": "RARE",
                            "n_samples": n_ctx,
                            "n_events": int(surv_ctx.loc[surv_ctx["sample"].isin(ctx_samples), "OS"].sum()),
                            "hr": np.nan,
                            "p_value": np.nan,
                            "details": "Too few samples in context"
                        })
                        continue

                    # Build Cox dataset
                    surv_subset = surv_ctx[surv_ctx["sample"].isin(ctx_samples)].copy()
                    surv_subset = surv_subset.dropna(subset=["OS", "OS.time"])

                    if surv_subset.shape[0] < MIN_SAMPLES:
                        out_rows.append({
                            "cancer": cancer,
                            "gene_symbol": gene_sym,
                            "ensembl_id": gene_id,
                            "context_col": ctx_col,
                            "context_value": ctx_val,
                            "label": "RARE",
                            "n_samples": surv_subset.shape[0],
                            "n_events": int(surv_subset["OS"].sum()),
                            "hr": np.nan,
                            "p_value": np.nan,
                            "details": "Too few samples in context after NA removal"
                        })
                        continue

                    # align expression
                    expr_vals = expr_gene[ctx_samples]
                    surv_idx = surv_subset.set_index("sample")

                    df_cox = pd.DataFrame({
                        "time": surv_idx.loc[ctx_samples, "OS.time"].astype(float),
                        "event": surv_idx.loc[ctx_samples, "OS"].astype(int),
                        "expr": expr_vals.astype(float)
                    })

                    # Need at least some events
                    n_events = int(df_cox["event"].sum())
                    if n_events < 10:
                        out_rows.append({
                            "cancer": cancer,
                            "gene_symbol": gene_sym,
                            "ensembl_id": gene_id,
                            "context_col": ctx_col,
                            "context_value": ctx_val,
                            "label": "RARE",
                            "n_samples": df_cox.shape[0],
                            "n_events": n_events,
                            "hr": np.nan,
                            "p_value": np.nan,
                            "details": "Too few events in context"
                        })
                        continue

                    try:
                        cph = CoxPHFitter()
                        cph.fit(df_cox, duration_col="time", event_col="event")
                        hr = float(np.exp(cph.params_["expr"]))
                        p = float(cph.summary.loc["expr", "p"])
                        label = classify_behavior(hr, p)
                        details = f"HR={hr:.3f}, p={p:.3g}"
                    except Exception as e:
                        hr = np.nan
                        p = np.nan
                        label = "NEUTRAL"
                        details = f"Cox failed: {e}"

                    out_rows.append({
                        "cancer": cancer,
                        "gene_symbol": gene_sym,
                        "ensembl_id": gene_id,
                        "context_col": ctx_col,
                        "context_value": ctx_val,
                        "label": label,
                        "n_samples": df_cox.shape[0],
                        "n_events": n_events,
                        "hr": hr,
                        "p_value": p,
                        "details": details
                    })

        out_df = pd.DataFrame(out_rows)
        out_path = os.path.join(OUT_DIR, f"{cancer}_gene_behavior_cox_context.tsv")
        out_df.to_csv(out_path, sep="\t", index=False)
        print(f"[SAVED] {out_path}  (rows={out_df.shape[0]})")


if __name__ == "__main__":
    main()