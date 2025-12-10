#!/usr/bin/env python

import os
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter

ROOT = "/mnt/d/Cancer Gene Context Atlas"

CANCERS = ["BRCA", "LUAD", "LUSC", "COAD"]

GENE_PANEL_PATH = os.path.join(ROOT, "01_config", "gene_panel_cosmic.csv")

IN_EXPR_TEMPLATE = os.path.join(ROOT, "03_data_processed", "{cancer}", "expression_tumor.tsv")
IN_SURV_TEMPLATE = os.path.join(ROOT, "03_data_processed", "{cancer}", "survival_tumor_context.tsv")

OUT_DIR = os.path.join(ROOT, "05_behavior_calls", "per_cancer")

MIN_SAMPLES = 50
MIN_EVENTS = 10

CONTEXT_COLS = ["stage_group", "age_group", "histology_group"]


def classify_behavior(hr: float, p_value: float) -> str:
    if np.isnan(hr) or np.isnan(p_value):
        return "NEUTRAL"
    if hr > 1.1 and p_value < 0.05:
        return "ONCOGENIC"
    if hr < 0.9 and p_value < 0.05:
        return "PROTECTIVE"
    return "NEUTRAL"


def run_cox_for_context(df_surv_ctx, expr_gene, context_col, context_value):
    # filter survival by context
    df_sub = df_surv_ctx[df_surv_ctx[context_col] == context_value].copy()
    if df_sub.shape[0] < MIN_SAMPLES:
        return {
            "label": "RARE",
            "n_samples": int(df_sub.shape[0]),
            "n_events": 0,
            "hr": np.nan,
            "p_value": np.nan,
            "details": "Too few samples in context"
        }

    # intersect with expression samples
    samples = sorted(set(df_sub["sample"].astype(str)) & set(expr_gene.index.astype(str)))
    if len(samples) < MIN_SAMPLES:
        return {
            "label": "RARE",
            "n_samples": len(samples),
            "n_events": 0,
            "hr": np.nan,
            "p_value": np.nan,
            "details": "Too few samples in context after sample intersection"
        }

    df_sub = df_sub.set_index("sample").loc[samples]

    df_cox = pd.DataFrame({
        "time": df_sub["OS.time"].astype(float),
        "event": df_sub["OS"].astype(int),
        "expr": expr_gene.loc[samples].astype(float)
    })

    n_events = int(df_cox["event"].sum())
    if n_events < MIN_EVENTS:
        return {
            "label": "RARE",
            "n_samples": df_cox.shape[0],
            "n_events": n_events,
            "hr": np.nan,
            "p_value": np.nan,
            "details": "Too few events in context for Cox"
        }

    try:
        cph = CoxPHFitter()
        cph.fit(df_cox, duration_col="time", event_col="event")
        hr = float(np.exp(cph.params_["expr"]))
        p = float(cph.summary.loc["expr", "p"])
        label = classify_behavior(hr, p)
        if label == "ONCOGENIC":
            details = f"HR={hr:.3f}, p={p:.4g}"
        elif label == "PROTECTIVE":
            details = f"HR={hr:.3f}, p={p:.4g}"
        else:
            details = f"HR={hr:.3f}, p={p:.4g}"
        return {
            "label": label,
            "n_samples": df_cox.shape[0],
            "n_events": n_events,
            "hr": hr,
            "p_value": p,
            "details": details
        }
    except Exception as e:
        return {
            "label": "NEUTRAL",
            "n_samples": df_cox.shape[0],
            "n_events": n_events,
            "hr": np.nan,
            "p_value": np.nan,
            "details": f"Cox failed: {e}"
        }


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    print(f"Loading gene panel from: {GENE_PANEL_PATH}")
    df_panel = pd.read_csv(GENE_PANEL_PATH)
    df_panel = df_panel[["gene_symbol", "ensembl_id"]].drop_duplicates()
    print(f"Gene panel size: {df_panel.shape[0]}")

    for cancer in CANCERS:
        print(f"\n=== {cancer} ===")

        expr_path = IN_EXPR_TEMPLATE.format(cancer=cancer)
        surv_path = IN_SURV_TEMPLATE.format(cancer=cancer)

        if not (os.path.exists(expr_path) and os.path.exists(surv_path)):
            print(f"[WARN] Missing expression_tumor or survival_tumor_context for {cancer}, skipping.")
            print(f"  expr: {expr_path}")
            print(f"  surv: {surv_path}")
            continue

        print(f"Loading expression_tumor: {expr_path}")
        expr = pd.read_csv(expr_path, sep="\t", index_col=0)
        expr.index = expr.index.astype(str).str.split(".").str[0]

        print(f"Loading survival_tumor_context: {surv_path}")
        surv_ctx = pd.read_csv(surv_path, sep="\t")

        # clean surv
        surv_ctx = surv_ctx.dropna(subset=["OS", "OS.time"])
        surv_ctx["OS"] = surv_ctx["OS"].astype(int)
        surv_ctx["OS.time"] = surv_ctx["OS.time"].astype(float)

        out_rows = []

        for _, g in df_panel.iterrows():
            gene_sym = g["gene_symbol"]
            gene_id = str(g["ensembl_id"])

            if gene_id not in expr.index:
                for context_col in CONTEXT_COLS:
                    # still record missing
                    for val in sorted(surv_ctx[context_col].dropna().unique()):
                        out_rows.append({
                            "cancer": cancer,
                            "gene_symbol": gene_sym,
                            "ensembl_id": gene_id,
                            "context_col": context_col,
                            "context_value": val,
                            "label": "MISSING",
                            "n_samples": 0,
                            "n_events": 0,
                            "hr": np.nan,
                            "p_value": np.nan,
                            "details": "Gene not found in expression matrix"
                        })
                continue

            expr_gene = expr.loc[gene_id]

            for context_col in CONTEXT_COLS:
                vals = sorted(surv_ctx[context_col].dropna().unique())
                for val in vals:
                    res = run_cox_for_context(surv_ctx, expr_gene, context_col, val)
                    out_rows.append({
                        "cancer": cancer,
                        "gene_symbol": gene_sym,
                        "ensembl_id": gene_id,
                        "context_col": context_col,
                        "context_value": val,
                        "label": res["label"],
                        "n_samples": res["n_samples"],
                        "n_events": res["n_events"],
                        "hr": res["hr"],
                        "p_value": res["p_value"],
                        "details": res["details"]
                    })

        out_df = pd.DataFrame(out_rows)
        out_path = os.path.join(OUT_DIR, f"{cancer}_gene_behavior_cox_context.tsv")
        out_df.to_csv(out_path, sep="\t", index=False)
        print(f"[SAVED] {out_path} (rows={out_df.shape[0]})")


if __name__ == "__main__":
    main()
