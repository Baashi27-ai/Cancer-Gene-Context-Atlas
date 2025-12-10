#!/usr/bin/env python

import os
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter

ROOT = "/mnt/d/Cancer Gene Context Atlas"

CANCERS = ["BRCA", "LUAD", "LUSC", "COAD"]

GENE_PANEL_PATH = os.path.join(ROOT, "01_config", "gene_panel_cosmic.csv")

OUT_DIR = os.path.join(ROOT, "05_behavior_calls", "per_cancer")

MIN_SAMPLES = 50   # if fewer, label RARE
MIN_EVENTS = 10    # if fewer deaths, label RARE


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

    print(f"Loading gene panel from: {GENE_PANEL_PATH}")
    df_panel = pd.read_csv(GENE_PANEL_PATH)  # CSV with gene_symbol, ensembl_id
    df_panel = df_panel[["gene_symbol", "ensembl_id"]].drop_duplicates()
    print(f"Gene panel size: {df_panel.shape[0]}")

    for cancer in CANCERS:
        print(f"\n=== {cancer} ===")

        expr_path = os.path.join(ROOT, "03_data_processed", cancer, "expression_tumor.tsv")
        surv_path = os.path.join(ROOT, "03_data_processed", cancer, "survival_tumor.tsv")

        if not (os.path.exists(expr_path) and os.path.exists(surv_path)):
            print(f"[WARN] Missing expr/surv for {cancer}, skipping.")
            print(f"  expr: {expr_path}")
            print(f"  surv: {surv_path}")
            continue

        print(f"Loading expression: {expr_path}")
        expr = pd.read_csv(expr_path, sep="\t", index_col=0)
        print(f"Expression shape: {expr.shape}")

        print(f"Loading survival: {surv_path}")
        surv = pd.read_csv(surv_path, sep="\t")
        print(f"Survival shape: {surv.shape}")

        # Normalize gene IDs: remove Ensembl version
        expr.index = expr.index.astype(str).str.split(".").str[0]

        # sample alignment
        expr_samples = set(expr.columns.astype(str))
        surv_samples = set(surv["sample"].astype(str))
        common = sorted(expr_samples & surv_samples)
        print(f"Common samples (expr ∩ surv): {len(common)}")

        expr = expr[common]
        surv = surv[surv["sample"].isin(common)].copy()

        # clean survival
        surv = surv.dropna(subset=["OS", "OS.time"])
        surv["OS"] = surv["OS"].astype(int)
        surv["OS.time"] = surv["OS.time"].astype(float)

        if surv.shape[0] < MIN_SAMPLES:
            print(f"[WARN] Too few samples for {cancer} after alignment: {surv.shape[0]}")
        
        out_rows = []

        for _, row in df_panel.iterrows():
            gene_sym = row["gene_symbol"]
            gene_id = str(row["ensembl_id"])

            if gene_id not in expr.index:
                out_rows.append({
                    "cancer": cancer,
                    "gene_symbol": gene_sym,
                    "gene": gene_id,
                    "label": "MISSING",
                    "n_samples": 0,
                    "n_events": 0,
                    "hr": np.nan,
                    "p_value": np.nan,
                    "reason": "Gene not found in expression matrix"
                })
                continue

            expr_gene = expr.loc[gene_id]

            # align expression to survival samples
            samples = sorted(set(expr_gene.index.astype(str)) & set(surv["sample"].astype(str)))
            if len(samples) < MIN_SAMPLES:
                out_rows.append({
                    "cancer": cancer,
                    "gene_symbol": gene_sym,
                    "gene": gene_id,
                    "label": "RARE",
                    "n_samples": len(samples),
                    "n_events": 0,
                    "hr": np.nan,
                    "p_value": np.nan,
                    "reason": "Too few samples for Cox"
                })
                continue

            surv_sub = surv[surv["sample"].isin(samples)].copy()
            surv_sub = surv_sub.set_index("sample").loc[samples]

            # build Cox dataframe
            df_cox = pd.DataFrame({
                "time": surv_sub["OS.time"].astype(float),
                "event": surv_sub["OS"].astype(int),
                "expr": expr_gene.loc[samples].astype(float)
            })

            n_events = int(df_cox["event"].sum())
            if n_events < MIN_EVENTS:
                out_rows.append({
                    "cancer": cancer,
                    "gene_symbol": gene_sym,
                    "gene": gene_id,
                    "label": "RARE",
                    "n_samples": df_cox.shape[0],
                    "n_events": n_events,
                    "hr": np.nan,
                    "p_value": np.nan,
                    "reason": "Too few events for Cox"
                })
                continue

            # fit Cox model
            try:
                cph = CoxPHFitter()
                cph.fit(df_cox, duration_col="time", event_col="event")
                hr = float(np.exp(cph.params_["expr"]))
                p = float(cph.summary.loc["expr", "p"])
                label = classify_behavior(hr, p)
                reason = ""
                if label == "ONCOGENIC":
                    reason = "HR>1.1 and p<0.05"
                elif label == "PROTECTIVE":
                    reason = "HR<0.9 and p<0.05"
                else:
                    reason = "No significant hazard change with expression"
            except Exception as e:
                hr = np.nan
                p = np.nan
                label = "NEUTRAL"
                reason = f"Cox failed: {e}"

            out_rows.append({
                "cancer": cancer,
                "gene_symbol": gene_sym,
                "gene": gene_id,
                "label": label,
                "n_samples": df_cox.shape[0],
                "n_events": n_events,
                "hr": hr,
                "p_value": p,
                "reason": reason
            })

        out_df = pd.DataFrame(out_rows)
        out_path = os.path.join(OUT_DIR, f"{cancer}_gene_behavior_cox.tsv")
        out_df.to_csv(out_path, sep="\t", index=False)
        print(f"[SAVED] {out_path} (rows={out_df.shape[0]})")


if __name__ == "__main__":
    main()
