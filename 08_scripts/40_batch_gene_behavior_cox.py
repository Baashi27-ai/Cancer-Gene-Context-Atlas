import os
import pandas as pd
import numpy as np
from lifelines import CoxPHFitter

ROOT = "/mnt/d/Cancer Gene Context Atlas"

def find_gene_row(df_expr, gene_id):
    """Find matching row in expression index for Ensembl ID (with or without version)."""
    if gene_id in df_expr.index:
        return gene_id
    matches = [g for g in df_expr.index if g.startswith(gene_id + ".")]
    if len(matches) == 0:
        raise ValueError(f"Gene {gene_id} not found in expression index.")
    if len(matches) > 1:
        print(f"[WARN] Multiple matches for {gene_id}, using first: {matches[0]}")
    return matches[0]

def classify_behavior_cox(cancer, gene_id):
    expr_path = os.path.join(ROOT, "03_data_processed", cancer, "expression_tumor.tsv")
    surv_path = os.path.join(ROOT, "03_data_processed", cancer, "survival_tumor.tsv")

    print(f"\n=== {cancer} :: {gene_id} (Cox batch) ===")
    print(f"Expression (tumor): {expr_path}")
    print(f"Survival (tumor):   {surv_path}")

    df_expr = pd.read_csv(expr_path, sep="\t", index_col=0)
    df_surv = pd.read_csv(surv_path, sep="\t")

    if "sample" not in df_surv.columns:
        raise ValueError("survival_tumor.tsv must have 'sample' column")
    if "OS" not in df_surv.columns or "OS.time" not in df_surv.columns:
        raise ValueError("survival_tumor.tsv must have OS and OS.time columns")

    expr_samples = set(df_expr.columns)
    surv_samples = set(df_surv["sample"])
    common = sorted(expr_samples & surv_samples)
    print(f"Common tumor samples (expr ∩ surv): {len(common)}")

    if len(common) < 50:
        return {
            "cancer": cancer,
            "gene": gene_id,
            "label": "RARE",
            "n_samples": len(common),
            "n_events": None,
            "hr": None,
            "p_value": None,
            "reason": "Too few common tumor samples"
        }

    df_surv_sub = df_surv[df_surv["sample"].isin(common)].copy().set_index("sample")
    df_expr_sub = df_expr[common].copy().T

    gene_row = find_gene_row(df_expr, gene_id)
    x = df_expr_sub[gene_row]

    df = pd.DataFrame({
        "expr": x,
        "OS_time": df_surv_sub["OS.time"],
        "OS_event": df_surv_sub["OS"]
    }).dropna()

    print(f"After drop NA: {df.shape[0]} samples")

    n_events = int(df["OS_event"].sum())
    if n_events < 20:
        return {
            "cancer": cancer,
            "gene": gene_id,
            "label": "RARE",
            "n_samples": df.shape[0],
            "n_events": n_events,
            "hr": None,
            "p_value": None,
            "reason": "Too few death events for stable Cox model"
        }

    df_fit = df.copy()
    df_fit["expr"] = (df_fit["expr"] - df_fit["expr"].mean()) / (df_fit["expr"].std() + 1e-8)

    cph = CoxPHFitter()
    cph.fit(df_fit, duration_col="OS_time", event_col="OS_event")

    summary = cph.summary
    coef = float(summary.loc["expr", "coef"])
    hr = float(summary.loc["expr", "exp(coef)"])
    p_value = float(summary.loc["expr", "p"])

    print(f"Cox coef={coef:.4f}, HR={hr:.3f}, p={p_value:.3g}")

    label = "NEUTRAL"
    reason = []

    if hr > 1.1 and p_value < 0.05:
        label = "ONCOGENIC"
        reason.append("HR>1.1 and p<0.05")
    elif hr < 0.9 and p_value < 0.05:
        label = "PROTECTIVE"
        reason.append("HR<0.9 and p<0.05")
    else:
        label = "NEUTRAL"
        reason.append("No significant hazard change with expression")

    return {
        "cancer": cancer,
        "gene": gene_id,
        "label": label,
        "n_samples": df.shape[0],
        "n_events": n_events,
        "hr": hr,
        "p_value": p_value,
        "reason": "; ".join(reason)
    }

def main():
    genes_path = os.path.join(ROOT, "01_config", "pilot_cancer_genes.tsv")
    print(f"Loading gene panel from: {genes_path}")
    df_genes = pd.read_csv(genes_path, sep="\t")

    cancers = ["BRCA", "LUAD", "LUSC", "COAD"]
    results_by_cancer = {c: [] for c in cancers}

    for cancer in cancers:
        for _, row in df_genes.iterrows():
            ...
        for _, row in df_genes.iterrows():
            gene_symbol = row["gene_symbol"]
            gene_id = row["ensembl_id"]
            print(f"\n[RUN] {cancer} :: {gene_symbol} ({gene_id})")
            try:
                res = classify_behavior_cox(cancer, gene_id)
            except Exception as e:
                print(f"[ERROR] {cancer} {gene_symbol} ({gene_id}): {e}")
                res = {
                    "cancer": cancer,
                    "gene": gene_id,
                    "label": "MISSING",
                    "n_samples": None,
                    "n_events": None,
                    "hr": None,
                    "p_value": None,
                    "reason": f"Error: {e}"
                }
            res["gene_symbol"] = gene_symbol
            results_by_cancer[cancer].append(res)

    out_dir = os.path.join(ROOT, "05_behavior_calls", "per_cancer")
    os.makedirs(out_dir, exist_ok=True)

    for cancer, res_list in results_by_cancer.items():
        df_out = pd.DataFrame(res_list)
        # Order columns nicely
        cols = ["cancer", "gene_symbol", "gene", "label",
                "n_samples", "n_events", "hr", "p_value", "reason"]
        df_out = df_out[cols]
        out_path = os.path.join(out_dir, f"{cancer}_gene_behavior_cox.tsv")
        df_out.to_csv(out_path, sep="\t", index=False)
        print(f"[SAVED] {out_path} ({df_out.shape[0]} genes)")

if __name__ == "__main__":
    main()
