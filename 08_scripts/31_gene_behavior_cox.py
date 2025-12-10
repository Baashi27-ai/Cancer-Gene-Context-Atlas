import os
import sys
import numpy as np
import pandas as pd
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

    print(f"\n=== {cancer} :: {gene_id} (Cox model) ===")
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
        print("[WARN] < 50 common samples, marking as RARE.")
        return {
            "cancer": cancer,
            "gene": gene_id,
            "label": "RARE",
            "n_samples": len(common),
            "n_events": None,
            "hr": None,
            "p_value": None,
            "details": "Too few common tumor samples"
        }

    df_surv_sub = df_surv[df_surv["sample"].isin(common)].copy().set_index("sample")
    df_expr_sub = df_expr[common].copy().T  # samples x genes

    gene_row = find_gene_row(df_expr, gene_id)
    print(f"Using expression row: {gene_row}")

    x = df_expr_sub[gene_row]
    df = pd.DataFrame({
        "expr": x,
        "OS_time": df_surv_sub["OS.time"],
        "OS_event": df_surv_sub["OS"]
    }).dropna()

    print(f"After drop NA: {df.shape[0]} samples")

    n_events = int(df["OS_event"].sum())
    if n_events < 20:
        print(f"[WARN] Only {n_events} events, marking as RARE.")
        return {
            "cancer": cancer,
            "gene": gene_id,
            "label": "RARE",
            "n_samples": df.shape[0],
            "n_events": n_events,
            "hr": None,
            "p_value": None,
            "details": "Too few death events for stable Cox model"
        }

    # Cox model: OS_time ~ expr
    df_fit = df.copy()
    # Optional: standardize expression for stability
    df_fit["expr"] = (df_fit["expr"] - df_fit["expr"].mean()) / (df_fit["expr"].std() + 1e-8)

    cph = CoxPHFitter()
    cph.fit(df_fit, duration_col="OS_time", event_col="OS_event")

    summary = cph.summary
    coef = float(summary.loc["expr", "coef"])
    hr = float(summary.loc["expr", "exp(coef)"])
    p_value = float(summary.loc["expr", "p"])
    print(f"Cox coef={coef:.4f}, HR={hr:.3f}, p={p_value:.3g}")

    # Behavior rules (one-gene Cox)
    label = "NEUTRAL"
    reason = []

    if hr > 1.1 and p_value < 0.05:
        label = "ONCOGENIC"
        reason.append("Higher expression associated with higher hazard (HR>1.1, p<0.05)")
    elif hr < 0.9 and p_value < 0.05:
        label = "PROTECTIVE"
        reason.append("Higher expression associated with lower hazard (HR<0.9, p<0.05)")
    else:
        label = "NEUTRAL"
        reason.append("Cox model does not show significant hazard change for expression")

    result = {
        "cancer": cancer,
        "gene": gene_id,
        "label": label,
        "n_samples": df.shape[0],
        "n_events": n_events,
        "hr": hr,
        "p_value": p_value,
        "reason": "; ".join(reason)
    }

    print(f"Behavior (Cox): {label}  ({result['reason']})")
    return result

def append_result(result):
    out_dir = os.path.join(ROOT, "05_behavior_calls", "per_cancer")
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, f"{result['cancer']}_gene_behavior_cox.tsv")

    df_row = pd.DataFrame([result])
    if os.path.exists(out_path):
        df_old = pd.read_csv(out_path, sep="\t")
        df_old = df_old[~((df_old["cancer"] == result["cancer"]) & (df_old["gene"] == result["gene"]))]
        df_new = pd.concat([df_old, df_row], ignore_index=True)
    else:
        df_new = df_row

    df_new.to_csv(out_path, sep="\t", index=False)
    print(f"[SAVED] Updated: {out_path}")

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python 31_gene_behavior_cox.py <CANCER> <GENE_ID>")
        print("Example: python 31_gene_behavior_cox.py BRCA ENSG00000121879")
        sys.exit(1)

    cancer = sys.argv[1]
    gene_id = sys.argv[2]

    res = classify_behavior_cox(cancer, gene_id)
    append_result(res)
