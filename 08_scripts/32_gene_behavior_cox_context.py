import os
import sys
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter

ROOT = "/mnt/d/Cancer Gene Context Atlas"

def find_gene_row(df_expr, gene_id):
    if gene_id in df_expr.index:
        return gene_id
    matches = [g for g in df_expr.index if g.startswith(gene_id + ".")]
    if len(matches) == 0:
        raise ValueError(f"Gene {gene_id} not found in expression index.")
    if len(matches) > 1:
        print(f"[WARN] Multiple matches for {gene_id}, using first: {matches[0]}")
    return matches[0]

def classify_behavior_cox_context(cancer, gene_id, context_col, context_value):
    expr_path = os.path.join(ROOT, "03_data_processed", cancer, "expression_tumor.tsv")
    surv_path = os.path.join(ROOT, "03_data_processed", cancer, "survival_tumor_context.tsv")

    print(f"\n=== {cancer} :: {gene_id} :: {context_col}={context_value} ===")
    print(f"Expression (tumor): {expr_path}")
    print(f"Survival (context): {surv_path}")

    df_expr = pd.read_csv(expr_path, sep="\t", index_col=0)
    df_surv = pd.read_csv(surv_path, sep="\t")

    if "sample" not in df_surv.columns:
        raise ValueError("survival_tumor_context.tsv must have 'sample' column")
    if "OS" not in df_surv.columns or "OS.time" not in df_surv.columns:
        raise ValueError("survival_tumor_context.tsv must have OS and OS.time")

    if context_col not in df_surv.columns:
        raise ValueError(f"Context column {context_col} not found in survival table")

    # Filter by context
    if context_value != "ALL":
        df_surv = df_surv[df_surv[context_col] == context_value].copy()
        print(f"After context filter {context_col}={context_value}: {df_surv.shape[0]} rows")

    # Align samples
    expr_samples = set(df_expr.columns)
    surv_samples = set(df_surv["sample"])
    common = sorted(expr_samples & surv_samples)
    print(f"Common tumor samples (expr ∩ surv): {len(common)}")

    if len(common) < 50:
        print("[WARN] < 50 common samples, marking as RARE.")
        return {
            "cancer": cancer,
            "gene": gene_id,
            "context_col": context_col,
            "context_value": context_value,
            "label": "RARE",
            "n_samples": len(common),
            "n_events": None,
            "hr": None,
            "p_value": None,
            "details": "Too few samples in context"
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
    if n_events < 15:
        print(f"[WARN] Only {n_events} events, marking as RARE.")
        return {
            "cancer": cancer,
            "gene": gene_id,
            "context_col": context_col,
            "context_value": context_value,
            "label": "RARE",
            "n_samples": df.shape[0],
            "n_events": n_events,
            "hr": None,
            "p_value": None,
            "details": "Too few death events"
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

    result = {
        "cancer": cancer,
        "gene": gene_id,
        "context_col": context_col,
        "context_value": context_value,
        "label": label,
        "n_samples": df.shape[0],
        "n_events": n_events,
        "hr": hr,
        "p_value": p_value,
        "reason": "; ".join(reason)
    }

    print(f"Behavior (Cox context): {label} ({result['reason']})")
    return result

def append_result(result):
    out_dir = os.path.join(ROOT, "05_behavior_calls", "per_cancer")
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, f"{result['cancer']}_gene_behavior_cox_context.tsv")

    df_row = pd.DataFrame([result])
    if os.path.exists(out_path):
        df_old = pd.read_csv(out_path, sep="\t")
        mask = (
            (df_old["cancer"] == result["cancer"]) &
            (df_old["gene"] == result["gene"]) &
            (df_old["context_col"] == result["context_col"]) &
            (df_old["context_value"] == result["context_value"])
        )
        df_old = df_old[~mask]
        df_new = pd.concat([df_old, df_row], ignore_index=True)
    else:
        df_new = df_row

    df_new.to_csv(out_path, sep="\t", index=False)
    print(f"[SAVED] Updated: {out_path}")

if __name__ == "__main__":
    if len(sys.argv) != 5:
        print("Usage: python 32_gene_behavior_cox_context.py <CANCER> <GENE_ID> <CONTEXT_COL> <CONTEXT_VALUE>")
        print("Example: python 32_gene_behavior_cox_context.py BRCA ENSG00000121879 stage_group EARLY")
        sys.exit(1)

    cancer = sys.argv[1]
    gene_id = sys.argv[2]
    context_col = sys.argv[3]
    context_value = sys.argv[4]

    res = classify_behavior_cox_context(cancer, gene_id, context_col, context_value)
    append_result(res)
