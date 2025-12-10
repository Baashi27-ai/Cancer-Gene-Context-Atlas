import os
import sys
import numpy as np
import pandas as pd

ROOT = "/mnt/d/Cancer Gene Context Atlas"

def find_gene_row(df_expr, gene_id):
    """Find a row in expression index matching gene_id or gene_id.* (version)."""
    if gene_id in df_expr.index:
        return gene_id
    # Try prefix match (e.g. ENSG00000121879 vs ENSG00000121879.13)
    matches = [g for g in df_expr.index if g.startswith(gene_id + ".")]
    if len(matches) == 1:
        return matches[0]
    elif len(matches) > 1:
        print(f"[WARN] Multiple matches for {gene_id}: {matches[:5]} ... using first.")
        return matches[0]
    else:
        raise ValueError(f"Gene {gene_id} not found in expression index.")

def classify_behavior(cancer, gene_id):
    # Paths
    expr_path = os.path.join(ROOT, "03_data_processed", cancer, "expression.tsv")
    surv_path = os.path.join(ROOT, "03_data_processed", cancer, "survival.tsv")

    print(f"\n=== {cancer} :: {gene_id} ===")
    print(f"Expression: {expr_path}")
    print(f"Survival:   {surv_path}")

    # Load data
    df_expr = pd.read_csv(expr_path, sep="\t", index_col=0)
    df_surv = pd.read_csv(surv_path, sep="\t")

    # Basic checks
    if "sample" not in df_surv.columns:
        raise ValueError("Survival file must contain a 'sample' column.")
    if "OS" not in df_surv.columns or "OS.time" not in df_surv.columns:
        raise ValueError("Survival file must contain 'OS' and 'OS.time' columns.")

    # Align samples
    expr_samples = set(df_expr.columns)
    surv_samples = set(df_surv["sample"])
    common = sorted(expr_samples & surv_samples)
    print(f"Common samples: {len(common)}")

    if len(common) < 50:
        print("[WARN] Very few samples overlap, marking as RARE.")
        return {
            "cancer": cancer,
            "gene": gene_id,
            "label": "RARE",
            "n_samples": len(common),
            "details": "Too few overlapping samples"
        }

    df_surv_sub = df_surv[df_surv["sample"].isin(common)].copy()
    df_surv_sub = df_surv_sub.set_index("sample")
    df_expr_sub = df_expr[common].copy()
    df_expr_sub = df_expr_sub.T  # samples x genes

    # Find gene row
    gene_row = find_gene_row(df_expr, gene_id)
    print(f"Using expression row: {gene_row}")

    x = df_expr_sub[gene_row]
    y_time = df_surv_sub["OS.time"]
    y_event = df_surv_sub["OS"]

    # Combine into a single DataFrame
    df = pd.DataFrame({
        "expr": x,
        "OS_time": y_time,
        "OS_event": y_event
    }).dropna()

    print(f"After dropping NA: {df.shape[0]} samples")

    if df["OS_event"].sum() < 20:
        print("[WARN] Less than 20 events, marking as RARE.")
        return {
            "cancer": cancer,
            "gene": gene_id,
            "label": "RARE",
            "n_samples": df.shape[0],
            "n_events": int(df["OS_event"].sum()),
            "details": "Too few death events"
        }

    # Split by median expression (high vs low)
    median_expr = df["expr"].median()
    df_high = df[df["expr"] >= median_expr]
    df_low  = df[df["expr"] <  median_expr]

    print(f"High group: {df_high.shape[0]} samples")
    print(f"Low group:  {df_low.shape[0]} samples")

    if df_high.shape[0] < 20 or df_low.shape[0] < 20:
        print("[WARN] One of the groups < 20 samples, marking as RARE.")
        return {
            "cancer": cancer,
            "gene": gene_id,
            "label": "RARE",
            "n_samples": df.shape[0],
            "details": "Group size too small"
        }

    # Compute crude hazard metrics
    def group_stats(d):
        n = d.shape[0]
        events = int(d["OS_event"].sum())
        death_rate = events / n if n > 0 else np.nan
        median_time = float(d["OS_time"].median()) if n > 0 else np.nan
        return n, events, death_rate, median_time

    nH, eH, drH, mtH = group_stats(df_high)
    nL, eL, drL, mtL = group_stats(df_low)

    print(f"High: deaths={eH}/{nH}, death_rate={drH:.3f}, median_time={mtH:.1f}")
    print(f"Low:  deaths={eL}/{nL}, death_rate={drL:.3f}, median_time={mtL:.1f}")

    # Simple decision rules
    diff_dr = drH - drL

    label = "NEUTRAL"
    reason = []

    if diff_dr > 0.05 and mtH < mtL:
        label = "ONCOGENIC"
        reason.append("Higher expression → higher death rate and shorter survival")

    elif diff_dr < -0.05 and mtH > mtL:
        label = "PROTECTIVE"
        reason.append("Higher expression → lower death rate and longer survival")

    else:
        label = "NEUTRAL"
        reason.append("No strong or consistent difference between high and low groups")

    result = {
        "cancer": cancer,
        "gene": gene_id,
        "label": label,
        "n_samples": df.shape[0],
        "n_events": int(df["OS_event"].sum()),
        "high_n": nH,
        "low_n": nL,
        "death_rate_high": drH,
        "death_rate_low": drL,
        "median_time_high": mtH,
        "median_time_low": mtL,
        "reason": "; ".join(reason)
    }

    print(f"Behavior: {label}  ({result['reason']})")
    return result

def append_result(result):
    out_dir = os.path.join(ROOT, "05_behavior_calls", "per_cancer")
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, f"{result['cancer']}_gene_behavior.tsv")

    df_row = pd.DataFrame([result])

    if os.path.exists(out_path):
        df_old = pd.read_csv(out_path, sep="\t")
        # Avoid duplicates
        df_old = df_old[~((df_old["cancer"] == result["cancer"]) & (df_old["gene"] == result["gene"]))]
        df_new = pd.concat([df_old, df_row], ignore_index=True)
    else:
        df_new = df_row

    df_new.to_csv(out_path, sep="\t", index=False)
    print(f"[SAVED] Updated: {out_path}")

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python 30_gene_behavior_brief.py <CANCER> <GENE_ID>")
        print("Example: python 30_gene_behavior_brief.py BRCA ENSG00000121879")
        sys.exit(1)

    cancer = sys.argv[1]
    gene_id = sys.argv[2]

    res = classify_behavior(cancer, gene_id)
    append_result(res)
