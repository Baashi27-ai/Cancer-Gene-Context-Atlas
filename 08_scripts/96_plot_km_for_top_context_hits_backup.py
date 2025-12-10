import os
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

BASE = "/mnt/d/Cancer Gene Context Atlas"

RANKED_HITS_PATH = f"{BASE}/06_results/CGCA_context_hits_ranked.tsv"
OUTDIR = f"{BASE}/07_plots/km_context_hits"
os.makedirs(OUTDIR, exist_ok=True)

# Try to use lifelines for KM + logrank
try:
    from lifelines import KaplanMeierFitter
    from lifelines.statistics import logrank_test
    HAS_LIFELINES = True
except ImportError:
    HAS_LIFELINES = False
    print("[WARN] lifelines not installed. Install with:")
    print("       conda activate cgca && pip install lifelines")
    print("       KM curves will be approximated without log-rank test.")

def sanitize(s: str) -> str:
    s = str(s)
    s = s.replace(" ", "_")
    s = s.replace("/", "_")
    s = s.replace(":", "_")
    s = s.replace("=", "-")
    return re.sub(r"[^A-Za-z0-9_\-]", "", s)

def load_expression(cancer: str, ensembl_id: str) -> pd.DataFrame:
    expr_path = f"{BASE}/03_data_processed/{cancer}/expression_tumor.tsv"
    df_expr = pd.read_csv(expr_path, sep="\t", index_col=0)
    if ensembl_id not in df_expr.index:
        raise ValueError(f"[ERR] {ensembl_id} not found in {expr_path}")
    ser = df_expr.loc[ensembl_id]
    df = ser.to_frame(name="expr").reset_index().rename(columns={"index": "sample"})
    return df

def load_survival_context(cancer: str) -> pd.DataFrame:
    surv_path = f"{BASE}/03_data_processed/{cancer}/survival_tumor_context.tsv"
    df = pd.read_csv(surv_path, sep="\t")
    # Expect at least: sample, OS.time, OS, stage_group, age_group, histology_group
    return df

def plot_km_for_hit(row: pd.Series, idx: int):
    cancer        = row["cancer"]
    gene_symbol   = row["gene_symbol"]
    ensembl_id    = row["ensembl_id"]
    context_col   = row["context_col"]
    context_value = row["context_value"]
    label         = row["label"]
    hr            = row["hr"]
    p_cox         = row["p_value"]

    print(f"\n[KM] ({idx}) {cancer} – {gene_symbol} – {context_col}={context_value}")

    # Load data
    df_expr = load_expression(cancer, ensembl_id)
    df_surv = load_survival_context(cancer)

    # Merge and filter context
    df = pd.merge(df_surv, df_expr, on="sample", how="inner")
    if context_col not in df.columns:
        print(f"[SKIP] context column {context_col} not in survival table.")
        return

    df_ctx = df[df[context_col] == context_value].copy()
    df_ctx = df_ctx.dropna(subset=["OS.time", "OS", "expr"])

    n_ctx = df_ctx.shape[0]
    events = df_ctx["OS"].sum() if "OS" in df_ctx.columns else np.nan
    print(f"   n_context = {n_ctx}, n_events = {events}")

    if n_ctx < 30 or events < 5:
        print("   [SKIP] Too few samples/events for reliable KM.")
        return

    # Median split
    median_expr = df_ctx["expr"].median()
    df_ctx["group"] = np.where(df_ctx["expr"] >= median_expr, "High", "Low")

    # Prepare KM
    T = df_ctx["OS.time"].astype(float)
    E = df_ctx["OS"].astype(int)

    # Indices
    high_idx = df_ctx["group"] == "High"
    low_idx  = df_ctx["group"] == "Low"

    if HAS_LIFELINES:
        km_high = KaplanMeierFitter()
        km_low  = KaplanMeierFitter()

        km_high.fit(T[high_idx], E[high_idx], label=f"High (n={high_idx.sum()})")
        km_low.fit(T[low_idx], E[low_idx], label=f"Low (n={low_idx.sum()})")

        # Log-rank test
        lr_res = logrank_test(
            T[high_idx], T[low_idx],
            event_observed_A=E[high_idx],
            event_observed_B=E[low_idx]
        )
        p_lr = lr_res.p_value
    else:
        km_high = km_low = None
        p_lr = np.nan

    # Plot
    plt.figure(figsize=(6, 5))

    if HAS_LIFELINES:
        km_high.plot(ci_show=False)
        km_low.plot(ci_show=False)
    else:
        # crude approximation: bin time and compute simple survival proportion
        for grp, color in [("High", "C0"), ("Low", "C1")]:
            mask = df_ctx["group"] == grp
            times = T[mask]
            events_grp = E[mask]
            # simple step function approximation
            order = np.argsort(times.values)
            times_sorted = times.values[order]
            events_sorted = events_grp.values[order]
            n_at_risk = len(times_sorted)
            surv = [1.0]
            surv_times = [0]
            s = 1.0
            for t, e in zip(times_sorted, events_sorted):
                if e == 1:
                    s *= (n_at_risk - 1) / n_at_risk
                n_at_risk -= 1
                surv.append(s)
                surv_times.append(t)
            plt.step(surv_times, surv, where="post", label=f"{grp} (n={mask.sum()})", color=color)

    title = f"{cancer} – {gene_symbol} ({context_col}={context_value})"
    plt.title(title)
    plt.xlabel("OS.time")
    plt.ylabel("Survival probability")
    plt.ylim(0, 1.05)

    text_lines = [
        f"Label: {label}",
        f"Cox HR={hr:.2f}, p={p_cox:.3g}",
    ]
    if HAS_LIFELINES:
        text_lines.append(f"KM log-rank p={p_lr:.3g}")
    text = "\n".join(text_lines)
    plt.text(
        0.05, 0.05,
        text,
        transform=plt.gca().transAxes,
        fontsize=8,
        bbox=dict(boxstyle="round", alpha=0.3)
    )

    plt.legend()
    plt.tight_layout()

    fname = f"km_{cancer}{gene_symbol}{context_col}_{context_value}.png"
    fname = sanitize(fname)
    outpath = os.path.join(OUTDIR, fname)
    plt.savefig(outpath, dpi=300)
    plt.close()

    print(f"   [SAVED] {outpath}")


def main():
    df_hits = pd.read_csv(RANKED_HITS_PATH, sep="\t")

    # Limit to top N hits to keep runtime light
    TOP_N = 10
    df_top = df_hits.head(TOP_N).copy()

    print(f"[INFO] Plotting KM curves for top {TOP_N} context hits...")
    for i, row in df_top.iterrows():
        plot_km_for_hit(row, i + 1)

    print("\n[DONE] Phase 15 KM plots generated.")

if __name__ == "__main__":
    main()
