#!/usr/bin/env python

"""
98_cgca_final_consolidation.py

Final consolidation for Cancer Gene Context Atlas (CGCA).

Inputs (expected in 06_results/):
- CGCA_behavior_labels.tsv
- CGCA_gene_behavior_summary.tsv
- CGCA_gene_flip_index.tsv
- CGCA_context_hits.tsv
- CGCA_context_hits_ranked.tsv

Outputs:
- 06_results/CGCA_context_gene_summary.tsv
- 06_results/CGCA_top_oncogenic_context_hits.tsv
- 06_results/CGCA_top_protective_context_hits.tsv
- 06_results/CGCA_top_flip_genes.tsv
- 06_results/CGCA_report.md
- 07_figures/cgca_summary/*.png
"""

import os
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


# ----------------------------
# Paths
# ----------------------------
ROOT = Path("/mnt/d/Cancer Gene Context Atlas")
RESULT_DIR = ROOT / "06_results"
FIG_DIR = ROOT / "07_figures" / "cgca_summary"

RESULT_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)


def load_tsv(name: str) -> pd.DataFrame:
    path = RESULT_DIR / name
    if not path.exists():
        raise FileNotFoundError(f"[ERR] Expected file not found: {path}")
    print(f"[LOAD] {path}")
    df = pd.read_csv(path, sep="\t")
    print(f"       shape={df.shape}")
    return df


def save_tsv(df: pd.DataFrame, name: str) -> Path:
    path = RESULT_DIR / name
    df.to_csv(path, sep="\t", index=False)
    print(f"[SAVE] {path}  shape={df.shape}")
    return path


# ----------------------------
# 1. Load core tables
# ----------------------------
def load_core_tables():
    labels = load_tsv("CGCA_behavior_labels.tsv")
    gene_summary = load_tsv("CGCA_gene_behavior_summary.tsv")
    flip_index = load_tsv("CGCA_gene_flip_index.tsv")

    # context hits (unranked + ranked)
    context_hits = load_tsv("CGCA_context_hits.tsv")
    context_hits_ranked = load_tsv("CGCA_context_hits_ranked.tsv")

    return labels, gene_summary, flip_index, context_hits, context_hits_ranked


# ----------------------------
# 2. Context gene summary
# ----------------------------
def build_context_gene_summary(context_hits: pd.DataFrame) -> pd.DataFrame:
    """
    Collapse context hits per gene:
    - n_context_hits
    - n_cancers
    - max_log_hr_abs
    - strongest_cancer / context / label
    """
    if context_hits.empty:
        print("[WARN] context_hits is empty; skipping context_gene_summary.")
        return pd.DataFrame()

    # Basic count summary per gene
    key_cols = ["gene_symbol", "ensembl_id"]
    grp = context_hits.groupby(key_cols, dropna=False)

    def summarize_group(g):
        # gene-level stats
        n_hits = len(g)
        cancers = sorted(g["cancer"].astype(str).unique().tolist())
        n_cancers = len(cancers)
        max_log = g["log_hr_abs"].max()

        # row with strongest |logHR|
        idx = g["log_hr_abs"].idxmax()
        strongest = g.loc[idx]

        return pd.Series(
            {
                "n_context_hits": n_hits,
                "n_cancers_with_hits": n_cancers,
                "cancers_with_hits": ",".join(cancers),
                "max_log_hr_abs": max_log,
                "strongest_cancer": strongest["cancer"],
                "strongest_context_col": strongest["context_col"],
                "strongest_context_value": strongest["context_value"],
                "strongest_label": strongest["label"],
                "strongest_hr": strongest["hr"],
                "strongest_p_value": strongest["p_value"],
            }
        )

    summary = grp.apply(summarize_group).reset_index()
    summary = summary.sort_values("max_log_hr_abs", ascending=False)

    return summary


# ----------------------------
# 3. Top hits & flip genes
# ----------------------------
def build_top_tables(context_hits_ranked: pd.DataFrame,
                     flip_index: pd.DataFrame,
                     top_n: int = 10):
    """
    Build:
    - top oncogenic context hits
    - top protective context hits
    - top flip genes
    """
    if context_hits_ranked.empty:
        print("[WARN] context_hits_ranked is empty; top onc/prot tables will be empty.")
        top_onc = pd.DataFrame()
        top_prot = pd.DataFrame()
    else:
        onc = context_hits_ranked[context_hits_ranked["label"] == "ONCOGENIC"].copy()
        prot = context_hits_ranked[context_hits_ranked["label"] == "PROTECTIVE"].copy()

        onc = onc.sort_values("log_hr_abs", ascending=False).head(top_n)
        prot = prot.sort_values("log_hr_abs", ascending=False).head(top_n)

        top_onc = onc
        top_prot = prot

    # Top flip genes (flip_index > 0)
    if flip_index.empty:
        top_flip = pd.DataFrame()
    else:
        flip_filtered = flip_index[flip_index["flip_index"] > 0].copy()
        flip_filtered = flip_filtered.sort_values("flip_index", ascending=False)
        top_flip = flip_filtered.head(top_n)

    return top_onc, top_prot, top_flip


# ----------------------------
# 4. Plots
# ----------------------------
def plot_flip_index_bar(flip_index: pd.DataFrame, outdir: Path):
    if flip_index.empty:
        print("[PLOT] flip_index empty; skipping flip barplot.")
        return

    df = flip_index.copy()
    df = df.sort_values("flip_index", ascending=False)

    plt.figure(figsize=(10, 5))
    plt.bar(df["gene_symbol"], df["flip_index"])
    plt.xticks(rotation=45, ha="right")
    plt.ylabel("Flip index")
    plt.title("CGCA: gene-level flip index across cancers")
    plt.tight_layout()

    outpath = outdir / "cgca_flip_index_bar.png"
    plt.savefig(outpath, dpi=300)
    plt.close()
    print(f"[PLOT] {outpath}")


def plot_context_hits_per_gene(context_gene_summary: pd.DataFrame, outdir: Path):
    if context_gene_summary.empty:
        print("[PLOT] context_gene_summary empty; skipping context-hit barplot.")
        return

    df = context_gene_summary.copy()
    df = df.sort_values("n_context_hits", ascending=False)

    plt.figure(figsize=(10, 5))
    plt.bar(df["gene_symbol"], df["n_context_hits"])
    plt.xticks(rotation=45, ha="right")
    plt.ylabel("Number of context hits")
    plt.title("CGCA: number of significant context hits per gene")
    plt.tight_layout()

    outpath = outdir / "cgca_context_hits_per_gene.png"
    plt.savefig(outpath, dpi=300)
    plt.close()
    print(f"[PLOT] {outpath}")


def plot_behavior_heatmap(labels: pd.DataFrame, outdir: Path):
    """
    Convert ONCOGENIC / PROTECTIVE / NEUTRAL / RARE / MISSING
    to numeric scores and show heatmap gene × cancer.
    """
    if labels.empty:
        print("[PLOT] labels empty; skipping heatmap.")
        return

    # Cancer columns = everything except first two
    meta_cols = ["gene_symbol", "ensembl_id"]
    cancer_cols = [c for c in labels.columns if c not in meta_cols]
    if not cancer_cols:
        print("[PLOT] no cancer columns detected in labels; skipping heatmap.")
        return

    label_to_score = {
        "ONCOGENIC": 1.0,
        "PROTECTIVE": -1.0,
        "NEUTRAL": 0.0,
        "RARE": 0.0,
        "MISSING": 0.0,
    }

    df = labels.set_index("gene_symbol")[cancer_cols].copy()
    df_score = df.replace(label_to_score)

    plt.figure(figsize=(1.8 * len(cancer_cols), 0.5 * len(df_score)))
    im = plt.imshow(df_score.values, aspect="auto", interpolation="nearest")

    plt.colorbar(im, label="Behavior score (+1 oncogenic, -1 protective)")
    plt.xticks(range(len(cancer_cols)), cancer_cols, rotation=45, ha="right")
    plt.yticks(range(len(df_score.index)), df_score.index)
    plt.title("CGCA: gene behavior across cancers")
    plt.tight_layout()

    outpath = outdir / "cgca_behavior_heatmap.png"
    plt.savefig(outpath, dpi=300)
    plt.close()
    print(f"[PLOT] {outpath}")


# ----------------------------
# 5. Markdown report
# ----------------------------
def write_markdown_report(
    labels: pd.DataFrame,
    gene_summary: pd.DataFrame,
    flip_index: pd.DataFrame,
    context_gene_summary: pd.DataFrame,
    top_onc: pd.DataFrame,
    top_prot: pd.DataFrame,
    top_flip: pd.DataFrame,
) -> Path:
    report_path = RESULT_DIR / "CGCA_report.md"

    # basic stats
    n_genes = labels["gene_symbol"].nunique() if not labels.empty else 0
    cancer_cols = [
        c for c in labels.columns if c not in ["gene_symbol", "ensembl_id"]
    ]
    n_cancers = len(cancer_cols)

    n_flip_genes = int((flip_index["flip_index"] > 0).sum()) if not flip_index.empty else 0
    n_context_hits = int(context_gene_summary["n_context_hits"].sum()) if not context_gene_summary.empty else 0

    def df_to_md_table(df: pd.DataFrame, max_rows: int = 5) -> str:
        if df is None or df.empty:
            return "None\n"
        df = df.head(max_rows).copy()
        return df.to_markdown(index=False) + "\n"

    lines = []
    lines.append("# Cancer Gene Context Atlas – Final Summary\n")
    lines.append("This report was auto-generated by 98_cgca_final_consolidation.py.\n")

    lines.append("## 1. Overview\n")
    lines.append(f"- Number of genes in panel: *{n_genes}*")
    lines.append(f"- Number of cancers profiled: *{n_cancers}*")
    lines.append(f"- Genes with non-zero flip index (context-dependent): *{n_flip_genes}*")
    lines.append(f"- Total significant context hits (p < 0.05, |logHR| ranked set): *{n_context_hits}*\n")

    if cancer_cols:
        lines.append("Cancers included:\n")
        lines.append(", ".join(sorted(cancer_cols)) + "\n")

    lines.append("## 2. Gene behavior classes\n")
    if not gene_summary.empty:
        cls_counts = gene_summary["class"].value_counts().to_dict()
        for cls, n in cls_counts.items():
            lines.append(f"- *{cls}*: {n} genes")
        lines.append("")

        lines.append("Example rows from CGCA_gene_behavior_summary.tsv:\n")
        lines.append(df_to_md_table(gene_summary))
    else:
        lines.append("No gene summary available.\n")

    lines.append("## 3. Flip index\n")
    if not flip_index.empty:
        lines.append("Top genes by flip index:\n")
        lines.append(df_to_md_table(top_flip))
        lines.append(
            "See: CGCA_gene_flip_index.tsv and CGCA_top_flip_genes.tsv for full details.\n"
        )
    else:
        lines.append("Flip index table is empty.\n")

    lines.append("## 4. Context-dependent hazard hits\n")
    if not context_gene_summary.empty:
        lines.append("Per-gene context-hit summary (top 5 rows):\n")
        lines.append(df_to_md_table(context_gene_summary))
        lines.append(
            "See: CGCA_context_gene_summary.tsv and CGCA_context_hits_ranked.tsv.\n"
        )
    else:
        lines.append("No context hits available.\n")

    lines.append("### 4.1 Strongest oncogenic context hits\n")
    lines.append(df_to_md_table(top_onc))

    lines.append("### 4.2 Strongest protective context hits\n")
    lines.append(df_to_md_table(top_prot))

    lines.append("## 5. Figures\n")
    lines.append("Generated figures (under 07_figures/cgca_summary/):\n")
    lines.append("- cgca_flip_index_bar.png – Flip index per gene\n")
    lines.append("- cgca_context_hits_per_gene.png – Number of context hits per gene\n")
    lines.append("- cgca_behavior_heatmap.png – Gene behavior across cancers\n")

    with open(report_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))

    print(f"[REPORT] {report_path}")
    return report_path


# ----------------------------
# Main
# ----------------------------
def main():
    print("=== CGCA Final Consolidation (Phase 12) ===")

    labels, gene_summary, flip_index, context_hits, context_hits_ranked = load_core_tables()

    # 1) Context gene summary
    print("\n[STEP] Building context gene summary...")
    context_gene_summary = build_context_gene_summary(context_hits_ranked)
    save_tsv(context_gene_summary, "CGCA_context_gene_summary.tsv")

    # 2) Top tables
    print("\n[STEP] Building top tables...")
    top_onc, top_prot, top_flip = build_top_tables(
        context_hits_ranked, flip_index, top_n=10
    )
    save_tsv(top_onc, "CGCA_top_oncogenic_context_hits.tsv")
    save_tsv(top_prot, "CGCA_top_protective_context_hits.tsv")
    save_tsv(top_flip, "CGCA_top_flip_genes.tsv")

    # 3) Plots
    print("\n[STEP] Generating plots...")
    plot_flip_index_bar(flip_index, FIG_DIR)
    plot_context_hits_per_gene(context_gene_summary, FIG_DIR)
    plot_behavior_heatmap(labels, FIG_DIR)

    # 4) Markdown report
    print("\n[STEP] Writing markdown report...")
    write_markdown_report(
        labels=labels,
        gene_summary=gene_summary,
        flip_index=flip_index,
        context_gene_summary=context_gene_summary,
        top_onc=top_onc,
        top_prot=top_prot,
        top_flip=top_flip,
    )

    print("\n=== DONE: CGCA final consolidation complete. ===")


if __name__ == "__main__":
    main()
