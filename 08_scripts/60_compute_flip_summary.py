import os
import pandas as pd
import numpy as np

ROOT = "/mnt/d/Cancer Gene Context Atlas"

def main():
    label_path = os.path.join(ROOT, "06_results", "CGCA_behavior_labels.tsv")
    score_path = os.path.join(ROOT, "06_results", "CGCA_behavior_scores.tsv")

    print(f"Loading labels from: {label_path}")
    print(f"Loading scores  from: {score_path}")

    df_labels = pd.read_csv(label_path, sep="\t")
    df_scores = pd.read_csv(score_path, sep="\t")

    # Melt into long format for easier logic
    cancers = [c for c in df_labels.columns if c not in ["gene_symbol", "ensembl_id"]]

    label_long = df_labels.melt(
        id_vars=["gene_symbol", "ensembl_id"],
        value_vars=cancers,
        var_name="cancer",
        value_name="label"
    )
    score_long = df_scores.melt(
        id_vars=["gene_symbol", "ensembl_id"],
        value_vars=cancers,
        var_name="cancer",
        value_name="score"
    )

    df = label_long.merge(
        score_long,
        on=["gene_symbol", "ensembl_id", "cancer"],
        how="inner"
    )

    # Per-gene summary across all cancers
    summaries = []

    for (g_sym, g_id), grp in df.groupby(["gene_symbol", "ensembl_id"]):
        labels = set(grp["label"].astype(str))

        has_onc = "ONCOGENIC" in labels
        has_prot = "PROTECTIVE" in labels
        has_neut = "NEUTRAL" in labels

        n_onc = (grp["label"] == "ONCOGENIC").sum()
        n_prot = (grp["label"] == "PROTECTIVE").sum()
        n_neut = (grp["label"] == "NEUTRAL").sum()
        n_rare = (grp["label"] == "RARE").sum()
        n_miss = (grp["label"] == "MISSING").sum()

        # Classification
        # With only 2 cancers now this is simple, but it scales
        if has_onc and not (has_prot or has_neut):
            cls = "CONSISTENT_ONCOGENE"
        elif has_prot and not (has_onc or has_neut):
            cls = "CONSISTENT_PROTECTIVE"
        elif has_neut and not (has_onc or has_prot):
            cls = "CONSISTENT_NEUTRAL"
        elif has_onc and (has_neut or has_prot):
            cls = "CONTEXT_DEPENDENT"
        elif has_prot and has_neut and not has_onc:
            cls = "CONTEXT_DEPENDENT_PROTECTIVE"
        else:
            cls = "MIXED/OTHER"

        summaries.append({
            "gene_symbol": g_sym,
            "ensembl_id": g_id,
            "n_cancers": len(grp),
            "n_oncogenic": n_onc,
            "n_protective": n_prot,
            "n_neutral": n_neut,
            "n_rare": n_rare,
            "n_missing": n_miss,
            "class": cls
        })

    df_sum = pd.DataFrame(summaries)

    out_dir = os.path.join(ROOT, "06_results")
    os.makedirs(out_dir, exist_ok=True)

    out_path = os.path.join(out_dir, "CGCA_gene_behavior_summary.tsv")
    df_sum.to_csv(out_path, sep="\t", index=False)
    print(f"[SAVED] {out_path} (n_genes={df_sum.shape[0]})")

if __name__ == "__main__":
    main()
