#!/usr/bin/env python

import os
import pandas as pd

ROOT = "/mnt/d/Cancer Gene Context Atlas"

LABEL_PATH = os.path.join(ROOT, "06_results", "CGCA_behavior_labels.tsv")
SUMMARY_PATH = os.path.join(ROOT, "06_results", "CGCA_gene_behavior_summary.tsv")
OUT_PATH = os.path.join(ROOT, "06_results", "CGCA_gene_flip_index.tsv")


def main():
    print(f"Loading label matrix from: {LABEL_PATH}")
    df_labels = pd.read_csv(LABEL_PATH, sep="\t")

    print(f"Loading gene summary from: {SUMMARY_PATH}")
    df_sum = pd.read_csv(SUMMARY_PATH, sep="\t")

    # Identify cancer columns (everything except ID columns)
    cancer_cols = [c for c in df_labels.columns if c not in ["gene_symbol", "ensembl_id"]]
    print(f"Cancers in atlas: {cancer_cols}")

    flip_rows = []

    for _, row in df_labels.iterrows():
        g_sym = row["gene_symbol"]
        g_id = row["ensembl_id"]

        labels = [str(row[c]) for c in cancer_cols]

        n_onc = sum(l == "ONCOGENIC" for l in labels)
        n_prot = sum(l == "PROTECTIVE" for l in labels)
        n_neut = sum(l == "NEUTRAL" for l in labels)
        n_rare = sum(l == "RARE" for l in labels)
        n_miss = sum(l == "MISSING" for l in labels)

        n_eff = n_onc + n_prot + n_neut  # cancers with a real label

        if n_eff == 0:
            flip_index = 0.0
        else:
            # Stability: fraction of cancers in the dominant state
            dominant = max(n_onc, n_prot, n_neut)
            stability = dominant / n_eff
            flip_index = 1.0 - stability   # 0 = stable, closer to 1 = more mixed

        # Flip flags
        has_onc = n_onc > 0
        has_prot = n_prot > 0
        has_neut = n_neut > 0

        is_flip_any = ( (has_onc and has_neut) or
                        (has_onc and has_prot) or
                        (has_neut and has_prot) )

        is_onc_vs_neut_flip = has_onc and has_neut and not has_prot
        is_onc_vs_prot_flip = has_onc and has_prot
        is_neut_vs_prot_flip = has_neut and has_prot and not has_onc

        flip_rows.append({
            "gene_symbol": g_sym,
            "ensembl_id": g_id,
            "n_cancers_with_label": n_eff,
            "n_oncogenic": n_onc,
            "n_protective": n_prot,
            "n_neutral": n_neut,
            "n_rare": n_rare,
            "n_missing": n_miss,
            "flip_index": round(flip_index, 3),
            "is_flip_any": int(is_flip_any),
            "is_onc_vs_neut_flip": int(is_onc_vs_neut_flip),
            "is_onc_vs_prot_flip": int(is_onc_vs_prot_flip),
            "is_neut_vs_prot_flip": int(is_neut_vs_prot_flip),
        })

    df_flip = pd.DataFrame(flip_rows)

    # Merge with existing summary (to keep 'class')
    df_merged = df_flip.merge(
        df_sum,
        on=["gene_symbol", "ensembl_id"],
        how="left",
        suffixes=("", "_summary")
    )

    # Sort: strongest flippers at top
    df_merged = df_merged.sort_values(
        by=["flip_index", "n_oncogenic", "n_protective"],
        ascending=[False, False, False]
    )

    df_merged.to_csv(OUT_PATH, sep="\t", index=False)
    print(f"[SAVED] {OUT_PATH}  (n_genes={df_merged.shape[0]})")


if __name__ == "__main__":
    main()
