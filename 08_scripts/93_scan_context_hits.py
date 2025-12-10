#!/usr/bin/env python

import os
import pandas as pd
import numpy as np

ROOT = "/mnt/d/Cancer Gene Context Atlas"

CANCERS = ["BRCA", "LUAD", "LUSC", "COAD"]

IN_DIR = os.path.join(ROOT, "05_behavior_calls", "per_cancer")
OUT_PATH = os.path.join(ROOT, "06_results", "CGCA_context_hits.tsv")


def main():
    all_hits = []

    for cancer in CANCERS:
        in_path = os.path.join(IN_DIR, f"{cancer}_gene_behavior_cox_context.tsv")
        if not os.path.exists(in_path):
            print(f"[WARN] Missing context file for {cancer}: {in_path}")
            continue

        print(f"Loading {in_path}")
        df = pd.read_csv(in_path, sep="\t")

        # Keep only ONCOGENIC / PROTECTIVE
        mask = df["label"].isin(["ONCOGENIC", "PROTECTIVE"])
        df_hit = df[mask].copy()

        if df_hit.empty:
            print(f"  No ONCOGENIC/PROTECTIVE hits in {cancer} contexts (with current thresholds).")
            continue

        # Add |log(HR)| for effect size
        df_hit["log_hr_abs"] = df_hit["hr"].apply(lambda x: abs(np.log(x)) if not np.isnan(x) else np.nan)

        all_hits.append(df_hit)

    if not all_hits:
        print("[INFO] No context hits found across cancers with current thresholds.")
        return

    df_all = pd.concat(all_hits, ignore_index=True)

    # Sort: strongest p-value first, then largest |log(HR)|
    df_all_sorted = df_all.sort_values(by=["p_value", "log_hr_abs"], ascending=[True, False])

    df_all_sorted.to_csv(OUT_PATH, sep="\t", index=False)
    print(f"[SAVED] {OUT_PATH}  (n_hits={df_all_sorted.shape[0]})")


if __name__ == "__main__":
    main()
