#!/usr/bin/env python

import os
import pandas as pd

ROOT = "/mnt/d/Cancer Gene Context Atlas"

IN_PATH = os.path.join(ROOT, "06_results", "CGCA_context_hits.tsv")
OUT_PATH = os.path.join(ROOT, "06_results", "CGCA_context_hits_ranked.tsv")

def main():
    print(f"Loading context hits from: {IN_PATH}")
    df = pd.read_csv(IN_PATH, sep="\t")

    if "log_hr_abs" not in df.columns:
        raise ValueError("Expected 'log_hr_abs' column in CGCA_context_hits.tsv")

    # Sort by effect size (largest |log(HR)| first), then by p-value
    df_ranked = df.sort_values(
        by=["log_hr_abs", "p_value"],
        ascending=[False, True]
    )

    print(f"Top hits:")
    print(df_ranked.head(10))

    df_ranked.to_csv(OUT_PATH, sep="\t", index=False)
    print(f"[SAVED] Ranked context hits -> {OUT_PATH} (rows={df_ranked.shape[0]})")

if __name__ == "__main__":
    main()
