#!/usr/bin/env python

import os
import pandas as pd
import numpy as np

ROOT = "/mnt/d/Cancer Gene Context Atlas"

CANCERS = ["BRCA", "LUAD", "LUSC", "COAD"]


def map_stage_to_group(stage_str: str) -> str:
    """Map AJCC/clinical stage string to EARLY/LATE/UNKNOWN."""
    if not isinstance(stage_str, str):
        return "UNKNOWN"
    s = stage_str.upper()
    # simple rules: I/II = EARLY, III/IV = LATE
    if "STAGE I" in s and "II" not in s:
        return "EARLY"
    if "STAGE II" in s:
        return "EARLY"
    if "STAGE III" in s:
        return "LATE"
    if "STAGE IV" in s:
        return "LATE"
    # fallback: unknown
    return "UNKNOWN"


def map_age_to_group(age_val) -> str:
    """YOUNG <55, OLD >=55, UNKNOWN otherwise."""
    try:
        age = float(age_val)
    except Exception:
        return "UNKNOWN"
    return "YOUNG" if age < 55 else "OLD"


def map_histology_to_group(cancer: str, histology: str) -> str:
    """For BRCA: DUCTAL / LOBULAR / OTHER; for others: OTHER/UNKNOWN."""
    if not isinstance(histology, str):
        return "UNKNOWN"
    h = histology.lower()
    if cancer == "BRCA":
        if "ductal" in h:
            return "DUCTAL"
        if "lobular" in h:
            return "LOBULAR"
        return "OTHER"
    else:
        # for LUAD/LUSC/COAD we don't deeply parse yet
        return "OTHER"


def main():
    for cancer in CANCERS:
        in_path = os.path.join(ROOT, "03_data_processed", cancer, "survival_tumor.tsv")
        out_path = os.path.join(ROOT, "03_data_processed", cancer, "survival_tumor_context.tsv")

        if not os.path.exists(in_path):
            print(f"[WARN] Missing survival file for {cancer}: {in_path}")
            continue

        print(f"\n=== {cancer} ===")
        print(f"Loading: {in_path}")
        df = pd.read_csv(in_path, sep="\t")

        # Make sure columns exist or fill as NaN
        if "ajcc_pathologic_tumor_stage" not in df.columns and "clinical_stage" not in df.columns:
            df["ajcc_pathologic_tumor_stage"] = np.nan

        if "age_at_initial_pathologic_diagnosis" not in df.columns:
            df["age_at_initial_pathologic_diagnosis"] = np.nan

        if "histological_type" not in df.columns:
            df["histological_type"] = np.nan

        # Pick stage source: AJCC > clinical
        if "ajcc_pathologic_tumor_stage" in df.columns:
            stage_source = df["ajcc_pathologic_tumor_stage"]
        else:
            stage_source = df["clinical_stage"] if "clinical_stage" in df.columns else pd.Series([np.nan] * len(df))

        df["stage_group"] = stage_source.apply(map_stage_to_group)
        df["age_group"] = df["age_at_initial_pathologic_diagnosis"].apply(map_age_to_group)
        df["histology_group"] = df["histological_type"].apply(lambda x: map_histology_to_group(cancer, x))

        print("stage_group value counts:")
        print(df["stage_group"].value_counts(dropna=False))
        print("age_group value counts:")
        print(df["age_group"].value_counts(dropna=False))
        print("histology_group value counts:")
        print(df["histology_group"].value_counts(dropna=False))

        df.to_csv(out_path, sep="\t", index=False)
        print(f"[SAVED] {out_path}  shape={df.shape}")


if __name__ == "__main__":
    main()
