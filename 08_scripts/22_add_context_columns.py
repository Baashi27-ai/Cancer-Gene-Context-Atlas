import os
import pandas as pd

ROOT = "/mnt/d/Cancer Gene Context Atlas"

# Simple mapping from detailed stage to EARLY/LATE
EARLY_STAGES = {"stage i", "stage ia", "stage ib", "stage iia", "stage iib"}
LATE_STAGES  = {"stage iii", "stage iiia", "stage iiib", "stage iiic", "stage iv"}

def normalize_stage(x):
    if pd.isna(x):
        return "UNKNOWN"
    s = str(x).strip().lower()
    if s in EARLY_STAGES:
        return "EARLY"
    if s in LATE_STAGES:
        return "LATE"
    return "UNKNOWN"

def age_group(age, cutoff):
    try:
        a = float(age)
    except Exception:
        return "UNKNOWN"
    return "YOUNG" if a < cutoff else "OLD"

def histology_group_brac(x):
    if pd.isna(x):
        return "OTHER"
    s = str(x).lower()
    if "ductal" in s or "nos" in s:
        return "DUCTAL"
    if "lobular" in s:
        return "LOBULAR"
    return "OTHER"

def process_cancer(cancer):
    surv_path = os.path.join(ROOT, "03_data_processed", cancer, "survival_tumor.tsv")
    print(f"\n=== {cancer} ===")
    print(f"Loading: {surv_path}")

    df = pd.read_csv(surv_path, sep="\t")

    if "ajcc_pathologic_tumor_stage" in df.columns:
        df["stage_group"] = df["ajcc_pathologic_tumor_stage"].apply(normalize_stage)
    elif "clinical_stage" in df.columns:
        df["stage_group"] = df["clinical_stage"].apply(normalize_stage)
    else:
        df["stage_group"] = "UNKNOWN"

    if "age_at_initial_pathologic_diagnosis" in df.columns:
        cutoff = 50 if cancer == "BRCA" else 65
        df["age_group"] = df["age_at_initial_pathologic_diagnosis"].apply(
            lambda x: age_group(x, cutoff)
        )
    else:
        df["age_group"] = "UNKNOWN"

    if cancer == "BRCA" and "histological_type" in df.columns:
        df["histology_group"] = df["histological_type"].apply(histology_group_brac)
    else:
        df["histology_group"] = "NA"

    out_path = os.path.join(ROOT, "03_data_processed", cancer, "survival_tumor_context.tsv")
    df.to_csv(out_path, sep="\t", index=False)
    print(f"[SAVED] {out_path} with columns: {df.columns.tolist()}")

if __name__ == "__main__":
    for cancer in ["BRCA", "LUAD"]:
        process_cancer(cancer)
