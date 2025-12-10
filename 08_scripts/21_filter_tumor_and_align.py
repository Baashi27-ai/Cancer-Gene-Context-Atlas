import os
import pandas as pd

ROOT = "/mnt/d/Cancer Gene Context Atlas"

def get_sample_type(sid: str) -> str:
    """
    Extract TCGA sample type code from barcode.
    Example: TCGA-3C-AAAU-01 -> '01'
    """
    parts = sid.split("-")
    if len(parts) < 4:
        return ""
    return parts[3][:2]

def process_cancer(cancer: str):
    expr_path = os.path.join(ROOT, "03_data_processed", cancer, "expression.tsv")
    surv_path = os.path.join(ROOT, "03_data_processed", cancer, "survival.tsv")

    print(f"\n=== {cancer} ===")
    print(f"Expression: {expr_path}")
    print(f"Survival:   {surv_path}")

    df_expr = pd.read_csv(expr_path, sep="\t", index_col=0)
    df_surv = pd.read_csv(surv_path, sep="\t")

    if "sample" not in df_surv.columns:
        raise ValueError(f"{cancer}: survival.tsv must contain a 'sample' column")

    # Determine tumor samples in expression (columns)
    expr_samples = list(df_expr.columns)
    tumor_expr_samples = [s for s in expr_samples if get_sample_type(s) == "01"]
    print(f"Total expr samples: {len(expr_samples)}")
    print(f"Tumor expr samples (type 01): {len(tumor_expr_samples)}")

    # Tumor samples in survival
    df_surv["sample_type"] = df_surv["sample"].apply(get_sample_type)
    df_surv_tumor = df_surv[df_surv["sample_type"] == "01"].copy()
    print(f"Tumor survival rows (type 01): {df_surv_tumor.shape[0]}")

    # Align by intersection
    common = sorted(set(tumor_expr_samples) & set(df_surv_tumor["sample"]))
    print(f"Common tumor samples (expr ∩ surv): {len(common)}")

    if len(common) < 50:
        print(f"[WARN] Very few tumor samples for {cancer} after alignment.")

    # Filter expression to tumor+common
    df_expr_tumor = df_expr[common].copy()
    # Filter survival to common
    df_surv_tumor = df_surv_tumor[df_surv_tumor["sample"].isin(common)].copy()

    # Drop helper column
    df_surv_tumor = df_surv_tumor.drop(columns=["sample_type"])

    # Save
    out_expr = os.path.join(ROOT, "03_data_processed", cancer, "expression_tumor.tsv")
    out_surv = os.path.join(ROOT, "03_data_processed", cancer, "survival_tumor.tsv")

    df_expr_tumor.to_csv(out_expr, sep="\t")
    df_surv_tumor.to_csv(out_surv, sep="\t", index=False)

    print(f"[SAVED] expression_tumor.tsv: {df_expr_tumor.shape}")
    print(f"[SAVED] survival_tumor.tsv:   {df_surv_tumor.shape}")

if __name__ == "__main__":
    for cancer in ["BRCA", "LUAD"]:
        process_cancer(cancer)
