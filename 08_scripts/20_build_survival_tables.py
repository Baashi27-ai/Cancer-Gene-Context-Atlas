import os
import pandas as pd

ROOT = "/mnt/d/Cancer Gene Context Atlas"
surv_path = os.path.join(ROOT, "02_data_raw", "pancancer", "Survival_SupplementalTable_S1_20171025_xena_sp")

def main():
    print(f"Loading survival table from: {surv_path}")
    df = pd.read_csv(surv_path, sep="\t")
    print("Survival table shape:", df.shape)
    print("Columns:", df.columns.tolist()[:15], "...")

    cancer_col = "cancer type abbreviation"
    print(f"Using cancer-type column: {cancer_col}")
    print(f"Detected cancer-type column: {cancer_col}")

    # We will keep only a few key columns plus endpoints
    # Common columns in this Xena file include:
    #  - sample (TCGA barcode)
    #  - OS, OS.time
    #  - DSS, DSS.time
    #  - DFI, DFI.time
    #  - PFI, PFI.time
    # If some are missing, we'll just keep what exists.
    core_cols = ["sample", cancer_col]
    endpoint_cols = ["OS", "OS.time", "PFI", "PFI.time", "DSS", "DSS.time", "DFI", "DFI.time"]
    keep_cols = []
    for c in core_cols + endpoint_cols:
        if c in df.columns:
            keep_cols.append(c)

    print("Keeping survival columns:", keep_cols)

    for cancer in ["BRCA", "LUAD"]:
        sub = df[df[cancer_col] == cancer].copy()
        if keep_cols:
            sub = sub[keep_cols]
        out_dir = os.path.join(ROOT, "03_data_processed", cancer)
        os.makedirs(out_dir, exist_ok=True)
        out_path = os.path.join(out_dir, "survival.tsv")
        print(f"{cancer}: {sub.shape[0]} samples → {out_path}")
        sub.to_csv(out_path, sep="\t", index=False)

    print("Done.")

if __name__ == "__main__":
    main()
