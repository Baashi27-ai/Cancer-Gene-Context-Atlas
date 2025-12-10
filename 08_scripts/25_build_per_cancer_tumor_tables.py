#!/usr/bin/env python

import os
import pandas as pd

# Project root
ROOT = "/mnt/d/Cancer Gene Context Atlas"

# Input pancancer files
PAN_EXPR = os.path.join(ROOT, "02_data_raw", "pancancer", "tcga_RSEM_gene_tpm.tsv")
PAN_SURV = os.path.join(ROOT, "02_data_raw", "pancancer", "Survival_SupplementalTable_S1_20171025_xena_sp")

# TCGA cancer codes to process (extend later if you want)
CANCERS = ["BRCA", "LUAD", "LUSC", "COAD"]


def main():
    # 1) Load pancancer survival (small, safe for pandas)
    print(f"Loading pancancer survival from: {PAN_SURV}")
    surv = pd.read_csv(PAN_SURV, sep="\t")
    print(f"Survival shape: {surv.shape}")

    if "sample" not in surv.columns or "cancer type abbreviation" not in surv.columns:
        raise ValueError("Survival table must have 'sample' and 'cancer type abbreviation' columns.")
    if "OS" not in surv.columns or "OS.time" not in surv.columns:
        raise ValueError("Survival table must have 'OS' and 'OS.time' columns.")

    # 2) Read only the HEADER of the big expression file to get sample IDs
    print(f"Reading header from pancancer expression: {PAN_EXPR}")
    with open(PAN_EXPR, "r", encoding="ISO-8859-1", errors="replace") as f:
        header_line = f.readline().rstrip("\n")

    header_parts = header_line.split("\t")
    if len(header_parts) < 2:
        raise ValueError("Expression header seems malformed.")

    gene_col_name = header_parts[0]
    expr_samples = header_parts[1:]  # all sample IDs in expression
    print(f"Expression file: {len(expr_samples)} samples found in header.")

    # Map sample -> column index in the file (0 = gene, 1..N = samples)
    sample_to_col = {s: i + 1 for i, s in enumerate(expr_samples)}

    # 3) Prepare per-cancer info (samples, column indices, survival tables)
    cancer_info = {}  # cancer -> dict with 'samples', 'col_indices'

    for cancer in CANCERS:
        print(f"\n=== Preparing {cancer} ===")

        surv_c = surv[surv["cancer type abbreviation"] == cancer].copy()
        print(f"{cancer}: total rows in survival = {surv_c.shape[0]}")

        # Force sample to string
        surv_c["sample"] = surv_c["sample"].astype(str)

        # Primary tumors only: '-01'
        surv_c = surv_c[surv_c["sample"].str.endswith("-01")]
        print(f"{cancer}: primary tumor samples (-01) = {surv_c.shape[0]}")

        # Drop NA OS/OS.time
        surv_c = surv_c.dropna(subset=["OS", "OS.time"])
        print(f"{cancer}: after dropping NA OS/OS.time = {surv_c.shape[0]}")

        surv_samples = set(surv_c["sample"])
        expr_sample_set = set(expr_samples)

        common = sorted(surv_samples & expr_sample_set)
        print(f"{cancer}: common tumor samples (expr ∩ surv) = {len(common)}")

        if len(common) < 10:
            print(f"[WARN] {cancer}: only {len(common)} common samples. "
                  f"Downstream models may end up labeled RARE.")

        # Restrict survival to these common samples
        surv_c = surv_c[surv_c["sample"].isin(common)].copy()

        # Choose survival columns to keep
        keep_cols = [
            "sample",
            "OS",
            "OS.time",
            "cancer type abbreviation",
            "age_at_initial_pathologic_diagnosis",
            "ajcc_pathologic_tumor_stage",
            "clinical_stage",
            "histological_type"
        ]
        keep_cols = [c for c in keep_cols if c in surv_c.columns]
        surv_c = surv_c[keep_cols]

        # Save survival_tumor.tsv
        out_dir = os.path.join(ROOT, "03_data_processed", cancer)
        os.makedirs(out_dir, exist_ok=True)

        surv_path = os.path.join(out_dir, "survival_tumor.tsv")
        surv_c.to_csv(surv_path, sep="\t", index=False)
        print(f"[SAVED] {surv_path}  shape={surv_c.shape}")

        # Store expression column indices for this cancer
        col_indices = [sample_to_col[s] for s in common]
        cancer_info[cancer] = {
            "samples": common,
            "col_indices": col_indices,
            "out_dir": out_dir
        }

    # 4) Open one expression output file per cancer and write their headers
    out_files = {}
    for cancer, info in cancer_info.items():
        samples = info["samples"]
        out_dir = info["out_dir"]
        expr_out_path = os.path.join(out_dir, "expression_tumor.tsv")
        fh = open(expr_out_path, "w", encoding="utf-8")
        # First column: gene_id (name doesn't matter, we use index_col=0 later)
        header_out = ["gene_id"] + samples
        fh.write("\t".join(header_out) + "\n")
        out_files[cancer] = fh
        print(f"{cancer}: will write expression to {expr_out_path} with {len(samples)} samples.")

    # 5) Stream through the big expression file line-by-line and subset columns
    print("\nStreaming through pancancer expression and writing per-cancer subsets...")
    line_count = 0
    with open(PAN_EXPR, "r", encoding="ISO-8859-1", errors="replace") as f:
        # Skip header (already processed)
        _ = f.readline()
        for line in f:
            line_count += 1
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            gene_id = parts[0]

            # For each cancer, pick the relevant columns
            for cancer, info in cancer_info.items():
                idxs = info["col_indices"]
                if not idxs:
                    continue
                vals = [parts[i] for i in idxs]
                out_files[cancer].write("\t".join([gene_id] + vals) + "\n")

            if line_count % 5000 == 0:
                print(f"... processed {line_count} genes", end="\r")

    print(f"\nDone streaming expression. Total genes processed: {line_count}")

    # 6) Close all output files
    for cancer, fh in out_files.items():
        fh.close()
        print(f"Closed expression file for {cancer}.")

    print("\nAll per-cancer tumor expression & survival tables are ready.")


if __name__ == "__main__":
    main()