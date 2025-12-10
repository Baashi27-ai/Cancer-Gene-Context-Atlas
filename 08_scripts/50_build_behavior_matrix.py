import os
import pandas as pd
import numpy as np

ROOT = "/mnt/d/Cancer Gene Context Atlas"

LABEL_TO_SCORE = {
    "ONCOGENIC": 1,
    "PROTECTIVE": -1,
    "NEUTRAL": 0,
    "RARE": np.nan,
    "MISSING": np.nan
}

def load_behavior_tables():
    per_cancer_dir = os.path.join(ROOT, "05_behavior_calls", "per_cancer")
    tables = {}
    for fname in os.listdir(per_cancer_dir):
        if not fname.endswith("_gene_behavior_cox.tsv"):
            continue
        cancer = fname.split("_")[0]   # BRCA_gene_behavior_cox.tsv -> BRCA
        path = os.path.join(per_cancer_dir, fname)
        print(f"Loading {cancer} from {path}")
        df = pd.read_csv(path, sep="\t")
        tables[cancer] = df
    return tables

def build_matrices(tables):
    # Collect all (gene_symbol, gene_id) pairs
    genes = []
    for cancer, df in tables.items():
        for _, row in df.iterrows():
            genes.append((row["gene_symbol"], row["gene"]))
    genes = sorted(set(genes))   # unique pairs

    # Prepare matrices
    cancers = sorted(tables.keys())
    index = pd.MultiIndex.from_tuples(genes, names=["gene_symbol", "ensembl_id"])

    label_mat = pd.DataFrame(index=index, columns=cancers, dtype=object)
    score_mat = pd.DataFrame(index=index, columns=cancers, dtype=float)

    for cancer, df in tables.items():
        df = df.set_index(["gene_symbol", "gene"])
        for (g_sym, g_id) in genes:
            if (g_sym, g_id) not in df.index:
                label = "MISSING"
                score = np.nan
            else:
                row = df.loc[(g_sym, g_id)]
                label = str(row["label"])
                score = LABEL_TO_SCORE.get(label, np.nan)
            label_mat.loc[(g_sym, g_id), cancer] = label
            score_mat.loc[(g_sym, g_id), cancer] = score

    return label_mat, score_mat

def main():
    tables = load_behavior_tables()
    label_mat, score_mat = build_matrices(tables)

    out_dir = os.path.join(ROOT, "06_results")
    os.makedirs(out_dir, exist_ok=True)

    label_path = os.path.join(out_dir, "CGCA_behavior_labels.tsv")
    score_path = os.path.join(out_dir, "CGCA_behavior_scores.tsv")

    label_mat.to_csv(label_path, sep="\t")
    score_mat.to_csv(score_path, sep="\t", float_format="%.3f")

    print(f"[SAVED] {label_path}  shape={label_mat.shape}")
    print(f"[SAVED] {score_path}  shape={score_mat.shape}")

if __name__ == "__main__":
    main()
