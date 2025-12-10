import os
import pandas as pd

ROOT = "/mnt/d/Cancer Gene Context Atlas"

for cancer in ["BRCA", "LUAD"]:
    path = os.path.join(ROOT, "03_data_processed", cancer, "expression.tsv")
    print(f"\n=== {cancer} ===")
    print(f"Loading: {path}")
    df = pd.read_csv(path, sep="\t", index_col=0)
    print("Shape (rows=genes, cols=samples):", df.shape)
    print("First 5 genes:", df.index[:5].tolist())
    print("First 5 samples:", df.columns[:5].tolist())

