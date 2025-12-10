#!/usr/bin/env python

import os
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

ROOT = "/mnt/d/Cancer Gene Context Atlas"

SCORES_PATH = os.path.join(ROOT, "06_results", "CGCA_behavior_scores.tsv")
OUT_DIR = os.path.join(ROOT, "06_results", "plots")


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    print(f"Loading score matrix from: {SCORES_PATH}")
    df = pd.read_csv(SCORES_PATH, sep="\t")

    # Identify cancer columns
    cancer_cols = [c for c in df.columns if c not in ["gene_symbol", "ensembl_id"]]
    print(f"Cancers: {cancer_cols}")

    # Use gene_symbol as index
    df_mat = df.set_index("gene_symbol")[cancer_cols]

    # Convert to numpy matrix
    mat = df_mat.values.astype(float)

    # Simple colormap:
    # -1 = blue (protective), 0 = grey (neutral), 1 = red (oncogenic)
    # We build it manually so it's reproducible.
    from matplotlib.colors import ListedColormap

    colors = [
        "#2166ac",  # blue-ish (protective, -1)
        "#f7f7f7",  # light grey (neutral, 0)
        "#b2182b",  # red-ish (oncogenic, 1)
    ]

    # Normalize values to {-1,0,1}, just in case
    mat_norm = np.clip(mat, -1, 1)

    # Map values -1,0,1 to indices 0,1,2
    value_to_index = {-1: 0, 0: 1, 1: 2}
    index_mat = np.vectorize(lambda v: value_to_index.get(int(v), 1))(mat_norm)

    cmap = ListedColormap(colors)

    fig, ax = plt.subplots(figsize=(6, 6))

    im = ax.imshow(index_mat, cmap=cmap, aspect="auto")

    # Set ticks
    ax.set_xticks(np.arange(len(cancer_cols)))
    ax.set_xticklabels(cancer_cols, rotation=45, ha="right")

    gene_names = df_mat.index.tolist()
    ax.set_yticks(np.arange(len(gene_names)))
    ax.set_yticklabels(gene_names)

    ax.set_xlabel("Cancer type")
    ax.set_ylabel("Gene")

    ax.set_title("CGCA – Gene Behavior Across Cancers\n(-1=Protective, 0=Neutral, 1=Oncogenic)")

    # Colorbar with custom ticks
    cbar = plt.colorbar(im, ticks=[0, 1, 2])
    cbar.ax.set_yticklabels(["Protective", "Neutral", "Oncogenic"])

    plt.tight_layout()

    out_path = os.path.join(OUT_DIR, "CGCA_behavior_heatmap.png")
    plt.savefig(out_path, dpi=300)
    plt.close()

    print(f"[SAVED] {out_path}")


if __name__ == "__main__":
    main()
