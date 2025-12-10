#!/usr/bin/env python

import os
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

ROOT = "/mnt/d/Cancer Gene Context Atlas"

FLIP_PATH = os.path.join(ROOT, "06_results", "CGCA_gene_flip_index.tsv")
OUT_DIR = os.path.join(ROOT, "06_results", "plots")


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    print(f"Loading flip index table from: {FLIP_PATH}")
    df = pd.read_csv(FLIP_PATH, sep="\t")

    # Keep small set of core genes and sort by flip_index desc
    df_plot = df.sort_values("flip_index", ascending=False)

    genes = df_plot["gene_symbol"].tolist()
    flips = df_plot["flip_index"].tolist()

    x = np.arange(len(genes))

    fig, ax = plt.subplots(figsize=(8, 4))

    ax.bar(x, flips)
    ax.set_xticks(x)
    ax.set_xticklabels(genes, rotation=45, ha="right")

    ax.set_ylabel("Flip index (0=stable, 1=highly mixed)")
    ax.set_ylim(0, max(flips) + 0.1)

    ax.set_title("CGCA – Context Flip Index per Gene")

    plt.tight_layout()

    out_path = os.path.join(OUT_DIR, "CGCA_flip_index_barplot.png")
    plt.savefig(out_path, dpi=300)
    plt.close()

    print(f"[SAVED] {out_path}")


if __name__ == "__main__":
    main()#!/usr/bin/env python

#!/usr/bin/env python

import os
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

ROOT = "/mnt/d/Cancer Gene Context Atlas"

FLIP_PATH = os.path.join(ROOT, "06_results", "CGCA_gene_flip_index.tsv")
OUT_DIR = os.path.join(ROOT, "06_results", "plots")


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    print(f"Loading flip index table from: {FLIP_PATH}")
    df = pd.read_csv(FLIP_PATH, sep="\t")

    # Keep small set of core genes and sort by flip_index desc
    df_plot = df.sort_values("flip_index", ascending=False)

    genes = df_plot["gene_symbol"].tolist()
    flips = df_plot["flip_index"].tolist()

    x = np.arange(len(genes))

    fig, ax = plt.subplots(figsize=(8, 4))

    ax.bar(x, flips)
    ax.set_xticks(x)
    ax.set_xticklabels(genes, rotation=45, ha="right")

    ax.set_ylabel("Flip index (0=stable, 1=highly mixed)")
    ax.set_ylim(0, max(flips) + 0.1)

    ax.set_title("CGCA – Context Flip Index per Gene")

    plt.tight_layout()

    out_path = os.path.join(OUT_DIR, "CGCA_flip_index_barplot.png")
    plt.savefig(out_path, dpi=300)
    plt.close()

    print(f"[SAVED] {out_path}")


if __name__ == "__main__":
    main()
