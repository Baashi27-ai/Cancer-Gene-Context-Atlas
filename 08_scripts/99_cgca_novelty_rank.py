#!/usr/bin/env python

"""
99_cgca_novelty_rank.py

Phase 13 – Ground-Shaking Novelty Extraction

Takes CGCA summary tables and:
- Annotates canonical roles (oncogene vs tumor suppressor vs ambiguous)
- Finds contexts where behavior contradicts that canonical role
- Combines with flip_index to compute a "novelty_score"
- Outputs a ranked table of paradoxical / context-dependent genes

Outputs:
  06_results/CGCA_novelty_rank.tsv
"""

import pandas as pd
import numpy as np
from pathlib import Path

BASE = Path("/mnt/d/Cancer Gene Context Atlas")
RES = BASE / "06_results"

PATH_BEHAVIOR_SUMMARY = RES / "CGCA_gene_behavior_summary.tsv"
PATH_FLIP_INDEX       = RES / "CGCA_gene_flip_index.tsv"
PATH_CONTEXT_HITS     = RES / "CGCA_context_hits.tsv"
OUT_PATH              = RES / "CGCA_novelty_rank.tsv"


def load_tables():
    print("[LOAD]", PATH_BEHAVIOR_SUMMARY)
    df_sum = pd.read_csv(PATH_BEHAVIOR_SUMMARY, sep="\t")

    print("[LOAD]", PATH_FLIP_INDEX)
    df_flip = pd.read_csv(PATH_FLIP_INDEX, sep="\t")

    print("[LOAD]", PATH_CONTEXT_HITS)
    df_ctx = pd.read_csv(PATH_CONTEXT_HITS, sep="\t")

    return df_sum, df_flip, df_ctx


def build_canonical_roles():
    """
    Rough canonical roles based on general cancer biology.
    This is intentionally simple and transparent.
    """

    # "oncogene"  -> expected: ONCOGENIC or NEUTRAL; PROTECTIVE is paradox
    # "tsg"       -> expected: PROTECTIVE or NEUTRAL; ONCOGENIC is paradox
    # "ambiguous" -> both directions plausible; only extreme flips will matter
    canonical = {
        "KRAS":  "oncogene",
        "BRAF":  "oncogene",
        "PIK3CA": "oncogene",
        "MYC":   "oncogene",
        "EGFR":  "oncogene",
        "ERBB2": "oncogene",
        "CCND1": "oncogene",
        "AKT1":  "oncogene",
        "MTOR":  "oncogene",

        "TP53":  "tsg",
        "CDKN2A": "tsg",
        "PTEN":  "tsg",
        "BRCA1": "tsg",
        "BRCA2": "tsg",
    }
    return canonical


def classify_context_paradox(row, canonical_role):
    """
    Given one context hit row and canonical role, decide if it is paradoxical.
    Returns: (is_unexpected, unexpected_type)
      unexpected_type in {"oncogenic", "protective", None}
    """

    label = row["label"]  # ONCOGENIC / PROTECTIVE
    if canonical_role == "oncogene":
        if label == "PROTECTIVE":
            return True, "protective"
        else:
            return False, None
    elif canonical_role == "tsg":
        if label == "ONCOGENIC":
            return True, "oncogenic"
        else:
            return False, None
    else:
        # ambiguous – don't treat any single direction as paradox by default
        return False, None


def compute_novelty(df_flip, df_ctx):
    canonical = build_canonical_roles()

    records = []
    for _, row in df_flip.iterrows():
        gene = row["gene_symbol"]
        ens  = row["ensembl_id"]
        canon = canonical.get(gene, "ambiguous")

        sub = df_ctx[df_ctx["gene_symbol"] == gene].copy()
        n_ctx_total = len(sub)

        n_unexp_onc = 0
        n_unexp_prot = 0
        cancers_unexp = set()

        for _, r in sub.iterrows():
            is_unexp, utype = classify_context_paradox(r, canon)
            if not is_unexp:
                continue
            cancers_unexp.add(r["cancer"])
            if utype == "oncogenic":
                n_unexp_onc += 1
            elif utype == "protective":
                n_unexp_prot += 1

        n_cancers_unexp = len(cancers_unexp)

        flip_index = float(row.get("flip_index", 0.0))

        # Simple transparent novelty score:
        #   flip_index (0–1) +
        #   0.6 * (# paradoxical contexts) +
        #   0.3 * (# distinct cancers with paradox)
        n_paradox = n_unexp_onc + n_unexp_prot
        novelty_score = (
            flip_index
            + 0.6 * n_paradox
            + 0.3 * n_cancers_unexp
        )

        records.append(
            dict(
                gene_symbol=gene,
                ensembl_id=ens,
                canonical_role=canon,
                n_context_hits=n_ctx_total,
                n_unexpected_paradox=n_paradox,
                n_unexpected_oncogenic=n_unexp_onc,
                n_unexpected_protective=n_unexp_prot,
                n_cancers_with_paradox=n_cancers_unexp,
                flip_index=flip_index,
                novelty_score=novelty_score,
            )
        )

    df = pd.DataFrame.from_records(records)
    df = df.sort_values("novelty_score", ascending=False).reset_index(drop=True)
    df["novelty_rank"] = df.index + 1
    return df


def main():
    df_sum, df_flip, df_ctx = load_tables()

    df_nov = compute_novelty(df_flip, df_ctx)

    # Add simple high-level behavior class from summary (CONSISTENT_ONCOGENE, CONTEXT_DEPENDENT, etc.)
    df_sum_small = df_sum[["gene_symbol", "class"]].rename(columns={"class": "overall_behavior_class"})
    df_nov = df_nov.merge(df_sum_small, on="gene_symbol", how="left")

    # Reorder columns nicely
    cols = [
        "novelty_rank",
        "gene_symbol",
        "ensembl_id",
        "canonical_role",
        "overall_behavior_class",
        "flip_index",
        "n_context_hits",
        "n_unexpected_paradox",
        "n_unexpected_oncogenic",
        "n_unexpected_protective",
        "n_cancers_with_paradox",
        "novelty_score",
    ]
    df_nov = df_nov[cols]

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    df_nov.to_csv(OUT_PATH, sep="\t", index=False)
    print(f"[SAVE] {OUT_PATH}  shape={df_nov.shape}")

    print("\n[TOP NOVEL CANDIDATES]")
    print(df_nov.head(10).to_string(index=False))


if __name__ == "__main__":
    main()
