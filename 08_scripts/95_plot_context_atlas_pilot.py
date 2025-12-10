import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
import os

BASE = "/mnt/d/Cancer Gene Context Atlas"
outdir = f"{BASE}/07_plots"
os.makedirs(outdir, exist_ok=True)

# ------------ Load files ------------
labels_path = f"{BASE}/06_results/CGCA_behavior_labels.tsv"
ranked_hits_path = f"{BASE}/06_results/CGCA_context_hits_ranked.tsv"

df_labels = pd.read_csv(labels_path, sep="\t")
df_ranked = pd.read_csv(ranked_hits_path, sep="\t")

# ------------ Build Heatmap Matrix ------------
df_heat = df_labels.copy()
cancers = [c for c in df_heat.columns if c not in ["gene_symbol","ensembl_id"]]

def map_label(x):
    if x == "ONCOGENIC": return  1
    if x == "PROTECTIVE": return -1
    return 0

heatmap_data = df_heat.set_index("gene_symbol")[cancers].applymap(map_label)

plt.figure(figsize=(10,6))
sns.heatmap(
    heatmap_data,
    cmap="coolwarm",
    center=0,
    annot=True,
    fmt="d",
    linewidths=.5,
    cbar_kws={"label": "Context Behavior"}
)
plt.title("CGCA Pilot Heatmap: 14 Genes × 4 Cancers")
plt.tight_layout()
plt.savefig(f"{outdir}/CGCA_pilot_heatmap.png", dpi=300)
plt.close()

# ------------ Ranked Hits Barplot ------------
df_plot = df_ranked.copy()
df_plot["direction"] = df_plot["label"].map(lambda x: "oncogenic" if x=="ONCOGENIC" else "protective")
df_plot["color"] = df_plot["direction"].map({"oncogenic":"red", "protective":"blue"})

plt.figure(figsize=(12,8))
sns.barplot(
    data=df_plot,
    y="gene_symbol",
    x="log_hr_abs",
    hue="cancer",
    dodge=False
)
plt.xlabel("log|HR| (effect size)")
plt.title("Top Context Hits (Pilot 14 Genes × 4 Cancers)")
plt.tight_layout()
plt.savefig(f"{outdir}/CGCA_pilot_top_hits_barplot.png", dpi=300)
plt.close()

print("=== Phase 14 Visuals Saved ===")
print(f"Heatmap: {outdir}/CGCA_pilot_heatmap.png")
print(f"Top Hits Plot: {outdir}/CGCA_pilot_top_hits_barplot.png")
