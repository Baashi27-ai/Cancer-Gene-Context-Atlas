# Cancer Gene Context Atlas (CGCA)

* title:* Canonical Cancer Gene Context Atlas  
*Scope (this release):* 14 canonical cancer genes × 4 TCGA cancers (BRCA, LUAD, LUSC, COAD)

This repository contains the analysis code, summary tables, and figures for a pilot *Cancer Gene Context Atlas* built around a small, curated panel of canonical cancer genes.  
For each gene, we systematically tested how its *tumor expression* relates to *overall survival* across multiple cancers and *clinical contexts* (stage, age, histology).

> 🧪 *Key idea:* Many “canonical oncogenes” and “tumor suppressors” are not uniformly oncogenic or protective across all tumors and contexts.  
> CGCA quantifies and visualizes this *context dependence*.



## 📈 Quick Stats (This Pilot)

- **Genes analyzed**: 14 (9 oncogenes, 5 tumor suppressors)
- **Cancers**: 4 (BRCA, LUAD, LUSC, COAD)
- **Clinical contexts**: Age, Stage, Histology
- **Significant context hits**: 19 (p < 0.05)
- **Context-dependent genes**: 6/14 (36%)
- **Strongest effect**: CDKN2A in young COAD (HR=2.00)
- **Most paradoxical**: BRCA1 (tumor suppressor acting as oncogene in LUAD)

---

## 1. Gene panel and cancers

### Canonical gene panel (14 genes)

- Oncogenes: *AKT1, BRAF, CCND1, EGFR, ERBB2, KRAS, MTOR, MYC, PIK3CA*
- Tumor suppressors: *BRCA1, BRCA2, CDKN2A, PTEN, TP53*

Defined in: 01_config/gene_panel.tsv

### Cancers (TCGA cohorts)

- *BRCA* – Breast invasive carcinoma  
- *LUAD* – Lung adenocarcinoma  
- *LUSC* – Lung squamous cell carcinoma  
- *COAD* – Colon adenocarcinoma  

Each cancer uses matched *tumor expression (TPM)* and *overall survival* from TCGA (via UCSC Xena / GDC-style matrices, stored locally and not included in this repo).

---

## 2. What this atlas computes

For each *gene × cancer*:

1. Fit a Cox proportional hazards model:
   - Surv(OS.time, OS) ~ log(TPM expression)
2. Classify behavior:
   - *ONCOGENIC: HR > 1.1 and *p < 0.05  
   - *PROTECTIVE: HR < 0.9 and *p < 0.05  
   - *NEUTRAL*: otherwise  
3. Aggregate across cancers:
   - CONSISTENT_ONCOGENE: oncogenic in all cancers with valid data  
   - CONSISTENT_NEUTRAL: neutral in all cancers  
   - CONTEXT_DEPENDENT: mix of labels across cancers  

Saved in:
- 06_results/CGCA_behavior_labels.tsv
- 06_results/CGCA_gene_behavior_summary.tsv

---

## 3. Context-aware behavior

For each *gene × cancer × context*, we re-fit Cox models in subgroups:

*Contexts:*

- stage_group: EARLY / LATE / UNKNOWN  
- age_group: YOUNG / OLD (median split)  
- histology_group: DUCTAL / LOBULAR / OTHER / UNKNOWN (where applicable)

Each subgroup is labelled:

- ONCOGENIC / PROTECTIVE / NEUTRAL  
- RARE (if too few samples; default < 50 tumor samples)

Outputs:

- Per-cancer context file, e.g.  
  05_behavior_calls/per_cancer/BRCA_gene_behavior_cox_context.tsv  
- Significant context hits across all cancers:  
  06_results/CGCA_context_hits.tsv  
- Ranked by |log(HR)| (effect size):  
  06_results/CGCA_context_hits_ranked.tsv  

There is also a gene-level summary of how often each gene shows significant context-dependent effects:

- 06_results/CGCA_context_gene_summary.tsv

---

## 4. Flip index and novelty scoring

To quantify *context dependence* across cancers, we define a *flip index*:

- For each gene, among cancers with a defined non-RARE behavior:
  - flip_index = (# cancers not matching the majority label) / (n_cancers_with_label)

Example:  
- KRAS: ONCOGENIC in 2 cancers, NEUTRAL in 2 cancers → flip_index = 2/4 = 0.5

Stored in:

- 06_results/CGCA_gene_flip_index.tsv

We also compute a *novelty score* that highlights paradoxical behavior relative to canonical roles (oncogene vs TSG), combining:

- flip index
- number of significant context hits
- “paradoxical” patterns (e.g., tumor suppressor behaving oncogenic)

Ranked table:

- 06_results/CGCA_novelty_ranked.tsv

---

## 5. Highlighted findings (current pilot)

Some examples from this 14-gene × 4-cancer atlas:

- *BRCA1 & BRCA2 (tumor suppressors)*  
  - Overall: often neutral at the bulk level  
  - *LUAD: clear **oncogenic-like* association (high expression → worse OS)  
  - Multiple significant context hits → high *novelty score*.

- *CDKN2A (tumor suppressor)*  
  - *COAD, age_group = YOUNG: strong oncogenic-like hazard (HR ≈ 2.0, *p ~ 0.008)  
  - Early-stage and histology-specific effects also present.

- *KRAS (canonical oncogene)*  
  - As expected, *ONCOGENIC* in BRCA and LUAD overall.  
  - Also shows strong context hits in LUAD (OLD, EARLY, OTHER histology) and ductal BRCA.  
  - Classified as *CONTEXT_DEPENDENT* (flip_index = 0.5).

- *TP53 (tumor suppressor)*  
  - Mostly neutral in this expression-based hazard framework.  
  - One protective hit in early-stage COAD.

The atlas is designed to be extended to *larger gene sets and more cancers* in future versions (e.g., ~600 genes × 31 cancers).

---



## 🚨 Clinical Implications

### **Immediate Actionable Findings:**

1. **CDKN2A in Young Colorectal Cancer**
   - HR = 2.00, p = 0.0084
   - **Action**: Young CRC patients (<50) should be tested for CDKN2A expression
   - **Impact**: Identifies highest-risk subgroup for intensive monitoring

2. **PIK3CA in Young/Ductal Breast Cancer**
   - Young BRCA: HR = 1.50, p = 0.0071
   - Ductal BRCA: HR = 1.44, p = 0.00096
   - **Action**: PI3K inhibitor trials should stratify by age and histology
   - **Impact**: Could improve PI3K inhibitor success rates

3. **BRCA1/2 in Lung Adenocarcinoma**
   - BRCA1 in old LUAD: HR = 1.19, p = 0.0074
   - **Implication**: PARP inhibitors may harm BRCA1-high lung cancer patients
   - **Action**: Test BRCA1 expression in LUAD before PARP inhibitor use

### **Therapeutic Strategy:**
- **Context-aware biomarker testing**: Not "Does gene matter?" but "When does gene matter?"
- **Precision trial design**: Stratify by age, stage, histology
- **Drug repurposing**: CDK4/6 inhibitors for CDKN2A-high young CRC

## 6. Repository structure

```text
01_config/
  gene_panel.tsv                 # Canonical gene list and annotations

05_behavior_calls/
  per_cancer/
    BRCA_gene_behavior_cox.tsv           # Per-gene Cox results (BRCA)
    LUAD_gene_behavior_cox.tsv
    LUSC_gene_behavior_cox.tsv
    COAD_gene_behavior_cox.tsv
    BRCA_gene_behavior_cox_context.tsv   # Context-stratified Cox (BRCA)
    LUAD_gene_behavior_cox_context.tsv
    LUSC_gene_behavior_cox_context.tsv
    COAD_gene_behavior_cox_context.tsv

06_results/
  CGCA_behavior_labels.tsv              # ONCOGENIC/PROTECTIVE/NEUTRAL per gene×cancer
  CGCA_gene_behavior_summary.tsv        # Per-gene summary across cancers
  CGCA_gene_flip_index.tsv              # Flip index and behavior class
  CGCA_context_hits.tsv                 # Significant context-specific hits
  CGCA_context_hits_ranked.tsv          # Same, sorted by |log(HR)|
  CGCA_context_gene_summary.tsv         # Per-gene context hit summary
  CGCA_novelty_ranked.tsv               # Novelty ranking for canonical genes

07_figures/
  cgca_summary/
    cgca_flip_index_bar.png             # Flip index bar plot
    cgca_context_hits_per_gene.png      # Context hits per gene
    cgca_behavior_heatmap.png           # Gene × cancer label heatmap

08_scripts/
  25_build_per_cancer_tumor_tables.py   # Build per-cancer expression/survival tables
  80_run_gene_behavior_cox_panel.py     # Panel-level Cox analysis
  90_build_behavior_matrices.py         # Label & score matrices
  92_batch_gene_behavior_cox_context.py # Context-stratified Cox runs
  94_extract_context_hits.py            # Extract significant context hits
  96_plot_km_for_top_context_hits.py    # KM plots for selected hits
  98_cgca_final_consolidation.py        # Final consolidation, plots, report
  utils_*                               # Helper functions (I/O, labeling, etc.)



> 🔒 Note: Raw TCGA expression and survival matrices (02_data_raw, 03_data_processed, etc.) are intentionally excluded from this repository because of file size and access constraints. They can be regenerated or downloaded following public TCGA/Xena instructions.




---

7. Reproducing the analysis (outline)

1. Set up a conda environment (example):

conda create -n cgca python=3.10 pandas lifelines matplotlib seaborn tabulate
conda activate cgca


2. Download TCGA expression and survival data (TPM + OS) for the desired cancers from UCSC Xena / GDC and place them under:

02_data_raw/pancancer/
03_data_processed/<CANCER>/


3. Run scripts in order (pilot workflow):

# Build per-cancer tumor tables (expression + survival, tumor-only)
python 08_scripts/25_build_per_cancer_tumor_tables.py

# Panel-level Cox hazard for 14 genes × cancers
python 08_scripts/80_run_gene_behavior_cox_panel.py

# Build behavior matrices and gene-level summaries
python 08_scripts/90_build_behavior_matrices.py

# Context-stratified Cox models
python 08_scripts/92_batch_gene_behavior_cox_context.py

# Extract and rank context hits, compute flip index, novelty scores
python 08_scripts/94_extract_context_hits.py
python 08_scripts/98_cgca_final_consolidation.py


4. Figures and tables will be written to:

05_behavior_calls/
06_results/
07_figures/




---

8. Future directions

Scale from 14 canonical genes → hundreds of cancer genes

Extend from 4 cancers → full TCGA pan-cancer cohort set

Integrate mutation, copy number, and pathway context (beyond expression-only)

Provide an interactive web viewer / atlas for browsing gene–context–cancer triplets.



---

9. Contact

Author: Bhaskararao Ch (Baashi)
Mail ID : bhaskarch.1602@gmail.com
GitHub: @Baashi27-ai

If you use or build upon this atlas, please consider citing this repository or reaching out for collaboration.

---
