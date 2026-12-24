# In vitro HPV16 E6 and E7 signatures are not inherently tumour-cell-specific readouts of viral activity in bulk tumours

[![R](https://img.shields.io/badge/R-4.4.1-276DC3?logo=r&logoColor=white)](https://www.r-project.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24942959.svg)](https://doi.org/10.5281/zenodo.24942959)

Reproducible analysis code, signature registries, session logs, supplementary tables, and figure-assembly scripts accompanying:

> **Aref Movaqar.** *Separable in vitro, Confounded in Bulk: A Multi-Layer Transcriptomic Audit of HPV16 E6 and E7.*

## Overview

This repository implements an end-to-end, seven-dataset multi-scale transcriptomic audit of HPV16 E6 and E7 across primary human keratinocytes, isogenic pharmacological inhibition, immortalised keratinocytes, bulk human tumour cohorts, and single-cell cervical cancer biopsies:

| Layer | Dataset | System / Cohort | Primary Audit Role |
| :--- | :--- | :--- | :--- |
| **1. Primary perturbation** | `GSE235662` | Primary human keratinocytes (4 paired donors: pLXSN, E6, E7, E6E7) | Donor-paired E6/E7 separation, canonical markers, interaction precision (`C4`), gene-set audits |
| **2. Isogenic pharmacology** | `GSE308563` | SiHa WT, SiHa C51S (target-dead), RPE-1 + 5 µM KTI-240 vs. DMSO | Electrophile stress subtraction (`OnTarget = WT - C51S`) & directional E6 signature reversal |
| **3. Immortalised control audit** | `GSE228187` | HaCaT cells transduced with HPV16/HPV84 E5, E6, E7 vs. pLVX-puro | Empty-vector transduction confounding & correlation-aware testing (`camera`, `fry`) |
| **4. Bulk tumour detection** | `TCGA-HNSC` | Primary head & neck SCC (`n = 497`; 70 HPV+, 413 HPV−) | AUC/OR vs. expression- and proliferation-matched random nulls; RT negative control |
| **5. Bulk survival dissection** | `TCGA-CESC` | Primary cervical cancer (`n = 294`; 68 OS, 68 PFS, 51 DSS events) | 10,000-draw Monte Carlo matched nulls, `singscore` weighting, 70-model BH FDR, `e7_down` blocks |
| **6. External clinical cohort** | `GSE44001` | Surgical FIGO IA2–IIA cervical cancer (`n = 300`, 38 DFS events, WG-DASL) | External non-replication, 30-gene cross-platform coverage audit, Wald heterogeneity |
| **7. Single-cell & pseudobulk** | `GSE297041` | Primary cervical cancer scRNA-seq (81,420 raw / 69,585 QC cells, 18 biopsies, 10 patients) | 99.3% tumour-restricted viral UMIs, cellular origin of `e7_down`, patient-paired pseudobulk lineage inversion, longitudinal RT turnover |

## Repository Structure

```text
hpv16-e6-e7-transcriptomics-audit/
├── README.md
├── LICENSE
├── .gitignore
├── R/
│   ├── 01_... to 05_...            # Core bulk DE, gene-set, pharmacological, HNSC & CESC pipelines
│   ├── 06_figures.R                # Assembly of Figures 1–5 (vector PDF & 300 DPI PNG)
│   ├── 07_revision.R               # Revision checks: BH global FDR, PH diagnostics, GSE44001
│   ├── 08_revision_sensitivity.R   # 10,000-draw Monte Carlo nulls, singscore weighting, 30-gene check, C4 MDE
│   ├── 09a_find_scRNA_datasets.R   # Systematic GEO query for cervical cancer scRNA-seq cohorts
│   ├── 09b_inspect_GSE297041.R     # Local Seurat RDS inspection & signature coverage verification
│   ├── 09c_cluster_markers_and_hpv.R # Canonical lineage marker & patient HPV genotype profiling
│   ├── 09d_scRNA_audit.R           # Unfiltered single-cell, pseudobulk, viral tracking & longitudinal RT audit
│   └── 09e_scRNA_qc_and_fig6.R     # Strict mitochondrial QC sensitivity audit & Figure 6 assembly
├── supplementary/
│   └── Supplementary_Tables_S1_to_S6.xlsx  # Complete registry (S1a–S1b, S2–S5, S6a–S6b)
├── results/
│   ├── 07_revision/                # Master survival BH table & signature gene-list CSV
│   ├── 08_revision_sensitivity/    # Sensitivity CSVs & summary log
│   ├── 09_scrna/                   # scRNA-seq QC, cellular-origin, pseudobulk, viral & RT CSVs + logs
│   └── session/                    # R sessionInfo() logs for reproducibility
└── figures/
    ├── figure_1.pdf ... figure_6.pdf  # Final publication-grade vector figures
```

> **Note on script numbering and execution order:** Core bulk analyses run sequentially from `01` through `05`, followed by revision and sensitivity audits (`07` and `08`). Script `06_figures.R` reads outputs from `01`–`05`, `07`, and `08` to assemble Figures 1–5. Single-cell analyses run sequentially from `09a` through `09e` (with `09e_scRNA_qc_and_fig6.R` generating Figure 6).

## Data Availability & Raw Data Download

Raw count matrices and large binary objects (such as the 3.1 GB `GSE297041` Seurat `.rds` file and recount3 TCGA caches) are **not** stored in this GitHub repository due to file-size limits. All seven datasets are publicly available:

1. **GSE235662** — GEO (`GSE235662_diff_gene_expr_paired.txt.gz` and raw counts)
2. **GSE308563** — GEO (SiHa WT, SiHa C51S, RPE-1 KTI-240 RNA-seq)
3. **GSE228187** — GEO (HaCaT HPV16/HPV84 E5/E6/E7 RNA-seq)
4. **TCGA-HNSC & TCGA-CESC** — Retrieved via Bioconductor `recount3` and PanCanAtlas `TCGA-CDR`
5. **GSE44001** — GEO (`GPL14951`, Illumina WG-DASL v4)
6. **GSE297041** — GEO (`GSE297041_CESC_18_scRNA_rmdoublet_0.2_cluster_ident_without_anchor.rds`, place in `data/scRNA/` before running `09b`–`09e`)

## Software Environment

All analyses were executed in **R 4.4.1** using seeded scripts (`set.seed(42)` where stochastic). Key packages include `limma` (3.62.2), `edgeR` (4.4.2), `survival` (3.6-4), `singscore`, `decoupleR` (2.12.0), `dorothea` (1.18.0), `Seurat` (5.5.0), `Matrix`, `ggplot2`, `patchwork`, and `svglite`. Complete package versions are archived in `results/session/`.

## Archival & Citation

This repository is permanently archived on Zenodo under DOI [10.5281/zenodo.24942959](https://doi.org/10.5281/zenodo.24942959) (release `v1.0.0`).

## License

This project is released under the [MIT License](LICENSE).
