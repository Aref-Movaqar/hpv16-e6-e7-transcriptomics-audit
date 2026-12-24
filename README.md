# *In vitro* HPV16 E6 and E7 signatures are not inherently tumour-cell-specific readouts of viral activity in bulk tumours

[![R](https://img.shields.io/badge/R-4.4.1-276DC3?logo=r&logoColor=white)](https://www.r-project.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24942959.svg)](https://doi.org/10.5281/zenodo.24942959)

Reproducible analysis code, signature registries, session logs, supplementary tables, and figure-assembly scripts accompanying:

> **Aref Movaqar, Atieh Yaghoubi.** *In vitro HPV16 E6 and E7 signatures are not inherently tumour-cell-specific readouts of viral activity in bulk tumours*

## Overview

This repository implements an end-to-end, seven-dataset multi-scale transcriptomic audit of HPV16 E6 and E7 across primary human keratinocytes, isogenic pharmacological inhibition, immortalised keratinocytes, bulk human tumour cohorts, and single-cell cervical cancer biopsies:

| Layer | Dataset | System / Cohort | Primary Audit Role |
| :--- | :--- | :--- | :--- |
| **1. Primary perturbation** | `GSE235662` | Primary human keratinocytes (4 paired healthy donor blocks: pLXSN, E6, E7, E6E7) | Donor-paired E6/E7 separation, canonical markers, interaction precision (`C4`), gene-set audits |
| **2. Isogenic pharmacology** | `GSE308563` | SiHa WT, SiHa C51S (target-dead), RPE-1 + 5 µM KTI-240 vs. DMSO | Electrophile stress subtraction (`OnTarget = WT - C51S`) & directional E6 signature reversal |
| **3. Immortalised control audit** | `GSE228187` | HaCaT cells transduced with HPV16/HPV84 E5, E6, E7 vs. pLVX-puro | Empty-vector transduction confounding & correlation-aware testing (`camera`, `fry`) |
| **4. Bulk tumour detection** | `TCGA-HNSC` | Primary head & neck SCC (`n = 497`; 70 HPV+, 413 HPV−) | AUC/OR vs. expression- and proliferation-matched random nulls; RT negative control |
| **5. Bulk survival & viral-load audit** | `TCGA-CESC` | Primary cervical cancer (`n = 294`; 68 OS, 68 PFS, 51 DSS events) | Viral-load Spearman & proliferation-adjusted partial Spearman checks, 10,000-draw Monte Carlo matched nulls, `singscore` weighting, 70-model BH FDR, `e7_down` blocks |
| **6. External clinical cohort** | `GSE44001` | Surgical FIGO IA2–IIA cervical cancer (`n = 300`, 38 DFS events, WG-DASL) | External non-replication, 30-gene cross-platform coverage audit, Wald heterogeneity |
| **7. Single-cell & pseudobulk** | `GSE297041` | Primary cervical cancer scRNA-seq (81,420 raw / 69,585 QC cells, 18 biopsies, 10 patients) | 99.3% tumour-restricted viral UMIs, primary within-tumour `E7_UP` positive control, cellular origin of `e7_down`, patient-paired pseudobulk lineage inversion (paired *t* & exact Wilcoxon), longitudinal RT turnover |

## Repository Structure

```text
hpv16-e6-e7-transcriptomics-audit/
├── README.md
├── LICENSE
├── .gitignore
├── R/
│   ├── 00_install.R                    # Package installation & environment setup
│   ├── 00_common.R                     # Shared helpers, paths & plotting themes
│   ├── 01_GSE235662_core.R             # Donor-paired DE, PCA, canonical markers & C1–C5 contrasts
│   ├── 02_GSE308563_mirror.R           # KTI-240 OnTarget/Selectivity contrasts & E6 reversal mirror
│   ├── 03_sensitivity_and_rotation.R   # limma::treat, camera (0.01 vs NA), fry & mroast audits
│   ├── 03b_E6signature_igc_check.R     # Inter-gene correlation (VIF) & E6 signature sensitivity
│   ├── 03c_GSE228187_confound.R        # HaCaT empty-vector vs matched-E5 confounding audit
│   ├── 04_TCGA_validation.R            # TCGA-HNSC/CESC singscore projection & matched-null benchmarks
│   ├── 04b_CESC_E7_sensitivity.R       # TCGA-CESC survival, HPV/RT strata & immune adjustments
│   ├── 05_mechanism.R                  # Six a priori functional arms of E7
│   ├── 05b_e7down_dissection.R         # Three-block e7_down decomposition & CAF stroma adjustment
│   ├── 05c_GSE44001_validation.R       # External surgical cohort DFS validation & heterogeneity
│   ├── 06_figures.R                    # Assembly of Figures 1–5 (vector SVG & PDF masters)
│   ├── 07_revision_analyses.R          # Global BH FDR (70 models), PH diagnostics & registries
│   ├── 08_revision_sensitivity.R       # 10,000-draw Monte Carlo nulls, weighting, 30-gene & C4 MDE
│   ├── 09a_find_scRNA_datasets.r       # Systematic GEO query for cervical cancer scRNA-seq cohorts
│   ├── 09b_inspect_GSE297041.r         # Local Seurat RDS inspection & signature coverage check
│   ├── 09c_cluster_markers_and_hpv.r   # Canonical lineage marker & patient HPV genotype profiling
│   ├── 09d_scRNA_audit.R               # Unfiltered single-cell, pseudobulk, viral & RT audit
│   └── 09e_scRNA_qc_and_fig6.R         # Strict mitochondrial QC sensitivity audit & Figure 6 assembly
├── supplementary/
│   └── Supplementary_Tables_S1_to_S6.xlsx  # Complete registry (S1a–S1b, S2–S5, S6a–S6b)
├── results/
│   ├── 07_revision/                    # Master survival BH table & signature gene-list CSVs
│   ├── 08_revision_sensitivity/        # Sensitivity CSVs & summary log
│   ├── 09_scrna/                       # scRNA-seq QC, cellular-origin, pseudobulk, viral & RT CSVs
│   └── session/                        # R sessionInfo() logs for reproducibility
└── figures/
    ├── figure_1.svg ... figure_5.svg                # Editable vector masters (Figures 1–5)
    ├── figure_1.pdf ... figure_6.pdf                # Final publication-grade vector figures
    └── Figure_1_600dpi.png ... Figure_6_600dpi.png  # 600 DPI submission rasters (opaque white)
```

> **Note on script numbering and execution order:** Core bulk analyses run sequentially from `00` through `05c`, followed by revision and sensitivity audits (`07_revision_analyses.R` and `08_revision_sensitivity.R`). Script `06_figures.R` reads outputs from `01`–`05c`, `07`, and `08` to assemble Figures 1–5. Single-cell analyses run sequentially from `09a` through `09e` (with `09e_scRNA_qc_and_fig6.R` generating Figure 6).

## Figures

Figures 1–5 are assembled by `06_figures.R`; Figure 6 is assembled by `09e_scRNA_qc_and_fig6.R`. Every figure is maintained as a vector master (SVG/PDF for Figures 1–5; PDF for Figure 6) and exported for submission as a 600 DPI PNG on an opaque white background.

| Figure | Source script | Page size | Composition |
| :--- | :--- | :--- | :--- |
| 1 | `06_figures.R` | 188 × 155 mm | Panel A vector schematic; B–E data plots |
| 2 | `06_figures.R` | 184 × 132 mm | All panels (A–D) data plots |
| 3 | `06_figures.R` | 184 × 165 mm | Panel A vector schematic; B–D data plots |
| 4 | `06_figures.R` | 180 × 138 mm | All panels (A–B) data plots |
| 5 | `06_figures.R` | 182 × 238 mm | All panels (A–E) data plots |
| 6 | `09e_scRNA_qc_and_fig6.R` | 310 × 350 mm | All panels (A–F) data plots |

**Schematic panels.** `06_figures.R` emits labelled placeholder slots for the two schematic panels (1A, paired donor-block study design; 3A, factorial pharmacological design). These two panels are drawn directly in vector and spliced into the corresponding SVG masters, so they are the only elements in the figure set that are not regenerated by re-running the pipeline. Every other panel in every figure is produced directly from the analysis outputs in `results/`.

**Export settings.** Vector masters are written with `svglite` (editable SVG for Figures 1–5) and `cairo_pdf` (font-embedded PDF for Figures 1–6); the base `pdf()` device is avoided because it references non-embedded base-14 Helvetica glyphs, which many publishers reject at figure check and which can reflow italic gene symbols. Submission PNGs are rendered at 600 DPI on an opaque white background. Because Figure 6 is laid out on a wider 310 × 350 mm canvas, scaling it to a 180 mm journal column yields an effective print resolution above 1,000 DPI.

## Data Availability & Raw Data Download

Raw count matrices and large binary objects (such as the 3.1 GB `GSE297041` Seurat `.rds` file and `recount3` TCGA caches) are **not** stored in this GitHub repository due to file-size limits. All seven datasets are publicly available:

1. **GSE235662** — GEO (`GSE235662_diff_gene_expr_paired.txt.gz` and raw counts; Medda et al., *Cell Death Dis.* 2023; four independent healthy donors reported in Ghiani et al., *J Exp Clin Cancer Res.* 2026;45:40)
2. **GSE308563** — GEO (SiHa WT, SiHa C51S, RPE-1 KTI-240 RNA-seq; Rietz et al., *PNAS* 2026)
3. **GSE228187** — GEO (HaCaT HPV16/HPV84 E5/E6/E7 RNA-seq; Nasiri-Aghdam et al., *Int J Mol Sci.* 2023)
4. **TCGA-HNSC & TCGA-CESC** — Retrieved via Bioconductor `recount3`, PanCanAtlas `TCGA-CDR`, and published TCGA-CESC viral quantification (Panayiotou et al., *PLoS Pathog.* 2020)
5. **GSE44001** — GEO (`GPL14951`, Illumina WG-DASL v4; Lee et al., *Gynecol Oncol.* 2013)
6. **GSE297041** — GEO (`GSE297041_CESC_18_scRNA_rmdoublet_0.2_cluster_ident_without_anchor.rds`; Sandoval et al., *Cancer Res.* 2026;86(7):1639–1656; place in `data/scRNA/` before running `09b`–`09e`)

## Software Environment

All analyses were executed in **R 4.4.1** using seeded scripts (`set.seed(42)` where stochastic). Key packages include `limma` (3.62.2), `edgeR` (4.4.2), `survival` (3.6-4), `singscore`, `decoupleR` (2.12.0), `dorothea` (1.18.0), `Seurat` (5.5.0), `Matrix`, `ggplot2`, `patchwork`, and `svglite`. Complete package versions are archived in `results/session/`.

## Archival & Citation

This repository is permanently archived on Zenodo under DOI [10.5281/zenodo.24942959](https://doi.org/10.5281/zenodo.24942959) (release `v1.0.0`).

## License

This project is released under the [MIT License](LICENSE).
