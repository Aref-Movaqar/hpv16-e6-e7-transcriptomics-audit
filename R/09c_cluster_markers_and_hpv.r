## ============================================================================
## R/09c_cluster_markers_and_hpv.R
## Profile canonical lineage markers across clusters 0-24 and HPV transcripts
## across the 10 patients in GSE297041 to establish transparent cell-type labels
## ============================================================================

setwd("D:/medical virology/HPV-transcriptomics/hpv-reanalysis")
PROJ   <- getwd()
SC_DIR <- file.path(PROJ, "data", "scRNA")
OUT    <- file.path(PROJ, "results", "09_scrna")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
})

out_txt <- file.path(OUT, "01_cluster_and_hpv_profile.txt")
writeLines(paste("=== GSE297041 CLUSTER MARKERS & PATIENT HPV PROFILE ===", Sys.time()), out_txt)
log_l <- function(...) {
  s <- paste0(..., collapse = "")
  cat(s, "\n")
  cat(s, "\n", file = out_txt, append = TRUE)
}
log_tbl <- function(df, title = NULL) {
  if (!is.null(title)) log_l("\n--- ", title, " ---")
  for (ln in capture.output(print(df, row.names = FALSE, width = 160))) log_l(ln)
}

## 1. Load RDS
rds_path <- file.path(SC_DIR, "GSE297041_CESC_18_scRNA_rmdoublet_0.2_cluster_ident_without_anchor.rds")
log_l("Loading RDS...")
obj <- readRDS(rds_path)
obj <- tryCatch(UpdateSeuratObject(obj), error = function(e) obj)

## Helper to safely extract sparse matrix from Seurat v4 or v5
get_mat <- function(se, assay, layer_name) {
  tryCatch(
    GetAssayData(se, assay = assay, layer = layer_name),
    error = function(e) GetAssayData(se, assay = assay, slot = layer_name)
  )
}

## Inspect RNA assay vs SCT assay
rna_counts <- get_mat(obj, "RNA", "counts")
sct_data   <- get_mat(obj, "SCT", "data")
log_l(sprintf("RNA counts dim: %d x %d (class: %s)", nrow(rna_counts), ncol(rna_counts), class(rna_counts)[1]))
log_l(sprintf("SCT data   dim: %d x %d (class: %s)", nrow(sct_data), ncol(sct_data), class(sct_data)[1]))

## 2. Find ALL viral genes in RNA and SCT
hpv_rna <- grep("^HPV", rownames(rna_counts), ignore.case = TRUE, value = TRUE)
hpv_sct <- grep("^HPV", rownames(sct_data),   ignore.case = TRUE, value = TRUE)
log_l("\nAll ^HPV genes in RNA (", length(hpv_rna), "): ", paste(hpv_rna, collapse = ", "))
log_l("All ^HPV genes in SCT (", length(hpv_sct), "): ", paste(hpv_sct, collapse = ", "))

## 3. Patient-level HPV transcript summary (from RNA raw counts)
md <- obj@meta.data
cases <- sort(unique(as.character(md$caseID)))

if (length(hpv_rna) > 0) {
  hpv_mat <- rna_counts[hpv_rna, , drop = FALSE]
  pat_rows <- lapply(cases, function(cs) {
    idx <- which(md$caseID == cs)
    sub_m <- hpv_mat[, idx, drop = FALSE]
    tot_umi <- Matrix::rowSums(sub_m)
    pct_pos <- round(100 * Matrix::rowMeans(sub_m > 0), 2)
    df_r <- data.frame(caseID = cs, n_cells = length(idx), stringsAsFactors = FALSE)
    for (g in hpv_rna) {
      df_r[[paste0(g, "_UMI")]] <- as.integer(tot_umi[g])
    }
    df_r
  })
  pat_hpv <- do.call(rbind, pat_rows)
  write.csv(pat_hpv, file.path(OUT, "01a_patient_hpv_umi.csv"), row.names = FALSE)
  log_tbl(pat_hpv, "Patient-level total viral UMI counts (RNA assay)")

  ## Also % cells expressing HPV16-E6, HPV16-E7, HPV18-E6, HPV18-E7, HPV45
  key_hpv <- intersect(c("HPV16-E6", "HPV16-E7", "HPV18-E6", "HPV18-E7", "HPV45"), hpv_rna)
  if (length(key_hpv) > 0) {
    pat_pct <- do.call(rbind, lapply(cases, function(cs) {
      idx <- which(md$caseID == cs)
      sub_m <- hpv_mat[key_hpv, idx, drop = FALSE]
      df_r <- data.frame(caseID = cs, n_cells = length(idx),
                         samples = paste(sort(unique(md$category[idx])), collapse = ","),
                         stringsAsFactors = FALSE)
      for (g in key_hpv) df_r[[paste0(g, "_pct")]] <- round(100 * mean(sub_m[g, ] > 0), 1)
      df_r
    }))
    log_tbl(pat_pct, "Patient-level % cells expressing key HPV transcripts")
  }
}

## 4. Cluster-level canonical marker profiling (clusters 0..24)
## Use log-normalised RNA expression (log1p(CP10K)) for uniform coverage across all genes
lib_rna <- Matrix::colSums(rna_counts)
norm_scale <- 1e4 / pmax(lib_rna, 1)

markers <- c(
  ## Epithelial / Malignant / Cycling
  "EPCAM", "KRT19", "KRT5", "CDKN2A", "MKI67",
  ## Fibroblast / CAF
  "COL1A1", "DCN", "LUM", "FAP",
  ## Mural / Pericyte / SMC
  "RGS5", "ACTA2", "MYH11",
  ## Endothelial
  "PECAM1", "VWF", "PLVAP",
  ## T / NK
  "PTPRC", "CD3D", "CD8A", "NKG7",
  ## B / Plasma
  "CD79A", "MS4A1", "MZB1",
  ## Myeloid / Mast
  "CD68", "LYZ", "C1QA", "TPSAB1",
  ## Viral
  intersect(c("HPV16-E6", "HPV16-E7", "HPV18-E6", "HPV18-E7"), hpv_rna)
)
markers <- intersect(markers, rownames(rna_counts))

sub_mk <- rna_counts[markers, , drop = FALSE]
## Multiply columns by norm_scale and log1p
sub_norm <- sub_mk %*% Matrix::Diagonal(x = norm_scale)
sub_norm@x <- log1p(sub_norm@x)

clusters <- sort(unique(as.integer(as.character(md$seurat_clusters))))
cl_mean <- do.call(rbind, lapply(clusters, function(cl) {
  idx <- which(as.integer(as.character(md$seurat_clusters)) == cl)
  m_vals <- Matrix::rowMeans(sub_norm[, idx, drop = FALSE])
  p_vals <- Matrix::rowMeans(sub_mk[, idx, drop = FALSE] > 0)
  ## Top 3 markers by mean expression
  top3 <- paste(head(names(sort(m_vals, decreasing = TRUE)), 4), collapse = ", ")
  df_c <- data.frame(
    cluster = cl,
    n_cells = length(idx),
    n_patients = length(unique(md$caseID[idx])),
    pct_preRT = round(100 * mean(md$category[idx] == "preRT"), 1),
    top_markers = top3,
    stringsAsFactors = FALSE
  )
  for (g in markers) df_c[[g]] <- round(m_vals[g], 2)
  df_c
}))

write.csv(cl_mean, file.path(OUT, "01b_cluster_canonical_markers.csv"), row.names = FALSE)

## Print readable blocks of columns so nothing wraps awkwardly
log_tbl(cl_mean[, c("cluster", "n_cells", "n_patients", "pct_preRT", "top_markers")],
        "Cluster overview & top canonical markers")
log_tbl(cl_mean[, intersect(c("cluster", "EPCAM", "KRT19", "KRT5", "CDKN2A", "MKI67",
                              "HPV16-E6", "HPV16-E7", "HPV18-E6", "HPV18-E7"), colnames(cl_mean))],
        "Cluster means: Epithelial / Malignant / Cycling / Viral")
log_tbl(cl_mean[, intersect(c("cluster", "COL1A1", "DCN", "LUM", "FAP",
                              "RGS5", "ACTA2", "MYH11", "PECAM1", "VWF", "PLVAP"), colnames(cl_mean))],
        "Cluster means: Fibroblast / Mural / Endothelial")
log_tbl(cl_mean[, intersect(c("cluster", "PTPRC", "CD3D", "CD8A", "NKG7",
                              "CD79A", "MS4A1", "MZB1", "CD68", "LYZ", "C1QA", "TPSAB1"), colnames(cl_mean))],
        "Cluster means: Immune (T/NK, B/Plasma, Myeloid, Mast)")

rm(obj, rna_counts, sct_data); gc()
log_l("\nDone! Profile written to: ", out_txt)