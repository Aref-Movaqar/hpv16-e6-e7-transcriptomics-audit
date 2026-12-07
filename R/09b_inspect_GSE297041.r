## ============================================================================
## R/09b_inspect_GSE297041.R
## Local-only inspection of the downloaded GSE297041 Seurat RDS object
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

out_txt <- file.path(OUT, "GSE297041_inspection.txt")
writeLines(paste("=== GSE297041 LOCAL RDS INSPECTION ===", Sys.time()), out_txt)
log_l <- function(...) {
  s <- paste0(..., collapse = "")
  cat(s, "\n")
  cat(s, "\n", file = out_txt, append = TRUE)
}

## 1. Locate RDS file in data/scRNA/
rds_name <- "GSE297041_CESC_18_scRNA_rmdoublet_0.2_cluster_ident_without_anchor.rds"
rds_path <- file.path(SC_DIR, rds_name)
if (!file.exists(rds_path)) {
  cand <- list.files(SC_DIR, pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE)
  if (length(cand) == 0) stop("No .rds file found in ", SC_DIR)
  rds_path <- cand[1]
}

fsize_mb <- file.info(rds_path)$size / (1024^2)
log_l("RDS file: ", basename(rds_path))
log_l(sprintf("File size on disk: %.1f MB (expected ~3137.8 MB)", fsize_mb))

## 2. Read object & check Seurat v4/v5 compatibility
log_l("Reading RDS object (may take 30-90 seconds)...")
obj <- readRDS(rds_path)
log_l("Object class: ", paste(class(obj), collapse = ", "))

if (inherits(obj, "Seurat")) {
  obj <- tryCatch(UpdateSeuratObject(obj), error = function(e) obj)
  log_l("Dimensions (genes x cells): ", paste(dim(obj), collapse = " x "))
  log_l("Assays: ", paste(Assays(obj), collapse = ", "), " | DefaultAssay: ", DefaultAssay(obj))
  
  ## Check layers / slots in default assay
  def_a <- DefaultAssay(obj)
  lyrs  <- tryCatch(Layers(obj[[def_a]]), error = function(e) slotNames(obj[[def_a]]))
  log_l("Layers/slots in ", def_a, ": ", paste(lyrs, collapse = ", "))
  log_l("Reductions: ", paste(Reductions(obj), collapse = ", "))

  log_l("\nActive Idents table:")
  for (ln in capture.output(print(table(Idents(obj))))) log_l("  ", ln)

  md <- obj@meta.data
  log_l("\nmeta.data columns (", ncol(md), "): ", paste(colnames(md), collapse = ", "))
  for (col in colnames(md)) {
    v <- md[[col]]
    if (is.character(v) || is.factor(v)) {
      uv <- length(unique(v))
      if (uv <= 40) {
        log_l(sprintf("\n  Column [%s] (%d unique):", col, uv))
        for (ln in capture.output(print(table(v, useNA = "ifany")))) log_l("    ", ln)
      } else {
        log_l(sprintf("  Column [%s]: %d unique character/factor values", col, uv))
      }
    }
  }

  ## Cross-tabulate sample/patient vs cell identity if obvious columns exist
  log_l("\nFirst 5 rows of meta.data:")
  for (ln in capture.output(print(head(md, 5)))) log_l("  ", ln)

  ## 3. Check exact gene coverage of our signatures
  genes_sc <- rownames(obj)
  s1_path  <- file.path(PROJ, "results", "07_revision", "Table_S1_signature_gene_lists.csv")
  if (file.exists(s1_path)) {
    s1 <- read.csv(s1_path, stringsAsFactors = FALSE)
    log_l("\n--- Signature gene coverage in GSE297041 ---")
    for (sg in unique(s1$signature)) {
      gs <- unique(s1$gene[s1$signature == sg])
      ov <- intersect(gs, genes_sc)
      miss <- setdiff(gs, genes_sc)
      log_l(sprintf("  %-24s : %3d / %3d present%s", sg, length(ov), length(gs),
                    if (length(miss) > 0 && length(miss) <= 8) paste0(" (missing: ", paste(miss, collapse = ", "), ")") else ""))
    }
  }

  ## 4. Check for viral transcripts & canonical lineage markers
  vh <- grep("HPV|E6|E7", genes_sc, ignore.case = TRUE, value = TRUE)
  log_l("\nViral gene matches in rownames: ", if (length(vh)) paste(head(vh, 25), collapse = ", ") else "NONE")

  lineage_mk <- c("EPCAM", "KRT19", "KRT5", "CDKN2A", "COL1A1", "DCN", "LUM", "FAP",
                  "PTPRC", "CD3D", "CD68", "CD79A", "PECAM1", "VWF", "MKI67")
  log_l("Canonical lineage markers present: ", paste(intersect(lineage_mk, genes_sc), collapse = ", "))
}

## Also dump full GEO series matrix sample table if present
sm_file <- file.path(SC_DIR, "GSE297041_series_matrix.txt.gz")
if (file.exists(sm_file)) {
  ml <- readLines(gzfile(sm_file), warn = FALSE)
  titles <- strsplit(sub("^!Sample_title\t", "", grep("^!Sample_title\t", ml, value = TRUE)[1]), "\t")[[1]]
  gsms   <- strsplit(sub("^!Sample_geo_accession\t", "", grep("^!Sample_geo_accession\t", ml, value = TRUE)[1]), "\t")[[1]]
  log_l("\n--- All 18 GEO Samples in GSE297041 ---")
  for (i in seq_along(gsms)) {
    log_l(sprintf("  %2d. %s : %s", i, gsub('"', '', gsms[i]), gsub('"', '', titles[i])))
  }
}

rm(obj); gc()
log_l("\nDone! Inspection written to: ", out_txt)