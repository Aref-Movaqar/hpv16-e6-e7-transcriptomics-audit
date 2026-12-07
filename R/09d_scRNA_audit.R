## ============================================================================
## R/09d_scRNA_audit.R
## Comprehensive single-cell & patient-paired pseudobulk audit of HPV16 E6/E7
## signatures and e7_down blocks in human cervical cancer (GSE297041;
## 81,420 cells, 18 samples, 10 patients: pre-RT and on-RT).
##
## Uses only already-installed packages: Matrix, Seurat, edgeR, limma.
## Writes all tables & summary log to results/09_scrna/
## ============================================================================

setwd("D:/medical virology/HPV-transcriptomics/hpv-reanalysis")
PROJ   <- getwd()
SC_DIR <- file.path(PROJ, "data", "scRNA")
RES    <- file.path(PROJ, "results")
OUT    <- file.path(RES, "09_scrna")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(edgeR)
  library(limma)
})

out_txt <- file.path(OUT, "02_scRNA_audit_summary.txt")
writeLines(paste("=== GSE297041 SINGLE-CELL & PSEUDOBULK AUDIT ===", Sys.time()), out_txt)
log_l <- function(...) {
  s <- paste0(..., collapse = "")
  cat(s, "\n")
  cat(s, "\n", file = out_txt, append = TRUE)
}
log_tbl <- function(df, title = NULL) {
  if (!is.null(title)) log_l("\n--- ", title, " ---")
  for (ln in capture.output(print(df, row.names = FALSE, width = 180))) log_l(ln)
}

## 1. Load RDS & extract raw RNA counts + metadata + UMAP
rds_path <- file.path(SC_DIR, "GSE297041_CESC_18_scRNA_rmdoublet_0.2_cluster_ident_without_anchor.rds")
log_l("Loading GSE297041 RDS...")
obj <- readRDS(rds_path)
obj <- tryCatch(UpdateSeuratObject(obj), error = function(e) obj)

get_mat <- function(se, assay, layer_name) {
  tryCatch(
    GetAssayData(se, assay = assay, layer = layer_name),
    error = function(e) GetAssayData(se, assay = assay, slot = layer_name)
  )
}

rna_counts <- get_mat(obj, "RNA", "counts")
md         <- obj@meta.data
umap_emb   <- as.data.frame(Embeddings(obj, "umap"))
colnames(umap_emb) <- c("UMAP_1", "UMAP_2")
rm(obj); gc()

log_l(sprintf("Extracted RNA counts: %d genes x %d cells", nrow(rna_counts), ncol(rna_counts)))

## Library-size normalised sparse log1p(CP10K) helper for gene subsets
lib_rna    <- Matrix::colSums(rna_counts)
norm_scale <- 1e4 / pmax(lib_rna, 1)
to_lognorm <- function(sub_counts) {
  m <- sub_counts %*% Matrix::Diagonal(x = norm_scale)
  m@x <- log1p(m@x)
  m
}

## ============================================================================
## 2. Diagnostic verification of ambiguous clusters (1, 4, 10, 11, 20, 23)
##    and patient-by-cluster composition
## ============================================================================
log_l("\n================ 1. DIAGNOSTIC CLUSTER VERIFICATION ================")
extra_mk <- intersect(
  c("CSF3R", "FCGR3B", "S100A8", "S100A9", "HLA-DRA", "CD1C", "LILRA4",
    "CD3E", "TRAC", "MUC5B", "PAX8", "WFDC2", "KRT7", "TP63", "EPCAM",
    "KRT5", "KRT19", "CDKN2A", "COL1A1", "DCN", "LUM", "FAP", "HPV45"),
  rownames(rna_counts)
)
ex_norm <- to_lognorm(rna_counts[extra_mk, , drop = FALSE])
cl_vec  <- as.integer(as.character(md$seurat_clusters))

diag_cls <- c(1, 4, 6, 7, 8, 9, 10, 11, 12, 14, 17, 18, 20, 21, 23)
diag_tab <- do.call(rbind, lapply(diag_cls, function(cl) {
  idx <- which(cl_vec == cl)
  mv  <- Matrix::rowMeans(ex_norm[, idx, drop = FALSE])
  pt_tb <- sort(table(md$caseID[idx]), decreasing = TRUE)
  top_pt <- paste0(names(pt_tb)[1], "(", round(100 * pt_tb[1] / length(idx)), "%)")
  r <- data.frame(
    cluster = cl, n_cells = length(idx),
    med_nFeat = round(median(md$nFeature_RNA[idx])),
    med_mito  = round(100 * median(md$percent.mito[idx]), 1),
    top_patient = top_pt,
    stringsAsFactors = FALSE
  )
  for (g in c("CSF3R", "FCGR3B", "S100A8", "HLA-DRA", "CD3E", "MUC5B", "PAX8",
              "TP63", "EPCAM", "KRT5", "CDKN2A", "COL1A1", "DCN", "LUM", "HPV45")) {
    if (g %in% names(mv)) r[[g]] <- round(mv[g], 2)
  }
  r
}))
write.csv(diag_tab, file.path(OUT, "02a_cluster_diagnostic_markers.csv"), row.names = FALSE)
log_tbl(diag_tab, "Extended diagnostic markers for key & ambiguous clusters")

## Broad compartment annotation based on canonical lineage markers
## Note: Cluster 11 (EPCAM+ KRT19+ KRT5- CDKN2A- MUC5B/PAX8 check) is tracked separately
## in sensitivity checks, while grouped under Epithelial in the primary 8-compartment map.
comp_map <- c(
  "0"  = "T_NK",
  "1"  = "Myeloid",
  "2"  = "T_NK",
  "3"  = "Myeloid",
  "4"  = "Epithelial_Tumour",
  "5"  = "Myeloid",
  "6"  = "Epithelial_Tumour",
  "7"  = "Epithelial_Tumour",
  "8"  = "Epithelial_Tumour",
  "9"  = "Epithelial_Tumour",
  "10" = "Myeloid",
  "11" = "Epithelial_Glandular",
  "12" = "Fibroblast_CAF",
  "13" = "T_NK",
  "14" = "Epithelial_Tumour",
  "15" = "Endothelial",
  "16" = "B_Plasma",
  "17" = "Pericyte_SMC",
  "18" = "Epithelial_Tumour",
  "19" = "Epithelial_Tumour",
  "20" = "Epithelial_Tumour",
  "21" = "Epithelial_Tumour",
  "22" = "B_Plasma",
  "23" = "T_NK",
  "24" = "Mast"
)
md$compartment <- unname(comp_map[as.character(cl_vec)])
## Also create a merged Epithelial_All label for sensitivity check
md$compartment_broad <- ifelse(md$compartment %in% c("Epithelial_Tumour", "Epithelial_Glandular"),
                               "Epithelial", md$compartment)

comp_levels <- c("Epithelial_Tumour", "Epithelial_Glandular", "Fibroblast_CAF",
                 "Pericyte_SMC", "Endothelial", "Myeloid", "T_NK", "B_Plasma", "Mast")
md$compartment <- factor(md$compartment, levels = comp_levels)

comp_counts <- as.data.frame(table(compartment = md$compartment, category = md$category))
comp_wide   <- reshape(comp_counts, idvar = "compartment", timevar = "category", direction = "wide")
comp_wide$Total <- rowSums(comp_wide[, -1])
comp_wide$Pct   <- round(100 * comp_wide$Total / nrow(md), 2)
write.csv(comp_wide, file.path(OUT, "02b_compartment_cell_counts.csv"), row.names = FALSE)
log_tbl(comp_wide, "Compartment cell counts across preRT, onRT1, onRT2")

## ============================================================================
## 3. Viral transcript compartmentalisation (HPV16, HPV18, HPV45)
## ============================================================================
log_l("\n================ 2. VIRAL TRANSCRIPT COMPARTMENTALISATION ================")
hpv_genes <- intersect(c("HPV16-E6", "HPV16-E7", "HPV18-E6", "HPV18-E7", "HPV45"), rownames(rna_counts))
hpv_tot_cell <- Matrix::colSums(rna_counts[hpv_genes, , drop = FALSE])
viral_by_comp <- do.call(rbind, lapply(comp_levels, function(cp) {
  idx <- which(md$compartment == cp)
  sub <- rna_counts[hpv_genes, idx, drop = FALSE]
  tot_u <- sum(sub)
  data.frame(
    compartment   = cp,
    n_cells       = length(idx),
    HPV_pos_cells = sum(hpv_tot_cell[idx] > 0),
    HPV_pos_pct   = round(100 * mean(hpv_tot_cell[idx] > 0), 2),
    total_HPV_UMI = as.integer(tot_u),
    pct_of_all_HPV_UMI = round(100 * tot_u / sum(hpv_tot_cell), 2),
    HPV16_E6E7_UMI = as.integer(sum(sub[intersect(c("HPV16-E6", "HPV16-E7"), rownames(sub)), , drop = FALSE])),
    HPV18_E6E7_UMI = as.integer(sum(sub[intersect(c("HPV18-E6", "HPV18-E7"), rownames(sub)), , drop = FALSE])),
    HPV45_UMI      = as.integer(if ("HPV45" %in% rownames(sub)) sum(sub["HPV45", ]) else 0),
    stringsAsFactors = FALSE
  )
}))
write.csv(viral_by_comp, file.path(OUT, "02c_viral_transcript_by_compartment.csv"), row.names = FALSE)
log_tbl(viral_by_comp, "Viral UMI distribution across cell compartments")

## ============================================================================
## 4. Gene-level cellular origin of ALL e7_down & CAF_stroma_panel genes
##    (Primary audit on preRT baseline cells; also checked on all cells)
## ============================================================================
log_l("\n================ 3. GENE-LEVEL ORIGIN OF e7_down & CAF GENES ================")
s1 <- read.csv(file.path(RES, "07_revision", "Table_S1_signature_gene_lists.csv"),
               stringsAsFactors = FALSE)

get_sig <- function(sig_name, dir = NULL) {
  sub <- s1[s1$signature == sig_name, ]
  if (!is.null(dir)) sub <- sub[sub$direction == dir, ]
  unique(sub$gene)
}

SIGS <- list(
  E6_UP                = get_sig("E6_eBayes", "up"),
  E6_DOWN              = get_sig("E6_eBayes", "down"),
  E7_UP                = get_sig("E7_eBayes", "up"),
  e7_down              = get_sig("E7_eBayes", "down"),
  e7_down_ECM_core     = get_sig("e7_down_ECM_core"),
  e7_down_PCDH_cluster = get_sig("e7_down_PCDH_cluster"),
  e7_down_other        = get_sig("e7_down_other"),
  OnTarget_UP          = get_sig("OnTarget_eBayes", "up"),
  OnTarget_DOWN        = get_sig("OnTarget_eBayes", "down"),
  CAF_stroma_panel     = get_sig("CAF_stroma_panel")
)

## Gene-level matrix for all e7_down blocks + CAF_stroma_panel
gene_audit_df <- rbind(
  data.frame(block = "e7_down_ECM_core",     gene = SIGS$e7_down_ECM_core,     stringsAsFactors = FALSE),
  data.frame(block = "e7_down_PCDH_cluster", gene = SIGS$e7_down_PCDH_cluster, stringsAsFactors = FALSE),
  data.frame(block = "e7_down_other",        gene = SIGS$e7_down_other,        stringsAsFactors = FALSE),
  data.frame(block = "CAF_stroma_panel",     gene = SIGS$CAF_stroma_panel,     stringsAsFactors = FALSE)
)
gene_audit_df <- gene_audit_df[gene_audit_df$gene %in% rownames(rna_counts), ]

ga_counts <- rna_counts[unique(gene_audit_df$gene), , drop = FALSE]
ga_norm   <- to_lognorm(ga_counts)

pre_idx <- which(md$category == "preRT")

compute_gene_origin <- function(cell_idx, label) {
  res_rows <- lapply(seq_len(nrow(gene_audit_df)), function(i) {
    g   <- gene_audit_df$gene[i]
    blk <- gene_audit_df$block[i]
    vals_n <- as.numeric(ga_norm[g, cell_idx])
    vals_c <- as.numeric(ga_counts[g, cell_idx] > 0)
    cp_sub <- md$compartment[cell_idx]

    means <- tapply(vals_n, cp_sub, mean)
    pcts  <- tapply(vals_c, cp_sub, function(x) 100 * mean(x))
    means[is.na(means)] <- 0
    pcts[is.na(pcts)]   <- 0

    ord <- order(means, decreasing = TRUE)
    top1_nm <- names(means)[ord[1]]
    top1_v  <- means[ord[1]]
    top2_nm <- names(means)[ord[2]]
    top2_v  <- means[ord[2]]
    tot_m   <- sum(means)
    epi_share <- if (tot_m > 0) 100 * (means["Epithelial_Tumour"] + means["Epithelial_Glandular"]) / tot_m else 0
    str_share <- if (tot_m > 0) 100 * (means["Fibroblast_CAF"] + means["Pericyte_SMC"] + means["Endothelial"]) / tot_m else 0
    imm_share <- if (tot_m > 0) 100 * (means["Myeloid"] + means["T_NK"] + means["B_Plasma"] + means["Mast"]) / tot_m else 0

    r <- data.frame(
      subset = label, block = blk, gene = g,
      dominant_comp = top1_nm,
      top1_mean = round(top1_v, 3),
      second_comp = top2_nm,
      top2_mean = round(top2_v, 3),
      fold_top1_vs_top2 = round((top1_v + 1e-4) / (top2_v + 1e-4), 2),
      epi_share_pct = round(epi_share, 1),
      stroma_vasc_share_pct = round(str_share, 1),
      immune_share_pct = round(imm_share, 1),
      stringsAsFactors = FALSE
    )
    for (cp in comp_levels) {
      r[[paste0("mean_", cp)]] <- round(means[cp], 3)
      r[[paste0("pct_", cp)]]  <- round(pcts[cp], 1)
    }
    r
  })
  do.call(rbind, res_rows)
}

origin_pre <- compute_gene_origin(pre_idx, "preRT")
origin_all <- compute_gene_origin(seq_len(ncol(rna_counts)), "all_cells")
write.csv(origin_pre, file.path(OUT, "02d_gene_cellular_origin_preRT.csv"), row.names = FALSE)
write.csv(origin_all, file.path(OUT, "02e_gene_cellular_origin_all.csv"),   row.names = FALSE)

log_tbl(origin_pre[, c("block", "gene", "dominant_comp", "top1_mean", "second_comp", "top2_mean",
                       "epi_share_pct", "stroma_vasc_share_pct", "immune_share_pct")],
        "Gene-level cellular origin in pre-RT primary tumours (n = 50,356 cells)")

## Block-level summary of dominant cell type & mean shares (pre-RT)
blk_sum <- do.call(rbind, lapply(unique(origin_pre$block), function(b) {
  sub <- origin_pre[origin_pre$block == b, ]
  data.frame(
    block = b,
    n_genes = nrow(sub),
    n_dom_Epi = sum(sub$dominant_comp %in% c("Epithelial_Tumour", "Epithelial_Glandular")),
    n_dom_Fibro_Mural_Endo = sum(sub$dominant_comp %in% c("Fibroblast_CAF", "Pericyte_SMC", "Endothelial")),
    n_dom_Immune = sum(sub$dominant_comp %in% c("Myeloid", "T_NK", "B_Plasma", "Mast")),
    med_epi_share = round(median(sub$epi_share_pct), 1),
    med_stroma_share = round(median(sub$stroma_vasc_share_pct), 1),
    med_immune_share = round(median(sub$immune_share_pct), 1),
    stringsAsFactors = FALSE
  )
}))
write.csv(blk_sum, file.path(OUT, "02f_block_origin_summary_preRT.csv"), row.names = FALSE)
log_tbl(blk_sum, "Block-level summary of cellular origin (pre-RT)")

## ============================================================================
## 5. PATIENT-LEVEL PSEUDOBULK AUDIT (zero pseudoreplication!)
##    Aggregate raw counts per (caseID x compartment) on pre-RT baseline
## ============================================================================
log_l("\n================ 4. PATIENT-PAIRED PSEUDOBULK AUDIT (pre-RT) ================")
pb_meta <- md[pre_idx, c("caseID", "compartment"), drop = FALSE]
pb_key  <- paste(pb_meta$caseID, as.character(pb_meta$compartment), sep = "__")
key_tab <- table(pb_key)
valid_keys <- names(key_tab)[key_tab >= 25]  # require >= 25 cells per pseudobulk profile
log_l(sprintf("Valid pre-RT (patient x compartment) pseudobulks (>=25 cells): %d", length(valid_keys)))

## Sparse indicator matrix to sum raw counts per pseudobulk in one matrix multiply
keep_cells_pb <- pre_idx[pb_key %in% valid_keys]
pb_fac        <- factor(pb_key[pb_key %in% valid_keys], levels = valid_keys)
ind_mat       <- Matrix::sparseMatrix(i = seq_along(pb_fac), j = as.integer(pb_fac), x = 1,
                                      dims = c(length(pb_fac), length(valid_keys)))
colnames(ind_mat) <- valid_keys
pb_counts <- as.matrix(rna_counts[, keep_cells_pb, drop = FALSE] %*% ind_mat)

## Filter & TMM-normalise pseudobulk counts
dge_pb <- DGEList(counts = pb_counts)
keep_g_pb <- rowSums(cpm(dge_pb) > 1) >= 5
dge_pb <- calcNormFactors(dge_pb[keep_g_pb, , keep.lib.sizes = FALSE])
E_pb   <- cpm(dge_pb, log = TRUE, prior.count = 1)
RK_pb  <- apply(E_pb, 2, rank, ties.method = "average")
rownames(RK_pb) <- rownames(E_pb)

## Parse pseudobulk metadata
sp_k <- strsplit(valid_keys, "__", fixed = TRUE)
pb_df <- data.frame(
  pb_id       = valid_keys,
  caseID      = vapply(sp_k, `[`, character(1), 1),
  compartment = factor(vapply(sp_k, `[`, character(1), 2), levels = comp_levels),
  n_cells     = as.integer(key_tab[valid_keys]),
  stringsAsFactors = FALSE
)

## Score all signatures on pseudobulk (mean expression & mean-rank, BOTH in expressed direction)
## NOTE: For e7_down and its blocks, "expressed" score means HIGHER = HIGHER expression of those genes
## (so we can see directly which cell type EXPRESSES them!)
score_pb_rank <- function(rk, genes) {
  g <- intersect(genes, rownames(rk))
  as.numeric(scale(colMeans(rk[g, , drop = FALSE])))
}
score_pb_mean <- function(mat, genes) {
  g <- intersect(genes, rownames(mat))
  colMeans(mat[g, , drop = FALSE])
}

for (nm in names(SIGS)) {
  pb_df[[paste0("rankZ_", nm)]] <- round(score_pb_rank(RK_pb, SIGS[[nm]]), 4)
  pb_df[[paste0("mean_",  nm)]] <- round(score_pb_mean(E_pb,  SIGS[[nm]]), 4)
}
## Bidirectional net scores (E6_UP - E6_DOWN; E7_UP - e7_down_expr)
pb_df$rankZ_E6_net <- round(as.numeric(scale(pb_df$rankZ_E6_UP - pb_df$rankZ_E6_DOWN)), 4)
pb_df$rankZ_E7_net <- round(as.numeric(scale(pb_df$rankZ_E7_UP - pb_df$rankZ_e7_down)), 4)

write.csv(pb_df, file.path(OUT, "02g_pseudobulk_preRT_scores.csv"), row.names = FALSE)

## Patient-paired linear model comparing Fibroblast_CAF, Pericyte_SMC, Endothelial, Myeloid, T_NK
## against Epithelial_Tumour (blocked by caseID!)
pb_limma_rows <- list()
test_sigs <- c("E6_UP", "E6_DOWN", "E6_net", "E7_UP", "E7_net", "e7_down",
               "e7_down_ECM_core", "e7_down_PCDH_cluster", "e7_down_other",
               "OnTarget_UP", "CAF_stroma_panel")
comp_vs <- c("Fibroblast_CAF", "Pericyte_SMC", "Endothelial", "Myeloid", "T_NK", "B_Plasma")

for (sn in test_sigs) {
  col_nm <- paste0("rankZ_", sn)
  for (cv in comp_vs) {
    sub <- pb_df[pb_df$compartment %in% c("Epithelial_Tumour", cv), ]
    pts_both <- names(which(table(sub$caseID) == 2))
    sub <- sub[sub$caseID %in% pts_both, ]
    if (length(pts_both) < 3) next
    v_epi <- sub[[col_nm]][match(pts_both, sub$caseID[sub$compartment == "Epithelial_Tumour"])]
    ## Align cleanly by patient
    s_epi <- sub[sub$compartment == "Epithelial_Tumour", ]
    s_oth <- sub[sub$compartment == cv, ]
    s_epi <- s_epi[match(pts_both, s_epi$caseID), ]
    s_oth <- s_oth[match(pts_both, s_oth$caseID), ]
    diffs <- s_oth[[col_nm]] - s_epi[[col_nm]]  # positive = higher in cv than Epithelial_Tumour
    tt    <- t.test(diffs)
    pb_limma_rows[[length(pb_limma_rows) + 1]] <- data.frame(
      signature      = sn,
      comparison     = paste0(cv, "_minus_EpiTumour"),
      n_paired_pts   = length(pts_both),
      mean_EpiTumour = round(mean(s_epi[[col_nm]]), 3),
      mean_Other     = round(mean(s_oth[[col_nm]]), 3),
      mean_diff      = round(mean(diffs), 3),
      paired_t       = round(unname(tt$statistic), 3),
      paired_p       = signif(tt$p.value, 3),
      stringsAsFactors = FALSE
    )
  }
}
pb_tests <- do.call(rbind, pb_limma_rows)
pb_tests$BH_FDR <- signif(p.adjust(pb_tests$paired_p, method = "BH"), 3)
write.csv(pb_tests, file.path(OUT, "02h_pseudobulk_paired_compartment_tests.csv"), row.names = FALSE)

## Print key comparisons: Fibroblast_CAF vs EpiTumour and Myeloid vs EpiTumour
log_tbl(pb_tests[pb_tests$comparison %in% c("Fibroblast_CAF_minus_EpiTumour",
                                            "Pericyte_SMC_minus_EpiTumour",
                                            "Myeloid_minus_EpiTumour",
                                            "T_NK_minus_EpiTumour"), ],
        "Patient-paired pseudobulk signature comparisons (Other minus Epithelial_Tumour, pre-RT)")

## Also summarise mean pseudobulk rankZ across all 9 compartments
pb_comp_mean <- aggregate(pb_df[, paste0("rankZ_", test_sigs)],
                          by = list(compartment = pb_df$compartment), FUN = function(x) round(mean(x), 2))
pb_comp_n <- as.data.frame(table(compartment = pb_df$compartment))
pb_comp_mean <- merge(pb_comp_n, pb_comp_mean, by = "compartment", sort = FALSE)
colnames(pb_comp_mean)[2] <- "n_patients"
write.csv(pb_comp_mean, file.path(OUT, "02i_pseudobulk_mean_by_compartment.csv"), row.names = FALSE)
log_tbl(pb_comp_mean, "Mean pseudobulk signature Z-score across compartments (pre-RT)")

## ============================================================================
## 6. SINGLE-CELL SCORES & DIRECT VIRAL CORRELATION INSIDE TUMOUR CELLS
## ============================================================================
log_l("\n================ 5. SINGLE-CELL SCORES & VIRAL TRANSCRIPT CORRELATION ================")
## Fast sparse single-cell mean log1p(CP10K) per signature (all 81,420 cells)
all_sig_genes <- unique(unlist(SIGS))
all_sig_genes <- intersect(all_sig_genes, rownames(rna_counts))
sig_norm <- to_lognorm(rna_counts[all_sig_genes, , drop = FALSE])

sc_scores <- data.frame(
  cell_id     = colnames(rna_counts),
  caseID      = as.character(md$caseID),
  category    = as.character(md$category),
  cluster     = cl_vec,
  compartment = as.character(md$compartment),
  nFeature_RNA = md$nFeature_RNA,
  UMAP_1      = round(umap_emb$UMAP_1, 3),
  UMAP_2      = round(umap_emb$UMAP_2, 3),
  stringsAsFactors = FALSE
)
for (nm in names(SIGS)) {
  gs <- intersect(SIGS[[nm]], rownames(sig_norm))
  sc_scores[[nm]] <- round(Matrix::colMeans(sig_norm[gs, , drop = FALSE]), 4)
}
## Add viral log1p(CP10K) for HPV16-E6, HPV16-E7, HPV18-E6, HPV18-E7, HPV45
hpv_norm <- to_lognorm(rna_counts[hpv_genes, , drop = FALSE])
for (vg in hpv_genes) sc_scores[[gsub("-", "_", vg)]] <- round(as.numeric(hpv_norm[vg, ]), 4)

## Within Epithelial_Tumour cells of HPV16+ (CE326) and HPV18+ (CE323, CE327, CE331) and HPV45+ (CE325, CE330):
## Test partial correlation (controlling for log(nFeature_RNA)) between viral E6/E7 expression and signature scores!
partial_spearman <- function(x, y, z) {
  rx <- resid(lm(rank(x) ~ rank(z)))
  ry <- resid(lm(rank(y) ~ rank(z)))
  ct <- suppressWarnings(cor.test(rx, ry))
  c(r = unname(ct$estimate), p = ct$p.value)
}

viral_cor_rows <- list()
epi_tum <- sc_scores[sc_scores$compartment == "Epithelial_Tumour", ]

check_viral_patient <- function(df_sub, viral_col, label) {
  if (nrow(df_sub) < 100 || sum(df_sub[[viral_col]] > 0) < 30) return(NULL)
  sigs_chk <- c("E6_UP", "E6_DOWN", "E7_UP", "e7_down", "e7_down_ECM_core",
                "e7_down_PCDH_cluster", "e7_down_other", "OnTarget_UP")
  do.call(rbind, lapply(sigs_chk, function(sg) {
    pc <- partial_spearman(df_sub[[viral_col]], df_sub[[sg]], df_sub$nFeature_RNA)
    ## Also compare viral-detected (>0) vs undetected (==0) adjusted for nFeature_RNA via lm
    df_sub$vpos <- as.integer(df_sub[[viral_col]] > 0)
    fit <- lm(df_sub[[sg]] ~ vpos + log1p(nFeature_RNA), data = df_sub)
    sm  <- summary(fit)$coefficients["vpos", ]
    data.frame(
      stratum     = label,
      viral_gene  = viral_col,
      signature   = sg,
      n_cells     = nrow(df_sub),
      n_viral_pos = sum(df_sub$vpos),
      partial_rho = round(pc["r"], 4),
      partial_p   = signif(pc["p"], 3),
      lm_beta_pos = round(sm["Estimate"], 4),
      lm_p        = signif(sm["Pr(>|t|)"], 3),
      stringsAsFactors = FALSE
    )
  }))
}

vc_list <- list(
  check_viral_patient(epi_tum[epi_tum$caseID == "CE326" & epi_tum$category == "preRT", ], "HPV16_E7", "CE326_preRT_HPV16"),
  check_viral_patient(epi_tum[epi_tum$caseID == "CE326" & epi_tum$category == "preRT", ], "HPV16_E6", "CE326_preRT_HPV16"),
  check_viral_patient(epi_tum[epi_tum$caseID == "CE323" & epi_tum$category == "preRT", ], "HPV18_E7", "CE323_preRT_HPV18"),
  check_viral_patient(epi_tum[epi_tum$caseID == "CE323" & epi_tum$category == "preRT", ], "HPV18_E6", "CE323_preRT_HPV18"),
  check_viral_patient(epi_tum[epi_tum$caseID %in% c("CE325", "CE330") & epi_tum$category == "preRT", ], "HPV45", "CE325_330_preRT_HPV45")
)
vc_df <- do.call(rbind, vc_list)
write.csv(vc_df, file.path(OUT, "02j_viral_transcript_vs_signatures_in_tumour.csv"), row.names = FALSE)
log_tbl(vc_df, "Within-tumour partial correlation (adj. nFeature_RNA): viral transcripts vs signatures")

## ============================================================================
## 7. LONGITUDINAL CHEMORADIATION (preRT -> onRT1 -> onRT2) AUDIT
##    in the 4 paired patients (CE322, CE323, CE326, CE331)
## ============================================================================
log_l("\n================ 6. LONGITUDINAL RT SHIFT (4 PAIRED PATIENTS) ================")
rt_pts <- c("CE322", "CE323", "CE326", "CE331")
md_rt  <- md[md$caseID %in% rt_pts, ]

## 7a. Compositional shift per patient x timepoint
rt_comp <- do.call(rbind, lapply(rt_pts, function(pt) {
  do.call(rbind, lapply(c("preRT", "onRT1", "onRT2"), function(tp) {
    sub <- md_rt[md_rt$caseID == pt & md_rt$category == tp, ]
    n <- nrow(sub)
    data.frame(
      caseID = pt, time = tp, n_cells = n,
      pct_EpiTumour = round(100 * mean(sub$compartment == "Epithelial_Tumour"), 1),
      pct_Fibro_Mural = round(100 * mean(sub$compartment %in% c("Fibroblast_CAF", "Pericyte_SMC")), 1),
      pct_Myeloid   = round(100 * mean(sub$compartment == "Myeloid"), 1),
      pct_T_NK      = round(100 * mean(sub$compartment == "T_NK"), 1),
      stringsAsFactors = FALSE
    )
  }))
}))
write.csv(rt_comp, file.path(OUT, "02k_longitudinal_RT_composition.csv"), row.names = FALSE)
log_tbl(rt_comp, "Longitudinal cell-type composition during chemoradiation (4 paired patients)")

## 7b. Within-Epithelial_Tumour mean signature shift across preRT -> onRT1 -> onRT2
rt_tum_rows <- do.call(rbind, lapply(rt_pts, function(pt) {
  do.call(rbind, lapply(c("preRT", "onRT1", "onRT2"), function(tp) {
    sub <- sc_scores[sc_scores$caseID == pt & sc_scores$category == tp &
                     sc_scores$compartment == "Epithelial_Tumour", ]
    data.frame(
      caseID = pt, time = tp, n_tum_cells = nrow(sub),
      E6_UP            = if (nrow(sub) >= 10) round(mean(sub$E6_UP), 3) else NA,
      E7_UP            = if (nrow(sub) >= 10) round(mean(sub$E7_UP), 3) else NA,
      e7_down_ECM_core = if (nrow(sub) >= 10) round(mean(sub$e7_down_ECM_core), 3) else NA,
      e7_down_other    = if (nrow(sub) >= 10) round(mean(sub$e7_down_other), 3) else NA,
      OnTarget_UP      = if (nrow(sub) >= 10) round(mean(sub$OnTarget_UP), 3) else NA,
      HPV16_E7         = if (nrow(sub) >= 10) round(mean(sub$HPV16_E7), 3) else NA,
      HPV18_E7         = if (nrow(sub) >= 10) round(mean(sub$HPV18_E7), 3) else NA,
      stringsAsFactors = FALSE
    )
  }))
}))
write.csv(rt_tum_rows, file.path(OUT, "02l_longitudinal_RT_tumour_intrinsic.csv"), row.names = FALSE)
log_tbl(rt_tum_rows, "Within-tumour cell-intrinsic signature trajectories during chemoradiation")

## Save lightweight plotting dataframe (all preRT cells downsampled to max 25,000 for crisp UMAP + full summary)
set.seed(42)
plot_idx <- if (length(pre_idx) > 25000) sample(pre_idx, 25000) else pre_idx
write.csv(sc_scores[plot_idx, ], file.path(OUT, "02m_preRT_umap_and_scores_25k.csv"), row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(RES, "session", "sessionInfo_09_scrna.txt"))
log_l("\nDone! All scRNA audit results written to: ", OUT)
