## ============================================================================
## R/09e_scRNA_qc_and_fig6.R
## 1. Mitochondrial QC sensitivity audit on GSE297041 (strict percent.mito <= 20%
##    & exclusion of high-mito dying cluster 14 vs. unfiltered object)
## 2. Publication-grade 5-panel Figure 6 (PDF + 300 DPI PNG) matching the
##    visual style and typography of Figures 1-5:
##      A. Pre-RT cervical cancer single-cell UMAP & 99.3% viral compartmentalisation
##      B. Gene-level cellular origin of all 32 e7_down genes (ECM_core, PCDH, other)
##      C. Patient-paired pseudobulk signature heatmap (lineage inversion of E6_net,
##         T/NK overlap of E7_net, stromal enrichment of ECM_core & other)
##      D. Within-tumour partial correlation with HPV16-E6/E7 transcripts (CE326)
##      E. Longitudinal chemoradiation compositional shift & cell-intrinsic E7_UP
##
## Uses only already-installed packages: Matrix, Seurat, edgeR, ggplot2, patchwork.
## Writes all outputs to results/09_scrna/ (and copies Figure 6 to results/figures/).
## ============================================================================

setwd("D:/medical virology/HPV-transcriptomics/hpv-reanalysis")
PROJ   <- getwd()
SC_DIR <- file.path(PROJ, "data", "scRNA")
RES    <- file.path(PROJ, "results")
OUT    <- file.path(RES, "09_scrna")
FIGDIR <- file.path(RES, "figures")
dir.create(OUT,    recursive = TRUE, showWarnings = FALSE)
dir.create(FIGDIR, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(edgeR)
  library(ggplot2)
  library(patchwork)
})

out_txt <- file.path(OUT, "03_scRNA_qc_sensitivity_summary.txt")
writeLines(paste("=== GSE297041 MITO QC SENSITIVITY & FIGURE 6 ===", Sys.time()), out_txt)
log_l <- function(...) {
  s <- paste0(..., collapse = "")
  cat(s, "\n")
  cat(s, "\n", file = out_txt, append = TRUE)
}
log_tbl <- function(df, title = NULL) {
  if (!is.null(title)) log_l("\n--- ", title, " ---")
  for (ln in capture.output(print(df, row.names = FALSE, width = 180))) log_l(ln)
}

## ============================================================================
## 1. Load RDS & extract raw RNA counts, metadata, and UMAP
## ============================================================================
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

cl_vec <- as.integer(as.character(md$seurat_clusters))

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
comp_levels <- c("Epithelial_Tumour", "Epithelial_Glandular", "Fibroblast_CAF",
                 "Pericyte_SMC", "Endothelial", "Myeloid", "T_NK", "B_Plasma", "Mast")
md$compartment <- factor(unname(comp_map[as.character(cl_vec)]), levels = comp_levels)
md$cluster     <- cl_vec

## Define QC masks
## Strict QC: percent.mito <= 0.20 AND excluding dying high-mito cluster 14 (med mito 73.3%)
qc_no14   <- (cl_vec != 14L)
qc_strict <- (md$percent.mito <= 0.20 & cl_vec != 14L)

log_l(sprintf("Total cells: %d | Excl. cluster 14: %d (%.1f%%) | Strict QC (mito<=20%% & cl!=14): %d (%.1f%%)",
              nrow(md), sum(qc_no14), 100 * mean(qc_no14),
              sum(qc_strict), 100 * mean(qc_strict)))
log_l(sprintf("Pre-RT cells: unfiltered = %d | excl. cl14 = %d | strict QC = %d",
              sum(md$category == "preRT"),
              sum(md$category == "preRT" & qc_no14),
              sum(md$category == "preRT" & qc_strict)))

qc_comp_tab <- data.frame(
  compartment = comp_levels,
  unfiltered_all   = as.integer(table(md$compartment)),
  strictQC_all     = as.integer(table(md$compartment[qc_strict])),
  unfiltered_preRT = as.integer(table(md$compartment[md$category == "preRT"])),
  strictQC_preRT   = as.integer(table(md$compartment[md$category == "preRT" & qc_strict])),
  stringsAsFactors = FALSE
)
qc_comp_tab$pct_retained_all <- round(100 * qc_comp_tab$strictQC_all / pmax(qc_comp_tab$unfiltered_all, 1), 1)
write.csv(qc_comp_tab, file.path(OUT, "03a_qc_cell_counts.csv"), row.names = FALSE)
log_tbl(qc_comp_tab, "Cell retention under strict QC (percent.mito <= 20% & cluster != 14)")

## Load signature registry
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

## Sparse library-size normalisation helper
lib_rna    <- Matrix::colSums(rna_counts)
norm_scale <- 1e4 / pmax(lib_rna, 1)
to_lognorm <- function(sub_counts, idx = NULL) {
  if (!is.null(idx)) {
    m <- sub_counts[, idx, drop = FALSE] %*% Matrix::Diagonal(x = norm_scale[idx])
  } else {
    m <- sub_counts %*% Matrix::Diagonal(x = norm_scale)
  }
  m@x <- log1p(m@x)
  m
}

## ============================================================================
## 2. Viral compartmentalisation under strict QC
## ============================================================================
log_l("\n================ 1. VIRAL COMPARTMENTALISATION (STRICT QC) ================")
hpv_genes <- intersect(c("HPV16-E6", "HPV16-E7", "HPV18-E6", "HPV18-E7", "HPV45"), rownames(rna_counts))
qc_idx_all <- which(qc_strict)
hpv_qc_mat <- rna_counts[hpv_genes, qc_idx_all, drop = FALSE]
hpv_qc_tot <- Matrix::colSums(hpv_qc_mat)

viral_qc <- do.call(rbind, lapply(comp_levels, function(cp) {
  ii <- which(md$compartment[qc_idx_all] == cp)
  sub <- hpv_qc_mat[, ii, drop = FALSE]
  tu  <- sum(sub)
  data.frame(
    compartment        = cp,
    n_cells_qc         = length(ii),
    HPV_pos_cells      = sum(hpv_qc_tot[ii] > 0),
    HPV_pos_pct        = round(100 * mean(hpv_qc_tot[ii] > 0), 2),
    total_HPV_UMI      = as.integer(tu),
    pct_of_all_HPV_UMI = round(100 * tu / sum(hpv_qc_tot), 2),
    stringsAsFactors   = FALSE
  )
}))
write.csv(viral_qc, file.path(OUT, "03b_viral_compartmentalisation_strictQC.csv"), row.names = FALSE)
log_tbl(viral_qc, "Viral UMI distribution across compartments (strict QC)")

## ============================================================================
## 3. Gene-level cellular origin under strict QC (pre-RT)
## ============================================================================
log_l("\n================ 2. GENE-LEVEL CELLULAR ORIGIN (STRICT QC, pre-RT) ================")
gene_audit_df <- rbind(
  data.frame(block = "e7_down_ECM_core",     gene = SIGS$e7_down_ECM_core,     stringsAsFactors = FALSE),
  data.frame(block = "e7_down_PCDH_cluster", gene = SIGS$e7_down_PCDH_cluster, stringsAsFactors = FALSE),
  data.frame(block = "e7_down_other",        gene = SIGS$e7_down_other,        stringsAsFactors = FALSE),
  data.frame(block = "CAF_stroma_panel",     gene = SIGS$CAF_stroma_panel,     stringsAsFactors = FALSE)
)
gene_audit_df <- gene_audit_df[gene_audit_df$gene %in% rownames(rna_counts), ]

pre_qc_idx <- which(md$category == "preRT" & qc_strict)
ga_norm_qc <- to_lognorm(rna_counts[unique(gene_audit_df$gene), , drop = FALSE], pre_qc_idx)
cp_pre_qc  <- md$compartment[pre_qc_idx]

origin_qc <- do.call(rbind, lapply(seq_len(nrow(gene_audit_df)), function(i) {
  g   <- gene_audit_df$gene[i]
  blk <- gene_audit_df$block[i]
  vn  <- as.numeric(ga_norm_qc[g, ])
  means <- tapply(vn, cp_pre_qc, mean)
  means[is.na(means)] <- 0
  ord <- order(means, decreasing = TRUE)
  tot_m <- sum(means)
  epi_sh <- if (tot_m > 0) 100 * (means["Epithelial_Tumour"] + means["Epithelial_Glandular"]) / tot_m else 0
  str_sh <- if (tot_m > 0) 100 * (means["Fibroblast_CAF"] + means["Pericyte_SMC"] + means["Endothelial"]) / tot_m else 0
  imm_sh <- if (tot_m > 0) 100 * (means["Myeloid"] + means["T_NK"] + means["B_Plasma"] + means["Mast"]) / tot_m else 0
  data.frame(
    block                 = blk,
    gene                  = g,
    dominant_comp         = names(means)[ord[1]],
    top1_mean             = round(means[ord[1]], 3),
    second_comp           = names(means)[ord[2]],
    top2_mean             = round(means[ord[2]], 3),
    epi_share_pct         = round(epi_sh, 1),
    stroma_vasc_share_pct = round(str_sh, 1),
    immune_share_pct      = round(imm_sh, 1),
    stringsAsFactors      = FALSE
  )
}))
write.csv(origin_qc, file.path(OUT, "03c_gene_cellular_origin_preRT_strictQC.csv"), row.names = FALSE)

blk_qc <- do.call(rbind, lapply(unique(origin_qc$block), function(b) {
  sub <- origin_qc[origin_qc$block == b, ]
  data.frame(
    block = b, n_genes = nrow(sub),
    n_dom_Epi  = sum(sub$dominant_comp %in% c("Epithelial_Tumour", "Epithelial_Glandular")),
    n_dom_EpiTumour = sum(sub$dominant_comp == "Epithelial_Tumour"),
    n_dom_StromaVasc = sum(sub$dominant_comp %in% c("Fibroblast_CAF", "Pericyte_SMC", "Endothelial")),
    n_dom_Immune = sum(sub$dominant_comp %in% c("Myeloid", "T_NK", "B_Plasma", "Mast")),
    med_epi_share    = round(median(sub$epi_share_pct), 1),
    med_stroma_share = round(median(sub$stroma_vasc_share_pct), 1),
    med_immune_share = round(median(sub$immune_share_pct), 1),
    stringsAsFactors = FALSE
  )
}))
write.csv(blk_qc, file.path(OUT, "03d_block_origin_summary_preRT_strictQC.csv"), row.names = FALSE)
log_tbl(blk_qc, "Block-level cellular origin summary (pre-RT, strict QC)")

## ============================================================================
## 4. Patient-paired Pseudobulk Audit under Strict QC (pre-RT)
## ============================================================================
log_l("\n================ 3. PATIENT-PAIRED PSEUDOBULK AUDIT (STRICT QC, pre-RT) ================")
pb_meta <- md[pre_qc_idx, c("caseID", "compartment"), drop = FALSE]
pb_key  <- paste(pb_meta$caseID, as.character(pb_meta$compartment), sep = "__")
key_tab <- table(pb_key)
valid_keys <- names(key_tab)[key_tab >= 25]
log_l(sprintf("Valid pre-RT strict-QC pseudobulks (>=25 cells): %d", length(valid_keys)))

keep_cells_pb <- pre_qc_idx[pb_key %in% valid_keys]
pb_fac        <- factor(pb_key[pb_key %in% valid_keys], levels = valid_keys)
ind_mat       <- Matrix::sparseMatrix(i = seq_along(pb_fac), j = as.integer(pb_fac), x = 1,
                                      dims = c(length(pb_fac), length(valid_keys)))
colnames(ind_mat) <- valid_keys
pb_counts <- as.matrix(rna_counts[, keep_cells_pb, drop = FALSE] %*% ind_mat)

dge_pb    <- DGEList(counts = pb_counts)
keep_g_pb <- rowSums(cpm(dge_pb) > 1) >= 5
dge_pb    <- calcNormFactors(dge_pb[keep_g_pb, , keep.lib.sizes = FALSE])
E_pb      <- cpm(dge_pb, log = TRUE, prior.count = 1)
RK_pb     <- apply(E_pb, 2, rank, ties.method = "average")
rownames(RK_pb) <- rownames(E_pb)

sp_k <- strsplit(valid_keys, "__", fixed = TRUE)
pb_df <- data.frame(
  pb_id       = valid_keys,
  caseID      = vapply(sp_k, `[`, character(1), 1),
  compartment = factor(vapply(sp_k, `[`, character(1), 2), levels = comp_levels),
  n_cells     = as.integer(key_tab[valid_keys]),
  stringsAsFactors = FALSE
)

score_pb_rank <- function(rk, genes) {
  g <- intersect(genes, rownames(rk))
  as.numeric(scale(colMeans(rk[g, , drop = FALSE])))
}
for (nm in names(SIGS)) {
  pb_df[[paste0("rankZ_", nm)]] <- round(score_pb_rank(RK_pb, SIGS[[nm]]), 4)
}
pb_df$rankZ_E6_net <- round(as.numeric(scale(pb_df$rankZ_E6_UP - pb_df$rankZ_E6_DOWN)), 4)
pb_df$rankZ_E7_net <- round(as.numeric(scale(pb_df$rankZ_E7_UP - pb_df$rankZ_e7_down)), 4)
write.csv(pb_df, file.path(OUT, "03e_pseudobulk_preRT_scores_strictQC.csv"), row.names = FALSE)

test_sigs <- c("E6_UP", "E6_DOWN", "E6_net", "E7_UP", "E7_net", "e7_down",
               "e7_down_ECM_core", "e7_down_PCDH_cluster", "e7_down_other",
               "OnTarget_UP", "CAF_stroma_panel")
comp_vs <- c("Fibroblast_CAF", "Pericyte_SMC", "Endothelial", "Myeloid", "T_NK", "B_Plasma")

pb_rows <- list()
for (sn in test_sigs) {
  col_nm <- paste0("rankZ_", sn)
  for (cv in comp_vs) {
    sub <- pb_df[pb_df$compartment %in% c("Epithelial_Tumour", cv), ]
    pts_both <- names(which(table(sub$caseID) == 2))
    if (length(pts_both) < 3) next
    s_epi <- sub[sub$compartment == "Epithelial_Tumour" & sub$caseID %in% pts_both, ]
    s_oth <- sub[sub$compartment == cv                  & sub$caseID %in% pts_both, ]
    s_epi <- s_epi[match(pts_both, s_epi$caseID), ]
    s_oth <- s_oth[match(pts_both, s_oth$caseID), ]
    diffs <- s_oth[[col_nm]] - s_epi[[col_nm]]
    tt    <- t.test(diffs)
    pb_rows[[length(pb_rows) + 1]] <- data.frame(
      signature      = sn,
      compartment    = cv,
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
pb_tests_qc <- do.call(rbind, pb_rows)
pb_tests_qc$BH_FDR <- signif(p.adjust(pb_tests_qc$paired_p, method = "BH"), 3)
write.csv(pb_tests_qc, file.path(OUT, "03f_pseudobulk_paired_tests_strictQC.csv"), row.names = FALSE)

log_tbl(pb_tests_qc[pb_tests_qc$compartment %in% c("Fibroblast_CAF", "Pericyte_SMC", "Myeloid", "T_NK"), ],
        "Patient-paired pseudobulk comparisons vs Epithelial_Tumour (strict QC, pre-RT)")

pb_comp_mean_qc <- aggregate(pb_df[, paste0("rankZ_", test_sigs)],
                             by = list(compartment = pb_df$compartment),
                             FUN = function(x) round(mean(x), 2))
pb_comp_n_qc <- as.data.frame(table(compartment = pb_df$compartment))
pb_comp_mean_qc <- merge(pb_comp_n_qc, pb_comp_mean_qc, by = "compartment", sort = FALSE)
colnames(pb_comp_mean_qc)[2] <- "n_patients"
write.csv(pb_comp_mean_qc, file.path(OUT, "03g_pseudobulk_mean_by_compartment_strictQC.csv"), row.names = FALSE)
log_tbl(pb_comp_mean_qc, "Mean pseudobulk signature Z-score across compartments (strict QC, pre-RT)")

## ============================================================================
## 5. Within-tumour HPV16 correlation & longitudinal RT under Strict QC
## ============================================================================
log_l("\n================ 4. WITHIN-TUMOUR HPV CORRELATION & RT (STRICT QC) ================")
all_sig_genes <- intersect(unique(unlist(SIGS)), rownames(rna_counts))
sig_norm_qc   <- to_lognorm(rna_counts[all_sig_genes, , drop = FALSE], qc_idx_all)
hpv_norm_qc   <- to_lognorm(rna_counts[hpv_genes, , drop = FALSE], qc_idx_all)

sc_qc <- data.frame(
  caseID       = as.character(md$caseID[qc_idx_all]),
  category     = as.character(md$category[qc_idx_all]),
  compartment  = as.character(md$compartment[qc_idx_all]),
  nFeature_RNA = md$nFeature_RNA[qc_idx_all],
  UMAP_1       = umap_emb$UMAP_1[qc_idx_all],
  UMAP_2       = umap_emb$UMAP_2[qc_idx_all],
  stringsAsFactors = FALSE
)
for (nm in names(SIGS)) {
  gs <- intersect(SIGS[[nm]], rownames(sig_norm_qc))
  sc_qc[[nm]] <- as.numeric(Matrix::colMeans(sig_norm_qc[gs, , drop = FALSE]))
}
for (vg in hpv_genes) sc_qc[[gsub("-", "_", vg)]] <- as.numeric(hpv_norm_qc[vg, ])

partial_spearman <- function(x, y, z) {
  rx <- resid(lm(rank(x) ~ rank(z)))
  ry <- resid(lm(rank(y) ~ rank(z)))
  ct <- suppressWarnings(cor.test(rx, ry))
  c(r = unname(ct$estimate), p = ct$p.value)
}

epi_qc <- sc_qc[sc_qc$compartment == "Epithelial_Tumour", ]
sigs_vchk <- c("E7_UP", "E6_UP", "e7_down_other", "e7_down", "e7_down_PCDH_cluster",
               "e7_down_ECM_core", "E6_DOWN", "OnTarget_UP")

run_vcor <- function(df_sub, vcol, label) {
  do.call(rbind, lapply(sigs_vchk, function(sg) {
    pc <- partial_spearman(df_sub[[vcol]], df_sub[[sg]], df_sub$nFeature_RNA)
    df_sub$vpos <- as.integer(df_sub[[vcol]] > 0)
    fit <- lm(df_sub[[sg]] ~ vpos + log1p(nFeature_RNA), data = df_sub)
    sm  <- summary(fit)$coefficients["vpos", ]
    data.frame(
      stratum = label, viral_gene = vcol, signature = sg,
      n_cells = nrow(df_sub), n_viral_pos = sum(df_sub$vpos),
      partial_rho = round(pc["r"], 4), partial_p = signif(pc["p"], 3),
      lm_beta_pos = round(sm["Estimate"], 4), lm_p = signif(sm["Pr(>|t|)"], 3),
      stringsAsFactors = FALSE
    )
  }))
}

vc_qc <- rbind(
  run_vcor(epi_qc[epi_qc$caseID == "CE326" & epi_qc$category == "preRT", ], "HPV16_E7", "CE326_preRT_HPV16"),
  run_vcor(epi_qc[epi_qc$caseID == "CE326" & epi_qc$category == "preRT", ], "HPV16_E6", "CE326_preRT_HPV16"),
  run_vcor(epi_qc[epi_qc$caseID == "CE323" & epi_qc$category == "preRT", ], "HPV18_E7", "CE323_preRT_HPV18"),
  run_vcor(epi_qc[epi_qc$caseID == "CE323" & epi_qc$category == "preRT", ], "HPV18_E6", "CE323_preRT_HPV18")
)
write.csv(vc_qc, file.path(OUT, "03h_viral_correlation_strictQC.csv"), row.names = FALSE)
log_tbl(vc_qc, "Within-tumour partial Spearman correlation (strict QC, adj. nFeature_RNA)")

## Longitudinal RT composition & tumour-intrinsic trajectories (strict QC, 4 paired patients)
rt_pts <- c("CE322", "CE323", "CE326", "CE331")
rt_comp_qc <- do.call(rbind, lapply(rt_pts, function(pt) {
  do.call(rbind, lapply(c("preRT", "onRT1", "onRT2"), function(tp) {
    sub <- sc_qc[sc_qc$caseID == pt & sc_qc$category == tp, ]
    n <- nrow(sub)
    data.frame(
      caseID = pt, time = tp, n_cells = n,
      Epithelial_Tumour = round(100 * mean(sub$compartment == "Epithelial_Tumour"), 1),
      Stroma_Vasc       = round(100 * mean(sub$compartment %in% c("Fibroblast_CAF", "Pericyte_SMC", "Endothelial")), 1),
      Myeloid           = round(100 * mean(sub$compartment == "Myeloid"), 1),
      T_NK              = round(100 * mean(sub$compartment == "T_NK"), 1),
      Other_Immune      = round(100 * mean(sub$compartment %in% c("B_Plasma", "Mast", "Epithelial_Glandular")), 1),
      stringsAsFactors  = FALSE
    )
  }))
}))
write.csv(rt_comp_qc, file.path(OUT, "03i_longitudinal_RT_composition_strictQC.csv"), row.names = FALSE)
log_tbl(rt_comp_qc, "Longitudinal RT composition (strict QC, 4 paired patients)")

rt_tum_qc <- do.call(rbind, lapply(rt_pts, function(pt) {
  do.call(rbind, lapply(c("preRT", "onRT1", "onRT2"), function(tp) {
    sub <- sc_qc[sc_qc$caseID == pt & sc_qc$category == tp &
                 sc_qc$compartment == "Epithelial_Tumour", ]
    n <- nrow(sub)
    data.frame(
      caseID = pt, time = tp, n_tum_cells = n,
      E7_UP         = if (n >= 20) round(mean(sub$E7_UP), 4) else NA_real_,
      E6_UP         = if (n >= 20) round(mean(sub$E6_UP), 4) else NA_real_,
      e7_down_other = if (n >= 20) round(mean(sub$e7_down_other), 4) else NA_real_,
      HPV16_E7      = if (n >= 20) round(mean(sub$HPV16_E7), 4) else NA_real_,
      HPV18_E7      = if (n >= 20) round(mean(sub$HPV18_E7), 4) else NA_real_,
      stringsAsFactors = FALSE
    )
  }))
}))
write.csv(rt_tum_qc, file.path(OUT, "03j_longitudinal_RT_tumour_intrinsic_strictQC.csv"), row.names = FALSE)
log_tbl(rt_tum_qc, "Within-tumour cell-intrinsic trajectories during chemoradiation (strict QC)")

## ============================================================================
## 6. BUILD PUBLICATION-GRADE FIGURE 6 (matching Figures 1-5 aesthetic)
## ============================================================================
log_l("\n================ 5. ASSEMBLING PUBLICATION-GRADE FIGURE 6 ================")

theme_pub <- function(base_size = 9.5) {
  theme_bw(base_size = base_size, base_family = "sans") +
    theme(
      plot.title        = element_text(face = "bold", size = base_size + 1.0, hjust = 0, color = "#111111", margin = margin(b = 2)),
      plot.subtitle     = element_text(size = base_size - 1.2, hjust = 0, color = "#444444", margin = margin(b = 5)),
      axis.title        = element_text(size = base_size - 0.3, color = "#111111"),
      axis.text         = element_text(size = base_size - 1.0, color = "#222222"),
      legend.title      = element_text(size = base_size - 0.8, face = "bold"),
      legend.text       = element_text(size = base_size - 1.3),
      strip.background  = element_rect(fill = "#F0F2F5", color = "#333333", linewidth = 0.4),
      strip.text        = element_text(face = "bold", size = base_size - 0.8, color = "#111111"),
      panel.border      = element_rect(color = "#333333", linewidth = 0.5),
      panel.grid.minor  = element_blank(),
      plot.margin       = margin(6, 8, 6, 6)
    )
}

comp_pretty <- c(
  "Epithelial_Tumour"    = "Epithelial / Tumour",
  "Epithelial_Glandular" = "Epithelial (Glandular)",
  "Fibroblast_CAF"       = "Fibroblast / CAF",
  "Pericyte_SMC"         = "Pericyte / SMC",
  "Endothelial"          = "Endothelial",
  "Myeloid"              = "Myeloid",
  "T_NK"                 = "T / NK",
  "B_Plasma"             = "B / Plasma",
  "Mast"                 = "Mast"
)
comp_cols <- c(
  "Epithelial / Tumour"    = "#B2182B",
  "Epithelial (Glandular)" = "#F4A582",
  "Fibroblast / CAF"       = "#2166AC",
  "Pericyte / SMC"         = "#67A9CF",
  "Endothelial"            = "#1B7837",
  "Myeloid"                = "#E08214",
  "T / NK"                 = "#762A83",
  "B / Plasma"             = "#C2A5CF",
  "Mast"                   = "#737373"
)

## --- PANEL A: Pre-RT UMAP (strict QC, downsampled cleanly to 22,000 cells) ---
set.seed(42)
pre_df <- sc_qc[sc_qc$category == "preRT", ]
pre_df$comp_label <- factor(unname(comp_pretty[pre_df$compartment]), levels = unname(comp_pretty))
umap_plot_df <- if (nrow(pre_df) > 22000) pre_df[sample(seq_len(nrow(pre_df)), 22000), ] else pre_df
## Plot Epithelial_Tumour slightly earlier so smaller stromal/immune islands remain crisp
umap_plot_df <- umap_plot_df[sample(seq_len(nrow(umap_plot_df))), ]

epi_umi_pct <- viral_qc$pct_of_all_HPV_UMI[viral_qc$compartment == "Epithelial_Tumour"]
n_pre_qc    <- nrow(pre_df)

pA <- ggplot(umap_plot_df, aes(x = UMAP_1, y = UMAP_2, color = comp_label)) +
  geom_point(size = 0.25, alpha = 0.65, stroke = 0) +
  scale_color_manual(values = comp_cols, name = "Cell compartment") +
  guides(color = guide_legend(override.aes = list(size = 2.6, alpha = 1), ncol = 1)) +
  annotate("label",
           x = min(umap_plot_df$UMAP_1) + 0.01 * diff(range(umap_plot_df$UMAP_1)),
           y = max(umap_plot_df$UMAP_2) - 0.01 * diff(range(umap_plot_df$UMAP_2)),
           hjust = 0, vjust = 1, size = 2.65, fill = "white", alpha = 0.94,
           linewidth = 0.35, color = "#1B365D", fontface = "bold",
           label = sprintf("HPV16/18/45 UMIs in\nEpithelial / Tumour: %.1f%%\n(%.1f%% across all other lineages)",
                           epi_umi_pct, 100 - epi_umi_pct)) +
  labs(
    title    = "Cervical cancer single-cell atlas (pre-RT)",
    subtitle = sprintf("GSE297041 (QC-filtered: %s pre-RT cells, 9 patients)", format(n_pre_qc, big.mark = ",")),
    x = "UMAP 1", y = "UMAP 2"
  ) +
  theme_pub(9.5) +
  theme(
    panel.grid.major = element_blank(),
    legend.position  = "right",
    legend.key.height = unit(0.36, "cm"),
    legend.margin     = margin(0, 0, 0, -4)
  )

## --- PANEL B: Gene-level cellular origin of all 32 e7_down genes (pre-RT, strict QC) ---
b_sub <- origin_qc[origin_qc$block != "CAF_stroma_panel", ]
blk_pretty <- c(
  "e7_down_ECM_core"     = "ECM_core (n = 7)",
  "e7_down_PCDH_cluster" = "PCDH (n = 4)",
  "e7_down_other"        = "other (n = 21)"
)
b_sub$block_f <- factor(unname(blk_pretty[b_sub$block]), levels = unname(blk_pretty))
## Order genes within each block by epi_share_pct descending (so highest epithelial is at top)
b_sub <- b_sub[order(b_sub$block_f, b_sub$epi_share_pct, -b_sub$stroma_vasc_share_pct), ]
b_sub$gene_f <- factor(b_sub$gene, levels = unique(b_sub$gene))

b_long <- rbind(
  data.frame(gene_f = b_sub$gene_f, block_f = b_sub$block_f,
             lineage = "Epithelial (Tumour + Glandular)", share = b_sub$epi_share_pct),
  data.frame(gene_f = b_sub$gene_f, block_f = b_sub$block_f,
             lineage = "Stroma / Vascular (CAF + Mural + Endo)", share = b_sub$stroma_vasc_share_pct),
  data.frame(gene_f = b_sub$gene_f, block_f = b_sub$block_f,
             lineage = "Immune (Myeloid + T/NK + B + Mast)", share = b_sub$immune_share_pct)
)
b_long$lineage <- factor(b_long$lineage, levels = c(
  "Immune (Myeloid + T/NK + B + Mast)",
  "Stroma / Vascular (CAF + Mural + Endo)",
  "Epithelial (Tumour + Glandular)"
))

pB <- ggplot(b_long, aes(x = share, y = gene_f, fill = lineage)) +
  geom_col(width = 0.78, color = "white", linewidth = 0.15) +
  geom_vline(xintercept = 50, linetype = "dashed", color = "#222222", linewidth = 0.4) +
  facet_grid(block_f ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(
    values = c(
      "Epithelial (Tumour + Glandular)"        = "#B2182B",
      "Stroma / Vascular (CAF + Mural + Endo)" = "#2166AC",
      "Immune (Myeloid + T/NK + B + Mast)"     = "#E08214"
    ),
    breaks = c(
      "Epithelial (Tumour + Glandular)",
      "Stroma / Vascular (CAF + Mural + Endo)",
      "Immune (Myeloid + T/NK + B + Mast)"
    ),
    name = NULL
  ) +
  scale_x_continuous(expand = c(0.01, 0), breaks = c(0, 25, 50, 75, 100)) +
  labs(
    title    = "Cellular origin of all 32 e7_down genes in primary tumours",
    subtitle = "ECM_core is 97% stromal/vascular; 'other' is multi-lineage (only CDH1 >50% epithelial)",
    x = "Relative expression share across major lineages (%)", y = NULL
  ) +
  theme_pub(9.5) +
  theme(
    axis.text.y      = element_text(size = 7.3, face = "italic"),
    panel.grid.major.y = element_blank(),
    legend.position  = "bottom",
    legend.direction = "horizontal",
    legend.text      = element_text(size = 7.3),
    legend.key.size  = unit(0.32, "cm"),
    strip.text.y     = element_text(size = 8.0, angle = 0)
  ) +
  guides(fill = guide_legend(nrow = 2))

## --- PANEL C: Patient-paired pseudobulk signature heatmap (pre-RT, strict QC) ---
hm_comps <- c("Epithelial_Tumour", "Fibroblast_CAF", "Pericyte_SMC",
              "Endothelial", "Myeloid", "T_NK", "B_Plasma")
hm_sigs  <- c("E6_UP", "E6_DOWN", "E6_net", "OnTarget_UP",
              "E7_UP", "E7_net", "e7_down", "e7_down_ECM_core",
              "e7_down_other", "CAF_stroma_panel")
sig_pretty <- c(
  "E6_UP"            = "E6_UP",
  "E6_DOWN"          = "E6_DOWN",
  "E6_net"           = "E6_net (UP - DN)",
  "OnTarget_UP"      = "OnTarget_UP",
  "E7_UP"            = "E7_UP",
  "E7_net"           = "E7_net (UP - DN)",
  "e7_down"          = "e7_down (all 32)",
  "e7_down_ECM_core" = "e7_down: ECM_core",
  "e7_down_other"    = "e7_down: other",
  "CAF_stroma_panel" = "CAF stroma panel"
)

hm_rows <- list()
for (sg in hm_sigs) {
  for (cp in hm_comps) {
    val <- pb_comp_mean_qc[pb_comp_mean_qc$compartment == cp, paste0("rankZ_", sg)]
    if (length(val) == 0) next
    star <- ""
    if (cp != "Epithelial_Tumour") {
      rr <- pb_tests_qc[pb_tests_qc$signature == sg & pb_tests_qc$compartment == cp, ]
      if (nrow(rr) == 1) {
        fdr <- rr$BH_FDR
        star <- if (fdr < 0.001) "***" else if (fdr < 0.01) "**" else if (fdr < 0.05) "*" else ""
      }
    }
    hm_rows[[length(hm_rows) + 1]] <- data.frame(
      signature   = sig_pretty[sg],
      compartment = comp_pretty[cp],
      z_mean      = val,
      lbl         = paste0(sprintf("%.2f", val), ifelse(star != "", paste0("\n", star), "")),
      stringsAsFactors = FALSE
    )
  }
}
hm_df <- do.call(rbind, hm_rows)
hm_df$signature   <- factor(hm_df$signature, levels = rev(unname(sig_pretty[hm_sigs])))
hm_df$compartment <- factor(hm_df$compartment, levels = unname(comp_pretty[hm_comps]))

pC <- ggplot(hm_df, aes(x = compartment, y = signature, fill = z_mean)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = lbl, color = abs(z_mean) > 1.1),
            size = 2.55, lineheight = 0.85, show.legend = FALSE) +
  scale_color_manual(values = c("FALSE" = "#111111", "TRUE" = "white")) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, limits = c(-1.8, 1.8), oob = scales::squish,
                       name = "Pseudobulk\nmean Z") +
  labs(
    title    = "Patient-paired pseudobulk audit reveals lineage confounding",
    subtitle = "Pre-RT TMM rank-Z; paired t-test BH FDR vs Tumour (* <0.05, ** <0.01, *** <0.001)",
    x = NULL, y = NULL
  ) +
  theme_pub(9.5) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1, size = 8.2),
    axis.text.y = element_text(size = 8.3),
    panel.grid  = element_blank(),
    legend.key.height = unit(0.65, "cm"),
    legend.key.width  = unit(0.32, "cm")
  )

## --- PANEL D: Within-tumour partial correlation with HPV16-E6 & E7 (CE326 pre-RT) ---
d_df <- vc_qc[vc_qc$stratum == "CE326_preRT_HPV16", ]
d_keep <- c("E7_UP", "E6_UP", "e7_down_other", "e7_down", "e7_down_ECM_core", "E6_DOWN", "OnTarget_UP")
d_df <- d_df[d_df$signature %in% d_keep, ]
d_sig_lbl <- c(
  "E7_UP"            = "E7_UP (344)",
  "E6_UP"            = "E6_UP (855)",
  "e7_down_other"    = "e7_down: other",
  "e7_down"          = "e7_down (all)",
  "e7_down_ECM_core" = "e7_down: ECM_core",
  "E6_DOWN"          = "E6_DOWN (601)",
  "OnTarget_UP"      = "OnTarget_UP (p53)"
)
d_df$sig_f <- factor(unname(d_sig_lbl[d_df$signature]), levels = rev(unname(d_sig_lbl[d_keep])))
d_df$v_lbl <- ifelse(d_df$viral_gene == "HPV16_E7", "HPV16-E7", "HPV16-E6")
n_ce326 <- unique(d_df$n_cells)[1]

pD <- ggplot(d_df, aes(x = partial_rho, y = sig_f, color = v_lbl, shape = v_lbl)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#444444", linewidth = 0.45) +
  geom_linerange(aes(xmin = pmin(0, partial_rho), xmax = pmax(0, partial_rho)),
                 position = position_dodge(width = 0.52), linewidth = 0.65) +
  geom_point(position = position_dodge(width = 0.52), size = 2.6) +
  geom_text(aes(label = sprintf("%+.3f", partial_rho),
                hjust = ifelse(partial_rho >= 0, -0.22, 1.22)),
            position = position_dodge(width = 0.52), size = 2.55, show.legend = FALSE) +
  scale_color_manual(values = c("HPV16-E7" = "#B2182B", "HPV16-E6" = "#2166AC"), name = "Viral transcript") +
  scale_shape_manual(values = c("HPV16-E7" = 16, "HPV16-E6" = 17), name = "Viral transcript") +
  scale_x_continuous(limits = c(-0.09, 0.29), breaks = seq(-0.05, 0.25, 0.05)) +
  labs(
    title    = "Within-tumour viral transcript tracking (HPV16+)",
    subtitle = sprintf("CE326 pre-RT tumour cells (n = %s); partial Spearman rho adj. nFeature", format(n_ce326, big.mark = ",")),
    x = "Partial Spearman rho (within-patient, cell level)", y = NULL
  ) +
  theme_pub(9.5) +
  theme(
    legend.position = "bottom",
    panel.grid.major.y = element_line(color = "#EFEFEF", linewidth = 0.35)
  )

## --- PANEL E: Longitudinal chemoradiation (composition + tumour-intrinsic E7_UP) ---
## E1 (left): Compositional replacement across preRT -> onRT1 -> onRT2
pt_lbl_map <- c(
  "CE322" = "CE322 (HPV16)",
  "CE323" = "CE323 (HPV18)",
  "CE326" = "CE326 (HPV16)",
  "CE331" = "CE331 (HPV18)"
)
e1_long <- rbind(
  data.frame(caseID = rt_comp_qc$caseID, time = rt_comp_qc$time, grp = "Epithelial / Tumour", pct = rt_comp_qc$Epithelial_Tumour),
  data.frame(caseID = rt_comp_qc$caseID, time = rt_comp_qc$time, grp = "Stroma / Vascular",   pct = rt_comp_qc$Stroma_Vasc),
  data.frame(caseID = rt_comp_qc$caseID, time = rt_comp_qc$time, grp = "Myeloid",             pct = rt_comp_qc$Myeloid),
  data.frame(caseID = rt_comp_qc$caseID, time = rt_comp_qc$time, grp = "T / NK",              pct = rt_comp_qc$T_NK),
  data.frame(caseID = rt_comp_qc$caseID, time = rt_comp_qc$time, grp = "Other Immune",        pct = rt_comp_qc$Other_Immune)
)
e1_long$time   <- factor(e1_long$time, levels = c("preRT", "onRT1", "onRT2"))
e1_long$case_f <- factor(unname(pt_lbl_map[e1_long$caseID]), levels = unname(pt_lbl_map))
e1_long$grp    <- factor(e1_long$grp, levels = c("Other Immune", "T / NK", "Myeloid", "Stroma / Vascular", "Epithelial / Tumour"))

pE1 <- ggplot(e1_long, aes(x = time, y = pct, fill = grp)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.25) +
  facet_wrap(~ case_f, nrow = 1) +
  scale_fill_manual(
    values = c(
      "Epithelial / Tumour" = "#B2182B",
      "Stroma / Vascular"   = "#2166AC",
      "Myeloid"             = "#E08214",
      "T / NK"              = "#762A83",
      "Other Immune"        = "#BDBDBD"
    ),
    breaks = c("Epithelial / Tumour", "Stroma / Vascular", "Myeloid", "T / NK", "Other Immune"),
    name = NULL
  ) +
  scale_y_continuous(expand = c(0.01, 0), breaks = c(0, 25, 50, 75, 100)) +
  labs(
    title    = "Chemoradiation drives rapid compositional turnover",
    subtitle = "Tumour depletion & myeloid surge dominate bulk tissue shifts (4 paired patients)",
    x = NULL, y = "Compartment share (%)"
  ) +
  theme_pub(9.5) +
  theme(
    axis.text.x = element_text(angle = 25, hjust = 1, size = 7.8),
    legend.position = "bottom",
    legend.key.size = unit(0.32, "cm"),
    legend.text = element_text(size = 7.6),
    panel.grid.major.x = element_blank()
  )

## E2 (right): Cell-intrinsic E7_UP & viral E7 trajectories inside tumour cells
e2_df <- rt_tum_qc
e2_df$time   <- factor(e2_df$time, levels = c("preRT", "onRT1", "onRT2"))
e2_df$case_f <- factor(unname(pt_lbl_map[e2_df$caseID]), levels = unname(pt_lbl_map))
e2_df$viral_E7 <- ifelse(e2_df$caseID %in% c("CE322", "CE326"), e2_df$HPV16_E7, e2_df$HPV18_E7)

e2_long <- rbind(
  data.frame(case_f = e2_df$case_f, time = e2_df$time, metric = "E7_UP score (tumour cells)", val = e2_df$E7_UP),
  data.frame(case_f = e2_df$case_f, time = e2_df$time, metric = "Viral E7 mRNA (HPV16/18)",   val = e2_df$viral_E7)
)
e2_long$metric <- factor(e2_long$metric, levels = c("E7_UP score (tumour cells)", "Viral E7 mRNA (HPV16/18)"))

e2_clean <- e2_long[!is.na(e2_long$val), ]
pE2 <- ggplot(e2_clean, aes(x = time, y = val, color = case_f, group = case_f)) +
  geom_line(aes(linetype = ifelse(case_f == "CE322 (HPV16)", "dashed", "solid")),
            linewidth = 0.9, show.legend = FALSE) +
  scale_linetype_identity() +
  geom_point(size = 2.4) +
  facet_wrap(~ metric, scales = "free_y", nrow = 1) +
  scale_color_manual(
    values = c(
      "CE322 (HPV16)" = "#878787",
      "CE323 (HPV18)" = "#B2182B",
      "CE326 (HPV16)" = "#2166AC",
      "CE331 (HPV18)" = "#1B7837"
    ),
    name = NULL
  ) +
  labs(
    title    = "Cell-intrinsic E7_UP tracks viral E7 under RT",
    subtitle = "Mean log1p(CP10K) inside Epithelial / Tumour cells (arms with >=20 cells)",
    x = NULL, y = "Mean expression"
  ) +
  theme_pub(9.5) +
  theme(
    axis.text.x = element_text(angle = 25, hjust = 1, size = 7.8),
    legend.position = "bottom",
    legend.text = element_text(size = 7.6)
  )

## Combine all 5 panels cleanly via patchwork
row1 <- (pA | pB) + plot_layout(widths = c(1.02, 1.18))
row2 <- (pC | pD) + plot_layout(widths = c(1.22, 0.98))
row3 <- (pE1 | pE2) + plot_layout(widths = c(1.12, 1.08))

fig6 <- (row1 / row2 / row3) +
  plot_layout(heights = c(1.18, 1.02, 0.78)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 13.5, color = "#111111"))

pdf_out1 <- file.path(OUT,    "figure_6.pdf")
png_out1 <- file.path(OUT,    "figure_6.png")
pdf_out2 <- file.path(FIGDIR, "figure_6.pdf")
png_out2 <- file.path(FIGDIR, "figure_6.png")

ggsave(pdf_out1, fig6, width = 12.2, height = 13.8, units = "in", bg = "white")
ggsave(png_out1, fig6, width = 12.2, height = 13.8, units = "in", dpi = 300, bg = "white")
file.copy(pdf_out1, pdf_out2, overwrite = TRUE)
file.copy(png_out1, png_out2, overwrite = TRUE)

log_l("Saved Figure 6 PDF & 300 DPI PNG to:")
log_l("  ", pdf_out1)
log_l("  ", png_out1)
log_l("  (and copied to results/figures/)")

writeLines(capture.output(sessionInfo()), file.path(RES, "session", "sessionInfo_09e_fig6.txt"))
log_l("\nDone! Summary written to: ", out_txt)
