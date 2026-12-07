## ============================================================================
## R/07_revision_analyses.R
## Targeted revision analyses addressing peer-review critiques (non-destructive)
## Writes all outputs to results/07_revision/
## ============================================================================

setwd("D:/medical virology/HPV-transcriptomics/hpv-reanalysis")
PROJ    <- getwd()
DATA    <- file.path(PROJ, "data")
RES     <- file.path(PROJ, "results")
OUT     <- file.path(RES, "07_revision")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(survival)
  library(msigdbr)
})

summary_txt <- file.path(OUT, "07_revision_summary.txt")
writeLines(paste("=== 07 REVISION ANALYSES SUMMARY ===", Sys.time()), summary_txt)
log_out <- function(...) {
  txt <- paste0(..., collapse = "")
  cat(txt, "\n")
  cat(txt, "\n", file = summary_txt, append = TRUE)
}
log_tbl <- function(df, title = NULL) {
  if (!is.null(title)) log_out("\n--- ", title, " ---")
  for (l in capture.output(print(df, row.names = FALSE))) log_out(l)
}

## Safe MSigDB loader compatible with both old and new msigdbr versions
fetch_msig <- function(cat_code, subcat_code = NULL) {
  fml <- names(formals(msigdbr::msigdbr))
  df <- if ("collection" %in% fml) {
    if (is.null(subcat_code)) msigdbr::msigdbr(species = "Homo sapiens", collection = cat_code)
    else msigdbr::msigdbr(species = "Homo sapiens", collection = cat_code, subcollection = subcat_code)
  } else {
    if (is.null(subcat_code)) msigdbr::msigdbr(species = "Homo sapiens", category = cat_code)
    else msigdbr::msigdbr(species = "Homo sapiens", category = cat_code, subcategory = subcat_code)
  }
  split(unique(df[, c("gs_name", "gene_symbol")])$gene_symbol,
        unique(df[, c("gs_name", "gene_symbol")])$gs_name)
}

gs_all <- list(
  HALLMARK = fetch_msig("H"),
  REACTOME = fetch_msig("C2", "CP:REACTOME")
)

## ============================================================================
## 1. GSE235662: E6E7 vs pLXSN, eBayes overlap, continuous logFC concordance,
##    canonical E6/E7 target validation, and C5 gene sets
## ============================================================================
log_out("\n================ 1. GSE235662 REVISION CHECKS ================")
core_rds <- readRDS(file.path(RES, "01_core", "GSE235662_core_objects.rds"))
v235     <- core_rds$v
des235   <- core_rds$design
meta235  <- core_rds$meta
mp235    <- core_rds$mapping

## Auto-detect symbol vector inside mp235 safely
sym_vec235 <- if (!is.null(mp235$symbol)) {
  mp235$symbol
} else if (!is.null(mp235$symbols)) {
  mp235$symbols
} else {
  cand <- Filter(function(x) is.character(x) && length(x) == length(mp235$index), mp235)
  if (length(cand) > 0) cand[[1]] else names(mp235$index)
}
stopifnot(length(sym_vec235) == length(mp235$index))

cm_ext <- makeContrasts(
  C1_E6_vs_pLXSN   = E6 - pLXSN,
  C2_E7_vs_pLXSN   = E7 - pLXSN,
  C3_E6_vs_E7      = E6 - E7,
  C4_synergy       = E6E7 - E6 - E7 + pLXSN,
  C5_E6E7_vs_pLXSN = E6E7 - pLXSN,
  levels = des235
)
fit_base <- contrasts.fit(lmFit(v235, des235), cm_ext)
fit_ext  <- eBayes(fit_base)
tfit_15  <- if ("fc" %in% names(formals(limma::treat))) {
  limma::treat(fit_base, fc = 1.5)
} else {
  limma::treat(fit_base, lfc = log2(1.5))
}

## 1a. Contrast summary including C5_E6E7_vs_pLXSN
c_names <- colnames(cm_ext)
csum <- do.call(rbind, lapply(c_names, function(cn) {
  tt <- topTable(fit_ext, coef = cn, number = Inf, sort.by = "none")
  tr <- topTreat(tfit_15, coef = cn, number = Inf, sort.by = "none")
  data.frame(
    contrast       = cn,
    n_tested       = nrow(tt),
    eBayes_up      = sum(tt$adj.P.Val < 0.05 & tt$logFC > 0),
    eBayes_down    = sum(tt$adj.P.Val < 0.05 & tt$logFC < 0),
    eBayes_total   = sum(tt$adj.P.Val < 0.05),
    treat1.5_up    = sum(tr$adj.P.Val < 0.05 & tr$logFC > 0),
    treat1.5_down  = sum(tr$adj.P.Val < 0.05 & tr$logFC < 0),
    treat1.5_total = sum(tr$adj.P.Val < 0.05)
  )
}))
write.csv(csum, file.path(OUT, "01a_GSE235662_contrast_summary_with_C5.csv"), row.names = FALSE)
log_tbl(csum, "1a. GSE235662 contrast summary (including C5_E6E7_vs_pLXSN)")

## 1b. Overlap at eBayes FDR < 0.05
tt_c1 <- topTable(fit_ext, coef = "C1_E6_vs_pLXSN",   number = Inf, sort.by = "none")
tt_c2 <- topTable(fit_ext, coef = "C2_E7_vs_pLXSN",   number = Inf, sort.by = "none")
tt_c3 <- topTable(fit_ext, coef = "C3_E6_vs_E7",      number = Inf, sort.by = "none")
tt_c5 <- topTable(fit_ext, coef = "C5_E6E7_vs_pLXSN", number = Inf, sort.by = "none")

eb_c1 <- rownames(tt_c1)[tt_c1$adj.P.Val < 0.05]
eb_c2 <- rownames(tt_c2)[tt_c2$adj.P.Val < 0.05]
eb_c3 <- rownames(tt_c3)[tt_c3$adj.P.Val < 0.05]
eb_c5 <- rownames(tt_c5)[tt_c5$adj.P.Val < 0.05]
shared_eb   <- intersect(eb_c1, eb_c2)
same_dir_eb <- if (length(shared_eb) > 0) sum(sign(tt_c1[shared_eb, "logFC"]) == sign(tt_c2[shared_eb, "logFC"])) else 0
opp_dir_eb  <- length(shared_eb) - same_dir_eb

ov_eb <- data.frame(
  metric = c("eBayes_C1_only", "eBayes_C2_only", "eBayes_C1_and_C2_total",
             "eBayes_C1_and_C2_same_dir", "eBayes_C1_and_C2_opp_dir",
             "eBayes_C3_total", "eBayes_C3_not_in_C1_or_C2", "eBayes_C5_E6E7_total"),
  n = c(length(setdiff(eb_c1, eb_c2)), length(setdiff(eb_c2, eb_c1)),
        length(shared_eb), same_dir_eb, opp_dir_eb,
        length(eb_c3), length(setdiff(eb_c3, union(eb_c1, eb_c2))), length(eb_c5))
)
write.csv(ov_eb, file.path(OUT, "01b_GSE235662_eBayes_overlap.csv"), row.names = FALSE)
log_tbl(ov_eb, "1b. GSE235662 gene-level overlap at eBayes FDR < 0.05")

## 1c. Continuous genome-wide concordance (logFC and moderated t)
lfc_mat <- cbind(C1_E6 = tt_c1$logFC, C2_E7 = tt_c2$logFC, C5_E6E7 = tt_c5$logFC)
t_mat   <- cbind(C1_E6 = tt_c1$t,     C2_E7 = tt_c2$t,     C5_E6E7 = tt_c5$t)
pairs <- list(c("C1_E6", "C2_E7"), c("C1_E6", "C5_E6E7"), c("C2_E7", "C5_E6E7"))
conc_df <- do.call(rbind, lapply(pairs, function(pr) {
  a <- pr[1]; b <- pr[2]
  data.frame(
    pair         = paste(a, "vs", b),
    n_genes      = nrow(lfc_mat),
    pearson_lfc  = round(cor(lfc_mat[, a], lfc_mat[, b]), 4),
    spearman_lfc = round(cor(lfc_mat[, a], lfc_mat[, b], method = "spearman"), 4),
    pearson_t    = round(cor(t_mat[, a], t_mat[, b]), 4),
    spearman_t   = round(cor(t_mat[, a], t_mat[, b], method = "spearman"), 4)
  )
}))
write.csv(conc_df, file.path(OUT, "01c_GSE235662_continuous_concordance.csv"), row.names = FALSE)
log_tbl(conc_df, "1c. GSE235662 genome-wide continuous concordance")

## 1d. Canonical E6/p53 and E7/RB/E2F target gene validation
sym_stats <- read.csv(file.path(RES, "01_core", "de", "symbol_level_stats_all_contrasts.csv"),
                      stringsAsFactors = FALSE)
markers <- c("TP53", "CDKN1A", "MDM2", "BBC3", "GDF15", "BTG2", "FAS", "NOTCH1",
             "RB1", "RBL1", "RBL2", "CDKN2A", "E2F1", "E2F2", "CCNE1", "CCNE2",
             "MCM2", "MCM4", "MCM6", "PCNA", "MKI67", "TOP2A", "CDK2")
m_sub <- sym_stats[sym_stats$symbol %in% markers &
                   sym_stats$contrast %in% c("C1_E6_vs_pLXSN", "C2_E7_vs_pLXSN", "C3_E6_vs_E7"), ]
m_wide <- reshape(m_sub[, c("symbol", "contrast", "logFC", "adj.P.Val")],
                  idvar = "symbol", timevar = "contrast", direction = "wide")
c5_sym <- data.frame(
  symbol            = sym_vec235,
  logFC.C5_E6E7     = tt_c5$logFC[mp235$index],
  adj.P.Val.C5_E6E7 = tt_c5$adj.P.Val[mp235$index],
  stringsAsFactors  = FALSE
)
m_wide <- merge(m_wide, c5_sym[c5_sym$symbol %in% markers, ], by = "symbol", all.x = TRUE)
m_wide <- m_wide[match(intersect(markers, m_wide$symbol), m_wide$symbol), ]
num_cols <- sapply(m_wide, is.numeric)
m_wide[num_cols] <- lapply(m_wide[num_cols], function(x) signif(x, 3))
write.csv(m_wide, file.path(OUT, "01d_GSE235662_canonical_markers.csv"), row.names = FALSE)
log_tbl(m_wide, "1d. Canonical E6/p53 and E7/RB/E2F marker genes in GSE235662")

## 1e. Original authors' paired file header + viral transcripts check
auth_file <- file.path(DATA, "GSE235662_diff_gene_expr_paired.txt.gz")
if (file.exists(auth_file)) {
  hdr_auth <- readLines(gzfile(auth_file), n = 2)
  log_out("\n--- 1e. Original authors' paired DE file header ---")
  log_out("Header: ", hdr_auth[1])
}
all_ids235 <- read.delim(file.path(DATA, "GSE235662_count_table.txt"), check.names = FALSE)[, 1]
viral_hits <- grep("HPV|E6|E7|pLXSN", all_ids235, ignore.case = TRUE, value = TRUE)
log_out("Viral transcript IDs in GSE235662 count table: ",
        if (length(viral_hits) == 0) "NONE (aligned to human genome only)" else paste(viral_hits, collapse = ", "))

## 1f. C5_E6E7_vs_pLXSN gene-set summary (camera vs fry)
v_sym235 <- v235[mp235$index, ]
rownames(v_sym235$E) <- sym_vec235
idx235_h <- ids2indices(gs_all$HALLMARK, rownames(v_sym235$E))
idx235_r <- ids2indices(gs_all$REACTOME, rownames(v_sym235$E))
fry_c5_h <- fry(v_sym235,    index = idx235_h, design = des235, contrast = cm_ext[, "C5_E6E7_vs_pLXSN"])
fry_c5_r <- fry(v_sym235,    index = idx235_r, design = des235, contrast = cm_ext[, "C5_E6E7_vs_pLXSN"])
cam_c5_h <- camera(v_sym235, index = idx235_h, design = des235, contrast = cm_ext[, "C5_E6E7_vs_pLXSN"])
cam_c5_r <- camera(v_sym235, index = idx235_r, design = des235, contrast = cm_ext[, "C5_E6E7_vs_pLXSN"])
c5_gs <- data.frame(
  contrast          = "C5_E6E7_vs_pLXSN",
  collection        = c("HALLMARK", "REACTOME"),
  camera_preset_sig = c(sum(cam_c5_h$FDR < 0.05), sum(cam_c5_r$FDR < 0.05)),
  fry_sig           = c(sum(fry_c5_h$FDR < 0.05), sum(fry_c5_r$FDR < 0.05)),
  fry_mixed_sig     = c(sum(fry_c5_h$FDR.Mixed < 0.05), sum(fry_c5_r$FDR.Mixed < 0.05))
)
write.csv(c5_gs, file.path(OUT, "01f_GSE235662_C5_genesets.csv"), row.names = FALSE)
log_tbl(c5_gs, "1f. C5_E6E7_vs_pLXSN gene-set summary (camera vs fry)")

## ============================================================================
## 2. GSE308563: fry on OnTarget (for Fig 2A) + fry & igc table for E6oe (Fig 3D)
## ============================================================================
log_out("\n================ 2. GSE308563 REVISION CHECKS ================")
mir_rds <- readRDS(file.path(RES, "02_mirror", "GSE308563_mirror_objects.rds"))
v308    <- mir_rds$v
des308  <- mir_rds$design
cm308   <- mir_rds$cm

idx308_h <- ids2indices(gs_all$HALLMARK, rownames(v308$E))
idx308_r <- ids2indices(gs_all$REACTOME, rownames(v308$E))
fry308_ont_h <- fry(v308,    index = idx308_h, design = des308, contrast = cm308[, "OnTarget_WT_minus_C51S"])
fry308_ont_r <- fry(v308,    index = idx308_r, design = des308, contrast = cm308[, "OnTarget_WT_minus_C51S"])
cam308_ont_h <- camera(v308, index = idx308_h, design = des308, contrast = cm308[, "OnTarget_WT_minus_C51S"])
cam308_ont_r <- camera(v308, index = idx308_r, design = des308, contrast = cm308[, "OnTarget_WT_minus_C51S"])

ont_2a <- data.frame(
  dataset           = "GSE308563_OnTarget",
  collection        = c("HALLMARK", "REACTOME", "POOLED"),
  camera_preset_sig = c(sum(cam308_ont_h$FDR < 0.05), sum(cam308_ont_r$FDR < 0.05),
                        sum(cam308_ont_h$FDR < 0.05) + sum(cam308_ont_r$FDR < 0.05)),
  fry_sig           = c(sum(fry308_ont_h$FDR < 0.05), sum(fry308_ont_r$FDR < 0.05),
                        sum(fry308_ont_h$FDR < 0.05) + sum(fry308_ont_r$FDR < 0.05)),
  fry_mixed_sig     = c(sum(fry308_ont_h$FDR.Mixed < 0.05), sum(fry308_ont_r$FDR.Mixed < 0.05),
                        sum(fry308_ont_h$FDR.Mixed < 0.05) + sum(fry308_ont_r$FDR.Mixed < 0.05))
)
write.csv(ont_2a, file.path(OUT, "02a_GSE308563_OnTarget_camera_vs_fry.csv"), row.names = FALSE)
log_tbl(ont_2a, "2a. GSE308563 OnTarget gene sets: camera vs fry (for Fig 2A)")

## E6oe_UP / E6oe_DOWN under preset, estimated, and fry across all 5 contrasts
c1_sym <- sym_stats[sym_stats$contrast == "C1_E6_vs_pLXSN", ]
e6_sets_308 <- list(
  E6oe_UP_treat1.5   = unique(c1_sym$symbol[!is.na(c1_sym$treat1.5x_FDR) & c1_sym$treat1.5x_FDR < 0.05 & c1_sym$logFC > 0]),
  E6oe_DOWN_treat1.5 = unique(c1_sym$symbol[!is.na(c1_sym$treat1.5x_FDR) & c1_sym$treat1.5x_FDR < 0.05 & c1_sym$logFC < 0]),
  E6_UP_eBayes       = unique(c1_sym$symbol[!is.na(c1_sym$adj.P.Val) & c1_sym$adj.P.Val < 0.05 & c1_sym$logFC > 0]),
  E6_DOWN_eBayes     = unique(c1_sym$symbol[!is.na(c1_sym$adj.P.Val) & c1_sym$adj.P.Val < 0.05 & c1_sym$logFC < 0])
)
idx_e6_308 <- ids2indices(e6_sets_308, rownames(v308$E))

e6_308_all <- do.call(rbind, lapply(colnames(cm308), function(cn) {
  fr <- fry(v308,    index = idx_e6_308, design = des308, contrast = cm308[, cn], sort = "none")
  cp <- camera(v308, index = idx_e6_308, design = des308, contrast = cm308[, cn], inter.gene.cor = 0.01, sort = FALSE)
  ce <- camera(v308, index = idx_e6_308, design = des308, contrast = cm308[, cn], inter.gene.cor = NA,   sort = FALSE)
  data.frame(
    contrast       = cn,
    gene_set       = rownames(fr),
    NGenes         = fr$NGenes,
    dir_cam_preset = cp$Direction, p_cam_preset = signif(cp$PValue, 3),
    cor_est        = round(ce$Correlation, 4),
    dir_cam_est    = ce$Direction, p_cam_est    = signif(ce$PValue, 3),
    dir_fry        = fr$Direction, p_fry        = signif(fr$PValue, 3),
    p_fry_mixed    = signif(fr$PValue.Mixed, 3)
  )
}))
write.csv(e6_308_all, file.path(OUT, "02b_GSE308563_E6sig_camera_and_fry.csv"), row.names = FALSE)
log_tbl(e6_308_all[grepl("treat1.5", e6_308_all$gene_set), ], "2b. E6oe_UP/DOWN in GSE308563 (preset, estimated, and fry)")

## Exact FDR for top OnTarget Hallmark pathways (for Fig 3C label fix)
cam308_all <- read.csv(file.path(RES, "02_mirror", "genesets", "GSE308563_camera.csv"), stringsAsFactors = FALSE)
ont_h_top  <- cam308_all[cam308_all$contrast == "OnTarget_WT_minus_C51S" & cam308_all$collection == "HALLMARK", ]
ont_h_top  <- ont_h_top[order(ont_h_top$FDR), ]
write.csv(ont_h_top, file.path(OUT, "02c_GSE308563_OnTarget_HALLMARK_exact.csv"), row.names = FALSE)
log_tbl(head(ont_h_top, 12), "2c. Exact FDR values for GSE308563 OnTarget Hallmark")

## ============================================================================
## 3. GSE228187: Correlation-aware camera & fry (replaces binomial test)
## ============================================================================
log_out("\n================ 3. GSE228187 CORRELATION-AWARE TESTS ================")
raw228 <- read.delim(gzfile(file.path(DATA, "GSE228187_raw_counts_GRCh38.p13_NCBI.tsv.gz")),
                     check.names = FALSE, stringsAsFactors = FALSE)
ann228 <- read.csv(file.path(RES, "03c_GSE228187", "01_sample_annotation.csv"), stringsAsFactors = FALSE)
cnt228 <- as.matrix(raw228[, ann228$sample])
rownames(cnt228) <- as.character(raw228[[1]])
grp228 <- factor(ann228$group)
des228 <- model.matrix(~ 0 + grp228)
colnames(des228) <- sub("^grp228", "", colnames(des228))

dge228  <- DGEList(counts = cnt228, group = grp228)
keep228 <- filterByExpr(dge228, group = grp228)
dge228  <- calcNormFactors(dge228[keep228, , keep.lib.sizes = FALSE])
v228    <- voom(dge228, des228, plot = FALSE)

suppressPackageStartupMessages(library(org.Hs.eg.db))
syms228  <- mapIds(org.Hs.eg.db, keys = rownames(v228$E), keytype = "ENTREZID",
                   column = "SYMBOL", multiVals = "first")
ok228    <- !is.na(syms228) & syms228 != ""
means228 <- rowMeans(v228$E[ok228, ])
ord228   <- order(means228, decreasing = TRUE)
idx_k228 <- which(ok228)[ord228]
sym_o228 <- syms228[idx_k228]
dedup228 <- !duplicated(sym_o228)
v228_sym <- v228[idx_k228[dedup228], ]
rownames(v228_sym$E) <- sym_o228[dedup228]

cm228 <- makeContrasts(
  g16E5_vs_Ctrl  = g16E5 - Control,
  g16E6_vs_Ctrl  = g16E6 - Control,
  g16E7_vs_Ctrl  = g16E7 - Control,
  g84E5_vs_Ctrl  = g84E5 - Control,
  g84E6_vs_Ctrl  = g84E6 - Control,
  g84E7_vs_Ctrl  = g84E7 - Control,
  g16E6_vs_g16E5 = g16E6 - g16E5,
  g16E7_vs_g16E5 = g16E7 - g16E5,
  g84E6_vs_g84E5 = g84E6 - g84E5,
  g84E7_vs_g84E5 = g84E7 - g84E5,
  g16E5_vs_g84E5 = g16E5 - g84E5,
  g16E6_vs_g84E6 = g16E6 - g84E6,
  g16E7_vs_g84E7 = g16E7 - g84E7,
  levels = des228
)

tcga_rds <- readRDS(file.path(RES, "04_tcga", "TCGA_validation_objects.rds"))
sigs228 <- list(
  E6_UP   = tcga_rds$SIGS$E6$up,
  E6_DOWN = tcga_rds$SIGS$E6$down,
  E7_UP   = tcga_rds$SIGS$E7$up,
  E7_DOWN = tcga_rds$SIGS$E7$down
)
idx_sig228 <- ids2indices(sigs228, rownames(v228_sym$E))

res228_gst <- do.call(rbind, lapply(colnames(cm228), function(cn) {
  cp <- camera(v228_sym, index = idx_sig228, design = des228, contrast = cm228[, cn], inter.gene.cor = 0.01, sort = FALSE)
  ce <- camera(v228_sym, index = idx_sig228, design = des228, contrast = cm228[, cn], inter.gene.cor = NA,   sort = FALSE)
  fr <- fry(v228_sym,    index = idx_sig228, design = des228, contrast = cm228[, cn], sort = "none")
  data.frame(
    contrast       = cn,
    signature      = rownames(fr),
    NGenes         = fr$NGenes,
    dir_cam_preset = cp$Direction, p_cam_preset = cp$PValue,
    cor_est        = round(ce$Correlation, 4),
    dir_cam_est    = ce$Direction, p_cam_est    = ce$PValue,
    dir_fry        = fr$Direction, p_fry        = fr$PValue,
    p_fry_mixed    = fr$PValue.Mixed
  )
}))
res228_gst$FDR_cam_preset <- ave(res228_gst$p_cam_preset, res228_gst$signature, FUN = function(x) p.adjust(x, "BH"))
res228_gst$FDR_cam_est    <- ave(res228_gst$p_cam_est,    res228_gst$signature, FUN = function(x) p.adjust(x, "BH"))
res228_gst$FDR_fry        <- ave(res228_gst$p_fry,        res228_gst$signature, FUN = function(x) p.adjust(x, "BH"))

write.csv(res228_gst, file.path(OUT, "03a_GSE228187_camera_and_fry.csv"), row.names = FALSE)
show228 <- res228_gst[res228_gst$signature == "E7_UP" &
                      res228_gst$contrast %in% c("g16E5_vs_Ctrl", "g16E6_vs_Ctrl", "g16E7_vs_Ctrl",
                                                 "g84E5_vs_Ctrl", "g84E6_vs_Ctrl", "g84E7_vs_Ctrl",
                                                 "g16E7_vs_g16E5", "g84E7_vs_g84E5", "g16E7_vs_g84E7"),
                      c("contrast", "NGenes", "dir_cam_preset", "p_cam_preset", "cor_est", "p_cam_est", "dir_fry", "p_fry", "FDR_fry")]
for (col in c("p_cam_preset", "p_cam_est", "p_fry", "FDR_fry")) show228[[col]] <- signif(show228[[col]], 3)
log_tbl(show228, "3a. GSE228187 E7_UP under correlation-aware camera & fry")

qc228 <- data.frame(
  sample         = ann228$sample,
  group          = ann228$group,
  lib_size_M     = round(colSums(cnt228) / 1e6, 2),
  genes_detected = colSums(cnt228 > 0)
)
write.csv(qc228, file.path(OUT, "03b_GSE228187_sample_qc.csv"), row.names = FALSE)

## ============================================================================
## 4. TCGA-HNSC: Stratified bootstrap 95% CIs for AUCs in Figure 4A
## ============================================================================
log_out("\n================ 4. TCGA-HNSC AUC 95% CIs ================")
hn_sc <- read.csv(file.path(RES, "04_tcga", "scores", "TCGA_HNSC_signature_scores.csv"), stringsAsFactors = FALSE)
hn_cl <- read.delim(file.path(DATA, "TCGA_HNSC_clinical_patient_pancanatlas.txt"),
                    comment.char = "#", quote = "", stringsAsFactors = FALSE)
hn_m  <- merge(hn_sc, hn_cl[, c("PATIENT_ID", "SUBTYPE")], by = "PATIENT_ID")
hn_m  <- hn_m[hn_m$SUBTYPE %in% c("HNSC_HPV+", "HNSC_HPV-"), ]
hn_m$y <- as.integer(hn_m$SUBTYPE == "HNSC_HPV+")

calc_auc <- function(score, y) {
  r <- rank(score)
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

set.seed(42)
B <- 2000
idx1 <- which(hn_m$y == 1); idx0 <- which(hn_m$y == 0)
auc_ci <- do.call(rbind, lapply(c("E6", "E7", "OnTarget", "proliferation"), function(sn) {
  sc <- hn_m[[sn]]
  a0 <- calc_auc(sc, hn_m$y)
  boots <- replicate(B, {
    i1 <- sample(idx1, length(idx1), replace = TRUE)
    i0 <- sample(idx0, length(idx0), replace = TRUE)
    calc_auc(sc[c(i1, i0)], c(rep(1L, length(i1)), rep(0L, length(i0))))
  })
  qs <- quantile(boots, c(0.025, 0.975))
  data.frame(
    signature = sn, n_HPV_pos = length(idx1), n_HPV_neg = length(idx0),
    AUC = round(a0, 3), CI_low = round(qs[1], 3), CI_high = round(qs[2], 3)
  )
}))
write.csv(auc_ci, file.path(OUT, "04a_HNSC_AUC_95CI.csv"), row.names = FALSE)
log_tbl(auc_ci, "4a. TCGA-HNSC AUCs with 2000-draw stratified bootstrap 95% CIs")

## ============================================================================
## 5. TCGA-CESC & GSE44001: Proportional hazards (cox.zph) & BH multiplicity
## ============================================================================
log_out("\n================ 5. SURVIVAL PH TESTS & BH MULTIPLICITY ================")
ce_df <- read.csv(file.path(RES, "05b_e7down", "00_analysis_frame_with_new_scores.csv"), stringsAsFactors = FALSE)
ce_df$stage2    <- factor(ce_df$stage2)
ce_df$histology <- factor(ce_df$histology)
ce_df$RT        <- factor(ce_df$RT, levels = c("No", "Yes"))

ph_list <- list(
  CESC_e7down_OS        = coxph(Surv(OS_time, OS_event) ~ e7_down + age + stage2 + histology, data = ce_df),
  CESC_e7down_DSS       = coxph(Surv(DSS_time, DSS_event) ~ e7_down + age + stage2 + histology, data = ce_df),
  CESC_e7down_OS_stroma = coxph(Surv(OS_time, OS_event) ~ e7_down + stroma + age + stage2 + histology, data = ce_df),
  CESC_e7down_OS_RTyes  = coxph(Surv(OS_time, OS_event) ~ e7_down + age + stage2 + histology, data = ce_df[which(ce_df$RT == "Yes"), ]),
  CESC_3block_OS        = coxph(Surv(OS_time, OS_event) ~ ECM_core + PCDH_cluster + other + age + stage2 + histology, data = ce_df),
  CESC_E7xRT_OS         = coxph(Surv(OS_time, OS_event) ~ E7_parent * RT + age + stage2 + histology, data = ce_df[!is.na(ce_df$RT), ])
)
gse44_df <- read.csv(file.path(RES, "05c_GSE44001", "05_clinical_with_scores.csv"), stringsAsFactors = FALSE)
ph_list$GSE44001_e7down_DFS <- coxph(Surv(dfs_time, dfs_event) ~ e7_down + stage_grp + diameter, data = gse44_df)

ph_res <- do.call(rbind, lapply(names(ph_list), function(nm) {
  zp <- cox.zph(ph_list[[nm]])$table
  data.frame(
    model        = nm,
    primary_term = rownames(zp)[1],
    primary_p    = round(zp[1, "p"], 4),
    global_chisq = round(zp["GLOBAL", "chisq"], 3),
    global_df    = zp["GLOBAL", "df"],
    global_p     = round(zp["GLOBAL", "p"], 4)
  )
}))
write.csv(ph_res, file.path(OUT, "05a_survival_cox_zph.csv"), row.names = FALSE)
log_tbl(ph_res, "5a. Proportional hazards diagnostics (cox.zph)")

aimA <- read.csv(file.path(RES, "05_mechanism", "aimA_radiation", "CESC_radiation_stratified_cox.csv"), stringsAsFactors = FALSE)
aimB <- read.csv(file.path(RES, "05_mechanism", "aimB_subarms", "arm_cox_models.csv"), stringsAsFactors = FALSE)
aimC <- read.csv(file.path(RES, "05_mechanism", "aimC_immune", "E7_adjusted_for_immune_cox.csv"), stringsAsFactors = FALSE)
strM <- read.csv(file.path(RES, "05b_e7down", "02_stromal_adjustment_cox.csv"), stringsAsFactors = FALSE)
blkM <- read.csv(file.path(RES, "05b_e7down", "03_block_cox_models.csv"), stringsAsFactors = FALSE)

aimA$p_BH_family <- p.adjust(aimA$p, "BH")
aimC$p_BH_family <- p.adjust(aimC$p, "BH")
strM$p_BH_family <- p.adjust(strM$p, "BH")
blkM$p_BH_family <- p.adjust(blkM$p, "BH")

surv_master <- rbind(
  data.frame(family = "AimA_radiation", aimA[, c("analysis", "endpoint", "term", "n", "events", "HR", "CI_low", "CI_high", "z", "p", "p_BH_family")]),
  data.frame(family = "AimB_subarms",   analysis = aimB$analysis, endpoint = aimB$endpoint, term = aimB$term,
             n = aimB$n, events = aimB$events, HR = aimB$HR, CI_low = aimB$CI_low, CI_high = aimB$CI_high,
             z = aimB$z, p = aimB$p, p_BH_family = aimB$p_BH_across_arms),
  data.frame(family = "AimC_immune",    aimC[, c("analysis", "endpoint", "term", "n", "events", "HR", "CI_low", "CI_high", "z", "p", "p_BH_family")]),
  data.frame(family = "05b_stromal",    strM[, c("analysis", "endpoint", "term", "n", "events", "HR", "CI_low", "CI_high", "z", "p", "p_BH_family")]),
  data.frame(family = "05b_blocks",     blkM[, c("analysis", "endpoint", "term", "n", "events", "HR", "CI_low", "CI_high", "z", "p", "p_BH_family")])
)
surv_master$p_BH_global_all_models <- p.adjust(surv_master$p, "BH")
write.csv(surv_master, file.path(OUT, "05b_CESC_survival_master_with_BH.csv"), row.names = FALSE)
log_out(sprintf("\n5b. Compiled %d exploratory CESC survival models with family-wise and global BH FDR.", nrow(surv_master)))

key_surv <- surv_master[surv_master$analysis %in% c("A_full_cohort", "A_irradiated", "A_interaction_E7_x_RT",
                                                    "B_e7_down", "S_e7_down_unadjusted",
                                                    "S_e7_down_ADJUSTED_for_stroma",
                                                    "S_e7_down_irradiated_ADJUSTED_for_stroma",
                                                    "BLK_other_all_patients", "BLK_other_irradiated",
                                                    "BLK_ECM_core_all_patients") &
                        surv_master$endpoint == "OS",
                        c("family", "analysis", "HR", "p", "p_BH_family", "p_BH_global_all_models")]
for (col in c("p", "p_BH_family", "p_BH_global_all_models")) key_surv[[col]] <- signif(key_surv[[col]], 3)
log_tbl(key_surv, "Key CESC OS models with family-wise and global BH FDR")

## ============================================================================
## 6. SUPPLEMENTARY TABLES: Complete Signature Registry & Dataset QC Summary
## ============================================================================
log_out("\n================ 6. SUPPLEMENTARY TABLES ================")
dis_rds <- readRDS(file.path(RES, "05b_e7down", "e7down_dissection_objects.rds"))

sig_rows <- list(
  data.frame(signature = "E6_eBayes", direction = "up",   source_dataset = "GSE235662", source_contrast = "C1_E6_vs_pLXSN", criterion = "limma-voom eBayes FDR < 0.05 & logFC > 0", gene = sort(tcga_rds$SIGS$E6$up)),
  data.frame(signature = "E6_eBayes", direction = "down", source_dataset = "GSE235662", source_contrast = "C1_E6_vs_pLXSN", criterion = "limma-voom eBayes FDR < 0.05 & logFC < 0", gene = sort(tcga_rds$SIGS$E6$down)),
  data.frame(signature = "E6oe_treat1.5", direction = "up",   source_dataset = "GSE235662", source_contrast = "C1_E6_vs_pLXSN", criterion = "limma::treat 1.5-fold FDR < 0.05 & logFC > 0", gene = sort(e6_sets_308$E6oe_UP_treat1.5)),
  data.frame(signature = "E6oe_treat1.5", direction = "down", source_dataset = "GSE235662", source_contrast = "C1_E6_vs_pLXSN", criterion = "limma::treat 1.5-fold FDR < 0.05 & logFC < 0", gene = sort(e6_sets_308$E6oe_DOWN_treat1.5)),
  data.frame(signature = "E7_eBayes", direction = "up",   source_dataset = "GSE235662", source_contrast = "C2_E7_vs_pLXSN", criterion = "limma-voom eBayes FDR < 0.05 & logFC > 0", gene = sort(tcga_rds$SIGS$E7$up)),
  data.frame(signature = "E7_eBayes", direction = "down", source_dataset = "GSE235662", source_contrast = "C2_E7_vs_pLXSN", criterion = "limma-voom eBayes FDR < 0.05 & logFC < 0", gene = sort(tcga_rds$SIGS$E7$down)),
  data.frame(signature = "OnTarget_eBayes", direction = "up",   source_dataset = "GSE308563", source_contrast = "OnTarget_WT_minus_C51S", criterion = "limma-voom eBayes FDR < 0.05 & logFC > 0", gene = sort(tcga_rds$SIGS$OnTarget$up)),
  data.frame(signature = "OnTarget_eBayes", direction = "down", source_dataset = "GSE308563", source_contrast = "OnTarget_WT_minus_C51S", criterion = "limma-voom eBayes FDR < 0.05 & logFC < 0", gene = sort(tcga_rds$SIGS$OnTarget$down)),
  data.frame(signature = "CAF_stroma_panel", direction = "up",  source_dataset = "Literature (zero-overlap with e7_down)", source_contrast = "A priori panel", criterion = "21 canonical CAF/ECM markers", gene = sort(dis_rds$caf))
)
for (bn in names(dis_rds$blocks)) {
  sig_rows[[paste0("blk_", bn)]] <- data.frame(
    signature = paste0("e7_down_", bn), direction = "down",
    source_dataset = "GSE235662", source_contrast = "C2_E7_vs_pLXSN (partition of e7_down)",
    criterion = "Mutually exclusive gene-identity block", gene = sort(dis_rds$blocks[[bn]])
  )
}
sig_genes_df <- do.call(rbind, sig_rows)
write.csv(sig_genes_df, file.path(OUT, "Table_S1_signature_gene_lists.csv"), row.names = FALSE)

sig_summary_df <- aggregate(gene ~ signature + direction + source_dataset + source_contrast + criterion,
                            data = sig_genes_df, FUN = length)
names(sig_summary_df)[names(sig_summary_df) == "gene"] <- "n_genes"
write.csv(sig_summary_df, file.path(OUT, "Table_S1_signature_registry.csv"), row.names = FALSE)
log_tbl(sig_summary_df, "6a. Table S1: Complete signature registry")

qc235   <- read.csv(file.path(RES, "01_core", "qc", "sample_qc.csv"), stringsAsFactors = FALSE)
qc308   <- read.csv(file.path(RES, "02_mirror", "qc", "sample_qc.csv"), stringsAsFactors = FALSE)
qc_tcga <- read.csv(file.path(RES, "04_tcga", "qc", "cohort_summary.csv"), stringsAsFactors = FALSE)

qc_overview <- data.frame(
  dataset = c("GSE235662", "GSE308563", "GSE228187", "TCGA-HNSC", "TCGA-CESC", "GSE44001"),
  platform = c("Illumina RNA-seq", "Illumina RNA-seq", "Illumina RNA-seq",
               "Illumina RNA-seq (recount3)", "Illumina RNA-seq (recount3)", "Illumina WG-DASL v4 (GPL14951)"),
  n_samples = c(nrow(qc235), nrow(qc308), nrow(qc228),
                qc_tcga$n_patients[qc_tcga$cohort == "HNSC"],
                qc_tcga$n_patients[qc_tcga$cohort == "CESC"],
                nrow(gse44_df)),
  lib_size_M_median_range = c(
    sprintf("%.2f (%.2f-%.2f)", median(qc235$lib_size_M), min(qc235$lib_size_M), max(qc235$lib_size_M)),
    sprintf("%.2f (%.2f-%.2f)", median(qc308$lib_size_M), min(qc308$lib_size_M), max(qc308$lib_size_M)),
    sprintf("%.2f (%.2f-%.2f)", median(qc228$lib_size_M), min(qc228$lib_size_M), max(qc228$lib_size_M)),
    "recount3 normalised", "recount3 normalised", "Microarray (probe-level)"
  ),
  genes_retained = c(nrow(v235$E), nrow(v308$E), nrow(v228_sym$E),
                     qc_tcga$n_genes[qc_tcga$cohort == "HNSC"],
                     qc_tcga$n_genes[qc_tcga$cohort == "CESC"],
                     20819)
)
write.csv(qc_overview, file.path(OUT, "Table_S2_dataset_qc_overview.csv"), row.names = FALSE)
log_tbl(qc_overview, "6b. Table S2: Six-dataset QC overview")

writeLines(capture.output(sessionInfo()), file.path(RES, "session", "sessionInfo_07_revision.txt"))
log_out("\nDone! Summary written to: ", summary_txt)