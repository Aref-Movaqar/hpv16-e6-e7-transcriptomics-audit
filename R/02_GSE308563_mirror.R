## ---------------------------------------------------------------------------
## 02_GSE308563_mirror.R
##
## GSE308563: KTI-240, a covalent HPV16 E6 inhibitor, versus DMSO in
##   SiHa       (HPV16+, wild-type E6)          -> on-target arm
##   SiHa C51S  (E6 cysteine-to-serine knock-in) -> on-target control
##   RPE-1      (HPV-negative)                   -> selectivity control
## Three independent experiments per line, so the model blocks on experiment.
##
## This is the pharmacological mirror of GSE235662 C1: E6 gain of function in
## keratinocytes versus E6 loss of function in an HPV16+ cancer line. The two
## should run in opposite directions.
##
## Input (place in data/):
##   GSE308563_Raw_counts_all_samples.xlsx
## Requires 01_GSE235662_core.R to have been run first.
##
## Output: results/02_mirror/{qc,de,genesets,activity,crossdataset}
## ---------------------------------------------------------------------------

if (!exists("PROJ")) PROJ <- getwd()
source(file.path(PROJ, "R", "00_common.R"))

need(c("edgeR", "limma", "readxl", "msigdbr", "decoupleR"))
suppressPackageStartupMessages({ library(edgeR); library(limma) })

set.seed(1)
OUT      <- file.path(RES_DIR, "02_mirror")
CORE_OUT <- file.path(RES_DIR, "01_core")
FC_PRIMARY <- 1.5
FC_SENSITIVE <- 2.0

## ===========================================================================
## 1. Load
## ===========================================================================
message("\n== 1. Load ==")
xfile <- file.path(DATA_DIR, "GSE308563_Raw_counts_all_samples.xlsx")
if (!file.exists(xfile)) stop("Missing ", xfile)

## read_excel preserves the original column names, including the hyphens
raw  <- as.data.frame(readxl::read_excel(xfile))
META_COLS <- c("Gene Id", "Chr", "Start", "End", "Strand", "Length")
stopifnot(all(META_COLS %in% colnames(raw)))
scols <- setdiff(colnames(raw), META_COLS)
message("samples: ", paste(scols, collapse = ", "))
stopifnot(length(scols) == 18)

counts <- as.matrix(raw[, scols])
rownames(counts) <- raw[["Gene Id"]]
storage.mode(counts) <- "double"

## symbols are already HGNC and unique in this file, but do not assume it
if (any(duplicated(rownames(counts)))) {
  message("  collapsing ", sum(duplicated(rownames(counts))), " duplicate symbols")
  o <- order(rownames(counts), -rowMeans(counts))
  counts <- counts[o, ][!duplicated(rownames(counts)[o]), ]
}
counts <- counts[!is.na(rownames(counts)) & nzchar(rownames(counts)), ]
message("counts: ", nrow(counts), " genes x ", ncol(counts), " samples")

## column names look like S1-240 (line letter, experiment number, arm)
line_code <- substr(scols, 1, 1)
expno     <- substr(scols, 2, 2)
arm       <- ifelse(grepl("-240$", scols), "KTI240", "DMSO")
line      <- c(S = "SiHa_WT", C = "SiHa_C51S", R = "RPE1")[line_code]
stopifnot(!any(is.na(line)))

meta <- data.frame(
  sample     = scols,
  line       = factor(unname(line), levels = c("SiHa_WT", "SiHa_C51S", "RPE1")),
  arm        = factor(arm, levels = c("DMSO", "KTI240")),
  experiment = factor(expno, levels = c("1", "2", "3")),
  stringsAsFactors = FALSE)
meta$group <- factor(paste(meta$line, meta$arm, sep = "_"),
                     levels = c("SiHa_WT_DMSO", "SiHa_WT_KTI240",
                                "SiHa_C51S_DMSO", "SiHa_C51S_KTI240",
                                "RPE1_DMSO", "RPE1_KTI240"))
print(table(meta$group, meta$experiment))

## ===========================================================================
## 2. Filter, TMM, voom
## ===========================================================================
message("\n== 2. Filter / TMM / voom ==")
design <- model.matrix(~ 0 + group + experiment, data = meta)
colnames(design) <- sub("^group", "", colnames(design))
colnames(design) <- sub("^experiment", "exp_", colnames(design))
message("design columns: ", paste(colnames(design), collapse = ", "))
message("residual df = ", nrow(design) - qr(design)$rank)

dge  <- DGEList(counts = counts, samples = meta, group = meta$group)
keep <- filterByExpr(dge, group = meta$group)
dge  <- dge[keep, , keep.lib.sizes = FALSE]
dge  <- calcNormFactors(dge, method = "TMM")
message("genes retained: ", nrow(dge), " of ", nrow(counts))
v <- voom(dge, design, plot = FALSE)

pdf(file.path(ensure_dir(OUT, "qc"), "voom_mean_variance.pdf"), 6, 5)
invisible(voom(dge, design, plot = TRUE)); dev.off()

qc <- data.frame(
  sample = meta$sample, line = meta$line, arm = meta$arm,
  experiment = meta$experiment,
  lib_size_M = round(colSums(counts) / 1e6, 2),
  tmm_norm_factor = round(dge$samples$norm.factors, 4),
  genes_detected = colSums(counts > 0))
write_tab(qc, OUT, "qc", "sample_qc.csv")
print(qc)

pca <- pca_variance_table(v$E, meta, factors = c("line", "arm", "experiment"),
                          n_top = 1000, n_pc = 6)
write_tab(pca$table, OUT, "qc", "pca_variance_explained.csv")
print(pca$table)

## ===========================================================================
## 3. Differential expression
## ===========================================================================
message("\n== 3. Differential expression ==")
cm <- makeContrasts(
  SiHaWT_KTI_vs_DMSO   = SiHa_WT_KTI240   - SiHa_WT_DMSO,
  C51S_KTI_vs_DMSO     = SiHa_C51S_KTI240 - SiHa_C51S_DMSO,
  RPE1_KTI_vs_DMSO     = RPE1_KTI240      - RPE1_DMSO,
  ## on-target: the drug effect that depends on an intact E6 Cys-51
  OnTarget_WT_minus_C51S = (SiHa_WT_KTI240 - SiHa_WT_DMSO) -
                           (SiHa_C51S_KTI240 - SiHa_C51S_DMSO),
  ## selectivity: the drug effect specific to the HPV-positive line
  Selectivity_WT_minus_RPE1 = (SiHa_WT_KTI240 - SiHa_WT_DMSO) -
                              (RPE1_KTI240 - RPE1_DMSO),
  levels = design)

fit  <- lmFit(v, design)
fit2 <- contrasts.fit(fit, cm)
efit <- eBayes(fit2)
tfits <- list()
tfits[[paste0("treat", FC_PRIMARY, "x")]]   <- treat_fc(fit2, FC_PRIMARY)
tfits[[paste0("treat", FC_SENSITIVE, "x")]] <- treat_fc(fit2, FC_SENSITIVE)

summ <- summarise_contrasts(efit, tfits, colnames(cm))
write_tab(summ, OUT, "de", "contrast_summary.csv")
print(summ)

de_dir <- ensure_dir(OUT, "de")
for (cn in colnames(cm)) {
  tt <- topTable(efit, coef = cn, number = Inf, sort.by = "none")
  tt$symbol <- rownames(tt)
  for (tg in names(tfits)) {
    tr <- topTreat(tfits[[tg]], coef = cn, number = Inf, sort.by = "none")
    tt[[paste0(tg, "_P")]]   <- tr$P.Value
    tt[[paste0(tg, "_FDR")]] <- tr$adj.P.Val
  }
  tt <- tt[order(tt$P.Value), c("symbol", setdiff(colnames(tt), "symbol"))]
  write_tab(tt, de_dir, paste0(cn, ".csv"))
}

tmat <- do.call(cbind, lapply(colnames(cm), function(cn)
  topTable(efit, coef = cn, number = Inf, sort.by = "none")$t))
rownames(tmat) <- rownames(v$E); colnames(tmat) <- colnames(cm)
write_tab(data.frame(symbol = rownames(tmat), tmat), OUT, "de",
          "moderated_t_matrix.csv")

## ===========================================================================
## 4. camera and decoupleR
## ===========================================================================
message("\n== 4. camera ==")
gs  <- get_gene_sets()
cam <- run_camera(v, rownames(v$E), design, cm, gs,
                  file.path(OUT, "genesets"), "GSE308563")
h <- cam[cam$collection == "HALLMARK" & cam$contrast == "SiHaWT_KTI_vs_DMSO", ]
cat("\nTop Hallmark sets, SiHa WT KTI-240 vs DMSO:\n")
print(head(h[, c("gene_set", "NGenes", "Direction", "PValue", "FDR")], 10))

message("\n== 5. decoupleR ==")
act <- run_decoupler(tmat[, c("SiHaWT_KTI_vs_DMSO", "C51S_KTI_vs_DMSO",
                              "RPE1_KTI_vs_DMSO")],
                     file.path(OUT, "activity"), "GSE308563")
if (!is.null(act$progeny)) {
  cat("\nPROGENy pathway activity:\n")
  print(as.data.frame(act$progeny)[, c("condition", "source", "score", "p_value")])
}

## ===========================================================================
## 6. Cross-dataset: E6 gain of function versus E6 loss of function
## ===========================================================================
message("\n== 6. Cross-dataset concordance ==")
cross_dir <- ensure_dir(OUT, "crossdataset")

core_stats_file <- file.path(CORE_OUT, "de", "symbol_level_stats_all_contrasts.csv")
if (!file.exists(core_stats_file))
  stop("Run 01_GSE235662_core.R first; missing ", core_stats_file)
core <- read.csv(core_stats_file, stringsAsFactors = FALSE)
c1 <- core[core$contrast == "C1_E6_vs_pLXSN", ]

## ---- 6a. gene-level correlation ------------------------------------------
cor_rows <- list()
for (cn in c("SiHaWT_KTI_vs_DMSO", "C51S_KTI_vs_DMSO", "RPE1_KTI_vs_DMSO")) {
  mir <- topTable(efit, coef = cn, number = Inf, sort.by = "none")
  mir$symbol <- rownames(mir)
  m <- merge(c1[, c("symbol", "logFC", "t", "adj.P.Val")],
             mir[, c("symbol", "logFC", "t", "adj.P.Val")],
             by = "symbol", suffixes = c("_E6oe", "_KTI"))
  ## restricted set: responsive in at least one dataset
  sel <- m$adj.P.Val_E6oe < 0.05 | m$adj.P.Val_KTI < 0.05
  cor_rows[[cn]] <- data.frame(
    mirror_contrast = cn,
    n_common_genes  = nrow(m),
    pearson_t_all   = cor(m$t_E6oe, m$t_KTI),
    spearman_t_all  = cor(m$t_E6oe, m$t_KTI, method = "spearman"),
    pearson_logFC_all = cor(m$logFC_E6oe, m$logFC_KTI),
    n_responsive    = sum(sel),
    pearson_t_responsive  = if (sum(sel) > 10) cor(m$t_E6oe[sel], m$t_KTI[sel]) else NA,
    spearman_t_responsive = if (sum(sel) > 10)
      cor(m$t_E6oe[sel], m$t_KTI[sel], method = "spearman") else NA)
  write_tab(m, cross_dir, paste0("gene_level_", cn, "_vs_GSE235662_C1.csv"))
}
cross_cor <- do.call(rbind, cor_rows); rownames(cross_cor) <- NULL
write_tab(cross_cor, cross_dir, "gene_level_correlation_summary.csv")
cat("\nExpect a NEGATIVE correlation for SiHa WT (E6 inhibited reverses E6",
    "\noverexpression) and a correlation near zero for C51S and RPE-1.\n\n")
print(cross_cor)

## ---- 6b. directional test: the E6 signature as a gene set ----------------
## Stronger than a raw correlation. Build up- and down-regulated sets from
## GSE235662 C1 at the primary treat threshold, then ask camera whether they
## move in the opposite direction under E6 inhibition.
fdr_col <- paste0("treat", FC_PRIMARY, "x_FDR")
if (fdr_col %in% colnames(c1)) {
  sig_sets <- list(
    E6oe_UP   = unique(c1$symbol[c1[[fdr_col]] < 0.05 & c1$logFC > 0]),
    E6oe_DOWN = unique(c1$symbol[c1[[fdr_col]] < 0.05 & c1$logFC < 0]))
} else {
  ## older run of script 01 without the treat columns
  warning("no ", fdr_col, " column; falling back to eBayes FDR plus a ",
          FC_PRIMARY, "-fold cut")
  sig_sets <- list(
    E6oe_UP   = unique(c1$symbol[c1$adj.P.Val < 0.05 & c1$logFC >  log2(FC_PRIMARY)]),
    E6oe_DOWN = unique(c1$symbol[c1$adj.P.Val < 0.05 & c1$logFC < -log2(FC_PRIMARY)]))
}
message("E6 overexpression signature: ", length(sig_sets$E6oe_UP), " up, ",
        length(sig_sets$E6oe_DOWN), " down")

idx <- ids2indices(sig_sets, rownames(v$E), remove.empty = TRUE)
sig_cam <- do.call(rbind, lapply(colnames(cm), function(cn) {
  z <- camera(v, index = idx, design = design, contrast = cm[, cn])
  z$gene_set <- rownames(z); z$contrast <- cn; rownames(z) <- NULL; z
}))
write_tab(sig_cam, cross_dir, "E6_signature_camera_in_GSE308563.csv")
cat("\nE6-overexpression signature tested under E6 inhibition.\n",
    "Expect E6oe_UP = Down and E6oe_DOWN = Up in SiHa WT, and no clear\n",
    "direction in SiHa C51S or RPE-1.\n\n", sep = "")
print(sig_cam[, c("contrast", "gene_set", "NGenes", "Direction", "PValue", "FDR")])

## ---- 6c. gene-set level concordance --------------------------------------
core_cam_file <- file.path(CORE_OUT, "genesets", "GSE235662_camera.csv")
if (file.exists(core_cam_file)) {
  cc <- read.csv(core_cam_file, stringsAsFactors = FALSE)
  cc <- cc[cc$contrast == "C1_E6_vs_pLXSN", ]
  cc$score_E6oe <- camera_signed_score(cc)
  gs_rows <- list()
  for (cn in c("SiHaWT_KTI_vs_DMSO", "C51S_KTI_vs_DMSO", "RPE1_KTI_vs_DMSO")) {
    mm <- cam[cam$contrast == cn, ]
    mm$score_KTI <- camera_signed_score(mm)
    j <- merge(cc[, c("gene_set", "collection", "score_E6oe")],
               mm[, c("gene_set", "collection", "score_KTI")],
               by = c("gene_set", "collection"))
    write_tab(j, cross_dir, paste0("geneset_level_", cn, "_vs_GSE235662_C1.csv"))
    gs_rows[[cn]] <- data.frame(
      mirror_contrast = cn, n_sets = nrow(j),
      pearson  = cor(j$score_E6oe, j$score_KTI),
      spearman = cor(j$score_E6oe, j$score_KTI, method = "spearman"),
      pct_opposite_direction =
        round(100 * mean(sign(j$score_E6oe) != sign(j$score_KTI)), 1))
  }
  gs_sum <- do.call(rbind, gs_rows); rownames(gs_sum) <- NULL
  write_tab(gs_sum, cross_dir, "geneset_level_concordance_summary.csv")
  print(gs_sum)
} else {
  warning("camera output from script 01 not found; skipping set-level concordance")
}

## ===========================================================================
## 7. session
## ===========================================================================
ensure_dir(RES_DIR, "session")
writeLines(capture.output(sessionInfo()),
           file.path(RES_DIR, "session", "sessionInfo_02_GSE308563.txt"))
saveRDS(list(meta = meta, design = design, v = v, efit = efit, cm = cm,
             camera = cam, cross = cross_cor),
        file.path(OUT, "GSE308563_mirror_objects.rds"))
message("\nDone. Results under ", OUT)
