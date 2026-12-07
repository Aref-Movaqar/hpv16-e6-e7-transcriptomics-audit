## ---------------------------------------------------------------------------
## 01_GSE235662_core.R
##
## GSE235662: primary human keratinocytes transduced with pLXSN (empty),
## HPV16 E6, HPV16 E7, or HPV16 E6+E7. Four biological replicates per arm,
## each replicate a matched donor/batch, so the model blocks on donor.
##
## Input (place in data/):
##   GSE235662_count_table.txt
##
## Output: results/01_core/{qc,de,genesets,activity}
## ---------------------------------------------------------------------------

if (!exists("PROJ")) PROJ <- getwd()
source(file.path(PROJ, "R", "00_common.R"))

need(c("edgeR", "limma", "org.Hs.eg.db", "AnnotationDbi", "msigdbr", "decoupleR"))
suppressPackageStartupMessages({
  library(edgeR); library(limma)
})

set.seed(1)
OUT    <- file.path(RES_DIR, "01_core")
FC_PRIMARY   <- 1.5   # treat threshold, primary
FC_SENSITIVE <- 2.0   # treat threshold, sensitivity
OUTLIER <- "RNA_seq_E7_rep4"

## ===========================================================================
## 1. Load and annotate samples
## ===========================================================================
message("\n== 1. Load ==")
cfile <- file.path(DATA_DIR, "GSE235662_count_table.txt")
if (!file.exists(cfile)) stop("Missing ", cfile)

counts <- as.matrix(read.delim(cfile, row.names = 1, check.names = FALSE))
message("counts: ", nrow(counts), " genes x ", ncol(counts), " samples")

## sample names look like RNA_seq_E6_7_rep3
s     <- sub("^RNA_seq_", "", colnames(counts))
grp   <- sub("_rep\\d+$", "", s)
donor <- sub("^.*_(rep\\d+)$", "\\1", s)
grp   <- c(NT = "pLXSN", E6 = "E6", E7 = "E7", E6_7 = "E6E7")[grp]

meta <- data.frame(
  sample = colnames(counts),
  group  = factor(unname(grp),   levels = c("pLXSN", "E6", "E7", "E6E7")),
  donor  = factor(unname(donor), levels = paste0("rep", 1:4)),
  stringsAsFactors = FALSE)
stopifnot(!any(is.na(meta$group)), !any(is.na(meta$donor)))
print(table(meta$group, meta$donor))

## ===========================================================================
## 2. Filter, TMM-normalise, voom
## ===========================================================================
message("\n== 2. Filter / TMM / voom ==")

## A function, because the leave-one-out sensitivity analysis repeats the
## whole thing on a subset. Filtering and normalisation must be redone on the
## subset rather than carried over, or the sensitivity test is not honest.
build_voom <- function(counts, meta, design) {
  dge  <- DGEList(counts = counts, samples = meta, group = meta$group)
  ## group= reproduces the feasibility run; design= is the alternative when
  ## the blocking factor should also inform filtering.
  keep <- filterByExpr(dge, group = meta$group)
  dge  <- dge[keep, , keep.lib.sizes = FALSE]
  dge  <- calcNormFactors(dge, method = "TMM")
  v    <- voom(dge, design, plot = FALSE)
  list(dge = dge, v = v, keep = keep)
}

make_design <- function(meta) {
  d <- model.matrix(~ 0 + group + donor, data = meta)
  colnames(d) <- sub("^group", "", colnames(d))
  colnames(d) <- sub("^donor", "donor_", colnames(d))
  d
}

design <- make_design(meta)
message("design columns: ", paste(colnames(design), collapse = ", "))
message("residual df = ", nrow(design) - qr(design)$rank)

bv  <- build_voom(counts, meta, design)
dge <- bv$dge; v <- bv$v
message("genes retained by filterByExpr: ", nrow(dge), " of ", nrow(counts))

## voom mean-variance plot, for the supplement
pdf(file.path(ensure_dir(OUT, "qc"), "voom_mean_variance.pdf"), 6, 5)
invisible(voom(dge, design, plot = TRUE)); dev.off()

## ---- QC table -------------------------------------------------------------
E <- v$E
cormat <- cor(E)
within_cor <- vapply(seq_len(ncol(E)), function(i) {
  same <- meta$group == meta$group[i]; same[i] <- FALSE
  mean(cormat[i, same])
}, numeric(1))

qc <- data.frame(
  sample           = meta$sample,
  group            = meta$group,
  donor            = meta$donor,
  lib_size_M       = round(colSums(counts) / 1e6, 2),
  tmm_norm_factor  = round(dge$samples$norm.factors, 4),
  genes_detected   = colSums(counts > 0),
  mean_cor_all     = round(colMeans(cormat), 4),
  mean_cor_within_group = round(within_cor, 4))
qc$z_within <- round(as.numeric(scale(qc$mean_cor_within_group)), 2)
write_tab(qc, OUT, "qc", "sample_qc.csv")
print(qc)

## ===========================================================================
## 3. PCA: justify blocking on donor
## ===========================================================================
message("\n== 3. PCA ==")
pca <- pca_variance_table(E, meta, factors = c("group", "donor"),
                          n_top = 1000, n_pc = 6)
write_tab(pca$table, OUT, "qc", "pca_variance_explained.csv")
print(pca$table)

scores <- data.frame(sample = meta$sample, group = meta$group,
                     donor = meta$donor, round(pca$scores[, 1:4], 4))
write_tab(scores, OUT, "qc", "pca_scores.csv")

pdf(file.path(OUT, "qc", "pca.pdf"), 10, 5)
op <- par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
for (pr in list(c(1, 2), c(3, 4))) {
  plot(pca$scores[, pr[1]], pca$scores[, pr[2]],
       col = as.integer(meta$group), pch = c(15:18)[as.integer(meta$donor)],
       cex = 1.6,
       xlab = sprintf("PC%d (%.1f%%)", pr[1], pca$pct[pr[1]]),
       ylab = sprintf("PC%d (%.1f%%)", pr[2], pca$pct[pr[2]]),
       main = "colour = group, shape = donor")
}
par(op); dev.off()

## ===========================================================================
## 4. Differential expression
## ===========================================================================
message("\n== 4. Differential expression ==")

CONTRASTS <- function(design) {
  makeContrasts(
    C1_E6_vs_pLXSN = E6 - pLXSN,
    C2_E7_vs_pLXSN = E7 - pLXSN,
    C3_E6_vs_E7    = E6 - E7,
    ## (E6E7 - pLXSN) - [(E6 - pLXSN) + (E7 - pLXSN)]
    C4_synergy     = E6E7 - E6 - E7 + pLXSN,
    levels = design)
}

fit_de <- function(v, design, tag, write_tables = TRUE) {
  cm   <- CONTRASTS(design)
  fit  <- lmFit(v, design)
  fit2 <- contrasts.fit(fit, cm)
  efit <- eBayes(fit2)
  tfits <- list()
  tfits[[paste0("treat", FC_PRIMARY, "x")]]   <- treat_fc(fit2, FC_PRIMARY)
  tfits[[paste0("treat", FC_SENSITIVE, "x")]] <- treat_fc(fit2, FC_SENSITIVE)

  summ <- summarise_contrasts(efit, tfits, colnames(cm))
  summ$analysis <- tag
  if (write_tables) {
    dir <- ensure_dir(OUT, "de", tag)
    for (cn in colnames(cm)) {
      tt <- topTable(efit, coef = cn, number = Inf, sort.by = "none")
      tt$ensembl_id <- rownames(tt)
      for (tg in names(tfits)) {
        tr <- topTreat(tfits[[tg]], coef = cn, number = Inf, sort.by = "none")
        tt[[paste0(tg, "_P")]]   <- tr$P.Value
        tt[[paste0(tg, "_FDR")]] <- tr$adj.P.Val
      }
      tt <- tt[order(tt$P.Value),
               c("ensembl_id", setdiff(colnames(tt), "ensembl_id"))]
      write_tab(tt, dir, paste0(cn, ".csv"))
    }
  }
  list(fit = fit, efit = efit, tfits = tfits, cm = cm, summary = summ)
}

de_full <- fit_de(v, design, "full")
message("\nContrast summary (full data, paired model):")
print(de_full$summary)

## ---- leave-one-out sensitivity, dropping the low-correlation E7 replicate --
message("\n== 4b. Leave-one-out sensitivity (drop ", OUTLIER, ") ==")
drop <- meta$sample != OUTLIER
meta_lo <- droplevels(meta[drop, ])
design_lo <- make_design(meta_lo)
bv_lo <- build_voom(counts[, drop, drop = FALSE], meta_lo, design_lo)
de_lo <- fit_de(bv_lo$v, design_lo, "leave_one_out_E7rep4")
print(de_lo$summary)

sens <- rbind(de_full$summary, de_lo$summary)
write_tab(sens, OUT, "de", "contrast_summary_with_sensitivity.csv")

## concordance of C2 logFC with and without the outlier
c2a <- topTable(de_full$efit, coef = "C2_E7_vs_pLXSN", number = Inf, sort.by = "none")
c2b <- topTable(de_lo$efit,   coef = "C2_E7_vs_pLXSN", number = Inf, sort.by = "none")
shared <- intersect(rownames(c2a), rownames(c2b))
loo <- data.frame(
  contrast = c("C1_E6_vs_pLXSN", "C2_E7_vs_pLXSN", "C3_E6_vs_E7", "C4_synergy"),
  pearson_logFC = NA_real_, spearman_logFC = NA_real_, n_shared = length(shared))
for (i in seq_len(nrow(loo))) {
  a <- topTable(de_full$efit, coef = loo$contrast[i], number = Inf, sort.by = "none")[shared, ]
  b <- topTable(de_lo$efit,   coef = loo$contrast[i], number = Inf, sort.by = "none")[shared, ]
  loo$pearson_logFC[i]  <- cor(a$logFC, b$logFC)
  loo$spearman_logFC[i] <- cor(a$logFC, b$logFC, method = "spearman")
}
write_tab(loo, OUT, "de", "leave_one_out_concordance.csv")
print(loo)

## ---- overlap of the E6 and E7 programmes ----------------------------------
tr_tag <- paste0("treat", FC_PRIMARY, "x")
sig <- lapply(c("C1_E6_vs_pLXSN", "C2_E7_vs_pLXSN", "C3_E6_vs_E7"), function(cn) {
  tr <- topTreat(de_full$tfits[[tr_tag]], coef = cn, number = Inf, sort.by = "none")
  rownames(tr)[tr$adj.P.Val < 0.05]
})
names(sig) <- c("C1", "C2", "C3")
ov <- data.frame(
  set = c("C1 only", "C2 only", "C1 and C2", "C3 total", "C3 not in C1 or C2"),
  n = c(length(setdiff(sig$C1, sig$C2)), length(setdiff(sig$C2, sig$C1)),
        length(intersect(sig$C1, sig$C2)), length(sig$C3),
        length(setdiff(sig$C3, union(sig$C1, sig$C2)))))
write_tab(ov, OUT, "de", "E6_E7_programme_overlap.csv")
print(ov)

## ===========================================================================
## 5. Symbol mapping
## ===========================================================================
message("\n== 5. Ensembl -> HGNC symbol ==")
mp <- map_to_symbol(rownames(v$E), v$E)
write_tab(mp$stats, OUT, "qc", "symbol_mapping_summary.csv")

v_sym <- v[mp$index, ]
rownames(v_sym$E) <- mp$symbol
symbols <- mp$symbol

## symbol-level statistics, one file, consumed by script 02.
## The treat FDRs travel with it so script 02 can rebuild the E6 signature
## without having to re-key anything on logFC.
stat_list <- lapply(colnames(de_full$cm), function(cn) {
  tt <- topTable(de_full$efit, coef = cn, number = Inf, sort.by = "none")[mp$index, ]
  d <- data.frame(symbol = symbols, contrast = cn, logFC = tt$logFC, t = tt$t,
                  P.Value = tt$P.Value, adj.P.Val = tt$adj.P.Val)
  for (tg in names(de_full$tfits)) {
    tr <- topTreat(de_full$tfits[[tg]], coef = cn, number = Inf,
                   sort.by = "none")[mp$index, ]
    d[[paste0(tg, "_FDR")]] <- tr$adj.P.Val
  }
  d
})
sym_stats <- do.call(rbind, stat_list)
write_tab(sym_stats, OUT, "de", "symbol_level_stats_all_contrasts.csv")

## wide matrix of moderated t, genes x contrasts, for decoupleR
tmat <- do.call(cbind, lapply(colnames(de_full$cm), function(cn) {
  topTable(de_full$efit, coef = cn, number = Inf, sort.by = "none")[mp$index, "t"]
}))
rownames(tmat) <- symbols; colnames(tmat) <- colnames(de_full$cm)
write_tab(data.frame(symbol = rownames(tmat), tmat), OUT, "de",
          "moderated_t_matrix.csv")

## ===========================================================================
## 6. camera (Hallmark + Reactome)
## ===========================================================================
message("\n== 6. camera ==")
gs <- get_gene_sets()
cam <- run_camera(v_sym, symbols, design, de_full$cm, gs,
                  file.path(OUT, "genesets"), "GSE235662")
message("top 10 gene sets per contrast (Hallmark):")
h <- cam[cam$collection == "HALLMARK", ]
for (cn in unique(h$contrast)) {
  cat("\n--", cn, "\n")
  print(head(h[h$contrast == cn, c("gene_set", "NGenes", "Direction", "PValue", "FDR")], 10))
}

## ===========================================================================
## 7. decoupleR: PROGENy and DoRothEA
## ===========================================================================
message("\n== 7. decoupleR ==")
act <- run_decoupler(tmat[, c("C1_E6_vs_pLXSN", "C2_E7_vs_pLXSN", "C3_E6_vs_E7")],
                     file.path(OUT, "activity"), "GSE235662")
if (!is.null(act$progeny)) {
  cat("\nPROGENy pathway activity (mlm score):\n")
  print(as.data.frame(act$progeny)[, c("condition", "source", "score", "p_value")])
}

## ===========================================================================
## 8. session
## ===========================================================================
ensure_dir(RES_DIR, "session")
writeLines(capture.output(sessionInfo()),
           file.path(RES_DIR, "session", "sessionInfo_01_GSE235662.txt"))
saveRDS(list(meta = meta, design = design, v = v, de = de_full,
             mapping = mp, camera = cam),
        file.path(OUT, "GSE235662_core_objects.rds"))
message("\nDone. Results under ", file.path(OUT))
