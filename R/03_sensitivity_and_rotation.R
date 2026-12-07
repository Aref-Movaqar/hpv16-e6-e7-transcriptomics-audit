## ---------------------------------------------------------------------------
## 03_sensitivity_and_rotation.R
##
## Closes the methodological caveats raised on the core and mirror layers:
##
##   1. limma::fry   rotation-based SELF-CONTAINED gene-set test on C1-C4,
##                   plus mroast with explicit rotations on the C4 Hallmark
##                   sets, to test whether the C4 synergy signal survives a
##                   null that respects the residual covariance structure.
##   2. filterByExpr(design=) sensitivity on GSE235662, compared against the
##                   primary group= run.
##   3. camera inter.gene.cor sensitivity, preset 0.01 vs estimated (NA), on
##                   both datasets.
##   4. Offline Bioconductor dorothea (A-C) run_ulm for both datasets, with
##                   full regulon provenance recorded.
##
## Self-contained: rebuilds both datasets from the raw counts rather than
## reading the .rds files, so the sensitivity comparisons are independent of
## the earlier runs.
##
## Inputs (data/):  GSE235662_count_table.txt
##                  GSE308563_Raw_counts_all_samples.xlsx
## Output: results/03_sensitivity/{fry,filtering,camera_igc,activity}
##         results/session/sessionInfo_03_sensitivity.txt
## ---------------------------------------------------------------------------

if (!exists("PROJ")) PROJ <- getwd()
source(file.path(PROJ, "R", "00_common.R"))

need(c("edgeR", "limma", "org.Hs.eg.db", "AnnotationDbi", "msigdbr",
       "decoupleR", "readxl", "dorothea"))
suppressPackageStartupMessages({ library(edgeR); library(limma) })

OUT <- ensure_dir(RES_DIR, "03_sensitivity")
FC_PRIMARY   <- 1.5
FC_SENSITIVE <- 2.0
N_ROT <- 9999          # rotations for mroast on the C4 Hallmark sets
SEED  <- 20261129      # rotations are random; fix the seed or results drift

## ===========================================================================
## 0. Rebuild both datasets
## ===========================================================================
message("\n== 0. Rebuild datasets ==")

load_GSE235662 <- function() {
  f <- file.path(DATA_DIR, "GSE235662_count_table.txt")
  if (!file.exists(f)) stop("Missing ", f)
  counts <- as.matrix(read.delim(f, row.names = 1, check.names = FALSE))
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
  design <- model.matrix(~ 0 + group + donor, data = meta)
  colnames(design) <- sub("^group", "", colnames(design))
  colnames(design) <- sub("^donor", "donor_", colnames(design))
  cm <- makeContrasts(
    C1_E6_vs_pLXSN = E6 - pLXSN,
    C2_E7_vs_pLXSN = E7 - pLXSN,
    C3_E6_vs_E7    = E6 - E7,
    C4_synergy     = E6E7 - E6 - E7 + pLXSN,
    levels = design)
  list(counts = counts, meta = meta, design = design, cm = cm,
       group = meta$group)
}

load_GSE308563 <- function() {
  f <- file.path(DATA_DIR, "GSE308563_Raw_counts_all_samples.xlsx")
  if (!file.exists(f)) stop("Missing ", f)
  raw <- as.data.frame(readxl::read_excel(f))
  META_COLS <- c("Gene Id", "Chr", "Start", "End", "Strand", "Length")
  scols <- setdiff(colnames(raw), META_COLS)
  counts <- as.matrix(raw[, scols]); rownames(counts) <- raw[["Gene Id"]]
  storage.mode(counts) <- "double"
  if (any(duplicated(rownames(counts)))) {
    o <- order(rownames(counts), -rowMeans(counts))
    counts <- counts[o, ][!duplicated(rownames(counts)[o]), ]
  }
  counts <- counts[!is.na(rownames(counts)) & nzchar(rownames(counts)), ]
  line <- c(S = "SiHa_WT", C = "SiHa_C51S", R = "RPE1")[substr(scols, 1, 1)]
  meta <- data.frame(
    sample     = scols,
    line       = factor(unname(line), levels = c("SiHa_WT", "SiHa_C51S", "RPE1")),
    arm        = factor(ifelse(grepl("-240$", scols), "KTI240", "DMSO"),
                        levels = c("DMSO", "KTI240")),
    experiment = factor(substr(scols, 2, 2), levels = c("1", "2", "3")),
    stringsAsFactors = FALSE)
  meta$group <- factor(paste(meta$line, meta$arm, sep = "_"),
    levels = c("SiHa_WT_DMSO", "SiHa_WT_KTI240", "SiHa_C51S_DMSO",
               "SiHa_C51S_KTI240", "RPE1_DMSO", "RPE1_KTI240"))
  design <- model.matrix(~ 0 + group + experiment, data = meta)
  colnames(design) <- sub("^group", "", colnames(design))
  colnames(design) <- sub("^experiment", "exp_", colnames(design))
  cm <- makeContrasts(
    SiHaWT_KTI_vs_DMSO = SiHa_WT_KTI240   - SiHa_WT_DMSO,
    C51S_KTI_vs_DMSO   = SiHa_C51S_KTI240 - SiHa_C51S_DMSO,
    RPE1_KTI_vs_DMSO   = RPE1_KTI240      - RPE1_DMSO,
    OnTarget_WT_minus_C51S = (SiHa_WT_KTI240 - SiHa_WT_DMSO) -
                             (SiHa_C51S_KTI240 - SiHa_C51S_DMSO),
    Selectivity_WT_minus_RPE1 = (SiHa_WT_KTI240 - SiHa_WT_DMSO) -
                                (RPE1_KTI240 - RPE1_DMSO),
    levels = design)
  list(counts = counts, meta = meta, design = design, cm = cm,
       group = meta$group)
}

## filter_mode: "group" reproduces the primary run, "design" the sensitivity
prep <- function(ds, filter_mode = c("group", "design")) {
  filter_mode <- match.arg(filter_mode)
  dge <- DGEList(counts = ds$counts, samples = ds$meta, group = ds$group)
  keep <- if (filter_mode == "group")
    filterByExpr(dge, group = ds$group) else
    filterByExpr(dge, design = ds$design)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge, method = "TMM")
  v <- voom(dge, ds$design, plot = FALSE)
  list(dge = dge, v = v, n_genes = nrow(dge), filter_mode = filter_mode)
}

## symbol-mapped EList, for anything that needs gene sets.
## Returns index = NULL when the rownames are already HGNC symbols, so callers
## never have to re-run the mapping or guess which case they are in.
to_symbol_elist <- function(v, already_symbols = FALSE) {
  if (already_symbols)
    return(list(v = v, symbols = rownames(v$E), index = NULL, stats = NULL))
  mp <- map_to_symbol(rownames(v$E), v$E)
  vs <- v[mp$index, ]
  rownames(vs$E) <- mp$symbol
  list(v = vs, symbols = mp$symbol, index = mp$index, stats = mp$stats)
}

g235 <- load_GSE235662()
g308 <- load_GSE308563()
p235 <- prep(g235, "group")
p308 <- prep(g308, "group")
message("GSE235662 genes (group= filter): ", p235$n_genes)
message("GSE308563 genes (group= filter): ", p308$n_genes)

s235 <- to_symbol_elist(p235$v)
s308 <- to_symbol_elist(p308$v, already_symbols = TRUE)

gs <- get_gene_sets()
idx235 <- lapply(gs, function(x) ids2indices(x, s235$symbols, remove.empty = TRUE))
idx308 <- lapply(gs, function(x) ids2indices(x, s308$symbols, remove.empty = TRUE))

## ===========================================================================
## 1. fry: rotation-based self-contained test, C1-C4
## ===========================================================================
## camera is COMPETITIVE (set vs the rest of the genes); fry is SELF-CONTAINED
## (set vs a rotation null built from the residual space). They answer
## different questions, so their p-values are not comparable in magnitude.
## What matters is whether the DIRECTION and the significance agree. If a
## camera result holds under fry, it does not depend on the comparison with
## the rest of the transcriptome, which is the specific worry for an
## interaction contrast such as C4 whose variance is inflated.
message("\n== 1. fry on GSE235662 C1-C4 ==")
set.seed(SEED)
fry_all <- list()
for (coll in names(idx235)) {
  for (cn in colnames(g235$cm)) {
    fr <- fry(s235$v, index = idx235[[coll]], design = g235$design,
              contrast = g235$cm[, cn], sort = "none")
    fr$gene_set <- rownames(fr); fr$collection <- coll; fr$contrast <- cn
    rownames(fr) <- NULL
    fry_all[[paste(coll, cn)]] <- fr
  }
  message("  ", coll, " done")
}
fry_res <- do.call(rbind, fry_all); rownames(fry_res) <- NULL
write_tab(fry_res, OUT, "fry", "GSE235662_fry_C1_C4.csv")

message("\nfry FDR<0.05 counts (directional):")
print(table(fry_res$contrast[fry_res$FDR < 0.05],
            fry_res$collection[fry_res$FDR < 0.05]))

## ---- side-by-side with the primary camera run -----------------------------
cam_file <- file.path(RES_DIR, "01_core", "genesets", "GSE235662_camera.csv")
if (file.exists(cam_file)) {
  cam <- read.csv(cam_file, stringsAsFactors = FALSE)
  j <- merge(cam[, c("gene_set", "collection", "contrast", "NGenes",
                     "Direction", "PValue", "FDR")],
             fry_res[, c("gene_set", "collection", "contrast", "Direction",
                         "PValue", "FDR", "PValue.Mixed", "FDR.Mixed")],
             by = c("gene_set", "collection", "contrast"),
             suffixes = c("_camera", "_fry"))
  j$same_direction <- j$Direction_camera == j$Direction_fry
  j$both_sig  <- j$FDR_camera < 0.05 & j$FDR_fry < 0.05
  j$camera_only <- j$FDR_camera < 0.05 & j$FDR_fry >= 0.05
  j$fry_only    <- j$FDR_camera >= 0.05 & j$FDR_fry < 0.05
  j <- j[order(j$contrast, j$collection, j$PValue_camera), ]
  write_tab(j, OUT, "fry", "GSE235662_camera_vs_fry.csv")

  agree <- do.call(rbind, lapply(split(j, list(j$contrast, j$collection),
                                       drop = TRUE), function(d) {
    data.frame(contrast = d$contrast[1], collection = d$collection[1],
               n_sets = nrow(d),
               camera_sig = sum(d$FDR_camera < 0.05),
               fry_sig    = sum(d$FDR_fry < 0.05),
               both_sig   = sum(d$both_sig),
               camera_only = sum(d$camera_only),
               fry_only    = sum(d$fry_only),
               pct_same_direction_among_camera_sig =
                 round(100 * mean(d$same_direction[d$FDR_camera < 0.05]), 1))
  }))
  rownames(agree) <- NULL
  write_tab(agree, OUT, "fry", "GSE235662_camera_fry_agreement.csv")
  message("\ncamera vs fry agreement:")
  print(agree)

  ## focused view: the C4 synergy sets that camera called significant
  c4 <- j[j$contrast == "C4_synergy" & j$FDR_camera < 0.05, ]
  c4 <- c4[order(c4$PValue_camera),
           c("collection", "gene_set", "NGenes", "Direction_camera",
             "PValue_camera", "FDR_camera", "Direction_fry", "PValue_fry",
             "FDR_fry", "FDR.Mixed")]
  write_tab(c4, OUT, "fry", "C4_synergy_camera_sig_under_fry.csv")
  message("\nC4 synergy: camera-significant sets, as judged by fry ",
          "(", nrow(c4), " sets)")
  print(head(c4, 20))
  message("\nC4 camera-significant sets that fry also calls FDR<0.05: ",
          sum(c4$FDR_fry < 0.05), " of ", nrow(c4),
          "; same direction: ", sum(c4$Direction_camera == c4$Direction_fry),
          " of ", nrow(c4))
} else {
  warning("script 01 camera output not found; skipping camera-vs-fry merge")
}

## ---- mroast with explicit rotations on the C4 Hallmark sets ---------------
## fry is the analytic limit of roast with infinitely many rotations. Running
## mroast with a finite, seeded number of rotations gives an empirical check
## on the same null, and is cheap when restricted to the 50 Hallmark sets.
message("\n== 1b. mroast, ", N_ROT, " rotations, C4 Hallmark ==")
set.seed(SEED)
mr <- mroast(s235$v, index = idx235$HALLMARK, design = g235$design,
             contrast = g235$cm[, "C4_synergy"], nrot = N_ROT,
             adjust.method = "BH", sort = "none")
mr$gene_set <- rownames(mr); rownames(mr) <- NULL
mr$contrast <- "C4_synergy"; mr$n_rotations <- N_ROT
write_tab(mr, OUT, "fry", "C4_synergy_mroast_HALLMARK.csv")
print(head(mr[order(mr$PValue), c("gene_set", "NGenes", "Direction",
                                  "PValue", "FDR", "PValue.Mixed")], 15))

## mroast on every contrast. Each contrast is seeded independently, so the
## C4 rows here reproduce the dedicated C4 run above exactly rather than
## depending on how far the RNG had advanced.
mr_all <- do.call(rbind, lapply(colnames(g235$cm), function(cn) {
  set.seed(SEED)
  m <- mroast(s235$v, index = idx235$HALLMARK, design = g235$design,
              contrast = g235$cm[, cn], nrot = N_ROT,
              adjust.method = "BH", sort = "none")
  m$gene_set <- rownames(m); rownames(m) <- NULL; m$contrast <- cn; m
}))
mr_all$n_rotations <- N_ROT
write_tab(mr_all, OUT, "fry", "GSE235662_mroast_HALLMARK_C1_C4.csv")

## ===========================================================================
## 2. filterByExpr(design=) sensitivity on GSE235662
## ===========================================================================
message("\n== 2. filterByExpr group= vs design= ==")

de_summary <- function(prep_obj, ds, tag) {
  fit  <- lmFit(prep_obj$v, ds$design)
  fit2 <- contrasts.fit(fit, ds$cm)
  efit <- eBayes(fit2)
  tf <- list()
  tf[[paste0("treat", FC_PRIMARY, "x")]]   <- treat_fc(fit2, FC_PRIMARY)
  tf[[paste0("treat", FC_SENSITIVE, "x")]] <- treat_fc(fit2, FC_SENSITIVE)
  s <- summarise_contrasts(efit, tf, colnames(ds$cm))
  s$filter <- tag
  s$n_genes_retained <- prep_obj$n_genes
  list(summary = s, efit = efit, tfits = tf)
}

d_group  <- de_summary(p235, g235, "group=")
p235d    <- prep(g235, "design")
d_design <- de_summary(p235d, g235, "design=")
message("genes retained: group= ", p235$n_genes, "   design= ", p235d$n_genes)

cmp <- rbind(d_group$summary, d_design$summary)
cmp <- cmp[order(cmp$contrast, cmp$filter), ]
write_tab(cmp, OUT, "filtering", "GSE235662_filterByExpr_comparison.csv")
print(cmp)

## stability of the called gene lists, not just the counts
tr_tag <- paste0("treat", FC_PRIMARY, "x")
stab <- do.call(rbind, lapply(colnames(g235$cm), function(cn) {
  a <- topTreat(d_group$tfits[[tr_tag]],  coef = cn, number = Inf, sort.by = "none")
  b <- topTreat(d_design$tfits[[tr_tag]], coef = cn, number = Inf, sort.by = "none")
  A <- rownames(a)[a$adj.P.Val < 0.05]
  B <- rownames(b)[b$adj.P.Val < 0.05]
  shared <- intersect(A, B); uni <- union(A, B)
  common_genes <- intersect(rownames(a), rownames(b))
  ca <- a[common_genes, "logFC"]; cb <- b[common_genes, "logFC"]
  data.frame(contrast = cn,
             n_sig_group = length(A), n_sig_design = length(B),
             n_shared = length(shared),
             ## NA rather than 0 when neither filter calls anything (C4)
             jaccard = if (length(uni) == 0) NA_real_
                       else round(length(shared) / length(uni), 3),
             n_genes_in_both_universes = length(common_genes),
             pearson_logFC = round(cor(ca, cb), 5),
             spearman_logFC = round(cor(ca, cb, method = "spearman"), 5))
}))
write_tab(stab, OUT, "filtering", "GSE235662_filter_gene_list_stability.csv")
print(stab)

## ===========================================================================
## 3. camera inter.gene.cor sensitivity, both datasets
## ===========================================================================
## inter.gene.cor = 0.01 is limma's preset. inter.gene.cor = NA makes camera
## estimate the correlation separately for every set, which is the original
## 2012 behaviour and adds a Correlation column to the output.
message("\n== 3. camera inter.gene.cor sensitivity ==")

camera_igc <- function(vobj, idx_list, design, cm, tag) {
  res <- list()
  for (coll in names(idx_list)) {
    for (cn in colnames(cm)) {
      for (mode in c("preset_0.01", "estimated")) {
        igc <- if (mode == "preset_0.01") 0.01 else NA
        z <- camera(vobj, index = idx_list[[coll]], design = design,
                    contrast = cm[, cn], inter.gene.cor = igc, sort = FALSE)
        z$gene_set <- rownames(z); rownames(z) <- NULL
        z$collection <- coll; z$contrast <- cn; z$igc_mode <- mode
        if (!"Correlation" %in% colnames(z)) z$Correlation <- NA_real_
        res[[paste(coll, cn, mode)]] <-
          z[, c("gene_set", "collection", "contrast", "igc_mode", "NGenes",
                "Correlation", "Direction", "PValue", "FDR")]
      }
    }
    message("  ", tag, " ", coll, " done")
  }
  out <- do.call(rbind, res); rownames(out) <- NULL
  write_tab(out, OUT, "camera_igc", paste0(tag, "_camera_igc_long.csv"))

  w <- merge(out[out$igc_mode == "preset_0.01", ],
             out[out$igc_mode == "estimated", ],
             by = c("gene_set", "collection", "contrast"),
             suffixes = c("_preset", "_est"))
  w$same_direction <- w$Direction_preset == w$Direction_est
  w$both_sig    <- w$FDR_preset < 0.05 & w$FDR_est < 0.05
  w$preset_only <- w$FDR_preset < 0.05 & w$FDR_est >= 0.05
  w$est_only    <- w$FDR_preset >= 0.05 & w$FDR_est < 0.05
  write_tab(w, OUT, "camera_igc", paste0(tag, "_camera_igc_wide.csv"))

  summ <- do.call(rbind, lapply(split(w, list(w$contrast, w$collection),
                                      drop = TRUE), function(d) {
    data.frame(dataset = tag, contrast = d$contrast[1],
               collection = d$collection[1], n_sets = nrow(d),
               sig_preset = sum(d$FDR_preset < 0.05),
               sig_estimated = sum(d$FDR_est < 0.05),
               both_sig = sum(d$both_sig),
               preset_only = sum(d$preset_only),
               est_only = sum(d$est_only),
               median_estimated_cor = round(median(d$Correlation_est,
                                                   na.rm = TRUE), 4),
               pct_same_direction_among_preset_sig =
                 round(100 * mean(d$same_direction[d$FDR_preset < 0.05]), 1))
  }))
  rownames(summ) <- NULL
  summ
}

igc235 <- camera_igc(s235$v, idx235, g235$design, g235$cm, "GSE235662")
igc308 <- camera_igc(s308$v, idx308, g308$design, g308$cm, "GSE308563")
igc <- rbind(igc235, igc308)
write_tab(igc, OUT, "camera_igc", "camera_igc_summary_both_datasets.csv")
print(igc)

## ===========================================================================
## 4. Offline DoRothEA A-C, with provenance
## ===========================================================================
message("\n== 4. DoRothEA A-C (offline Bioconductor package) ==")

dor_env <- new.env()
utils::data("dorothea_hs", package = "dorothea", envir = dor_env)
dor_raw <- as.data.frame(get("dorothea_hs", envir = dor_env))
stopifnot(all(c("tf", "confidence", "target", "mor") %in% colnames(dor_raw)))

dor <- dor_raw[dor_raw$confidence %in% c("A", "B", "C"), ]
net <- data.frame(source = dor$tf, target = dor$target, mor = dor$mor,
                  confidence = dor$confidence, stringsAsFactors = FALSE)

prov <- data.frame(
  resource            = "DoRothEA (Bioconductor dorothea package)",
  object              = "dorothea_hs",
  dorothea_version    = as.character(utils::packageVersion("dorothea")),
  decoupleR_version   = as.character(utils::packageVersion("decoupleR")),
  confidence_levels   = "A,B,C",
  n_edges_all_levels  = nrow(dor_raw),
  n_edges_ABC         = nrow(net),
  n_tfs_ABC           = length(unique(net$source)),
  n_targets_ABC       = length(unique(net$target)),
  method              = "decoupleR::run_ulm",
  minsize             = 5,
  input_statistic     = "limma moderated t per contrast",
  date_run            = as.character(Sys.Date()),
  stringsAsFactors = FALSE)
write_tab(prov, OUT, "activity", "dorothea_provenance.csv")
print(t(prov))

conf_tab <- as.data.frame(table(dor_raw$confidence),
                          stringsAsFactors = FALSE)
colnames(conf_tab) <- c("confidence", "n_edges")
write_tab(conf_tab, OUT, "activity", "dorothea_edges_by_confidence.csv")

t_matrix <- function(efit, cm) {
  m <- do.call(cbind, lapply(colnames(cm), function(cn)
    topTable(efit, coef = cn, number = Inf, sort.by = "none")$t))
  colnames(m) <- colnames(cm); m
}

run_dor <- function(prep_obj, ds, symbols_info, tag) {
  fit  <- lmFit(prep_obj$v, ds$design)
  efit <- eBayes(contrasts.fit(fit, ds$cm))
  tm <- t_matrix(efit, ds$cm)
  ## restrict to the same symbol universe the gene-set layers used, reusing
  ## the mapping computed once in to_symbol_elist
  if (is.null(symbols_info$index)) {
    rownames(tm) <- rownames(prep_obj$v$E)
  } else {
    tm <- tm[symbols_info$index, , drop = FALSE]
    rownames(tm) <- symbols_info$symbols
  }
  res <- decoupleR::run_ulm(mat = tm, network = net, .source = "source",
                            .target = "target", .mor = "mor", minsize = 5)
  res <- as.data.frame(res)
  write_tab(res, OUT, "activity", paste0(tag, "_dorothea_ulm.csv"))
  message("  ", tag, ": ", length(unique(res$source)), " TFs x ",
          length(unique(res$condition)), " contrasts")
  res
}

dor235 <- run_dor(p235, g235, s235, "GSE235662")
dor308 <- run_dor(p308, g308, s308, "GSE308563")

for (d in list(list(dor235, "GSE235662"), list(dor308, "GSE308563"))) {
  r <- d[[1]]
  cat("\n", d[[2]], ": top 10 TFs by |score| per contrast\n", sep = "")
  for (cond in unique(r$condition)) {
    s <- r[r$condition == cond, ]
    s <- s[order(-abs(s$score)), ][1:min(10, nrow(s)), ]
    cat("-- ", cond, "\n", sep = "")
    print(s[, c("source", "score", "p_value")], row.names = FALSE)
  }
}

## ===========================================================================
## 5. session
## ===========================================================================
ensure_dir(RES_DIR, "session")
si <- file.path(RES_DIR, "session", "sessionInfo_03_sensitivity.txt")
writeLines(c(
  "## 03_sensitivity_and_rotation.R",
  paste("## run date:", Sys.time()),
  paste("## seed:", SEED, " mroast rotations:", N_ROT),
  paste("## dorothea:", as.character(utils::packageVersion("dorothea")),
        " decoupleR:", as.character(utils::packageVersion("decoupleR")),
        " msigdbr:", as.character(utils::packageVersion("msigdbr")),
        " limma:", as.character(utils::packageVersion("limma")),
        " edgeR:", as.character(utils::packageVersion("edgeR"))),
  paste("## dorothea A-C edges:", nrow(net), " TFs:",
        length(unique(net$source))),
  "",
  capture.output(sessionInfo())), si)
message("\nWrote ", si)
message("Done. Results under ", OUT)
