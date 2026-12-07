## ---------------------------------------------------------------------------
## 03b_E6signature_igc_check.R
##
## Insulates the 02_mirror on-target claim against the inter.gene.cor issue.
##
## The Hallmark and Reactome runs lose every call under an estimated
## inter-gene correlation, but that is a mass-multiple-testing effect on top
## of a correlation estimate that rises with set coherence. This test uses
## only TWO gene sets, so BH over 2 tests cannot wipe it out, and the claim
## rests on the DIFFERENCE between arms rather than on any single p-value.
##
## Three modes:
##   preset_0.01          limma's current default (what scripts 02/03 used)
##   estimated            inter.gene.cor = NA, correlation fitted per set
##   estimated_legacy     inter.gene.cor = NA + allow.neg.cor = TRUE, the
##                        full pre-limma-3.28 behaviour
##
## WHAT TO LOOK FOR. Do not read this as pass/fail on p < 0.05. Under the
## estimated modes every p-value will rise, because both sets are coherent by
## construction. The claim is insulated if, in all three modes:
##   (a) Direction is unchanged: E6oe_UP Down and E6oe_DOWN Up in SiHaWT,
##       OnTarget and Selectivity;
##   (b) OnTarget and SiHaWT stay orders of magnitude more extreme than
##       C51S_KTI_vs_DMSO and RPE1_KTI_vs_DMSO.
## A uniform recalibration moves all p-values together and cannot create that
## differential, which is why the across-arm comparison is the robust part.
##
## Requires: results/02_mirror/GSE308563_mirror_objects.rds  (script 02)
##           results/01_core/de/symbol_level_stats_all_contrasts.csv (script 01)
## Output:   results/02_mirror/crossdataset/E6_signature_camera_igc_check.csv
## ---------------------------------------------------------------------------

if (!exists("PROJ")) PROJ <- getwd()
source(file.path(PROJ, "R", "00_common.R"))
suppressPackageStartupMessages(library(limma))

rds <- file.path(RES_DIR, "02_mirror", "GSE308563_mirror_objects.rds")
if (!file.exists(rds)) stop("Missing ", rds, " (run 02_GSE308563_mirror.R)")
mir <- readRDS(rds)
v <- mir$v; design <- mir$design; cm <- mir$cm

## rebuild the E6 overexpression signature exactly as script 02 did
core <- read.csv(file.path(RES_DIR, "01_core", "de",
                           "symbol_level_stats_all_contrasts.csv"),
                 stringsAsFactors = FALSE)
c1 <- core[core$contrast == "C1_E6_vs_pLXSN", ]
fdr_col <- "treat1.5x_FDR"
if (!fdr_col %in% colnames(c1)) stop("no ", fdr_col, " column in script 01 output")
sig <- list(
  E6oe_UP   = unique(c1$symbol[c1[[fdr_col]] < 0.05 & c1$logFC > 0]),
  E6oe_DOWN = unique(c1$symbol[c1[[fdr_col]] < 0.05 & c1$logFC < 0]))
idx <- ids2indices(sig, rownames(v$E), remove.empty = TRUE)
message("set sizes in the GSE308563 universe: ",
        paste(names(idx), lengths(idx), sep = " = ", collapse = ", "))

modes <- list(preset_0.01     = list(igc = 0.01, neg = FALSE),
              estimated       = list(igc = NA,   neg = FALSE),
              estimated_legacy = list(igc = NA,  neg = TRUE))

res <- do.call(rbind, lapply(colnames(cm), function(cn) {
  do.call(rbind, lapply(names(modes), function(mn) {
    p <- modes[[mn]]
    z <- camera(v, index = idx, design = design, contrast = cm[, cn],
                inter.gene.cor = p$igc, allow.neg.cor = p$neg, sort = FALSE)
    z$gene_set <- rownames(z); rownames(z) <- NULL
    z$contrast <- cn; z$igc_mode <- mn
    if (!"Correlation" %in% colnames(z)) z$Correlation <- NA_real_
    z[, c("contrast", "igc_mode", "gene_set", "NGenes", "Correlation",
          "Direction", "PValue", "FDR")]
  }))
}))
res <- res[order(res$gene_set, res$contrast, res$igc_mode), ]
write_tab(res, RES_DIR, "02_mirror", "crossdataset",
          "E6_signature_camera_igc_check.csv")

cat("\n")
print(res, row.names = FALSE, digits = 3)

## compact verdict: direction stability and the across-arm separation
cat("\n--- direction stability across modes ---\n")
for (gsname in unique(res$gene_set)) {
  s <- res[res$gene_set == gsname, ]
  w <- tapply(s$Direction, list(s$contrast, s$igc_mode), function(x) x[1])
  cat("\n", gsname, "\n", sep = ""); print(w)
}
cat("\n--- p-values by mode (log10) ---\n")
for (gsname in unique(res$gene_set)) {
  s <- res[res$gene_set == gsname, ]
  w <- tapply(round(log10(s$PValue), 2), list(s$contrast, s$igc_mode),
              function(x) x[1])
  cat("\n", gsname, "\n", sep = ""); print(w)
}

writeLines(c(paste("## 03b run:", Sys.time()),
             paste("## limma:", as.character(utils::packageVersion("limma"))),
             "", capture.output(sessionInfo())),
           file.path(ensure_dir(RES_DIR, "session"),
                     "sessionInfo_03b_igc_check.txt"))
message("\nDone.")
