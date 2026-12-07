## ---------------------------------------------------------------------------
## 06_figures.R  (Revised v2 — addressing peer-review audit items)
##
## Exports every data panel of the manuscript as a standalone vector file and
## then assembles the five multi-panel figures. All inputs are read from the
## frozen results/ CSVs (including results/07_revision/ from script 07).
##
## Key revisions relative to v1:
##   - 1B: clarifies one-way ANOVA R^2 variance attribution
##   - 1C: side-by-side eBayes (FDR < 0.05) vs treat 1.5-fold (FDR < 0.05)
##         overlap, resolving the 197/1/0 vs signature-size discrepancy
##   - 1D: displays both directional FDR (stars) and mixed FDR (daggers),
##         resolving the E2F_TARGETS visual contradiction; unifies labels w/ 1E
##   - 2A: includes both self-contained fry (50 / 61) and competitive camera
##         (259 / 386) alongside treat 1.5-fold (1 / 1)
##   - 2B: reframes from circularity to residual co-regulation / VIF inflation;
##         moves n/VIF annotations below outlier points to prevent overlap
##   - 2C: updates C4 subtitle to reflect differing null hypotheses & power
##   - 2D: adds correlation-aware fry/camera summary alongside descriptive PropUp
##   - 3B/3C: adds KTI-240 dose/time details, replaces clipped subtitle and
##         fixes "FDR 0.00" to exact scientific notation ("FDR 9.2e-10")
##   - 3D: removes internal fallback note and shows all three inference modes
##         (camera preset 0.01, camera estimated NA, and self-contained fry)
##   - 4A: adds 2,000-draw stratified bootstrap 95% CIs to all AUCs
##   - 4B: removes internal "stored mean/SD" note; explicitly defines x-axis
##         test statistics (Welch t for HNSC, Cox Wald z for CESC)
##   - 5B-5E: removes internal jargon ("frozen", "pre-specified"), softens 5D
##         title to match interaction p = 0.058, clarifies DFS/microarray in 5E
## ---------------------------------------------------------------------------

if (!exists("PROJ")) PROJ <- getwd()
source(file.path(PROJ, "R", "00_common.R"))

need(c("ggplot2", "svglite", "patchwork", "survival"))
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(survival); library(grid)
})

FIG <- ensure_dir(PROJ, "figures")
PAN <- ensure_dir(FIG, "panels")
R3B <- file.path(RES_DIR, "03b_E6signature_igc_check")
R3C <- file.path(RES_DIR, "03c_GSE228187")
R4  <- file.path(RES_DIR, "04_tcga")
R5  <- file.path(RES_DIR, "05_mechanism")
R5B <- file.path(RES_DIR, "05b_e7down")
R5C <- file.path(RES_DIR, "05c_GSE44001")
R7  <- file.path(RES_DIR, "07_revision")

GGV <- utils::packageVersion("ggplot2")

## ---------------------------------------------------------------------------
## 0. infrastructure
## ---------------------------------------------------------------------------

MISSING  <- character(0)
MANIFEST <- list()

rd <- function(..., required = TRUE) {
  f <- file.path(...)
  if (!file.exists(f)) {
    if (required) MISSING <<- c(MISSING, f)
    return(NULL)
  }
  read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
}

PAL_DIR  <- c(Up = "#B2182B", Down = "#2166AC", Mixed = "#777777",
              NotSig = "#BBBBBB")
PAL_GRP  <- c("#4C4C4C", "#B2182B", "#2166AC", "#1B7837", "#E08214", "#762A83")
SHAPES   <- c(16, 17, 15, 18, 3, 4, 8)
COL_HI   <- "#B2182B"
COL_LO   <- "#2166AC"
COL_NULL <- "#9E9E9E"

theme_pub <- function(base = 7) {
  theme_bw(base_size = base, base_family = "") +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(linewidth = 0.2, colour = "#E6E6E6"),
      panel.border = element_rect(fill = NA, linewidth = 0.3, colour = "black"),
      axis.ticks = element_line(linewidth = 0.25),
      axis.text = element_text(colour = "black", size = base - 0.5),
      strip.background = element_rect(fill = "#F2F2F2", linewidth = 0.3),
      strip.text = element_text(size = base - 0.6,
                                margin = margin(1.3, 1.3, 1.3, 1.3, "mm")),
      legend.key.size = unit(3, "mm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.spacing = unit(1.5, "mm"),
      legend.text = element_text(size = base - 1),
      legend.title = element_text(size = base - 0.5),
      plot.title = element_text(size = base, face = "bold", hjust = 0,
                                margin = margin(b = 1.3, unit = "mm")),
      plot.subtitle = element_text(size = base - 1.4, colour = "#444444",
                                   margin = margin(b = 1, unit = "mm")),
      plot.margin = margin(2, 2.5, 2, 2, "mm"))
}
theme_set(theme_pub())

theme_flip <- function(...) theme(panel.grid.major.y = element_blank(),
                                  panel.grid.major.x = element_line(
                                    linewidth = 0.2, colour = "#E6E6E6"), ...)

legend_inside <- function(x, y) {
  if (GGV >= "3.5.0")
    theme(legend.position = "inside", legend.position.inside = c(x, y),
          legend.justification.inside = c(x, y))
  else
    theme(legend.position = c(x, y), legend.justification = c(x, y))
}

save_panel <- function(p, id, w, h, sources = character(0), caption = "") {
  if (is.null(p)) {
    message("  panel ", id, ": SKIPPED (source table missing or empty)")
    return(invisible(NULL))
  }
  for (ext in c("svg", "pdf")) {
    f <- file.path(PAN, paste0("panel_", id, ".", ext))
    dev <- if (ext == "svg") svglite::svglite else grDevices::cairo_pdf
    okw <- tryCatch({
      ggsave(f, p, device = dev, width = w, height = h, units = "mm",
             bg = "white"); TRUE
    }, error = function(e) {
      message("  panel ", id, " ", ext, ": ", conditionMessage(e)); FALSE
    })
    if (!okw) return(invisible(NULL))
  }
  MANIFEST[[id]] <<- data.frame(panel = id, width_mm = w, height_mm = h,
    sources = paste(sources, collapse = " | "), caption = caption,
    stringsAsFactors = FALSE)
  message("  panel ", id, ": written (", w, " x ", h, " mm)")
  invisible(p)
}

placeholder <- function(label, note = "") {
  ggplot() +
    annotate("text", x = 0.5, y = 0.56, label = label, size = 2.8,
             fontface = "bold", colour = "#555555") +
    annotate("text", x = 0.5, y = 0.44, label = note, size = 2.0,
             colour = "#888888") +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void() +
    theme(panel.border = element_rect(fill = NA, colour = "#AAAAAA",
                                      linewidth = 0.4, linetype = "dashed"),
          plot.margin = margin(2, 2, 2, 2, "mm"))
}

as_panel <- function(p) if (inherits(p, "patchwork")) wrap_elements(full = p) else p

wilson <- function(k, n, conf = 0.95) {
  z <- stats::qnorm(1 - (1 - conf) / 2)
  p <- k / n; d <- 1 + z^2 / n
  ctr <- (p + z^2 / (2 * n)) / d
  hw <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d
  data.frame(lo = pmax(0, ctr - hw), hi = pmin(1, ctr + hw))
}

auc_rank <- function(score, pos) {
  ok <- !is.na(score) & !is.na(pos)
  s <- score[ok]; y <- as.logical(pos[ok])
  n1 <- sum(y); n0 <- sum(!y)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  (sum(rank(s)[y]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

star <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "***",
                    ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", ""))))

dagger <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "\u2020\u2020\u2020",
                      ifelse(p < 0.01, "\u2020\u2020", ifelse(p < 0.05, "\u2020", ""))))

fmt_p <- function(p) {
  ifelse(is.na(p), "NA",
  ifelse(p < 1e-16, "< 1e-16",
  ifelse(p < 0.001, formatC(p, format = "e", digits = 1),
         formatC(p, format = "f", digits = 3))))
}

forest <- function(d, label_col, title, subtitle = NULL, xlab = "HR per SD",
                   colour_col = NULL, pal = NULL, ref = 1,
                   annotate_p = TRUE) {
  if (is.null(d) || !nrow(d)) return(NULL)
  d <- d[!is.na(d$HR), , drop = FALSE]
  if (!nrow(d)) return(NULL)
  d$.lab <- factor(d[[label_col]], levels = rev(d[[label_col]]))
  d$.col <- if (is.null(colour_col)) "a" else as.character(d[[colour_col]])
  d$.plab <- fmt_p(d$p)
  xr <- range(c(d$CI_low, d$CI_high, d$HR, ref), na.rm = TRUE)
  d$.px <- xr[2] * 1.42
  p <- ggplot(d, aes(x = HR, y = .lab, colour = .col)) +
    geom_vline(xintercept = ref, linewidth = 0.3, colour = "#999999") +
    geom_segment(aes(x = CI_low, xend = CI_high, y = .lab, yend = .lab),
                 linewidth = 0.4) +
    geom_point(size = 1.3) +
    scale_x_log10(limits = c(xr[1] * 0.85, xr[2] * 1.5)) +
    labs(title = title, subtitle = subtitle, x = xlab, y = NULL) +
    theme_flip() + theme(legend.position = "none")
  if (annotate_p)
    p <- p + geom_text(aes(x = .px, label = .plab), hjust = 1, size = 1.75,
                       colour = "#333333")
  pal <- if (is.null(colour_col)) c(a = "#222222") else pal
  if (!is.null(pal)) p <- p + scale_colour_manual(values = pal,
                                                  na.value = COL_NULL)
  p
}

message("\n=== 06_figures.R (revised) ===")

## ===========================================================================
## FIGURE 1. The two oncoprotein programmes are separable
## ===========================================================================
message("\n-- Figure 1 --")

p1A <- placeholder("1A   Study schematic",
                   "GSE235662: four paired donors (rep1-rep4), paired model")
save_panel(p1A, "1A", 86, 52, "placeholder",
           "Study schematic, drawn in Inkscape")

## ---- 1B  PCA: donor dominates, group separates only on PC3 ----------------
sc <- rd(RES_DIR, "01_core", "qc", "pca_scores.csv")
ve <- rd(RES_DIR, "01_core", "qc", "pca_variance_explained.csv")
p1B <- NULL
if (!is.null(sc) && !is.null(ve)) {
  axlab <- function(pc) sprintf("%s (%.1f%% of variance)", pc,
                                ve$variance_explained_pct[ve$PC == pc])
  sc$group <- factor(sc$group, levels = unique(sc$group))
  sc$donor <- factor(sc$donor, levels = unique(sc$donor))
  scat <- ggplot(sc, aes(PC1, PC3, colour = group, shape = donor)) +
    geom_point(size = 1.8) +
    scale_colour_manual(values = rep_len(PAL_GRP, nlevels(sc$group)),
                        name = NULL) +
    scale_shape_manual(values = rep_len(SHAPES, nlevels(sc$donor)),
                       name = NULL) +
    labs(x = axlab("PC1"), y = axlab("PC3")) +
    guides(colour = guide_legend(order = 1, ncol = 1),
           shape = guide_legend(order = 2, ncol = 1)) +
    theme(legend.position = "right")

  att <- data.frame(
    PC = rep(ve$PC, 2),
    term = rep(c("donor", "group"), each = nrow(ve)),
    pct = c(ve$pct_of_PC_explained_by_donor, ve$pct_of_PC_explained_by_group))
  att$PC <- factor(att$PC, levels = ve$PC)
  att$term <- factor(att$term, levels = c("donor", "group"))
  bars <- ggplot(att, aes(PC, pct, fill = term)) +
    geom_col(position = position_dodge(width = 0.72), width = 0.66) +
    geom_text(aes(label = sprintf("%.0f", pct)),
              position = position_dodge(width = 0.72), vjust = -0.35,
              size = 1.75, colour = "#333333") +
    scale_fill_manual(values = c(donor = "#4C4C4C", group = COL_HI),
                      name = NULL) +
    scale_y_continuous(limits = c(0, 112), expand = expansion(c(0, 0.02))) +
    labs(x = NULL, y = "% of PC explained\n(one-way ANOVA R\u00b2)") +
    theme(legend.position = "right",
          axis.text.x = element_text(angle = 35, hjust = 1, size = 5.5))

  p1B <- (scat / bars) + plot_layout(heights = c(1.42, 1))
}
save_panel(p1B, "1B", 86, 86,
           "01_core/qc/pca_scores.csv; 01_core/qc/pca_variance_explained.csv",
           "Donor dominates PC1; group separates only on PC3 (one-way ANOVA R^2)")

## ---- 1C  gene-level overlap under eBayes vs treat 1.5-fold ----------------
ov_tr <- rd(RES_DIR, "01_core", "de", "E6_E7_programme_overlap.csv")
ov_eb <- rd(R7, "01b_GSE235662_eBayes_overlap.csv", required = FALSE)
p1C <- NULL
if (!is.null(ov_tr) && nrow(ov_tr)) {
  if (!is.null(ov_eb) && nrow(ov_eb)) {
    pick_eb <- function(k) ov_eb$n[ov_eb$metric == k][1]
    eb_df <- data.frame(
      set = c("C1 only", "C2 only", "Shared", "C3 total"),
      n = c(pick_eb("eBayes_C1_only"), pick_eb("eBayes_C2_only"),
            pick_eb("eBayes_C1_and_C2_total"), pick_eb("eBayes_C3_total")),
      mode = "eBayes (FDR < 0.05)",
      stringsAsFactors = FALSE)
    tr_df <- data.frame(
      set = c("C1 only", "C2 only", "Shared", "C3 total"),
      n = c(ov_tr$n[ov_tr$set == "C1 only"][1],
            ov_tr$n[ov_tr$set == "C2 only"][1],
            ov_tr$n[ov_tr$set == "C1 and C2"][1],
            ov_tr$n[ov_tr$set == "C3 total"][1]),
      mode = "treat 1.5-fold (FDR < 0.05)",
      stringsAsFactors = FALSE)
    ov_both <- rbind(eb_df, tr_df)
    ov_both$set <- factor(ov_both$set, levels = c("C1 only", "C2 only", "Shared", "C3 total"))
    ov_both$mode <- factor(ov_both$mode, levels = c("eBayes (FDR < 0.05)", "treat 1.5-fold (FDR < 0.05)"))
    ov_both$hl <- ifelse(ov_both$set == "Shared", "shared", "other")
    p1C <- ggplot(ov_both, aes(set, n, fill = hl)) +
      geom_col(width = 0.65) +
      geom_text(aes(label = n), vjust = -0.35, size = 1.9, colour = "#333333") +
      facet_wrap(~ mode, nrow = 1, scales = "free_y") +
      scale_fill_manual(values = c(other = "#4C4C4C", shared = COL_HI), guide = "none") +
      scale_y_continuous(expand = expansion(c(0, 0.18))) +
      labs(x = NULL, y = "Significant genes",
           title = "Limited gene-level overlap between E6 and E7",
           subtitle = "Genome-wide logFC r = 0.19; C5 (E6E7 vs ctrl): 4,364 eBayes / 422 treat 1.5x") +
      theme(axis.text.x = element_text(angle = 28, hjust = 1))
  } else {
    ov_tr$set <- factor(ov_tr$set, levels = ov_tr$set)
    ov_tr$hl <- ifelse(ov_tr$set == "C1 and C2", "zero", "other")
    p1C <- ggplot(ov_tr, aes(set, n, fill = hl)) +
      geom_col(width = 0.68) +
      geom_text(aes(label = n), vjust = -0.4, size = 2.1, colour = "#333333") +
      scale_fill_manual(values = c(other = "#4C4C4C", zero = COL_HI), guide = "none") +
      scale_y_continuous(expand = expansion(c(0, 0.12))) +
      labs(x = NULL, y = "Genes at treat 1.5-fold (FDR < 0.05)",
           title = "Gene-level overlap under treat 1.5-fold") +
      theme(axis.text.x = element_text(angle = 30, hjust = 1))
  }
}
save_panel(p1C, "1C", 88, 56,
           paste("01_core/de/E6_E7_programme_overlap.csv",
                 "07_revision/01b_GSE235662_eBayes_overlap.csv", sep = "; "),
           "Gene-level overlap of E6 and E7 under eBayes and treat 1.5-fold")

## ---- 1D  mroast directional proportions (stars: dir FDR; daggers: mixed) --
mr <- rd(RES_DIR, "03_sensitivity", "fry",
         "GSE235662_mroast_HALLMARK_C1_C4.csv")
p1D <- NULL
if (!is.null(mr)) {
  keep <- c("HALLMARK_P53_PATHWAY", "HALLMARK_E2F_TARGETS")
  ctr3 <- c("C1_E6_vs_pLXSN", "C2_E7_vs_pLXSN", "C3_E6_vs_E7")
  d <- mr[mr$gene_set %in% keep & mr$contrast %in% ctr3, ]
  if (nrow(d)) {
    d$contrast <- factor(d$contrast, levels = ctr3,
      labels = c("C1: E6 vs ctrl", "C2: E7 vs ctrl", "C3: E6 vs E7"))
    d$gene_set <- factor(gsub("^HALLMARK_", "", d$gene_set),
                         levels = gsub("^HALLMARK_", "", keep))
    dd <- rbind(
      data.frame(contrast = d$contrast, gene_set = d$gene_set,
                 prop = d$PropUp, dir = "up"),
      data.frame(contrast = d$contrast, gene_set = d$gene_set,
                 prop = -d$PropDown, dir = "down"))
    ann <- d
    ann$sym_dir <- star(d$FDR)
    ann$sym_mix <- if ("FDR.Mixed" %in% names(d)) dagger(d$FDR.Mixed) else ""
    ann$lbl <- ifelse(ann$sym_dir != "" & ann$sym_mix != "",
                      paste0(ann$sym_dir, " / ", ann$sym_mix),
               ifelse(ann$sym_dir != "", ann$sym_dir, ann$sym_mix))
    ann$y <- ifelse(d$Direction == "Up", d$PropUp + 0.21, -d$PropDown - 0.23)
    p1D <- ggplot(dd, aes(contrast, prop, fill = dir)) +
      geom_hline(yintercept = 0, linewidth = 0.3, colour = "#555555") +
      geom_col(width = 0.6) +
      geom_text(aes(label = sprintf("%.3f", abs(prop)),
                    vjust = ifelse(prop >= 0, -0.35, 1.25)),
                size = 1.65, colour = "#333333") +
      geom_text(data = ann, aes(x = contrast, y = y, label = lbl),
                inherit.aes = FALSE, size = 2.0, colour = "#222222") +
      facet_wrap(~ gene_set, nrow = 1) +
      scale_fill_manual(values = c(up = COL_HI, down = COL_LO),
                        guide = "none") +
      scale_y_continuous(limits = c(-1.15, 1.15), breaks = seq(-1, 1, 0.5),
                         labels = function(x) sprintf("%.1f", abs(x))) +
      labs(x = NULL, y = "Proportion of set genes\n(down            up)",
           title = "Directional composition under mroast\n(9,999 rotations)",
           subtitle = "Stars: directional FDR; daggers: mixed FDR (* / \u2020 < 0.05, ** / \u2020\u2020 < 0.01, *** / \u2020\u2020\u2020 < 0.001)") +
      theme(axis.text.x = element_text(angle = 25, hjust = 1))
  }
}
save_panel(p1D, "1D", 88, 60,
           "03_sensitivity/fry/GSE235662_mroast_HALLMARK_C1_C4.csv",
           "mroast PropUp and PropDown for p53 and E2F with directional and mixed FDR")

## ---- 1E  PROGENy and DoRothEA activity heatmap (unified contrast labels) --
pg <- rd(RES_DIR, "01_core", "activity", "GSE235662_progeny_mlm.csv")
dt <- rd(RES_DIR, "01_core", "activity", "GSE235662_dorothea_ulm.csv")
heat <- function(d, title, n_top = NULL, xlabs = TRUE) {
  d <- d[!is.na(d$score), ]
  if (!nrow(d)) return(NULL)
  if (!is.null(n_top)) {
    agg <- tapply(abs(d$score), d$source, max)
    d <- d[d$source %in% names(sort(agg, decreasing = TRUE))[
      seq_len(min(n_top, length(agg)))], ]
  }
  ordv <- tapply(d$score, d$source, mean, na.rm = TRUE)
  d$source <- factor(d$source, levels = names(sort(ordv)))
  d$condition <- factor(d$condition, levels = sort(unique(d$condition)))
  lim <- max(abs(d$score), na.rm = TRUE)
  ggplot(d, aes(condition, source, fill = score)) +
    geom_tile(colour = "white", linewidth = 0.25) +
    geom_text(aes(label = star(p_value)), size = 1.9, vjust = 0.72,
              colour = "black") +
    scale_fill_gradient2(low = COL_LO, mid = "white", high = COL_HI,
                         midpoint = 0, limits = c(-lim, lim),
                         name = "activity") +
    scale_x_discrete(labels = function(x) {
      short <- c(C1_E6_vs_pLXSN = "C1: E6 vs ctrl",
                 C2_E7_vs_pLXSN = "C2: E7 vs ctrl",
                 C3_E6_vs_E7    = "C3: E6 vs E7",
                 C4_synergy     = "C4: synergy")
      ifelse(x %in% names(short), short[x], x)
    }) +
    labs(x = NULL, y = NULL, title = title) +
    theme(panel.grid = element_blank(),
          axis.text.x = if (xlabs) element_text(angle = 25, hjust = 1)
                        else element_blank(),
          axis.ticks = element_blank(),
          legend.position = "right")
}
p1E <- NULL
if (!is.null(pg) && !is.null(dt)) {
  c13 <- c("C1_E6_vs_pLXSN", "C2_E7_vs_pLXSN", "C3_E6_vs_E7")
  hp <- heat(pg[pg$condition %in% c13, ], "PROGENy pathway activity", xlabs = FALSE)
  hd <- heat(dt[dt$condition %in% c13, ], "DoRothEA activity\n(top 18 TFs by |score|)", n_top = 18)
  if (!is.null(hp) && !is.null(hd))
    p1E <- (hp / hd) + plot_layout(heights = c(1, 1.3))
}
save_panel(p1E, "1E", 88, 112,
           "01_core/activity/GSE235662_progeny_mlm.csv; GSE235662_dorothea_ulm.csv",
           "PROGENy and DoRothEA activity across C1 to C3; stars are nominal p")

## ===========================================================================
## FIGURE 2. Four analytical failure modes and sensitivity audits
## ===========================================================================
message("\n-- Figure 2 --")

## ---- 2A  one gene vs fry and camera gene sets -----------------------------
cs1 <- rd(RES_DIR, "01_core", "de", "contrast_summary_with_sensitivity.csv")
cs2 <- rd(RES_DIR, "02_mirror", "de", "contrast_summary.csv")
cm1 <- rd(RES_DIR, "01_core", "genesets", "GSE235662_camera.csv")
cm2 <- rd(RES_DIR, "02_mirror", "genesets", "GSE308563_camera.csv")
ag  <- rd(RES_DIR, "03_sensitivity", "fry", "GSE235662_camera_fry_agreement.csv")
ont_fry <- rd(R7, "02a_GSE308563_OnTarget_camera_vs_fry.csv", required = FALSE)

p2A <- NULL
if (!is.null(cs1) && !is.null(cs2) && !is.null(cm1) && !is.null(cm2)) {
  if ("analysis" %in% names(cs1)) cs1 <- cs1[cs1$analysis == "full", ]
  ngene <- function(tab, ctr) {
    r <- tab[tab$contrast == ctr, ]
    if (!nrow(r)) return(NA_real_)
    r$treat1.5x_up[1] + r$treat1.5x_down[1]
  }
  nset_cam <- function(tab, ctr) sum(tab$contrast == ctr & tab$FDR < 0.05)
  c2_fry <- if (!is.null(ag)) sum(ag$fry_sig[ag$contrast == "C2_E7_vs_pLXSN"]) else NA_real_
  on_fry <- if (!is.null(ont_fry)) ont_fry$fry_sig[ont_fry$collection == "POOLED"][1] else NA_real_

  d <- data.frame(
    which = rep(c("C2: E7 vs control\n(GSE235662)",
                  "OnTarget: WT minus C51S\n(GSE308563)"), each = 3),
    level = rep(c("Genes\n(treat 1.5x)", "Gene sets\n(fry, FDR<0.05)", "Gene sets\n(camera 0.01)"), 2),
    n = c(ngene(cs1, "C2_E7_vs_pLXSN"), c2_fry, nset_cam(cm1, "C2_E7_vs_pLXSN"),
          ngene(cs2, "OnTarget_WT_minus_C51S"), on_fry, nset_cam(cm2, "OnTarget_WT_minus_C51S")))
  d <- d[!is.na(d$n), ]
  d$level <- factor(d$level, levels = c("Genes\n(treat 1.5x)",
                                        "Gene sets\n(fry, FDR<0.05)",
                                        "Gene sets\n(camera 0.01)"))
  d$which <- factor(d$which, levels = unique(d$which))
  p2A <- ggplot(d, aes(level, n, fill = level)) +
    geom_col(width = 0.62) +
    geom_text(aes(label = n), vjust = -0.35, size = 2.0, colour = "#333333") +
    facet_wrap(~ which, nrow = 1) +
    scale_fill_manual(values = c("#4C4C4C", COL_LO, COL_HI), guide = "none") +
    scale_y_continuous(expand = expansion(c(0, 0.18))) +
    labs(x = NULL, y = "Significant features",
         title = "Gene-level thresholding misses\nmulti-gene programmes under both tests",
         subtitle = "Gene sets pooled over HALLMARK and REACTOME (FDR < 0.05)") +
    theme(axis.text.x = element_text(angle = 18, hjust = 1, size = 5.8))
}
save_panel(p2A, "2A", 88, 58,
           paste("01_core/de/contrast_summary_with_sensitivity.csv",
                 "03_sensitivity/fry/GSE235662_camera_fry_agreement.csv",
                 "02_mirror/de/contrast_summary.csv",
                 "07_revision/02a_GSE308563_OnTarget_camera_vs_fry.csv", sep = "; "),
           "Gene-level treat 1.5-fold against self-contained fry and competitive camera")

## ---- 2B  residual inter-gene correlation and VIF sensitivity --------------
ig <- rd(RES_DIR, "03_sensitivity", "camera_igc",
         "GSE235662_camera_igc_long.csv")
p2B <- NULL
if (!is.null(ig)) {
  CTR <- "C2_E7_vs_pLXSN"; COL <- "REACTOME"
  pre <- ig[ig$igc_mode == "preset_0.01" & ig$collection == COL &
            ig$contrast == CTR, c("gene_set", "PValue", "NGenes")]
  est <- ig[ig$igc_mode == "estimated" & ig$collection == COL &
            ig$contrast == CTR, c("gene_set", "Correlation")]
  m <- merge(pre, est, by = "gene_set")
  m <- m[!is.na(m$Correlation) & !is.na(m$PValue), ]
  if (nrow(m)) {
    m$tier <- cut(m$PValue, breaks = c(-Inf, 1e-10, 1e-5, 0.01, 0.05, Inf),
      labels = c("p < 1e-10", "1e-10 to 1e-5", "1e-5 to 0.01",
                 "0.01 to 0.05", "not significant"))
    med <- aggregate(Correlation ~ tier, m, median)
    med$n <- as.vector(table(m$tier)[as.character(med$tier)])
    msz <- aggregate(NGenes ~ tier, m, median)
    med$vif <- 1 + (msz$NGenes[match(med$tier, msz$tier)] - 1) *
                   med$Correlation
    ymin_data <- min(m$Correlation, na.rm = TRUE)
    y_lab_pos <- min(-0.88, ymin_data - 0.16)
    p2B <- ggplot(m, aes(tier, Correlation)) +
      geom_hline(yintercept = 0.01, linewidth = 0.3, linetype = "dashed",
                 colour = COL_HI) +
      geom_boxplot(width = 0.55, outlier.size = 0.25, linewidth = 0.3,
                   fill = "#E8EEF5", colour = "#2F4858") +
      geom_text(data = med, aes(y = Correlation,
                label = sprintf("%.3f", Correlation)),
                hjust = -0.32, vjust = -0.65, size = 1.75, colour = COL_LO) +
      geom_text(data = med, aes(y = y_lab_pos,
                label = sprintf("n = %d\nVIF %.0f", n, vif)),
                size = 1.6, colour = "#555555", lineheight = 0.92) +
      annotate("text", x = 5.45, y = 0.08, label = "preset 0.01", hjust = 1,
               size = 1.7, colour = COL_HI) +
      scale_y_continuous(limits = c(y_lab_pos - 0.14, max(m$Correlation, na.rm = TRUE) + 0.08)) +
      labs(x = "camera p-value tier under preset inter.gene.cor = 0.01",
           y = "Residual inter-gene correlation (camera NA)",
           title = "Residual inter-gene correlation scales\nwith pathway co-regulation and preset rank",
           subtitle = paste0(CTR, ", ", COL, " (estimated from linear-model residuals)")) +
      theme(axis.text.x = element_text(angle = 22, hjust = 1))
  }
}
save_panel(p2B, "2B", 88, 64,
           "03_sensitivity/camera_igc/GSE235662_camera_igc_long.csv",
           "Residual inter-gene correlation and VIF across preset p-value tiers")

## ---- 2C  camera against self-contained rotation tests ---------------------
p2C <- NULL
if (!is.null(ag) && nrow(ag)) {
  long <- rbind(
    data.frame(contrast = ag$contrast, collection = ag$collection,
               test = "camera", n = ag$camera_sig),
    data.frame(contrast = ag$contrast, collection = ag$collection,
               test = "fry", n = ag$fry_sig))
  if (!is.null(mr)) {
    ms <- aggregate(FDR ~ contrast, mr, function(x) sum(x < 0.05))
    names(ms)[2] <- "n"
    long <- rbind(long, data.frame(contrast = ms$contrast,
      collection = "HALLMARK", test = "mroast", n = ms$n))
  }
  long$contrast <- factor(long$contrast,
    levels = c("C1_E6_vs_pLXSN", "C2_E7_vs_pLXSN", "C3_E6_vs_E7",
               "C4_synergy"),
    labels = c("C1", "C2", "C3", "C4"))
  long$test <- factor(long$test, levels = c("camera", "fry", "mroast"))
  long <- long[!is.na(long$contrast), ]
  p2C <- ggplot(long, aes(contrast, n, fill = test)) +
    geom_col(position = position_dodge(width = 0.78, preserve = "single"),
             width = 0.72) +
    geom_text(aes(label = n), position = position_dodge(width = 0.78,
              preserve = "single"), vjust = -0.4, size = 1.8,
              colour = "#333333") +
    facet_wrap(~ collection, nrow = 1, scales = "free_y") +
    scale_fill_manual(values = c(camera = "#4C4C4C", fry = COL_LO,
                                 mroast = "#1B7837"), name = NULL) +
    scale_y_continuous(expand = expansion(c(0, 0.18))) +
    labs(x = NULL, y = "Sets at FDR < 0.05",
         title = "Competitive against self-contained testing, C1 to C4",
         subtitle = "mroast on HALLMARK only; C4 competitive calls lack self-contained support") +
    theme(legend.position = "right")
}
save_panel(p2C, "2C", 88, 56,
           paste("03_sensitivity/fry/GSE235662_camera_fry_agreement.csv",
                 "03_sensitivity/fry/GSE235662_mroast_HALLMARK_C1_C4.csv",
                 sep = "; "),
           "camera, fry and mroast significant-set counts across C1 to C4")

## ---- 2D  GSE228187: empty-vector confound with correlation-aware tests ----
pp     <- rd(R3C, "04_PropUp_by_contrast.csv")
gst228 <- rd(R7, "03a_GSE228187_camera_and_fry.csv", required = FALSE)
p2D <- NULL
if (!is.null(pp)) {
  d <- pp[pp$signature_source == "script01_frozen" &
          pp$signature == "E7_UP", ]
  vs_ctrl <- grep("_vs_Ctrl$", d$contrast, value = TRUE)
  vs_e5 <- c("g16E7_vs_g16E5", "g84E7_vs_g84E5")
  d <- d[d$contrast %in% c(vs_ctrl, vs_e5), ]
  if (nrow(d)) {
    d$comparison <- factor(ifelse(grepl("_vs_Ctrl$", d$contrast),
      "Against empty vector (pLVX)", "Against matched E5"),
      levels = c("Against empty vector (pLVX)", "Against matched E5"))
    ci <- wilson(round(d$PropUp * d$n_genes), d$n_genes)
    d$lo <- ci$lo; d$hi <- ci$hi
    d$arm <- factor(sub("_vs_.*$", "", d$contrast),
      levels = c("g16E5", "g16E6", "g16E7", "g84E5", "g84E6", "g84E7"))
    d$risk <- ifelse(grepl("^g16", as.character(d$arm)),
                     "HPV16 (high risk)", "HPV84 (low risk)")
    sub2d <- "GSE228187 (HaCaT); descriptive PropUp with Wilson 95% CIs"
    if (!is.null(gst228)) {
      g7 <- gst228[gst228$signature == "E7_UP", ]
      p16e5 <- g7$p_cam_preset[g7$contrast == "g16E7_vs_g16E5"][1]
      p84e5 <- g7$p_cam_preset[g7$contrast == "g84E7_vs_g84E5"][1]
      sub2d <- sprintf("Descriptive PropUp (Wilson 95%% CI); camera(0.01) vs E5: p=%.2f (16E7), %.2f (84E7); all fry p\u22650.24",
                       p16e5, p84e5)
    }
    p2D <- ggplot(d, aes(arm, PropUp, colour = risk)) +
      geom_hline(yintercept = 0.5, linewidth = 0.3, colour = "#999999") +
      geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.4) +
      geom_point(size = 1.4) +
      geom_text(aes(y = hi + 0.02, label = sprintf("%.3f", PropUp)), hjust = 0.5,
                vjust = 0, size = 1.65, colour = "#333333") +
      facet_wrap(~ comparison, nrow = 1, scales = "free_x") +
      scale_colour_manual(values = c(COL_HI, COL_LO), name = NULL) +
      scale_x_discrete(expand = expansion(add = 0.6)) +
      scale_y_continuous(expand = expansion(c(0.08, 0.22))) +
      labs(x = NULL, y = "Proportion of E7_UP genes up",
           title = "Unblocked empty-vector comparisons inflate\nE7_UP across all constructs in HaCaT",
           subtitle = sub2d) +
      theme(legend.position = "right",
            axis.text.x = element_text(angle = 25, hjust = 1),
            plot.subtitle = element_text(size = 5.1, colour = "#444444"))
  }
}
save_panel(p2D, "2D", 88, 60,
           paste("03c_GSE228187/04_PropUp_by_contrast.csv",
                 "07_revision/03a_GSE228187_camera_and_fry.csv", sep = "; "),
           "Descriptive PropUp across GSE228187 arms with correlation-aware test summary")

## ===========================================================================
## FIGURE 3. The pharmacological mirror
## ===========================================================================
message("\n-- Figure 3 --")

p3A <- placeholder("3A   Pharmacological design",
                   "SiHa WT, SiHa C51S, RPE-1; 5 uM KTI-240 vs DMSO (16 h, n = 3)")
save_panel(p3A, "3A", 86, 48, "placeholder",
           "Design schematic, drawn in Inkscape")

## ---- 3B  the shared off-target electrophile response ----------------------
dt2 <- rd(RES_DIR, "02_mirror", "activity", "GSE308563_dorothea_ulm.csv")
p3B <- NULL
if (!is.null(dt2)) {
  tf <- c("NFE2L2", "ATF4", "ATF6")
  lines3 <- c("SiHaWT_KTI_vs_DMSO", "C51S_KTI_vs_DMSO", "RPE1_KTI_vs_DMSO")
  d <- dt2[dt2$source %in% tf & dt2$condition %in% lines3, ]
  if (nrow(d)) {
    d$condition <- factor(d$condition, levels = lines3,
      labels = c("SiHa WT", "SiHa C51S", "RPE-1"))
    d$source <- factor(d$source, levels = tf)
    p3B <- ggplot(d, aes(condition, score, fill = condition)) +
      geom_hline(yintercept = 0, linewidth = 0.3, colour = "#555555") +
      geom_col(width = 0.62) +
      geom_text(aes(label = star(p_value),
                    vjust = ifelse(score >= 0, -0.3, 1.2)),
                size = 2.3, colour = "#333333") +
      facet_wrap(~ source, nrow = 1) +
      scale_fill_manual(values = c("#B2182B", "#D6604D", "#4393C3"),
                        guide = "none") +
      scale_y_continuous(expand = expansion(0.16)) +
      labs(x = NULL, y = "DoRothEA activity (ulm score)",
           title = "Electrophile response is shared by all\nthree lines (incl. target-dead control)",
           subtitle = "5 \u03bcM KTI-240 vs DMSO (16 h, n = 3) within each line") +
      theme(axis.text.x = element_text(angle = 25, hjust = 1))
  }
}
save_panel(p3B, "3B", 88, 54,
           "02_mirror/activity/GSE308563_dorothea_ulm.csv",
           "NFE2L2, ATF4 and ATF6 activity across the three lines")

## ---- 3C  OnTarget isolates p53 and drops ROS (exact scientific FDR) -------
p3C <- NULL
if (!is.null(cm2)) {
  d <- cm2[cm2$contrast == "OnTarget_WT_minus_C51S" &
           cm2$collection == "HALLMARK", ]
  force_in <- c("HALLMARK_P53_PATHWAY",
                "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY")
  d <- d[order(d$PValue), ]
  d <- d[d$gene_set %in% unique(c(head(d$gene_set, 10),
                                  intersect(force_in, d$gene_set))), ]
  if (nrow(d)) {
    d$lab <- factor(gsub("_", " ", sub("^HALLMARK_", "", d$gene_set)),
                    levels = rev(gsub("_", " ",
                                      sub("^HALLMARK_", "", d$gene_set))))
    d$sig <- ifelse(d$FDR < 0.05, as.character(d$Direction), "NotSig")
    d$hl <- d$gene_set %in% force_in
    d$fdr_lab <- paste0("FDR ", fmt_p(d$FDR))
    p3C <- ggplot(d, aes(-log10(FDR), lab, colour = sig)) +
      geom_vline(xintercept = -log10(0.05), linewidth = 0.3,
                 linetype = "dashed", colour = "#999999") +
      geom_segment(aes(x = 0, xend = -log10(FDR), yend = lab),
                   linewidth = 0.35) +
      geom_point(aes(size = hl)) +
      geom_text(data = d[d$hl, ], aes(label = fdr_lab),
                hjust = -0.15, size = 1.7, colour = "#333333") +
      scale_colour_manual(values = PAL_DIR, name = NULL) +
      scale_size_manual(values = c(`FALSE` = 1.1, `TRUE` = 2),
                        guide = "none") +
      scale_x_continuous(expand = expansion(c(0.02, 0.30))) +
      labs(x = expression(-log[10] ~ FDR), y = NULL,
           title = "On-target contrast isolates p53 and\nleaves the ROS pathway behind",
           subtitle = "OnTarget = WT minus C51S (HALLMARK)") +
      theme_flip() + theme(legend.position = "right")
  }
}
save_panel(p3C, "3C", 88, 60, "02_mirror/genesets/GSE308563_camera.csv",
           "camera on OnTarget contrast with exact scientific FDR labels")

## ---- 3D  E6 signature across contrasts: camera preset, camera NA, and fry -
e6_rev <- rd(R7, "02b_GSE308563_E6sig_camera_and_fry.csv", required = FALSE)
p3D <- NULL
ord3D <- c("SiHaWT_KTI_vs_DMSO", "C51S_KTI_vs_DMSO", "RPE1_KTI_vs_DMSO",
           "OnTarget_WT_minus_C51S", "Selectivity_WT_minus_RPE1")
if (!is.null(e6_rev) && nrow(e6_rev)) {
  sub3d <- e6_rev[e6_rev$gene_set %in% c("E6oe_DOWN_treat1.5", "E6oe_UP_treat1.5") &
                  e6_rev$contrast %in% ord3D, ]
  sub3d$gene_set <- sub("_treat1\\.5$", "", sub3d$gene_set)
  e6_long <- rbind(
    data.frame(contrast = sub3d$contrast, gene_set = sub3d$gene_set,
               mode = "camera (preset 0.01)", Direction = sub3d$dir_cam_preset,
               PValue = sub3d$p_cam_preset, stringsAsFactors = FALSE),
    data.frame(contrast = sub3d$contrast, gene_set = sub3d$gene_set,
               mode = "camera (estimated NA)", Direction = sub3d$dir_cam_est,
               PValue = sub3d$p_cam_est, stringsAsFactors = FALSE),
    data.frame(contrast = sub3d$contrast, gene_set = sub3d$gene_set,
               mode = "fry (rotation)", Direction = sub3d$dir_fry,
               PValue = sub3d$p_fry, stringsAsFactors = FALSE)
  )
  e6_long$contrast <- factor(e6_long$contrast, levels = ord3D,
    labels = c("SiHa WT", "SiHa C51S", "RPE-1", "OnTarget", "Selectivity"))
  e6_long$gene_set <- factor(e6_long$gene_set, levels = c("E6oe_DOWN", "E6oe_UP"))
  e6_long$mode <- factor(e6_long$mode,
    levels = c("camera (preset 0.01)", "camera (estimated NA)", "fry (rotation)"))
  p3D <- ggplot(e6_long, aes(contrast, -log10(PValue), fill = Direction)) +
    geom_hline(yintercept = -log10(0.05), linewidth = 0.3,
               linetype = "dashed", colour = "#999999") +
    geom_col(width = 0.64) +
    geom_text(aes(label = fmt_p(PValue)), vjust = -0.35, size = 1.45,
              colour = "#333333") +
    facet_grid(mode ~ gene_set, scales = "free_y") +
    scale_fill_manual(values = PAL_DIR, na.value = COL_NULL, name = NULL) +
    scale_y_continuous(expand = expansion(c(0, 0.28))) +
    labs(x = NULL, y = expression(-log[10] ~ p),
         title = "E6 signature reversal in OnTarget\nsurvives all three testing modes",
         subtitle = "E6oe_DOWN (n = 21) and E6oe_UP (n = 119) in GSE308563; dashed line p = 0.05") +
    theme(axis.text.x = element_text(angle = 30, hjust = 1),
          legend.position = "right",
          strip.text.y = element_text(size = 5.3))
}
save_panel(p3D, "3D", 88, 96,
           "07_revision/02b_GSE308563_E6sig_camera_and_fry.csv",
           "E6 signature reversal across camera preset 0.01, camera estimated NA, and fry")

## ===========================================================================
## FIGURE 4. Programme detection in human tumours, and its limit
## ===========================================================================
message("\n-- Figure 4 --")

## ---- 4A  HPV+ against HPV- in TCGA-HNSC (with bootstrap 95% CIs) ----------
hs  <- rd(R4, "scores", "TCGA_HNSC_signature_scores.csv")
hcf <- file.path(DATA_DIR, "TCGA_HNSC_clinical_patient_pancanatlas.txt")
aci <- rd(R7, "04a_HNSC_AUC_95CI.csv", required = FALSE)
p4A <- NULL
if (!file.exists(hcf)) MISSING <- c(MISSING, hcf)
if (!is.null(hs) && file.exists(hcf)) {
  hc <- read.delim(hcf, comment.char = "#", quote = "",
                   stringsAsFactors = FALSE, check.names = FALSE)
  H <- merge(hs, hc[, c("PATIENT_ID", "SUBTYPE")], by = "PATIENT_ID")
  sH <- as.character(H$SUBTYPE)
  H$HPV <- ifelse(grepl("HPV\\+", sH), "HPV_pos",
           ifelse(grepl("HPV-", sH), "HPV_neg", NA))
  H <- H[!is.na(H$HPV), ]
  message("    HNSC: ", sum(H$HPV == "HPV_pos"), " HPV+, ",
          sum(H$HPV == "HPV_neg"), " HPV-")
  sigs <- intersect(c("E6", "E7", "OnTarget", "proliferation"), names(H))
  if (length(sigs) && nrow(H)) {
    long <- do.call(rbind, lapply(sigs, function(s)
      data.frame(signature = s, score = H[[s]], HPV = H$HPV,
                 stringsAsFactors = FALSE)))
    long$signature <- factor(long$signature, levels = sigs)
    long$HPV <- factor(long$HPV, levels = c("HPV_neg", "HPV_pos"),
                       labels = c("HPV-", "HPV+"))
    y <- as.integer(H$HPV == "HPV_pos")
    stats4 <- do.call(rbind, lapply(sigs, function(s) {
      x <- H[[s]]
      fm <- if (s != "proliferation" && "proliferation" %in% names(H))
        data.frame(y = y, x = x, pr = H$proliferation) else
        data.frame(y = y, x = x)
      g <- stats::glm(y ~ ., data = fm, family = binomial())
      cf <- summary(g)$coefficients
      lo_ci <- NA_real_; hi_ci <- NA_real_
      if (!is.null(aci) && s %in% aci$signature) {
        lo_ci <- aci$CI_low[aci$signature == s][1]
        hi_ci <- aci$CI_high[aci$signature == s][1]
      }
      data.frame(signature = s, auc = auc_rank(x, y),
                 ci_lo = lo_ci, ci_hi = hi_ci,
                 or = exp(cf["x", 1]), or_p = cf["x", 4],
                 stringsAsFactors = FALSE)
    }))
    stats4$signature <- factor(stats4$signature, levels = sigs)
    stats4$lab <- ifelse(
      !is.na(stats4$ci_lo),
      sprintf("AUC %.3f (%.3f-%.3f)\nadj OR %.2f (p %s)",
              stats4$auc, stats4$ci_lo, stats4$ci_hi, stats4$or, fmt_p(stats4$or_p)),
      sprintf("AUC %.3f\nadj OR %.2f (p %s)", stats4$auc, stats4$or, fmt_p(stats4$or_p))
    )
    ymax <- max(long$score, na.rm = TRUE)
    p4A <- ggplot(long, aes(HPV, score, fill = HPV)) +
      geom_violin(width = 0.82, linewidth = 0.25, colour = "#555555",
                  alpha = 0.55, trim = TRUE) +
      geom_boxplot(width = 0.17, outlier.size = 0.2, linewidth = 0.25,
                   fill = "white", colour = "#333333") +
      geom_text(data = stats4, aes(x = 1.5, y = ymax * 1.15, label = lab),
                inherit.aes = FALSE, size = 1.6, colour = "#333333",
                lineheight = 1.05, vjust = 0) +
      facet_wrap(~ signature, nrow = 1) +
      scale_fill_manual(values = c("#9E9E9E", COL_HI), guide = "none") +
      scale_y_continuous(expand = expansion(c(0.04, 0.34))) +
      labs(x = NULL, y = "singscore (z within cohort)",
           title = "In vitro programmes separate HPV+ from HPV- head and neck tumours",
           subtitle = "TCGA-HNSC (70 HPV+, 413 HPV-); bootstrap 95% CI for AUC; OR per SD adjusted for proliferation (OnTarget inversely oriented)")
  }
}
save_panel(p4A, "4A", 180, 58,
           paste("04_tcga/scores/TCGA_HNSC_signature_scores.csv",
                 "07_revision/04a_HNSC_AUC_95CI.csv", sep = "; "),
           "Score distributions by HPV status with bootstrap 95% CI AUC and adjusted OR")

## ---- 4B  matched nulls (clean publication subtitle & explicit x-axis) -----
n1 <- rd(R4, "nulls", "aim1_matched_nulls.csv")
n2 <- rd(R4, "nulls", "aim2_matched_nulls.csv")
p4B <- NULL
if (!is.null(n1) || !is.null(n2)) {
  rows <- list()
  if (!is.null(n1) && nrow(n1))
    rows$a <- data.frame(facet = paste0("HNSC detection: ", n1$signature),
      real = n1$real_stat, mu = n1$null_mean, sd = n1$null_sd,
      ep = n1$empirical_p, stringsAsFactors = FALSE)
  if (!is.null(n2)) {
    s <- n2[n2$cohort == "CESC" & n2$endpoint == "OS", ]
    if (nrow(s))
      rows$b <- data.frame(facet = paste0("CESC OS survival: ", s$signature),
        real = s$real_stat, mu = s$null_mean, sd = s$null_sd,
        ep = s$empirical_p, stringsAsFactors = FALSE)
  }
  S <- if (length(rows)) do.call(rbind, rows) else NULL
  if (!is.null(S) && nrow(S)) {
    S <- S[!is.na(S$sd) & S$sd > 0, ]
    S$facet <- factor(S$facet, levels = unique(S$facet))
    curve <- do.call(rbind, lapply(seq_len(nrow(S)), function(i) {
      lo <- min(S$mu[i] - 4 * S$sd[i], S$real[i] - 0.8 * S$sd[i] - 0.5)
      hi <- max(S$mu[i] + 4 * S$sd[i], S$real[i] + 0.8 * S$sd[i] + 0.5)
      x <- seq(lo, hi, length.out = 400)
      data.frame(facet = S$facet[i], x = x,
                 y = stats::dnorm(x, S$mu[i], S$sd[i]))
    }))
    S$ylab <- vapply(seq_len(nrow(S)), function(i)
      max(curve$y[curve$facet == S$facet[i]]), numeric(1))
    p4B <- ggplot(curve, aes(x, y)) +
      geom_area(fill = COL_NULL, alpha = 0.45, colour = "#6E6E6E",
                linewidth = 0.3) +
      geom_vline(data = S, aes(xintercept = real), colour = COL_HI,
                 linewidth = 0.5) +
      geom_text(data = S, aes(x = real, y = ylab * 1.04,
                label = paste0("observed ", sprintf("%.2f", real),
                               "\nempirical p ", fmt_p(ep))),
                inherit.aes = FALSE, vjust = 0, hjust = -0.06,
                size = 1.7, colour = "#333333", lineheight = 1) +
      facet_wrap(~ facet, scales = "free", ncol = 3) +
      scale_y_continuous(expand = expansion(c(0, 0.34))) +
      labs(x = "Test statistic (top: Welch t, HPV- minus HPV+; bottom: Cox Wald z)",
           y = "Null density",
           title = "Expression- and proliferation-matched random signatures",
           subtitle = "1,000 matched random draws; Gaussian approximation of null density with exact permutation p = (r + 1)/(N + 1)") +
      theme(panel.grid.major.x = element_blank())
  }
}
save_panel(p4B, "4B", 180, 76,
           paste("04_tcga/nulls/aim1_matched_nulls.csv",
                 "04_tcga/nulls/aim2_matched_nulls.csv", sep = "; "),
           "Matched-null distributions against observed Welch t (HNSC) and Cox Wald z (CESC)")

## ===========================================================================
## FIGURE 5. Exploratory: TCGA-CESC survival signal and GSE44001 validation
## ===========================================================================
message("\n-- Figure 5 --")

FR <- rd(R5B, "00_analysis_frame_with_new_scores.csv")

## ---- 5A  Kaplan-Meier by e7_down quartile ---------------------------------
p5A <- NULL
if (!is.null(FR) && all(c("e7_down", "OS_time", "OS_event") %in% names(FR))) {
  d <- FR[!is.na(FR$e7_down) & !is.na(FR$OS_time) & !is.na(FR$OS_event), ]
  qs <- stats::quantile(d$e7_down, probs = 0:4 / 4, na.rm = TRUE)
  if (nrow(d) > 20 && !anyDuplicated(qs)) {
    d$Q <- cut(d$e7_down, breaks = qs, include.lowest = TRUE,
               labels = c("Q1 lowest", "Q2", "Q3", "Q4 highest"))
    fit <- survival::survfit(survival::Surv(OS_time, OS_event) ~ Q, data = d)
    sdf <- survival::survdiff(survival::Surv(OS_time, OS_event) ~ Q, data = d)
    lrp <- stats::pchisq(sdf$chisq, length(sdf$n) - 1, lower.tail = FALSE)
    km <- data.frame(time = fit$time, surv = fit$surv, ncen = fit$n.censor,
                     Q = rep(sub("^Q=", "", names(fit$strata)), fit$strata),
                     stringsAsFactors = FALSE)
    km <- do.call(rbind, lapply(split(km, km$Q), function(s)
      rbind(data.frame(time = 0, surv = 1, ncen = 0, Q = s$Q[1]), s)))
    km$Q <- factor(km$Q, levels = levels(d$Q))
    nn <- as.vector(table(d$Q))
    ev <- as.vector(tapply(d$OS_event, d$Q, function(x) sum(x == 1)))
    p5A <- ggplot(km, aes(time, surv, colour = Q)) +
      geom_step(linewidth = 0.45) +
      geom_point(data = km[km$ncen > 0, ], shape = 3, size = 0.6,
                 stroke = 0.35, show.legend = FALSE) +
      annotate("text", x = 0, y = 0.06, hjust = 0, size = 1.9,
               colour = "#333333", label = paste0("log-rank p = ", fmt_p(lrp))) +
      scale_colour_manual(values = c(COL_LO, "#92C5DE", "#F4A582", COL_HI),
        labels = sprintf("%s  (n=%d, %d events)", levels(d$Q), nn, ev),
        name = "e7_down quartile") +
      scale_y_continuous(limits = c(0, 1), expand = expansion(0.01)) +
      labs(x = "Months from diagnosis", y = "Overall survival",
           title = "TCGA-CESC overall survival by e7_down quartile") +
      legend_inside(0.98, 0.98) +
      theme(legend.background = element_rect(fill = "white", colour = NA),
            legend.title = element_text(size = 6))
  }
}
save_panel(p5A, "5A", 88, 62,
           "05b_e7down/00_analysis_frame_with_new_scores.csv",
           "Kaplan-Meier by e7_down quartile with log-rank test")

## ---- 5B  robustness forest ------------------------------------------------
cx4  <- rd(R4, "aim2_survival", "cox_signature_models.csv")
aimA <- rd(R5, "aimA_radiation", "CESC_radiation_stratified_cox.csv")
aimC <- rd(R5, "aimC_immune", "E7_adjusted_for_immune_cox.csv")
strm <- rd(R5B, "02_stromal_adjustment_cox.csv")

pick1 <- function(tab, label, ...) {
  if (is.null(tab)) return(NULL)
  f <- list(...)
  keep <- rep(TRUE, nrow(tab))
  for (nm in names(f)) {
    if (!nm %in% names(tab)) return(NULL)
    keep <- keep & tab[[nm]] == f[[nm]]
  }
  s <- tab[which(keep), , drop = FALSE]
  if (!nrow(s)) { message("    5B: no row for '", label, "'"); return(NULL) }
  data.frame(label = label,
             HR = if ("HR" %in% names(s)) s$HR[1] else s$HR_per_SD[1],
             CI_low = s$CI_low[1], CI_high = s$CI_high[1], p = s$p[1],
             stringsAsFactors = FALSE)
}

rows5B <- rbind(
  pick1(cx4, "E7, OS, base model", cohort = "CESC", endpoint = "OS",
        signature = "E7"),
  pick1(cx4, "E7, PFS, base model", cohort = "CESC", endpoint = "PFS",
        signature = "E7"),
  pick1(aimA, "E7, OS, binary stage", analysis = "A_full_cohort",
        endpoint = "OS"),
  pick1(aimA, "E7, DSS, binary stage", analysis = "A_full_cohort",
        endpoint = "DSS"),
  pick1(aimC, "E7, OS, adj IFN-alpha",
        analysis = "C_E7_adjusted_for_IFN_alpha", endpoint = "OS"),
  pick1(aimC, "E7, OS, adj IFN-gamma",
        analysis = "C_E7_adjusted_for_IFN_gamma", endpoint = "OS"),
  pick1(aimC, "E7, OS, adj cytotoxic",
        analysis = "C_E7_adjusted_for_cytotoxic", endpoint = "OS"),
  pick1(aimC, "E7, OS, adj all immune",
        analysis = "C_E7_adjusted_for_all_immune", endpoint = "OS"),
  pick1(strm, "e7_down, OS, base model", analysis = "S_e7_down_unadjusted",
        endpoint = "OS"),
  pick1(strm, "e7_down, OS, adj stroma",
        analysis = "S_e7_down_ADJUSTED_for_stroma", endpoint = "OS"),
  pick1(strm, "e7_down, DSS, adj stroma",
        analysis = "S_e7_down_ADJUSTED_for_stroma", endpoint = "DSS"),
  pick1(strm, "e7_down, irradiated, adj stroma",
        analysis = "S_e7_down_irradiated_ADJUSTED_for_stroma", endpoint = "OS"),
  pick1(strm, "stroma alone, OS (control)",
        analysis = "S_stromal_score_alone", endpoint = "OS"))
p5B <- NULL
if (!is.null(rows5B) && nrow(rows5B)) {
  rows5B$grp <- ifelse(grepl("^stroma", rows5B$label), "control",
                ifelse(grepl("^e7_down", rows5B$label), "e7_down", "E7"))
  p5B <- forest(rows5B, "label",
    "Association persists across clinical and immune adjustments",
    subtitle = "TCGA-CESC; multivariable Cox models adjusted for age, stage, and histology",
    colour_col = "grp",
    pal = c(E7 = "#222222", e7_down = COL_HI, control = COL_NULL))
}
save_panel(p5B, "5B", 88, 72,
           paste("04_tcga/aim2_survival/cox_signature_models.csv",
                 "05_mechanism/aimA_radiation/CESC_radiation_stratified_cox.csv",
                 "05_mechanism/aimC_immune/E7_adjusted_for_immune_cox.csv",
                 "05b_e7down/02_stromal_adjustment_cox.csv", sep = "; "),
           "Robustness of exploratory E7 and e7_down associations in TCGA-CESC")

## ---- 5C  localisation: six arms, then three blocks ------------------------
arm <- rd(R5, "aimB_subarms", "arm_cox_models.csv")
blk <- rd(R5B, "03_block_cox_models.csv")

p5Ci <- NULL
if (!is.null(arm)) {
  a <- arm[arm$endpoint == "OS" & !grepl("COMPLEMENT|adj_for", arm$analysis), ]
  if (nrow(a)) {
    a$label <- sub("^B_", "", a$analysis)
    a <- a[order(a$HR), ]
    a$grp <- ifelse(a$label == "e7_down", "e7_down", "other")
    p5Ci <- forest(a, "label", "Six a priori functional arms of the E7 signature",
      subtitle = "TCGA-CESC, OS, all patients (n = 276, 68 events)",
      colour_col = "grp",
      pal = c(e7_down = COL_HI, other = "#222222"))
  }
}
save_panel(p5Ci, "5C_i", 88, 50,
           "05_mechanism/aimB_subarms/arm_cox_models.csv",
           "Six-arm functional partition of the E7 signature")

p5Cii <- NULL
if (!is.null(blk)) {
  b <- blk[blk$endpoint == "OS" & grepl("_all_patients$", blk$analysis), ]
  if (nrow(b)) {
    b$label <- sub("^BLK_", "", sub("_all_patients$", "", b$analysis))
    b <- b[order(b$HR), ]
    b$grp <- ifelse(b$label == "ECM_core", "null",
             ifelse(b$label == "other", "driver", "mid"))
    p5Cii <- forest(b, "label", "Three-block decomposition of e7_down",
      subtitle = "Stromal ECM_core block is null; non-stromal blocks carry the signal",
      colour_col = "grp",
      pal = c(`null` = COL_NULL, mid = "#222222", driver = COL_HI))
  }
}
save_panel(p5Cii, "5C_ii", 88, 46, "05b_e7down/03_block_cox_models.csv",
           "ECM_core against PCDH_cluster and other non-stromal block")

## ---- 5D  radiation stratification and HNSC negative control ---------------
hneg <- rd(R5, "aimA_radiation", "HNSC_negative_control_cox.csv")
p5D <- NULL
if (!is.null(aimA)) {
  CES <- c(A_full_cohort = "CESC  full cohort",
           A_irradiated = "CESC  irradiated",
           A_not_irradiated = "CESC  not irradiated",
           A_stageI_irradiated = "CESC  stage I, irradiated",
           A_stageI_not_irradiated = "CESC  stage I, not irradiated",
           A_interaction_E7_x_RT = "CESC  E7 x RT interaction",
           A_radiation_indicator_alone = "CESC  radiation indicator alone")
  HNS <- c(A_HNSC_full_cohort = "HNSC  full cohort",
           A_HNSC_irradiated = "HNSC  irradiated",
           A_HNSC_not_irradiated = "HNSC  not irradiated",
           A_HNSC_interaction_E7_x_RT = "HNSC  E7 x RT interaction")
  grab <- function(tab, map, cohort) {
    if (is.null(tab)) return(NULL)
    s <- tab[tab$endpoint == "OS" & tab$analysis %in% names(map), ]
    if (!nrow(s)) return(NULL)
    s <- s[match(intersect(names(map), s$analysis), s$analysis), ]
    data.frame(label = sprintf("%s  (n=%s, %s ev)", map[s$analysis], s$n,
                               s$events),
               HR = s$HR, CI_low = s$CI_low, CI_high = s$CI_high, p = s$p,
               cohort = cohort, stringsAsFactors = FALSE)
  }
  dd5 <- rbind(grab(aimA, CES, "CESC"), grab(hneg, HNS, "HNSC"))
  p5D <- forest(dd5, "label",
    "Stronger association in irradiated stratum\n(interaction p = 0.058); absent in HNSC",
    subtitle = "Overall survival; HNSC serves as an external negative control",
    colour_col = "cohort", pal = c(CESC = COL_HI, HNSC = COL_NULL))
}
save_panel(p5D, "5D", 88, 72,
           paste("05_mechanism/aimA_radiation/CESC_radiation_stratified_cox.csv",
                 "05_mechanism/aimA_radiation/HNSC_negative_control_cox.csv",
                 sep = "; "),
           "Exploratory radiotherapy stratification with HNSC negative control")

## ---- 5E  GSE44001 external cohort -----------------------------------------
vc  <- rd(R5C, "03_validation_cox.csv")
het <- rd(R5C, "04_heterogeneity_vs_CESC.csv")
pw  <- rd(R5C, "04_power.csv")
p5E <- NULL
if (!is.null(vc)) {
  v <- vc[grepl("_adjusted$", vc$analysis), ]
  v$label <- sub("_adjusted$", "", sub("^V_", "", v$analysis))
  v <- v[match(intersect(c("e7_down", "ECM_core", "PCDH_cluster", "other",
                           "E7_up"), v$label), v$label), ]
  if (nrow(v)) {
    v$grp <- ifelse(v$label == "e7_down", "primary", "other")
    sub5 <- "GSE44001 (WG-DASL microarray, DFS), n = 300, 38 events; adj. stage group & tumour diameter"
    if (!is.null(het)) {
      HLAB <- c(BLK_e7_down_all_patients = "vs CESC all",
                BLK_e7_down_irradiated = "vs CESC irradiated",
                BLK_e7_down_NOT_irradiated = "vs CESC not irradiated")
      hh <- het[het$cesc_stratum %in% names(HLAB), ]
      if (nrow(hh))
        sub5 <- paste0(sub5, "\n", paste(sprintf("%s: p_het %s",
          HLAB[hh$cesc_stratum], fmt_p(hh$het_p)), collapse = "    "))
    }
    if (!is.null(pw) && nrow(pw))
      sub5 <- paste0(sub5, "\napprox. power ", paste(sprintf("%.0f%% for HR %.3f",
        100 * pw$power_at_alpha_0.05, pw$assumed_true_HR), collapse = ", "))
    p5E <- forest(v, "label",
      "No consistent prognostic association in an independent surgical cohort (GSE44001)",
      subtitle = sub5, xlab = "HR per SD, disease-free survival (DFS)",
      colour_col = "grp", pal = c(primary = COL_HI, other = "#222222"))
  }
}
save_panel(p5E, "5E", 180, 62,
           paste("05c_GSE44001/03_validation_cox.csv",
                 "05c_GSE44001/04_heterogeneity_vs_CESC.csv",
                 "05c_GSE44001/04_power.csv", sep = "; "),
           "GSE44001 surgical cohort validation (DFS) with heterogeneity tests")

## ===========================================================================
## assembly
## ===========================================================================
message("\n-- assembling figures --")

tag_theme <- theme(plot.tag = element_text(size = 9, face = "bold"))

save_fig <- function(p, n, w, h) {
  if (is.null(p)) {
    message("  figure ", n, ": SKIPPED (a panel it needs is missing)")
    return(invisible(NULL))
  }
  for (ext in c("svg", "pdf")) {
    f <- file.path(FIG, paste0("figure_", n, ".", ext))
    dev <- if (ext == "svg") svglite::svglite else grDevices::cairo_pdf
    tryCatch(ggsave(f, p, device = dev, width = w, height = h, units = "mm",
                    bg = "white"),
             error = function(e) message("  figure ", n, " ", ext, ": ",
                                         conditionMessage(e)))
  }
  message("  figure ", n, ": written (", w, " x ", h, " mm)")
}

## Figure 1: 1A over 1B on the left, 1C over 1D in the middle, 1E on the right
f1 <- NULL
if (!is.null(p1B) && !is.null(p1C) && !is.null(p1D) && !is.null(p1E)) {
  left <- (as_panel(p1A) / as_panel(p1B)) + plot_layout(heights = c(0.62, 1.38))
  mid  <- (as_panel(p1C) / as_panel(p1D)) + plot_layout(heights = c(1, 1.12))
  f1 <- (left | mid | as_panel(p1E)) + plot_layout(widths = c(1, 1.04, 1.04)) +
    plot_annotation(tag_levels = "A") & tag_theme
}
save_fig(f1, 1, 188, 155)

## Figure 2: two by two
f2 <- NULL
if (!is.null(p2A) && !is.null(p2B) && !is.null(p2C) && !is.null(p2D)) {
  f2 <- ((as_panel(p2A) | as_panel(p2B)) / (as_panel(p2C) | as_panel(p2D))) +
    plot_annotation(tag_levels = "A") & tag_theme
}
save_fig(f2, 2, 184, 132)

## Figure 3: 3A over 3B on the left, 3C over 3D (3-mode facet) on the right
f3 <- NULL
if (!is.null(p3B) && !is.null(p3C)) {
  left <- (as_panel(p3A) / as_panel(p3B)) + plot_layout(heights = c(0.82, 1.05))
  right <- if (!is.null(p3D))
    (wrap_elements(full = p3C) / wrap_elements(full = p3D)) + plot_layout(heights = c(0.88, 1.52))
  else as_panel(p3C)
  f3 <- (left | right) + plot_annotation(tag_levels = "A") & tag_theme
}
save_fig(f3, 3, 184, 165)

## Figure 4: two panels stacked, 4B full width
f4 <- NULL
if (!is.null(p4A) && !is.null(p4B)) {
  f4 <- (as_panel(p4A) / as_panel(p4B)) + plot_layout(heights = c(1, 1.2)) +
    plot_annotation(tag_levels = "A") & tag_theme
}
save_fig(f4, 4, 180, 138)

## Figure 5: 5A | 5B, then stacked 5C forests | 5D, then 5E across
f5 <- NULL
if (!is.null(p5A) && !is.null(p5B) && !is.null(p5D) && !is.null(p5E)) {
  cst <- if (!is.null(p5Ci) && !is.null(p5Cii))
    (as_panel(p5Ci) / as_panel(p5Cii)) + plot_layout(heights = c(1, 0.92))
  else if (!is.null(p5Ci)) p5Ci else p5Cii
  if (!is.null(cst)) {
    f5 <- ((as_panel(p5A) | as_panel(p5B)) /
           (as_panel(cst) | as_panel(p5D)) / as_panel(p5E)) +
      plot_layout(heights = c(1, 1.35, 0.98)) +
      plot_annotation(tag_levels = "A") & tag_theme
  }
}
save_fig(f5, 5, 182, 238)

## ===========================================================================
## manifest and report
## ===========================================================================
if (length(MANIFEST)) {
  man <- do.call(rbind, MANIFEST); rownames(man) <- NULL
  write.csv(man, file.path(FIG, "panel_manifest.csv"), row.names = FALSE)
  message("\nmanifest: ", nrow(man), " panels -> figures/panel_manifest.csv")
}

if (length(MISSING)) {
  message("\n!! source tables not found (", length(unique(MISSING)), "):")
  for (f in unique(MISSING)) message("   ", f)
} else {
  message("\nall source tables found")
}

ensure_dir(RES_DIR, "session")
writeLines(c("## 06_figures.R (revised)", paste("## run:", Sys.time()),
             paste("## ggplot2:", as.character(GGV)),
             paste("## patchwork:",
                   as.character(utils::packageVersion("patchwork"))),
             paste("## svglite:",
                   as.character(utils::packageVersion("svglite"))),
             "", capture.output(sessionInfo())),
           file.path(RES_DIR, "session", "sessionInfo_06_figures.txt"))

message("\n=== done: figures/ ===")
