## ---------------------------------------------------------------------------
## 05b_e7down_dissection.R
##
## Aim B of script 05 found that the whole CESC survival signal sits in
## e7_down, the 34 genes REPRESSED by E7 in GSE235662, and not in any of the
## replication, HR-repair or mitotic arms. This script dissects that result.
##
## The reason it matters: seven of those genes are collagen and fibroblast
## genes (COL1A2, COL3A1, COL6A3, TNC, HSPG2, CCDC80, PDGFRB). In bulk tumour
## RNA-seq a score built on those largely measures STROMAL CONTENT, and low
## stroma predicting better survival is one of the most established prognostic
## axes in solid tumours. If that were the explanation the finding would be
## real but not novel, so it has to be tested, not assumed away.
##
##   1  CAF/stromal panel adjustment, overall and in the irradiated stratum
##   2  three-block decomposition: ECM_core vs PCDH cluster vs other,
##      across OS, DSS, irradiated and non-irradiated
##   3  per-gene univariate Cox and leave-one-gene-out jackknife
##   4  the singscore equal-weighting disclosure: why a 31-gene arm dominates
##      a 378-gene signature
##
## Reads the frozen script 05 outputs for clinical data and scores, and the
## cached recount3 CESC counts for per-gene expression. Nothing is recomputed
## that script 05 already wrote.
##
## Output: results/05b_e7down/
## ---------------------------------------------------------------------------

if (!exists("PROJ")) PROJ <- getwd()
source(file.path(PROJ, "R", "00_common.R"))

need(c("recount3", "singscore", "survival", "SummarizedExperiment", "edgeR"))
suppressPackageStartupMessages({
  library(recount3); library(singscore); library(survival)
  library(SummarizedExperiment); library(edgeR)
})

OUT <- ensure_dir(RES_DIR, "05b_e7down")
M5  <- file.path(RES_DIR, "05_mechanism")
options(recount3_url = "https://recount-opendata.s3.amazonaws.com/recount3/release")
options(timeout = max(600, getOption("timeout")))

## ---- helpers (mirror scripts 04 and 05) -----------------------------------
cd_col <- function(cd, name) {
  if (name %in% names(cd)) return(cd[[name]])
  pref <- paste0("tcga.", name)
  if (pref %in% names(cd)) return(cd[[pref]])
  hit <- grep(paste0("(^|\\.)", gsub(".", "\\.", name, fixed = TRUE), "$"),
              names(cd), value = TRUE)
  if (length(hit) >= 1) return(cd[[hit[1]]])
  stop("colData column not found: ", name)
}

cox_fit <- function(d, focus, covars, ep, label, extra_terms = character(0)) {
  tt <- paste0(ep, "_time"); ee <- paste0(ep, "_event")
  cand <- covars
  for (k in seq(length(cand), 0)) {
    cv <- if (k == 0) character(0) else cand[seq_len(k)]
    vars0 <- unique(trimws(unlist(strsplit(c(focus, extra_terms, cv), "[:*]"))))
    vars0 <- intersect(vars0, names(d))
    d2 <- d[!is.na(d[[tt]]) & d[[tt]] > 0 & !is.na(d[[ee]]), , drop = FALSE]
    d2 <- d2[stats::complete.cases(d2[, c(tt, ee, vars0), drop = FALSE]), ,
             drop = FALSE]
    if (!nrow(d2)) next
    d2 <- droplevels(d2)
    usable <- vapply(cv, function(v) {
      x <- d2[[v]]
      !((is.factor(x) && nlevels(x) < 2) || length(unique(x[!is.na(x)])) < 2)
    }, logical(1))
    terms <- c(focus, extra_terms, cv[usable])
    f <- stats::as.formula(paste0("Surv(", tt, ", ", ee, ") ~ ",
                                  paste(terms, collapse = " + ")))
    m <- try(coxph(f, data = d2), silent = TRUE)
    if (inherits(m, "try-error") || !all(is.finite(stats::coef(m)))) next
    s <- summary(m)
    key <- if (focus %in% rownames(s$coefficients)) focus else
      grep(paste0("^", focus), rownames(s$coefficients), value = TRUE)[1]
    if (is.na(key)) next
    return(data.frame(analysis = label, endpoint = ep,
      model = paste(terms, collapse = " + "), term = key,
      n = m$n, events = m$nevent,
      HR = round(s$coefficients[key, "exp(coef)"], 3),
      CI_low = round(s$conf.int[key, "lower .95"], 3),
      CI_high = round(s$conf.int[key, "upper .95"], 3),
      z = round(s$coefficients[key, "z"], 3),
      p = s$coefficients[key, "Pr(>|z|)"], stringsAsFactors = FALSE))
  }
  warning("cox_fit failed: ", label); NULL
}

## Mean within-sample rank, sign-flipped for a repressed set so that a HIGHER
## score means the genes are MORE suppressed, i.e. more E7-like. This is
## singscore's statistic up to a linear transform, which leaves Cox estimates
## unchanged, and unlike simpleScore it works for sets below singscore's
## minimum size (needed for the 4-gene PCDH block and the per-gene models).
## Section 1 verifies it reproduces the frozen script 05 score.
mean_rank_score <- function(ranked, genes, flip = TRUE) {
  g <- intersect(genes, rownames(ranked))
  if (!length(g)) return(NULL)
  v <- colMeans(ranked[g, , drop = FALSE])
  if (flip) v <- -v
  list(score = as.numeric(scale(v)), n = length(g), genes = g)
}

## ===========================================================================
## 0. Load: clinical and scores from script 05, expression from recount3
## ===========================================================================
message("\n== 0. Load ==")
afile <- file.path(M5, "qc", "CESC_analysis_frame.csv")
gfile <- file.path(M5, "aimB_subarms", "arm_gene_membership.csv")
if (!file.exists(afile)) stop("Missing ", afile, " (run 05_mechanism.R)")
if (!file.exists(gfile)) stop("Missing ", gfile, " (run 05_mechanism.R)")

D <- read.csv(afile, stringsAsFactors = FALSE)
D$stage     <- factor(D$stage,     levels = c("I", "II", "III", "IV"))
D$stage2    <- factor(D$stage2,    levels = c("I", "II_plus"))
D$histology <- factor(D$histology)
D$RT        <- factor(D$RT, levels = c("No", "Yes"))
message("  analysis frame: ", nrow(D), " patients")

memb <- read.csv(gfile, stringsAsFactors = FALSE)
E7_DOWN <- unique(memb$gene[memb$arm == "e7_down"])
E7_UP   <- unique(memb$gene[memb$arm != "e7_down"])
message("  E7 signature from script 05: ", length(E7_UP), " up, ",
        length(E7_DOWN), " down")

## expression, prepared exactly as in script 05 so the gene universe (and
## therefore every within-sample rank) is identical
hp <- available_projects()
pr <- hp[hp$project == "CESC" & hp$file_source == "tcga" &
           hp$project_type == "data_sources", , drop = FALSE]
if (nrow(pr) != 1) stop("could not resolve recount3 CESC")
rse <- create_rse(pr)
SummarizedExperiment::assay(rse, "counts") <- transform_counts(rse)
cd <- as.data.frame(SummarizedExperiment::colData(rse))
st <- cd_col(cd, "gdc_cases.samples.sample_type")
keep <- !is.na(st) & st == "Primary Tumor"
rse <- rse[, keep]; cd <- cd[keep, , drop = FALSE]
cd$PATIENT_ID <- as.character(cd_col(cd, "gdc_cases.submitter_id"))
cnt <- SummarizedExperiment::assay(rse, "counts")
ord <- order(cd$PATIENT_ID, -colSums(cnt))
k2 <- ord[!duplicated(cd$PATIENT_ID[ord])]
rse <- rse[, k2]; cd <- cd[k2, , drop = FALSE]
cnt <- SummarizedExperiment::assay(rse, "counts")
sy <- as.character(SummarizedExperiment::rowData(rse)$gene_name)
okg <- !is.na(sy) & nzchar(sy)
cnt <- cnt[okg, , drop = FALSE]; sy <- sy[okg]
o <- order(sy, -rowMeans(cnt)); fi <- o[!duplicated(sy[o])]
cnt <- cnt[fi, , drop = FALSE]; rownames(cnt) <- sy[fi]
dge <- DGEList(counts = cnt)
dge <- dge[rowSums(cpm(dge) > 1) >= ceiling(0.10 * ncol(dge)), ,
           keep.lib.sizes = FALSE]
dge <- calcNormFactors(dge, method = "TMM")
EX <- cpm(dge, log = TRUE, prior.count = 1)
colnames(EX) <- cd$PATIENT_ID
## align on patients present in both, dropping rather than indexing by NA
keepP <- intersect(D$PATIENT_ID, colnames(EX))
if (length(keepP) < nrow(D)) {
  message("  ", nrow(D) - length(keepP),
          " patient(s) in the script 05 frame have no expression; dropped")
  D <- D[D$PATIENT_ID %in% keepP, , drop = FALSE]
}
EX <- EX[, D$PATIENT_ID, drop = FALSE]
stopifnot(identical(colnames(EX), D$PATIENT_ID))
message("  expression: ", nrow(EX), " genes x ", ncol(EX), " tumours")
RK <- as.matrix(rankGenes(EX))

present <- intersect(E7_DOWN, rownames(EX))
cov0 <- data.frame(n_defined = length(E7_DOWN), n_present = length(present),
                   missing = paste(sort(setdiff(E7_DOWN, present)),
                                   collapse = ", "))
write_tab(cov0, OUT, "00_e7down_gene_coverage.csv")
print(cov0)

BASE <- c("age", "stage2", "histology")

## ===========================================================================
## 1. Reproduction check
## ===========================================================================
message("\n== 1. Reproduction ==")
r0 <- mean_rank_score(RK, E7_DOWN, flip = TRUE)
D$e7_down_rebuilt <- r0$score
rep1 <- data.frame(
  pearson_rebuilt_vs_script05 = round(cor(D$e7_down_rebuilt, D$e7_down,
                                          use = "complete.obs"), 5))
rep_cox <- rbind(
  cox_fit(D, "e7_down",         BASE, "OS", "REPRO_script05_e7_down"),
  cox_fit(D, "e7_down_rebuilt", BASE, "OS", "REPRO_rebuilt_e7_down"))
write_tab(rep1, OUT, "01_reproduction_correlation.csv")
write_tab(rep_cox, OUT, "01_reproduction_cox.csv")
print(rep1); print(rep_cox)
if (abs(rep1$pearson_rebuilt_vs_script05) < 0.99)
  warning("rebuilt score does not match script 05; check the gene filter")

## ===========================================================================
## 2. The stromal confounder
## ===========================================================================
message("\n== 2. CAF/stromal adjustment ==")
## A 21-gene fibroblast and matrix panel, stated explicitly. It deliberately
## does NOT reuse any e7_down gene; COL1A1/COL5A1/COL5A2 are different genes
## from the signature's COL1A2/COL3A1/COL6A3.
CAF_PANEL <- c("FAP", "THY1", "ACTA2", "POSTN", "LUM", "DCN", "VCAN", "SPARC",
               "TAGLN", "MMP2", "PDGFRA", "FBLN1", "THBS2", "SULF1", "INHBA",
               "MYL9", "CALD1", "COL1A1", "COL5A1", "COL11A1", "FN1")
stopifnot(length(intersect(CAF_PANEL, E7_DOWN)) == 0)
rs <- mean_rank_score(RK, CAF_PANEL, flip = FALSE)   # higher = MORE stroma
D$stroma <- rs$score
caf_cov <- data.frame(panel_size = length(CAF_PANEL), n_present = rs$n,
                      genes_used = paste(rs$genes, collapse = ", "),
                      spearman_with_e7_down = round(cor(D$stroma, D$e7_down,
                        method = "spearman", use = "complete.obs"), 3))
write_tab(caf_cov, OUT, "02_CAF_panel_coverage.csv")
print(caf_cov[, c("panel_size", "n_present", "spearman_with_e7_down")])

S2 <- list()
for (ep in c("OS", "DSS")) {
  S2[[paste("a", ep)]] <- cox_fit(D, "e7_down", BASE, ep,
    "S_e7_down_unadjusted")
  S2[[paste("b", ep)]] <- cox_fit(D, "stroma", BASE, ep,
    "S_stromal_score_alone")
  S2[[paste("c", ep)]] <- cox_fit(D, "e7_down", BASE, ep,
    "S_e7_down_ADJUSTED_for_stroma", extra_terms = "stroma")
  S2[[paste("d", ep)]] <- cox_fit(D, "stroma", BASE, ep,
    "S_stroma_term_in_joint_model", extra_terms = "e7_down")
}
rt <- D[which(D$RT == "Yes"), ]
S2[["e"]] <- cox_fit(rt, "e7_down", BASE, "OS",
                     "S_e7_down_irradiated_unadjusted")
S2[["f"]] <- cox_fit(rt, "e7_down", BASE, "OS",
                     "S_e7_down_irradiated_ADJUSTED_for_stroma",
                     extra_terms = "stroma")
S2[["g"]] <- cox_fit(rt, "stroma", BASE, "OS",
                     "S_stroma_alone_irradiated")
Stab <- do.call(rbind, S2); rownames(Stab) <- NULL
write_tab(Stab, OUT, "02_stromal_adjustment_cox.csv")
print(Stab)
cat("\nRead this as: if the effect were stromal content, adjusting for the\n",
    "CAF panel would move the e7_down HR toward 1.0 and the stroma term\n",
    "would carry the signal instead.\n", sep = "")

## ===========================================================================
## 3. Three-block decomposition
## ===========================================================================
message("\n== 3. Block decomposition ==")
## Blocks are assigned on gene identity alone, before any survival model.
ECM_CORE <- c("COL1A2", "COL3A1", "COL6A3", "TNC", "HSPG2", "CCDC80", "PDGFRB")
BLOCKS <- list(
  ECM_core     = intersect(ECM_CORE, E7_DOWN),
  PCDH_cluster = grep("^PCDH", E7_DOWN, value = TRUE),
  other        = setdiff(E7_DOWN, c(ECM_CORE, grep("^PCDH", E7_DOWN, value = TRUE))))
for (b in names(BLOCKS)) {
  r <- mean_rank_score(RK, BLOCKS[[b]], flip = TRUE)
  if (is.null(r)) { warning("block unscoreable: ", b); next }
  D[[b]] <- r$score
}
bdef <- do.call(rbind, lapply(names(BLOCKS), function(b) data.frame(
  block = b, n_defined = length(BLOCKS[[b]]),
  n_present = length(intersect(BLOCKS[[b]], rownames(EX))),
  r_with_e7_down = round(cor(D[[b]], D$e7_down, use = "complete.obs"), 3),
  r_with_stroma = round(cor(D[[b]], D$stroma, use = "complete.obs"), 3),
  genes = paste(BLOCKS[[b]], collapse = ", "))))
write_tab(bdef, OUT, "03_block_definitions.csv")
print(bdef[, c("block", "n_defined", "n_present", "r_with_e7_down",
               "r_with_stroma")])

B3 <- list()
for (b in c(names(BLOCKS), "e7_down")) {
  for (ep in c("OS", "DSS")) {
    B3[[paste(b, ep, "all")]] <- cox_fit(D, b, BASE, ep,
      paste0("BLK_", b, "_all_patients"))
  }
  B3[[paste(b, "rt")]] <- cox_fit(D[which(D$RT == "Yes"), ], b, BASE, "OS",
    paste0("BLK_", b, "_irradiated"))
  B3[[paste(b, "nort")]] <- cox_fit(D[which(D$RT == "No"), ], b, BASE, "OS",
    paste0("BLK_", b, "_NOT_irradiated"))
}
Btab <- do.call(rbind, B3); rownames(Btab) <- NULL
write_tab(Btab, OUT, "03_block_cox_models.csv")
print(Btab)

## all three blocks together, to see which survives mutual adjustment.
## Fitted directly because every block's coefficient is wanted.
bl <- intersect(names(BLOCKS), names(D))
dj <- D[!is.na(D$OS_time) & D$OS_time > 0 & !is.na(D$OS_event), ]
dj <- dj[stats::complete.cases(dj[, c("OS_time", "OS_event", bl, BASE)]), ]
mj <- coxph(stats::as.formula(paste0("Surv(OS_time, OS_event) ~ ",
       paste(c(bl, BASE), collapse = " + "))), data = dj)
sj <- summary(mj)
jt <- data.frame(block = bl, n = mj$n, events = mj$nevent,
                 HR = round(sj$coefficients[bl, "exp(coef)"], 3),
                 CI_low = round(sj$conf.int[bl, "lower .95"], 3),
                 CI_high = round(sj$conf.int[bl, "upper .95"], 3),
                 z = round(sj$coefficients[bl, "z"], 3),
                 p = sj$coefficients[bl, "Pr(>|z|)"])
write_tab(jt, OUT, "03_block_joint_model.csv")
print(jt)

## ===========================================================================
## 4. Per-gene Cox and leave-one-gene-out
## ===========================================================================
message("\n== 4. Per-gene and jackknife (", length(present), " genes) ==")
## Direction convention: a HIGHER single-gene score means that gene is LOWER,
## i.e. more repressed, i.e. more E7-like. So HR < 1 means suppression of
## that gene associates with better survival.
pg <- do.call(rbind, lapply(present, function(g) {
  r <- mean_rank_score(RK, g, flip = TRUE)
  d2 <- D; d2$one <- r$score
  out <- suppressWarnings(cox_fit(d2, "one", BASE, "OS",
                                  paste0("GENE_", g)))
  if (is.null(out)) return(NULL)
  out$gene <- g; out
}))
pg <- pg[order(pg$z), ]
pg$p_BH <- p.adjust(pg$p, "BH")
pg <- pg[, c("gene", "n", "events", "HR", "CI_low", "CI_high", "z", "p", "p_BH")]
write_tab(pg, OUT, "04_per_gene_univariate_cox.csv")
print(pg)
message("  genes with p < 0.05 alone: ", sum(pg$p < 0.05), " of ", nrow(pg),
        "; surviving BH: ", sum(pg$p_BH < 0.05))

loo <- do.call(rbind, lapply(present, function(g) {
  r <- mean_rank_score(RK, setdiff(present, g), flip = TRUE)
  d2 <- D; d2$loo <- r$score
  out <- suppressWarnings(cox_fit(d2, "loo", BASE, "OS",
                                  paste0("LOO_drop_", g)))
  if (is.null(out)) return(NULL)
  out$dropped <- g; out$n_genes_remaining <- r$n; out
}))
loo <- loo[order(loo$z, decreasing = TRUE), ]
loo <- loo[, c("dropped", "n_genes_remaining", "n", "events", "HR", "z", "p")]
write_tab(loo, OUT, "04_leave_one_gene_out.csv")
print(loo)
full_z <- rep_cox$z[rep_cox$analysis == "REPRO_rebuilt_e7_down"]
if (!length(full_z)) full_z <- NA_real_
jk <- data.frame(n_genes = length(present), full_z = full_z,
                 min_z = min(loo$z), max_z = max(loo$z),
                 n_drops_losing_p05 = sum(loo$p > 0.05))
write_tab(jk, OUT, "04_jackknife_summary.csv")
print(jk)

## ===========================================================================
## 5. singscore equal-weighting disclosure
## ===========================================================================
message("\n== 5. singscore weighting ==")
## simpleScore's TotalScore is UpScore + DownScore, and the two components are
## weighted equally regardless of how many genes are in each set. With 322 up
## and 31 down genes in the CESC universe, those 31 genes therefore carry the
## same weight as the other 322. This is why e7_down tracks the parent E7
## score so closely, and why the parent result was never mainly about the
## replication arms.
up_p <- intersect(E7_UP, rownames(EX)); dn_p <- intersect(E7_DOWN, rownames(EX))
ss <- simpleScore(rankGenes(EX), upSet = up_p, downSet = dn_p)
comp <- data.frame(
  component = c("UpScore", "DownScore"),
  n_genes = c(length(up_p), length(dn_p)),
  r_with_TotalScore = c(round(cor(ss$UpScore, ss$TotalScore), 3),
                        round(cor(ss$DownScore, ss$TotalScore), 3)),
  r_with_E7_parent  = c(round(cor(ss$UpScore, D$E7_parent), 3),
                        round(cor(ss$DownScore, D$E7_parent), 3)),
  sd_of_component = c(round(sd(ss$UpScore), 4), round(sd(ss$DownScore), 4)))
write_tab(comp, OUT, "05_singscore_component_weighting.csv")
print(comp)
cat("\nr(UpScore, DownScore) = ", round(cor(ss$UpScore, ss$DownScore), 3),
    "\n", sep = "")

armcols <- intersect(c("licensing", "repl_stress", "hr_repair", "mitotic",
                       "remainder", "e7_down"), names(D))
arm_r <- data.frame(arm = armcols,
  n_genes = vapply(armcols, function(a) as.numeric(
    if (a == "e7_down") length(dn_p) else
      length(intersect(memb$gene[memb$arm == a], rownames(EX)))), numeric(1)),
  r_with_E7_parent = vapply(armcols, function(a)
    round(cor(D[[a]], D$E7_parent, use = "complete.obs"), 3), numeric(1)))
rownames(arm_r) <- NULL
write_tab(arm_r, OUT, "05_arm_correlation_with_parent.csv")
print(arm_r)
cat("\nA 31-gene arm correlating with the parent score more strongly than\n",
    "any 19- to 281-gene cell-cycle arm is the equal-weighting above, not a\n",
    "biological claim. State it in Methods.\n", sep = "")

## ===========================================================================
## 6. session
## ===========================================================================
ensure_dir(RES_DIR, "session")
writeLines(c("## 05b_e7down_dissection.R", paste("## run:", Sys.time()),
             paste("## singscore:", as.character(utils::packageVersion("singscore")),
                   " survival:", as.character(utils::packageVersion("survival")),
                   " recount3:", as.character(utils::packageVersion("recount3"))),
             "", capture.output(sessionInfo())),
           file.path(RES_DIR, "session", "sessionInfo_05b_e7down.txt"))
write_tab(D, OUT, "00_analysis_frame_with_new_scores.csv")
saveRDS(list(D = D, blocks = BLOCKS, caf = CAF_PANEL, per_gene = pg,
             loo = loo, stromal = Stab, blockcox = Btab, weighting = comp),
        file.path(OUT, "e7down_dissection_objects.rds"))
message("\nDone. Results under ", OUT)
