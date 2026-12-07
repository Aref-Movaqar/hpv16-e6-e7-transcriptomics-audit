## ---------------------------------------------------------------------------
## 04_TCGA_validation.R
##
## External validation of the frozen GSE235662 / GSE308563 programmes in
## TCGA-CESC and TCGA-HNSC.
##
##   Aim 1 (primary, well powered)  Are the programmes DETECTABLE in human
##         tumours? Score comparison between HPV+ (n=70) and HPV- (n=413)
##         HNSC. No event requirement. This is the validation layer.
##   Aim 2 (secondary)              Prognosis. Cox on OS and PFI in both
##         cohorts, against expression- and proliferation-matched nulls.
##   Aim 3 (exploratory, UNDERPOWERED)  Signature x HPV interaction in HNSC.
##         Governed by 17 OS / 19 PFI events in the HPV+ stratum. Reported
##         with event counts; must not carry a claim.
##
## Counts come from recount3 (TCGA data source). Endpoints and HPV status come
## from the cBioPortal PanCanAtlas clinical tables, which are the curated
## TCGA-CDR endpoints (Liu et al., Cell 2018) merged with molecular subtype.
##
## Inputs (data/):
##   TCGA_HNSC_clinical_patient_pancanatlas.txt
##   TCGA_CESC_clinical_patient_pancanatlas.txt
## Requires frozen outputs of scripts 01 and 02.
##
## Output: results/04_tcga/{qc,scores,aim1_detection,aim2_survival,
##                          aim3_interaction,nulls}
## ---------------------------------------------------------------------------

if (!exists("PROJ")) PROJ <- getwd()
source(file.path(PROJ, "R", "00_common.R"))

need(c("recount3", "singscore", "survival", "SummarizedExperiment",
       "edgeR", "limma", "msigdbr"))
suppressPackageStartupMessages({
  library(recount3); library(singscore); library(survival)
  library(SummarizedExperiment); library(edgeR); library(limma)
})

OUT      <- ensure_dir(RES_DIR, "04_tcga")
SEED     <- 20261129
N_PERM   <- 1000     # matched random signatures per test
N_BINS   <- 10       # deciles for expression and proliferation matching
MIN_SET  <- 5        # minimum genes for a scoring direction to be used
PROLIF_SET <- "HALLMARK_G2M_CHECKPOINT"
set.seed(SEED)

## ===========================================================================
## 1. Signatures from the frozen contrasts
## ===========================================================================
## Defined at eBayes FDR < 0.05 split by direction, NOT by treat. Two of the
## three contrasts yield exactly 1 gene under treat at 1.5-fold, which is the
## paper's own central finding, so treat is the wrong tool for building a
## signature. The matched nulls handle the resulting size differences.
message("\n== 1. Signatures ==")

core_f <- file.path(RES_DIR, "01_core", "de",
                    "symbol_level_stats_all_contrasts.csv")
ont_f  <- file.path(RES_DIR, "02_mirror", "de", "OnTarget_WT_minus_C51S.csv")
if (!file.exists(core_f)) stop("Missing ", core_f)
if (!file.exists(ont_f))  stop("Missing ", ont_f)

core <- read.csv(core_f, stringsAsFactors = FALSE)
ont  <- read.csv(ont_f,  stringsAsFactors = FALSE)

split_sig <- function(sym, lfc, fdr, tag) {
  ok <- !is.na(fdr) & fdr < 0.05 & !is.na(sym) & nzchar(sym)
  list(up   = unique(sym[ok & lfc > 0]),
       down = unique(sym[ok & lfc < 0]), tag = tag)
}

c1 <- core[core$contrast == "C1_E6_vs_pLXSN", ]
c2 <- core[core$contrast == "C2_E7_vs_pLXSN", ]

SIGS <- list(
  E6       = split_sig(c1$symbol, c1$logFC, c1$adj.P.Val, "E6 overexpression (GSE235662 C1)"),
  E7       = split_sig(c2$symbol, c2$logFC, c2$adj.P.Val, "E7 overexpression (GSE235662 C2)"),
  OnTarget = split_sig(ont$symbol, ont$logFC, ont$adj.P.Val,
                       "E6-Cys51-dependent drug response (GSE308563 OnTarget)"))

sig_tab <- do.call(rbind, lapply(names(SIGS), function(n)
  data.frame(signature = n, description = SIGS[[n]]$tag,
             n_up = length(SIGS[[n]]$up), n_down = length(SIGS[[n]]$down))))
write_tab(sig_tab, OUT, "qc", "signature_definitions.csv")
print(sig_tab)

## Direction semantics, for interpreting the score:
##   E6 / E7 high  = the oncoprotein programme is ON
##   OnTarget high = p53 reactivation, i.e. E6 activity is LOW
## So in HPV+ tumours expect E6 and E7 scores UP and OnTarget DOWN.
## Caveat on the p53 axis: HPV+ HNSC carries wild-type TP53 degraded by E6,
## while HPV- HNSC is typically TP53-mutant, so p53 target expression is not
## a clean contrast between the groups. The E7/E2F comparison is the better
## powered prediction and effectively serves as a pipeline positive control.

## ===========================================================================
## 2. TCGA expression from recount3
## ===========================================================================
message("\n== 2. recount3 ==")

## The default recount3 host can be slow or unreachable; the AWS mirror is
## the reliable one. The long timeout matters because the HNSC gene_sums file
## is large enough to trip R's 60-second default on a slow link.
options(recount3_url = "https://recount-opendata.s3.amazonaws.com/recount3/release")
options(timeout = max(600, getOption("timeout")))

## recount3 prefixes colData names with the data source, so a TCGA rse has
## `tcga.gdc_cases.submitter_id` rather than `gdc_cases.submitter_id`, and the
## prefix differs between sources. Resolve by exact name, then by prefix, then
## by suffix match, so this keeps working if the naming changes again.
cd_col <- function(cd, name) {
  if (name %in% names(cd)) return(cd[[name]])
  pref <- paste0("tcga.", name)
  if (pref %in% names(cd)) return(cd[[pref]])
  hit <- grep(paste0("(^|\\.)", gsub(".", "\\.", name, fixed = TRUE), "$"),
              names(cd), value = TRUE)
  if (length(hit) >= 1) {
    if (length(hit) > 1)
      warning("ambiguous colData column for '", name, "', using ", hit[1])
    return(cd[[hit[1]]])
  }
  stop("colData column not found: ", name)
}

has_cd_col <- function(cd, name) {
  !inherits(try(cd_col(cd, name), silent = TRUE), "try-error")
}

get_tcga <- function(project) {
  message("  fetching ", project, " ...")
  hp <- available_projects()
  ## plain indexing, not subset(): inside subset() the name `project` would
  ## resolve to the data frame's own column, not the function argument
  pr <- hp[hp$project == project & hp$file_source == "tcga" &
             hp$project_type == "data_sources", , drop = FALSE]
  if (nrow(pr) != 1)
    stop("could not resolve recount3 project ", project, " (got ", nrow(pr), " rows)")
  rse <- create_rse(pr)
  ## recount3 stores base-pair coverage sums, NOT read counts. Skipping this
  ## conversion is the most common recount3 error.
  SummarizedExperiment::assay(rse, "counts") <- transform_counts(rse)
  rse
}

prep_cohort <- function(rse, project) {
  cd <- as.data.frame(SummarizedExperiment::colData(rse))
  stype <- cd_col(cd, "gdc_cases.samples.sample_type")
  keep <- !is.na(stype) & stype == "Primary Tumor"
  rse <- rse[, keep]; cd <- cd[keep, , drop = FALSE]
  cd$PATIENT_ID <- as.character(cd_col(cd, "gdc_cases.submitter_id"))
  ## carry stage forward under a stable name, whatever recount3 called it
  cd$clinical_stage_raw <- if (has_cd_col(cd, "cgc_case_clinical_stage"))
    as.character(cd_col(cd, "cgc_case_clinical_stage")) else NA_character_

  ## one aliquot per patient: keep the deepest library
  cnt <- SummarizedExperiment::assay(rse, "counts")
  libsize <- colSums(cnt)
  ord <- order(cd$PATIENT_ID, -libsize)
  keep2 <- ord[!duplicated(cd$PATIENT_ID[ord])]
  rse <- rse[, keep2]; cd <- cd[keep2, , drop = FALSE]
  cnt <- SummarizedExperiment::assay(rse, "counts")

  ## Ensembl -> symbol using recount3's own annotation, collapsing
  ## many-to-one by highest mean expression (same rule as scripts 01-03)
  sym <- as.character(SummarizedExperiment::rowData(rse)$gene_name)
  okg <- !is.na(sym) & nzchar(sym)
  cnt <- cnt[okg, , drop = FALSE]; sym <- sym[okg]
  amean <- rowMeans(cnt)
  o <- order(sym, -amean)
  first <- o[!duplicated(sym[o])]
  cnt <- cnt[first, , drop = FALSE]; rownames(cnt) <- sym[first]

  dge <- DGEList(counts = cnt)
  ## NOT filterByExpr here. With one group of ~500 it demands expression in
  ## roughly 70% of samples, which would discard any gene expressed only in a
  ## subtype, including HPV+-restricted genes. A tumour cohort needs a
  ## permissive filter: CPM > 1 in at least 10% of samples.
  keepg <- rowSums(cpm(dge) > 1) >= ceiling(0.10 * ncol(dge))
  dge <- dge[keepg, , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge, method = "TMM")
  logcpm <- cpm(dge, log = TRUE, prior.count = 1)
  colnames(logcpm) <- cd$PATIENT_ID
  message("    ", project, ": ", ncol(logcpm), " primary tumours, ",
          nrow(logcpm), " genes")
  list(logcpm = logcpm, meta = cd, libsize = colSums(cnt))
}

read_clin <- function(file) {
  f <- file.path(DATA_DIR, file)
  if (!file.exists(f)) stop("Missing ", f)
  d <- read.delim(f, comment.char = "#", stringsAsFactors = FALSE,
                  check.names = FALSE)
  d$PATIENT_ID <- as.character(d$PATIENT_ID)
  d
}

## Collapse a stage string to I/II/III/IV. Returns CHARACTER so two sources
## can be combined before factoring. Handles FIGO sub-stages (IB1, IIA2) and
## AJCC suffixes (IVA, IVB, IVC); verified against the real value sets.
collapse_stage <- function(x) {
  s <- toupper(trimws(as.character(x)))
  s <- sub("^STAGE\\s*", "", s)
  s[s %in% c("", "NA", "NOT REPORTED", "[NOT AVAILABLE]", "[DISCREPANCY]",
             "[UNKNOWN]", "[NOT APPLICABLE]")] <- NA
  out <- rep(NA_character_, length(s))
  out[grepl("^IV", s)] <- "IV"
  out[grepl("^III", s)] <- "III"
  out[grepl("^II(?!I)", s, perl = TRUE)] <- "II"
  out[grepl("^I(?!I|V)", s, perl = TRUE)] <- "I"
  out
}

## CESC has NO AJCC_PATHOLOGIC_TUMOR_STAGE in the PanCanAtlas file (0%
## complete; it is FIGO-staged). recount3's cgc_case_clinical_stage is 97%
## complete in both cohorts, so that is the primary source and the cBioPortal
## AJCC column is the fallback.
build_stage <- function(cl, meta, ids) {
  r3 <- if ("clinical_stage_raw" %in% names(meta))
    collapse_stage(meta$clinical_stage_raw[match(ids, meta$PATIENT_ID)])
  else rep(NA_character_, length(ids))
  fb <- if ("AJCC_PATHOLOGIC_TUMOR_STAGE" %in% names(cl))
    collapse_stage(cl$AJCC_PATHOLOGIC_TUMOR_STAGE) else rep(NA_character_, nrow(cl))
  st <- ifelse(is.na(r3), fb, r3)
  factor(st, levels = c("I", "II", "III", "IV"))
}

surv_event <- function(x) {
  ## PanCanAtlas codes status as "0:LIVING" / "1:DECEASED" etc.
  as.integer(substr(as.character(x), 1, 1) == "1")
}

cohorts <- list()
for (p in c("CESC", "HNSC")) {
  ex <- prep_cohort(get_tcga(p), p)
  cl <- read_clin(sprintf("TCGA_%s_clinical_patient_pancanatlas.txt", p))
  common <- intersect(colnames(ex$logcpm), cl$PATIENT_ID)
  cl <- cl[match(common, cl$PATIENT_ID), , drop = FALSE]
  E  <- ex$logcpm[, common, drop = FALSE]

  cl$stage <- build_stage(cl, ex$meta, common)
  cl$age   <- suppressWarnings(as.numeric(cl$AGE))
  cl$sex   <- factor(cl$SEX)
  for (ep in c("OS", "PFS", "DSS")) {
    st <- paste0(ep, "_STATUS"); mo <- paste0(ep, "_MONTHS")
    if (st %in% names(cl)) {
      cl[[paste0(ep, "_event")]] <- surv_event(cl[[st]])
      cl[[paste0(ep, "_time")]]  <- suppressWarnings(as.numeric(cl[[mo]]))
    }
  }
  if (p == "HNSC") {
    s <- as.character(cl$SUBTYPE)
    cl$HPV <- factor(ifelse(grepl("HPV\\+", s), "HPV_pos",
                     ifelse(grepl("HPV-", s), "HPV_neg", NA)),
                     levels = c("HPV_neg", "HPV_pos"))
  } else {
    cl$histology <- factor(ifelse(grepl("Adeno", as.character(cl$SUBTYPE)),
                                  "Adeno", "Squamous"))
  }
  cohorts[[p]] <- list(E = E, cl = cl)
  message("    joined to clinical: ", length(common))
}

## ---- cohort QC table ------------------------------------------------------
qc <- do.call(rbind, lapply(names(cohorts), function(p) {
  cl <- cohorts[[p]]$cl
  r <- data.frame(cohort = p, n_patients = nrow(cl),
                  n_genes = nrow(cohorts[[p]]$E),
                  stage_complete_pct = round(100 * mean(!is.na(cl$stage)), 1),
                  age_complete_pct = round(100 * mean(!is.na(cl$age)), 1))
  for (ep in c("OS", "PFS", "DSS")) {
    tt <- paste0(ep, "_time"); ee <- paste0(ep, "_event")
    if (tt %in% names(cl)) {
      ok <- !is.na(cl[[tt]]) & !is.na(cl[[ee]])
      r[[paste0(ep, "_n")]] <- sum(ok)
      r[[paste0(ep, "_events")]] <- sum(cl[[ee]][ok] == 1)
    }
  }
  r
}))
write_tab(qc, OUT, "qc", "cohort_summary.csv")
print(qc)

hn <- cohorts$HNSC$cl
hn$HPV_chr <- ifelse(is.na(hn$HPV), "unassigned", as.character(hn$HPV))
lv <- c("HPV_neg", "HPV_pos", "unassigned")
hpv_tab <- data.frame(HPV_status = lv,
                      n = as.integer(sapply(lv, function(l) sum(hn$HPV_chr == l))))
for (ep in c("OS", "PFS")) {
  hpv_tab[[paste0(ep, "_events")]] <- as.integer(sapply(lv, function(l)
    sum(hn[[paste0(ep, "_event")]][hn$HPV_chr == l] == 1, na.rm = TRUE)))
}
write_tab(hpv_tab, OUT, "qc", "HNSC_HPV_status_and_events.csv")
print(hpv_tab)

## analysis-ready clinical frame per cohort, so 04b and any downstream script
## never has to re-derive stage or the endpoint coding
for (p in names(cohorts)) {
  cl <- cohorts[[p]]$cl
  kc <- intersect(c("PATIENT_ID", "age", "sex", "stage", "SUBTYPE", "HPV",
                    "histology", "OS_time", "OS_event", "PFS_time",
                    "PFS_event", "DSS_time", "DSS_event"), names(cl))
  write_tab(cl[, kc, drop = FALSE], OUT, "qc",
            paste0("TCGA_", p, "_model_frame.csv"))
}

## ===========================================================================
## 3. Scoring (singscore) and the proliferation covariate
## ===========================================================================
message("\n== 3. singscore ==")
gs <- get_gene_sets()
prolif_genes <- gs$HALLMARK[[PROLIF_SET]]
if (is.null(prolif_genes)) stop("missing ", PROLIF_SET)

## rank once per cohort, then score any number of signatures cheaply
rank_cache <- lapply(cohorts, function(x) rankGenes(x$E))

score_sig <- function(ranked, up, down, universe) {
  up <- intersect(up, universe); down <- intersect(down, universe)
  if (length(up) < MIN_SET && length(down) < MIN_SET) return(NULL)
  if (length(down) < MIN_SET) {
    s <- simpleScore(ranked, upSet = up)
  } else if (length(up) < MIN_SET) {
    s <- simpleScore(ranked, upSet = down)
    s$TotalScore <- -s$TotalScore      # flip: scoring the down set alone
  } else {
    s <- simpleScore(ranked, upSet = up, downSet = down)
  }
  list(score = s$TotalScore, n_up = length(up), n_down = length(down))
}

coverage <- list(); scores <- list()
for (p in names(cohorts)) {
  uni <- rownames(cohorts[[p]]$E)
  sc <- data.frame(PATIENT_ID = colnames(cohorts[[p]]$E),
                   stringsAsFactors = FALSE)
  for (sn in names(SIGS)) {
    r <- score_sig(rank_cache[[p]], SIGS[[sn]]$up, SIGS[[sn]]$down, uni)
    if (is.null(r)) { warning(sn, " unscoreable in ", p); next }
    sc[[sn]] <- as.numeric(scale(r$score))     # per-SD units
    coverage[[paste(p, sn)]] <- data.frame(
      cohort = p, signature = sn,
      n_up_defined = length(SIGS[[sn]]$up), n_up_in_cohort = r$n_up,
      n_down_defined = length(SIGS[[sn]]$down), n_down_in_cohort = r$n_down)
  }
  pr <- simpleScore(rank_cache[[p]], upSet = intersect(prolif_genes, uni))
  sc$proliferation <- as.numeric(scale(pr$TotalScore))
  scores[[p]] <- sc
  stopifnot(identical(sc$PATIENT_ID, cohorts[[p]]$cl$PATIENT_ID))
  write_tab(sc, OUT, "scores", paste0("TCGA_", p, "_signature_scores.csv"))
}
cov_tab <- do.call(rbind, coverage); rownames(cov_tab) <- NULL
write_tab(cov_tab, OUT, "qc", "signature_gene_coverage.csv")
print(cov_tab)

message("\nscore correlation with the proliferation score:")
for (p in names(scores)) {
  s <- scores[[p]]
  cc <- sapply(names(SIGS)[names(SIGS) %in% names(s)], function(sn)
    round(cor(s[[sn]], s$proliferation, method = "spearman"), 3))
  cat(" ", p, ":", paste(names(cc), cc, sep = "=", collapse = "  "), "\n")
}

## ===========================================================================
## 4. Matched random-signature nulls
## ===========================================================================
## Each real signature gene is replaced by a random gene from the same
## (mean-expression decile x proliferation-correlation decile) bin. Genes in
## the real signature are excluded from the sampling pool so a draw cannot
## trivially recover the signature itself.
message("\n== 4. Building matched null pools ==")

make_bins <- function(E, prolif) {
  mu  <- rowMeans(E)
  rho <- apply(E, 1, function(g) suppressWarnings(
    cor(g, prolif, method = "spearman")))
  rho[is.na(rho)] <- 0
  ## unique() on the breaks: with ties, quantile() can return duplicates and
  ## cut() then errors with "'breaks' are not unique"
  bin <- function(x) cut(x, breaks = unique(quantile(
                           x, probs = seq(0, 1, 1 / N_BINS), na.rm = TRUE)),
                         include.lowest = TRUE, labels = FALSE)
  data.frame(gene = rownames(E), mu = mu, rho = rho,
             cell = paste(bin(mu), bin(rho), sep = "_"),
             stringsAsFactors = FALSE)
}

bins <- lapply(names(cohorts), function(p)
  make_bins(cohorts[[p]]$E, scores[[p]]$proliferation))
names(bins) <- names(cohorts)

## Build the per-cell sampling pool ONCE. Doing this inside the permutation
## loop would re-split the whole 20k-gene universe on every draw.
make_pool <- function(bt, exclude) {
  g <- setdiff(bt$gene, exclude)
  list(by_cell = split(g, bt$cell[match(g, bt$gene)]), all = g)
}

## Draw a size-matched replacement: for each bin cell, take exactly as many
## genes as the real signature has in that cell, without replacement. Earlier
## versions de-duplicated at the end, which silently shrank the random
## signature and broke the size matching.
draw_matched <- function(bt, genes, pool) {
  cells <- bt$cell[match(genes, bt$gene)]
  tb <- table(cells, useNA = "no")
  out <- character(0)
  for (ce in names(tb)) {
    k <- as.integer(tb[[ce]])
    cand <- pool$by_cell[[ce]]
    if (is.null(cand) || length(cand) < k) cand <- pool$all   # sparse cell
    out <- c(out, cand[sample.int(length(cand), k)])
  }
  out
}

## one reusable engine: build N_PERM matched signatures, score each, apply a
## caller-supplied statistic, and return the real value with its empirical p
matched_null <- function(p, sn, stat_fun) {
  uni <- rownames(cohorts[[p]]$E)
  up   <- intersect(SIGS[[sn]]$up, uni)
  down <- intersect(SIGS[[sn]]$down, uni)
  excl <- union(up, down)
  bt   <- bins[[p]]
  real <- stat_fun(scores[[p]][[sn]])
  if (is.na(real)) return(NULL)
  pool <- make_pool(bt, excl)          # once, not per permutation
  null <- numeric(N_PERM)
  for (i in seq_len(N_PERM)) {
    ru <- if (length(up))   draw_matched(bt, up, pool)   else character(0)
    rd <- if (length(down)) draw_matched(bt, down, pool) else character(0)
    r  <- score_sig(rank_cache[[p]], ru, rd, uni)
    null[i] <- if (is.null(r)) NA_real_ else stat_fun(as.numeric(scale(r$score)))
  }
  null <- null[is.finite(null)]
  data.frame(real_stat = real, n_null = length(null),
             null_mean = mean(null), null_sd = sd(null),
             pct_null_more_extreme = round(
               100 * mean(abs(null) >= abs(real)), 2),
             empirical_p = (1 + sum(abs(null) >= abs(real))) / (1 + length(null)))
}

## ===========================================================================
## 5. AIM 1: is the programme detectable? HPV+ vs HPV- HNSC
## ===========================================================================
message("\n== 5. Aim 1: detection in HPV+ vs HPV- HNSC ==")
cl <- cohorts$HNSC$cl; sc <- scores$HNSC
use <- !is.na(cl$HPV)
grp <- droplevels(cl$HPV[use])

aim1 <- list(); aim1_null <- list()
for (sn in names(SIGS)) {
  if (!sn %in% names(sc)) next
  tfun <- function(v) {
    tt <- try(t.test(v[use] ~ grp), silent = TRUE)
    if (inherits(tt, "try-error")) NA_real_ else unname(tt$statistic)
  }
  tt <- t.test(sc[[sn]][use] ~ grp)
  wt <- wilcox.test(sc[[sn]][use] ~ grp)
  aim1[[sn]] <- data.frame(
    signature = sn,
    n_HPV_neg = sum(grp == "HPV_neg"), n_HPV_pos = sum(grp == "HPV_pos"),
    mean_HPV_neg = round(mean(sc[[sn]][use][grp == "HPV_neg"]), 3),
    mean_HPV_pos = round(mean(sc[[sn]][use][grp == "HPV_pos"]), 3),
    ## HPV_pos minus HPV_neg, in SD units. Note the t statistic from
    ## t.test(v ~ grp) is for HPV_neg minus HPV_pos, so its sign is the
    ## opposite of diff_SD. Read diff_SD for direction.
    diff_SD = round(mean(sc[[sn]][use][grp == "HPV_pos"]) -
                    mean(sc[[sn]][use][grp == "HPV_neg"]), 3),
    t = round(unname(tt$statistic), 3), t_p = tt$p.value,
    wilcox_p = wt$p.value)
  nl <- matched_null("HNSC", sn, tfun)
  if (!is.null(nl)) { nl$signature <- sn; aim1_null[[sn]] <- nl }
  message("  ", sn, " done")
}
a1 <- do.call(rbind, aim1); rownames(a1) <- NULL
a1$t_p_BH <- p.adjust(a1$t_p, "BH")
write_tab(a1, OUT, "aim1_detection", "HNSC_HPVpos_vs_HPVneg_scores.csv")
print(a1)
if (length(aim1_null)) {
  a1n <- do.call(rbind, aim1_null); rownames(a1n) <- NULL
  write_tab(a1n, OUT, "nulls", "aim1_matched_nulls.csv")
  print(a1n)
}

## ===========================================================================
## 6. AIM 2: prognosis
## ===========================================================================
message("\n== 6. Aim 2: survival ==")

fit_cox <- function(cl, sc, sn, ep, cohort, extra = character(0)) {
  tt <- paste0(ep, "_time"); ee <- paste0(ep, "_event")
  d <- data.frame(time = cl[[tt]], event = cl[[ee]],
                  score = sc[[sn]], age = cl$age, stage = cl$stage)
  if (cohort == "HNSC") { d$sex <- cl$sex; d$HPV <- cl$HPV }
  if (cohort == "CESC") d$histology <- cl$histology
  covs <- "score"
  if (mean(!is.na(d$age)) > 0.8)   covs <- c(covs, "age")
  ## include stage only when it is reasonably complete, and say so
  if (mean(!is.na(d$stage)) > 0.8) covs <- c(covs, "stage")
  covs <- c(covs, intersect(extra, names(d)))
  d <- d[!is.na(d$time) & !is.na(d$event) & d$time > 0, , drop = FALSE]
  d <- d[stats::complete.cases(d[, c("time", "event", covs)]), , drop = FALSE]
  f <- stats::as.formula(paste("Surv(time, event) ~", paste(covs, collapse = " + ")))
  m <- coxph(f, data = d)
  s <- summary(m)
  data.frame(cohort = cohort, endpoint = ep, signature = sn,
             model = paste(covs, collapse = " + "),
             n = m$n, events = m$nevent,
             HR_per_SD = round(s$coefficients["score", "exp(coef)"], 3),
             CI_low = round(s$conf.int["score", "lower .95"], 3),
             CI_high = round(s$conf.int["score", "upper .95"], 3),
             z = round(s$coefficients["score", "z"], 3),
             p = s$coefficients["score", "Pr(>|z|)"],
             stringsAsFactors = FALSE)
}

cox_z_fun <- function(cl, ep, cohort, extra = character(0)) {
  function(v) {
    r <- try(fit_cox(cl, data.frame(tmp = v), "tmp", ep, cohort, extra),
             silent = TRUE)
    if (inherits(r, "try-error")) NA_real_ else r$z
  }
}

aim2 <- list(); aim2_null <- list()
for (p in c("CESC", "HNSC")) {
  cl <- cohorts[[p]]$cl; sc <- scores[[p]]
  extra <- if (p == "CESC") "histology" else c("sex", "HPV")
  for (ep in c("OS", "PFS")) {
    for (sn in names(SIGS)) {
      if (!sn %in% names(sc)) next
      r <- try(fit_cox(cl, sc, sn, ep, p, extra), silent = TRUE)
      if (inherits(r, "try-error")) { warning("cox failed: ", p, ep, sn); next }
      aim2[[paste(p, ep, sn)]] <- r
      nl <- matched_null(p, sn, cox_z_fun(cl, ep, p, extra))
      if (!is.null(nl)) {
        nl$cohort <- p; nl$endpoint <- ep; nl$signature <- sn
        aim2_null[[paste(p, ep, sn)]] <- nl
      }
      message("  ", p, " ", ep, " ", sn, " done")
    }
  }
}
a2 <- do.call(rbind, aim2); rownames(a2) <- NULL
a2$p_BH <- p.adjust(a2$p, "BH")
write_tab(a2, OUT, "aim2_survival", "cox_signature_models.csv")
print(a2)
if (length(aim2_null)) {
  a2n <- do.call(rbind, aim2_null); rownames(a2n) <- NULL
  a2n <- a2n[, c("cohort", "endpoint", "signature", setdiff(names(a2n),
              c("cohort", "endpoint", "signature")))]
  write_tab(a2n, OUT, "nulls", "aim2_matched_nulls.csv")
  print(a2n)
}

## ===========================================================================
## 7. AIM 3: HPV interaction in HNSC (EXPLORATORY, UNDERPOWERED)
## ===========================================================================
message("\n== 7. Aim 3: HPV interaction (exploratory) ==")
cl <- cohorts$HNSC$cl; sc <- scores$HNSC
aim3 <- list()
for (ep in c("OS", "PFS")) {
  for (sn in names(SIGS)) {
    if (!sn %in% names(sc)) next
    d <- data.frame(time = cl[[paste0(ep, "_time")]],
                    event = cl[[paste0(ep, "_event")]],
                    score = sc[[sn]], age = cl$age, stage = cl$stage,
                    sex = cl$sex, HPV = cl$HPV)
    d <- d[!is.na(d$time) & d$time > 0 & !is.na(d$event) & !is.na(d$HPV), ]
    covs <- c("score * HPV", "age", "sex")
    if (mean(!is.na(d$stage)) > 0.8) covs <- c(covs, "stage")
    d <- d[stats::complete.cases(d[, c("time", "event", "score", "HPV", "age", "sex")]), ]
    m <- try(coxph(stats::as.formula(paste("Surv(time, event) ~",
             paste(covs, collapse = " + "))), data = d), silent = TRUE)
    if (inherits(m, "try-error")) next
    s <- summary(m)
    ir <- grep(":", rownames(s$coefficients), value = TRUE)[1]
    ## stratified estimates, which is what is actually interpretable here
    strat <- lapply(levels(d$HPV), function(lv) {
      dd <- d[d$HPV == lv, ]
      mm <- try(coxph(Surv(time, event) ~ score + age + sex, data = dd), silent = TRUE)
      if (inherits(mm, "try-error")) return(c(NA, NA, NA))
      ss <- summary(mm)
      c(mm$nevent, ss$coefficients["score", "exp(coef)"],
        ss$coefficients["score", "Pr(>|z|)"])
    })
    aim3[[paste(ep, sn)]] <- data.frame(
      endpoint = ep, signature = sn, n = m$n, events_total = m$nevent,
      events_HPV_neg = strat[[1]][1], events_HPV_pos = strat[[2]][1],
      HR_HPV_neg = round(strat[[1]][2], 3), p_HPV_neg = strat[[1]][3],
      HR_HPV_pos = round(strat[[2]][2], 3), p_HPV_pos = strat[[2]][3],
      interaction_term = ir,
      interaction_z = round(s$coefficients[ir, "z"], 3),
      interaction_p = s$coefficients[ir, "Pr(>|z|)"],
      stringsAsFactors = FALSE)
  }
}
a3 <- do.call(rbind, aim3); rownames(a3) <- NULL
write_tab(a3, OUT, "aim3_interaction", "HNSC_score_by_HPV_interaction.csv")
print(a3)
message("\nNOTE: the HPV+ stratum carries ~17 OS and ~19 PFI events. These ",
        "interaction tests are exploratory and must be reported with the ",
        "event counts, not as findings.")

## ===========================================================================
## 8. session
## ===========================================================================
ensure_dir(RES_DIR, "session")
writeLines(c("## 04_TCGA_validation.R",
             paste("## run:", Sys.time()),
             paste("## seed:", SEED, " N_PERM:", N_PERM, " bins:", N_BINS),
             paste("## proliferation set:", PROLIF_SET),
             paste("## recount3:", as.character(utils::packageVersion("recount3")),
                   " singscore:", as.character(utils::packageVersion("singscore")),
                   " survival:", as.character(utils::packageVersion("survival"))),
             "", capture.output(sessionInfo())),
           file.path(RES_DIR, "session", "sessionInfo_04_TCGA.txt"))
saveRDS(list(SIGS = SIGS, scores = scores, qc = qc, aim1 = a1, aim2 = a2,
             aim3 = a3), file.path(OUT, "TCGA_validation_objects.rds"))
message("\nDone. Results under ", OUT)
