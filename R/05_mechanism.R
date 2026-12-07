## ---------------------------------------------------------------------------
## 05_mechanism.R
##
## Why is the E7 signature protective in TCGA-CESC, independently of
## proliferation, HPV status, HPV type and viral load?
##
##   Aim A (PRIMARY, pre-specified)  Treatment stratification. The effect is
##     HR 0.499 in irradiated patients and 0.878 in non-irradiated, and within
##     stage I alone (72 vs 58 patients) HR 0.416 vs 0.920. Aim A runs that
##     properly: OS and DSS, overall and stage I, interaction term, matched
##     nulls for the irradiated arm, and HNSC as a negative control.
##
##   Aim B (EXPLORATORY)  Decompose the 378-gene E7 signature into six
##     pre-specified functional arms and ask which carries the signal. The
##     partition comes from the GSE235662 camera output in script 01 and
##     NEVER from TCGA survival. A correlation gatekeeper runs first: if the
##     arm scores are collinear, 68 events cannot separate them and the
##     honest answer is that the decomposition is unresolvable here.
##
##   Aim C (COMPETING MECHANISM)  Immune infiltration. Replication stress can
##     activate innate immune signalling, and that is a rival explanation for
##     a proliferation-independent protective replication signature. Note the
##     prediction conflicts with our own in vitro result: in GSE235662 the E7
##     arm SUPPRESSED interferon signalling (DoRothEA STAT1 -3.64). If the
##     tumour correlation is positive, that conflict is itself a finding.
##
## Requires frozen outputs of scripts 01, 02 and 04.
## Output: results/05_mechanism/{aimA_radiation,aimB_subarms,aimC_immune,qc}
## ---------------------------------------------------------------------------

if (!exists("PROJ")) PROJ <- getwd()
source(file.path(PROJ, "R", "00_common.R"))

need(c("recount3", "singscore", "survival", "SummarizedExperiment",
       "edgeR", "limma", "msigdbr"))
suppressPackageStartupMessages({
  library(recount3); library(singscore); library(survival)
  library(SummarizedExperiment); library(edgeR); library(limma)
})

OUT      <- ensure_dir(RES_DIR, "05_mechanism")
TCGA_OUT <- file.path(RES_DIR, "04_tcga")
SEED     <- 20261129
N_PERM   <- 1000     # lower to 200 for a fast plumbing pass
N_BINS   <- 10
MIN_SET  <- 5
set.seed(SEED)

## Same as the frozen script 04.
options(recount3_url = "https://recount-opendata.s3.amazonaws.com/recount3/release")
options(timeout = max(600, getOption("timeout")))

## ===========================================================================
## 0. Helpers (mirror the frozen script 04; duplicated so 05 is standalone)
## ===========================================================================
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
has_cd_col <- function(cd, name)
  !inherits(try(cd_col(cd, name), silent = TRUE), "try-error")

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

score_sig <- function(ranked, up, down, universe) {
  up <- intersect(up, universe); down <- intersect(down, universe)
  if (length(up) < MIN_SET && length(down) < MIN_SET) return(NULL)
  if (length(down) < MIN_SET) {
    s <- simpleScore(ranked, upSet = up)
  } else if (length(up) < MIN_SET) {
    s <- simpleScore(ranked, upSet = down); s$TotalScore <- -s$TotalScore
  } else {
    s <- simpleScore(ranked, upSet = up, downSet = down)
  }
  list(score = s$TotalScore, n_up = length(up), n_down = length(down))
}

make_bins <- function(E, prolif) {
  mu  <- rowMeans(E)
  rho <- apply(E, 1, function(g)
    suppressWarnings(cor(g, prolif, method = "spearman")))
  rho[is.na(rho)] <- 0
  bin <- function(x) cut(x, breaks = unique(quantile(
                           x, probs = seq(0, 1, 1 / N_BINS), na.rm = TRUE)),
                         include.lowest = TRUE, labels = FALSE)
  data.frame(gene = rownames(E), mu = mu, rho = rho,
             cell = paste(bin(mu), bin(rho), sep = "_"),
             stringsAsFactors = FALSE)
}
make_pool <- function(bt, exclude) {
  g <- setdiff(bt$gene, exclude)
  list(by_cell = split(g, bt$cell[match(g, bt$gene)]), all = g)
}
draw_matched <- function(bt, genes, pool) {
  cells <- bt$cell[match(genes, bt$gene)]
  tb <- table(cells, useNA = "no"); out <- character(0)
  for (ce in names(tb)) {
    k <- as.integer(tb[[ce]]); cand <- pool$by_cell[[ce]]
    if (is.null(cand) || length(cand) < k) cand <- pool$all
    out <- c(out, cand[sample.int(length(cand), k)])
  }
  out
}

## Cox with a transparent fallback: covariates are dropped from the end until
## the model is identifiable, and the model actually used is reported. The
## non-irradiated arm has 14 events, so a 4-level stage term does not fit
## there; this is why Aim A collapses stage to I vs II+.
cox_fit <- function(d, focus, covars, ep, label, extra_terms = character(0)) {
  tt <- paste0(ep, "_time"); ee <- paste0(ep, "_event")
  cand <- covars                      # never mutate; k indexes into this
  for (k in seq(length(cand), 0)) {
    cv <- if (k == 0) character(0) else cand[seq_len(k)]
    vars0 <- unique(trimws(unlist(strsplit(c(focus, extra_terms, cv), "[:*]"))))
    vars0 <- intersect(vars0, names(d))
    d2 <- d[!is.na(d[[tt]]) & d[[tt]] > 0 & !is.na(d[[ee]]), , drop = FALSE]
    d2 <- d2[stats::complete.cases(d2[, c(tt, ee, vars0), drop = FALSE]), ,
             drop = FALSE]
    if (!nrow(d2)) next
    d2 <- droplevels(d2)
    ## drop covariates that became constant or single-level in this subset,
    ## rather than failing; the model actually used is reported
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

## ===========================================================================
## 1. CESC expression, scores and clinical
## ===========================================================================
message("\n== 1. Load CESC ==")
hp <- available_projects()
pr <- hp[hp$project == "CESC" & hp$file_source == "tcga" &
           hp$project_type == "data_sources", , drop = FALSE]
if (nrow(pr) != 1) stop("could not resolve recount3 CESC")
rse <- create_rse(pr)
SummarizedExperiment::assay(rse, "counts") <- transform_counts(rse)

cd <- as.data.frame(SummarizedExperiment::colData(rse))
stype <- cd_col(cd, "gdc_cases.samples.sample_type")
keep <- !is.na(stype) & stype == "Primary Tumor"
rse <- rse[, keep]; cd <- cd[keep, , drop = FALSE]
cd$PATIENT_ID <- as.character(cd_col(cd, "gdc_cases.submitter_id"))
cd$clinical_stage_raw <- if (has_cd_col(cd, "cgc_case_clinical_stage"))
  as.character(cd_col(cd, "cgc_case_clinical_stage")) else NA_character_

cnt <- SummarizedExperiment::assay(rse, "counts")
ord <- order(cd$PATIENT_ID, -colSums(cnt))
k2 <- ord[!duplicated(cd$PATIENT_ID[ord])]
rse <- rse[, k2]; cd <- cd[k2, , drop = FALSE]
cnt <- SummarizedExperiment::assay(rse, "counts")

sym <- as.character(SummarizedExperiment::rowData(rse)$gene_name)
okg <- !is.na(sym) & nzchar(sym)
cnt <- cnt[okg, , drop = FALSE]; sym <- sym[okg]
o <- order(sym, -rowMeans(cnt)); first <- o[!duplicated(sym[o])]
cnt <- cnt[first, , drop = FALSE]; rownames(cnt) <- sym[first]

dge <- DGEList(counts = cnt)
dge <- dge[rowSums(cpm(dge) > 1) >= ceiling(0.10 * ncol(dge)), ,
           keep.lib.sizes = FALSE]
dge <- calcNormFactors(dge, method = "TMM")
E <- cpm(dge, log = TRUE, prior.count = 1)
colnames(E) <- cd$PATIENT_ID
message("  CESC: ", ncol(E), " primary tumours, ", nrow(E), " genes")

clin <- read.delim(file.path(DATA_DIR, "TCGA_CESC_clinical_patient_pancanatlas.txt"),
                   comment.char = "#", stringsAsFactors = FALSE, check.names = FALSE)
common <- intersect(colnames(E), clin$PATIENT_ID)
E <- E[, common, drop = FALSE]
cl <- clin[match(common, clin$PATIENT_ID), , drop = FALSE]

st <- collapse_stage(cd$clinical_stage_raw[match(common, cd$PATIENT_ID)])
fb <- collapse_stage(cl$AJCC_PATHOLOGIC_TUMOR_STAGE)
cl$stage  <- factor(ifelse(is.na(st), fb, st), levels = c("I", "II", "III", "IV"))
## collapsed stage, for arms too small to support four levels
cl$stage2 <- factor(ifelse(is.na(cl$stage), NA,
                    ifelse(as.character(cl$stage) == "I", "I", "II_plus")),
                    levels = c("I", "II_plus"))
cl$age <- suppressWarnings(as.numeric(cl$AGE))
cl$histology <- factor(ifelse(grepl("Adeno", as.character(cl$SUBTYPE)),
                              "Adeno", "Squamous"))
for (ep in c("OS", "PFS", "DSS")) {
  cl[[paste0(ep, "_event")]] <-
    as.integer(substr(as.character(cl[[paste0(ep, "_STATUS")]]), 1, 1) == "1")
  cl[[paste0(ep, "_time")]] <-
    suppressWarnings(as.numeric(cl[[paste0(ep, "_MONTHS")]]))
}
## radiation: keep only unambiguous Yes/No. TCGA has "Yes|No" and "NA|Yes"
## collisions from multiple records; those are dropped, not guessed.
rt_raw <- as.character(cl$RADIATION_THERAPY)
cl$RT <- factor(ifelse(rt_raw %in% c("Yes", "No"), rt_raw, NA),
                levels = c("No", "Yes"))
rt_tab <- as.data.frame(table(RADIATION_THERAPY = rt_raw, useNA = "ifany"))
write_tab(rt_tab, OUT, "qc", "CESC_radiation_raw_values.csv")
print(rt_tab)

ranked <- rankGenes(E)
uni <- rownames(E)

## ===========================================================================
## 2. Signature, its six pre-specified arms, and the score set
## ===========================================================================
message("\n== 2. Signature arms ==")
core <- read.csv(file.path(RES_DIR, "01_core", "de",
                           "symbol_level_stats_all_contrasts.csv"),
                 stringsAsFactors = FALSE)
c2 <- core[core$contrast == "C2_E7_vs_pLXSN", ]
ok <- !is.na(c2$adj.P.Val) & c2$adj.P.Val < 0.05
E7_UP   <- unique(c2$symbol[ok & c2$logFC > 0])
E7_DOWN <- unique(c2$symbol[ok & c2$logFC < 0])
message("  E7 signature: ", length(E7_UP), " up, ", length(E7_DOWN), " down")

gs <- get_gene_sets()
## Arm membership is taken from the sets that camera called for C2 in script
## 01. Defined BEFORE looking at any TCGA outcome, and each gene is assigned
## to the FIRST arm it matches, so the arms partition rather than overlap.
ARM_SETS <- list(
  licensing = c("REACTOME_ACTIVATION_OF_THE_PRE_REPLICATIVE_COMPLEX",
                "REACTOME_UNWINDING_OF_DNA",
                "REACTOME_DNA_STRAND_ELONGATION",
                "REACTOME_LAGGING_STRAND_SYNTHESIS",
                "REACTOME_SYNTHESIS_OF_DNA"),
  repl_stress = c("REACTOME_ACTIVATION_OF_ATR_IN_RESPONSE_TO_REPLICATION_STRESS"),
  hr_repair = c("REACTOME_HDR_THROUGH_HOMOLOGOUS_RECOMBINATION_HRR",
                "REACTOME_HOMOLOGOUS_DNA_PAIRING_AND_STRAND_EXCHANGE"),
  mitotic   = c("HALLMARK_G2M_CHECKPOINT", "HALLMARK_MITOTIC_SPINDLE"))

pool_all <- c(gs$HALLMARK, gs$REACTOME)
missing <- setdiff(unlist(ARM_SETS), names(pool_all))
if (length(missing)) {
  warning("MSigDB set names not found (version drift?): ",
          paste(missing, collapse = ", "))
  for (m in missing) {
    near <- grep(substr(m, 1, 28), names(pool_all), value = TRUE)
    message("    near matches for ", m, ": ",
            if (length(near)) paste(head(near, 4), collapse = " | ") else "none")
  }
}

arms <- list(); assigned <- character(0)
for (a in names(ARM_SETS)) {
  g <- unique(unlist(pool_all[intersect(ARM_SETS[[a]], names(pool_all))]))
  g <- setdiff(intersect(g, E7_UP), assigned)   # first-match wins
  arms[[a]] <- g; assigned <- c(assigned, g)
}
arms$remainder <- setdiff(E7_UP, assigned)      # up genes in no named arm
arms$e7_down   <- E7_DOWN                       # TGFb/SMAD-repressed arm

arm_tab <- do.call(rbind, lapply(names(arms), function(a) {
  g <- arms[[a]]
  data.frame(arm = a, direction = if (a == "e7_down") "down" else "up",
             n_genes = length(g), n_in_CESC = length(intersect(g, uni)))
}))
write_tab(arm_tab, OUT, "aimB_subarms", "arm_definitions.csv")
print(arm_tab)
write_tab(data.frame(arm = rep(names(arms), lengths(arms)),
                     gene = unlist(arms, use.names = FALSE)),
          OUT, "aimB_subarms", "arm_gene_membership.csv")

## scores: parent signature, each arm, proliferation, and the immune panels
## Cytotoxic / effector-lymphocyte panel, stated explicitly for reproducibility
CYTOTOX <- c("CD8A", "CD8B", "GZMA", "GZMB", "GZMH", "GZMK", "GZMM", "PRF1",
             "NKG7", "KLRD1", "KLRK1", "IFNG", "CXCL9", "CXCL10", "CXCL13",
             "GNLY", "EOMES", "TBX21")
SCORE_SETS <- c(
  list(E7_parent = list(up = E7_UP, down = E7_DOWN)),
  lapply(names(arms), function(a) if (a == "e7_down")
    list(up = character(0), down = arms[[a]]) else
    list(up = arms[[a]], down = character(0))),
  list(proliferation = list(up = gs$HALLMARK$HALLMARK_G2M_CHECKPOINT,
                            down = character(0)),
       IFN_alpha = list(up = gs$HALLMARK$HALLMARK_INTERFERON_ALPHA_RESPONSE,
                        down = character(0)),
       IFN_gamma = list(up = gs$HALLMARK$HALLMARK_INTERFERON_GAMMA_RESPONSE,
                        down = character(0)),
       cytotoxic = list(up = CYTOTOX, down = character(0))))
names(SCORE_SETS)[2:(1 + length(arms))] <- names(arms)

S <- data.frame(PATIENT_ID = colnames(E), stringsAsFactors = FALSE)
cov_rows <- list()
for (nm in names(SCORE_SETS)) {
  r <- score_sig(ranked, SCORE_SETS[[nm]]$up, SCORE_SETS[[nm]]$down, uni)
  if (is.null(r)) { warning("unscoreable: ", nm); next }
  S[[nm]] <- as.numeric(scale(r$score))
  cov_rows[[nm]] <- data.frame(score = nm, n_up = r$n_up, n_down = r$n_down)
}
write_tab(do.call(rbind, cov_rows), OUT, "qc", "score_coverage_CESC.csv")
stopifnot(identical(S$PATIENT_ID, cl$PATIENT_ID))
D <- cbind(cl[, intersect(c("PATIENT_ID", "age", "stage", "stage2", "histology",
  "RT", "OS_time", "OS_event", "PFS_time", "PFS_event", "DSS_time",
  "DSS_event"), names(cl))], S[, setdiff(names(S), "PATIENT_ID")])
write_tab(D, OUT, "qc", "CESC_analysis_frame.csv")

## sanity: the parent score must reproduce the frozen script 04 result
old <- read.csv(file.path(TCGA_OUT, "scores", "TCGA_CESC_signature_scores.csv"),
                stringsAsFactors = FALSE)
chk <- merge(S[, c("PATIENT_ID", "E7_parent")], old[, c("PATIENT_ID", "E7")],
             by = "PATIENT_ID")
message("  parent E7 score vs script 04: Pearson r = ",
        round(cor(chk$E7_parent, chk$E7), 5))

bins <- make_bins(E, S$proliferation)

## null engine: build N_PERM matched versions of a given up/down set, score
## each, and apply a caller-supplied statistic
run_null <- function(up, down, stat_fun, label) {
  u <- intersect(up, uni); dn <- intersect(down, uni)
  excl <- union(u, dn); pool <- make_pool(bins, excl)
  r0 <- score_sig(ranked, u, dn, uni)
  if (is.null(r0)) return(NULL)
  real <- stat_fun(as.numeric(scale(r0$score)))
  if (is.null(real) || is.na(real)) return(NULL)
  nullv <- rep(NA_real_, N_PERM)
  for (i in seq_len(N_PERM)) {
    ru <- if (length(u))  draw_matched(bins, u, pool)  else character(0)
    rd <- if (length(dn)) draw_matched(bins, dn, pool) else character(0)
    rr <- score_sig(ranked, ru, rd, uni)
    if (!is.null(rr)) nullv[i] <- stat_fun(as.numeric(scale(rr$score)))
  }
  nullv <- nullv[is.finite(nullv)]
  data.frame(analysis = label, real_stat = round(real, 3),
             n_null = length(nullv), null_mean = round(mean(nullv), 3),
             null_sd = round(sd(nullv), 3),
             pct_more_extreme = round(100 * mean(abs(nullv) >= abs(real)), 2),
             empirical_p = (1 + sum(abs(nullv) >= abs(real))) / (1 + length(nullv)),
             stringsAsFactors = FALSE)
}

## ===========================================================================
## 3. AIM A: treatment stratification
## ===========================================================================
message("\n== 3. Aim A: radiation ==")
A <- list()
for (ep in c("OS", "DSS")) {
  A[[paste("all", ep)]]  <- cox_fit(D, "E7_parent",
    c("age", "stage2", "histology"), ep, "A_full_cohort")
  A[[paste("rt", ep)]]   <- cox_fit(D[which(D$RT == "Yes"), ], "E7_parent",
    c("age", "stage2", "histology"), ep, "A_irradiated")
  A[[paste("nort", ep)]] <- cox_fit(D[which(D$RT == "No"), ], "E7_parent",
    c("age", "stage2", "histology"), ep, "A_not_irradiated")
  dd <- D[!is.na(D$RT), ]
  A[[paste("int", ep)]]  <- cox_fit(dd, "E7_parent:RT",
    c("age", "stage2", "histology"), ep, "A_interaction_E7_x_RT",
    extra_terms = c("E7_parent", "RT"))
  A[[paste("rtonly", ep)]] <- cox_fit(dd, "RT",
    c("age", "stage2", "histology"), ep, "A_radiation_indicator_alone")
  ## stage I only: the single stratum where both arms are well represented
  s1 <- D[which(D$stage == "I"), ]
  A[[paste("s1rt", ep)]]   <- cox_fit(s1[which(s1$RT == "Yes"), ], "E7_parent",
    c("age", "histology"), ep, "A_stageI_irradiated")
  A[[paste("s1nort", ep)]] <- cox_fit(s1[which(s1$RT == "No"), ], "E7_parent",
    c("age", "histology"), ep, "A_stageI_not_irradiated")
}
Atab <- do.call(rbind, A); rownames(Atab) <- NULL
write_tab(Atab, OUT, "aimA_radiation", "CESC_radiation_stratified_cox.csv")
print(Atab)

## arm sizes and event counts, which must be reported alongside every HR
acount <- do.call(rbind, lapply(c("OS", "DSS"), function(ep) {
  do.call(rbind, lapply(list(c("all", NA), c("Yes", "Yes"), c("No", "No")),
    function(x) {
      s <- if (is.na(x[2])) D else D[which(D$RT == x[2]), ]
      ok <- !is.na(s[[paste0(ep, "_time")]]) & !is.na(s[[paste0(ep, "_event")]])
      s1 <- s[which(s$stage == "I"), ]
      ok1 <- !is.na(s1[[paste0(ep, "_time")]])
      data.frame(endpoint = ep, arm = x[1], n = sum(ok),
                 events = sum(s[[paste0(ep, "_event")]][ok] == 1),
                 n_stageI = sum(ok1),
                 events_stageI = sum(s1[[paste0(ep, "_event")]][ok1] == 1))
    }))
}))
write_tab(acount, OUT, "aimA_radiation", "CESC_radiation_arm_counts.csv")
print(acount)

## matched null for the irradiated-arm effect
message("  matched null, irradiated arm (", N_PERM, " draws) ...")
rt_yes <- D[which(D$RT == "Yes"), ]
rt_idx <- match(rt_yes$PATIENT_ID, S$PATIENT_ID)
## suppressWarnings: a failed permutation fit is expected occasionally and
## would otherwise emit a thousand warnings
stat_rt <- function(v) {
  d2 <- rt_yes; d2$sc <- v[rt_idx]
  r <- suppressWarnings(cox_fit(d2, "sc", c("age", "stage2", "histology"),
                                "OS", "x"))
  if (is.null(r)) NA_real_ else r$z
}
nullA <- run_null(E7_UP, E7_DOWN, stat_rt, "A_irradiated_OS_matched_null")
if (!is.null(nullA)) {
  write_tab(nullA, OUT, "aimA_radiation", "CESC_irradiated_matched_null.csv")
  print(nullA)
}

## ---- HNSC negative control ------------------------------------------------
message("  HNSC negative control ...")
hs <- read.csv(file.path(TCGA_OUT, "scores", "TCGA_HNSC_signature_scores.csv"),
               stringsAsFactors = FALSE)
hc <- read.delim(file.path(DATA_DIR, "TCGA_HNSC_clinical_patient_pancanatlas.txt"),
                 comment.char = "#", stringsAsFactors = FALSE, check.names = FALSE)
H <- merge(hs, hc, by = "PATIENT_ID")
H$age <- suppressWarnings(as.numeric(H$AGE)); H$sex <- factor(H$SEX)
H$stage2 <- factor(ifelse(collapse_stage(H$AJCC_PATHOLOGIC_TUMOR_STAGE) == "I",
                          "I", "II_plus"), levels = c("I", "II_plus"))
sH <- as.character(H$SUBTYPE)
H$HPV <- factor(ifelse(grepl("HPV\\+", sH), "HPV_pos",
                ifelse(grepl("HPV-", sH), "HPV_neg", NA)),
                levels = c("HPV_neg", "HPV_pos"))
for (ep in c("OS", "DSS")) {
  H[[paste0(ep, "_event")]] <-
    as.integer(substr(as.character(H[[paste0(ep, "_STATUS")]]), 1, 1) == "1")
  H[[paste0(ep, "_time")]] <-
    suppressWarnings(as.numeric(H[[paste0(ep, "_MONTHS")]]))
}
rtH <- as.character(H$RADIATION_THERAPY)
H$RT <- factor(ifelse(rtH %in% c("Yes", "No"), rtH, NA), levels = c("No", "Yes"))
write_tab(as.data.frame(table(RADIATION_THERAPY = rtH, useNA = "ifany")),
          OUT, "qc", "HNSC_radiation_raw_values.csv")
names(H)[names(H) == "E7"] <- "E7_parent"
HA <- list()
HA[["all"]]   <- cox_fit(H, "E7_parent", c("age", "stage2", "sex", "HPV"), "OS",
                         "A_HNSC_full_cohort")
HA[["rt"]]    <- cox_fit(H[which(H$RT == "Yes"), ], "E7_parent",
                         c("age", "stage2", "sex", "HPV"), "OS",
                         "A_HNSC_irradiated")
HA[["nort"]]  <- cox_fit(H[which(H$RT == "No"), ], "E7_parent",
                         c("age", "stage2", "sex", "HPV"), "OS",
                         "A_HNSC_not_irradiated")
HA[["int"]]   <- cox_fit(H[!is.na(H$RT), ], "E7_parent:RT",
                         c("age", "stage2", "sex", "HPV"), "OS",
                         "A_HNSC_interaction_E7_x_RT",
                         extra_terms = c("E7_parent", "RT"))
Htab <- do.call(rbind, HA); rownames(Htab) <- NULL
write_tab(Htab, OUT, "aimA_radiation", "HNSC_negative_control_cox.csv")
print(Htab)

## ===========================================================================
## 4. AIM B: sub-arm decomposition (EXPLORATORY)
## ===========================================================================
message("\n== 4. Aim B: sub-arms ==")
ARMS <- intersect(names(arms), names(D))

## ---- GATEKEEPER: if the arm scores are collinear, stop interpreting -------
cm <- cor(D[, c("E7_parent", ARMS, "proliferation")], method = "spearman",
          use = "pairwise.complete.obs")
write_tab(as.data.frame(round(cm, 3)), OUT, "aimB_subarms",
          "GATEKEEPER_arm_score_correlations.csv", row.names = TRUE)
cat("\nGATEKEEPER: Spearman correlations between arm scores\n")
print(round(cm, 3))
offdiag <- cm[ARMS, ARMS][upper.tri(cm[ARMS, ARMS])]
cat(sprintf("\nmax |r| between arms = %.3f ; median = %.3f\n",
            max(abs(offdiag)), median(abs(offdiag))))
if (max(abs(offdiag)) > 0.8)
  message("  WARNING: arms are collinear (max |r| > 0.8). With 68 events the ",
          "decomposition cannot separate them. Report it as unresolvable ",
          "rather than naming a driver.")

## ---- per-arm Cox, with matched nulls and complement tests ----------------
B <- list(); Bnull <- list()
for (a in ARMS) {
  B[[a]] <- cox_fit(D, a, c("age", "stage2", "histology"), "OS",
                    paste0("B_", a))
  ## complement: the rest of the parent signature, same direction convention
  cu <- setdiff(E7_UP,   if (a == "e7_down") character(0) else arms[[a]])
  cdn <- setdiff(E7_DOWN, if (a == "e7_down") arms[[a]] else character(0))
  rc <- score_sig(ranked, cu, cdn, uni)
  if (!is.null(rc)) {
    D2 <- D; D2$complement <- as.numeric(scale(rc$score))
    B[[paste0(a, "_complement")]] <- cox_fit(D2, "complement",
      c("age", "stage2", "histology"), "OS", paste0("B_", a, "_COMPLEMENT"))
    ## arm and complement together: does the arm add beyond the rest?
    B[[paste0(a, "_joint")]] <- cox_fit(D2, a,
      c("age", "stage2", "histology"), "OS",
      paste0("B_", a, "_adj_for_complement"), extra_terms = "complement")
  }
  message("  ", a, ": matched null ...")
  up <- if (a == "e7_down") character(0) else arms[[a]]
  dn <- if (a == "e7_down") arms[[a]] else character(0)
  stat_os <- function(v) {
    d2 <- D; d2$sc <- v
    r <- suppressWarnings(cox_fit(d2, "sc", c("age", "stage2", "histology"),
                                  "OS", "x"))
    if (is.null(r)) NA_real_ else r$z
  }
  Bnull[[a]] <- run_null(up, dn, stat_os, paste0("B_", a, "_matched_null"))
}
Btab <- do.call(rbind, B); rownames(Btab) <- NULL
prim <- Btab$analysis %in% paste0("B_", ARMS)
Btab$p_BH_across_arms <- NA_real_
Btab$p_BH_across_arms[prim] <- p.adjust(Btab$p[prim], "BH")
write_tab(Btab, OUT, "aimB_subarms", "arm_cox_models.csv")
print(Btab)
Bn <- do.call(rbind, Bnull)
if (!is.null(Bn)) {
  rownames(Bn) <- NULL
  write_tab(Bn, OUT, "aimB_subarms", "arm_matched_nulls.csv"); print(Bn)
}

## ---- all arms in one model ------------------------------------------------
## fitted directly rather than through cox_fit, because every arm's
## coefficient is wanted, not just one focus term
tt <- "OS_time"; ee <- "OS_event"
dj <- D[!is.na(D[[tt]]) & D[[tt]] > 0 & !is.na(D[[ee]]), ]
dj <- dj[stats::complete.cases(dj[, c(tt, ee, ARMS, "age", "stage2",
                                      "histology")]), ]
mj <- coxph(stats::as.formula(paste0("Surv(", tt, ", ", ee, ") ~ ",
      paste(c(ARMS, "age", "stage2", "histology"), collapse = " + "))), data = dj)
sj <- summary(mj)
jtab <- data.frame(arm = ARMS, n = mj$n, events = mj$nevent,
                   HR = round(sj$coefficients[ARMS, "exp(coef)"], 3),
                   CI_low = round(sj$conf.int[ARMS, "lower .95"], 3),
                   CI_high = round(sj$conf.int[ARMS, "upper .95"], 3),
                   z = round(sj$coefficients[ARMS, "z"], 3),
                   p = sj$coefficients[ARMS, "Pr(>|z|)"])
write_tab(jtab, OUT, "aimB_subarms", "joint_model_all_arms.csv")
print(jtab)

## ---- arms within the irradiated stratum (thin; clearly secondary) --------
Birr <- do.call(rbind, lapply(ARMS, function(a)
  cox_fit(D[which(D$RT == "Yes"), ], a, c("age", "stage2", "histology"), "OS",
          paste0("B_", a, "_irradiated_only"))))
if (!is.null(Birr)) {
  rownames(Birr) <- NULL
  write_tab(Birr, OUT, "aimB_subarms", "arm_cox_irradiated_only.csv")
  print(Birr)
}

## ===========================================================================
## 5. AIM C: the immune alternative
## ===========================================================================
message("\n== 5. Aim C: immune ==")
IMM <- intersect(c("IFN_alpha", "IFN_gamma", "cytotoxic"), names(D))

## C1: direction of the correlation. Our in vitro E7 arm SUPPRESSED interferon
## (DoRothEA STAT1 -3.64), so a positive tumour correlation is a conflict.
C1 <- do.call(rbind, lapply(IMM, function(i) {
  ct <- suppressWarnings(cor.test(D$E7_parent, D[[i]], method = "spearman"))
  cp <- suppressWarnings(cor.test(D$proliferation, D[[i]], method = "spearman"))
  data.frame(immune_score = i,
             rho_with_E7 = round(unname(ct$estimate), 3), p_E7 = ct$p.value,
             rho_with_proliferation = round(unname(cp$estimate), 3),
             p_prolif = cp$p.value,
             in_vitro_expectation = "E7 SUPPRESSED interferon in GSE235662",
             stringsAsFactors = FALSE)
}))
write_tab(C1, OUT, "aimC_immune", "E7_vs_immune_correlation.csv")
print(C1)

## C2: is the immune score itself prognostic, and does adjusting for it
## attenuate the E7 effect? Attenuation toward HR 1 would mean mediation.
C2 <- list()
C2[["E7_unadj"]] <- cox_fit(D, "E7_parent", c("age", "stage2", "histology"),
                            "OS", "C_E7_unadjusted")
for (i in IMM) {
  C2[[paste0(i, "_alone")]] <- cox_fit(D, i, c("age", "stage2", "histology"),
    "OS", paste0("C_", i, "_alone"))
  C2[[paste0("E7_adj_", i)]] <- cox_fit(D, "E7_parent",
    c("age", "stage2", "histology"), "OS", paste0("C_E7_adjusted_for_", i),
    extra_terms = i)
  ## and inside the irradiated stratum, where the effect lives
  C2[[paste0("E7_adj_", i, "_rt")]] <- cox_fit(D[which(D$RT == "Yes"), ],
    "E7_parent", c("age", "stage2", "histology"), "OS",
    paste0("C_E7_adjusted_for_", i, "_irradiated_only"), extra_terms = i)
}
C2[["E7_adj_all"]] <- cox_fit(D, "E7_parent",
  c("age", "stage2", "histology"), "OS", "C_E7_adjusted_for_all_immune",
  extra_terms = IMM)
Ctab <- do.call(rbind, C2); rownames(Ctab) <- NULL
write_tab(Ctab, OUT, "aimC_immune", "E7_adjusted_for_immune_cox.csv")
print(Ctab)

cat("\nHow to read Aim C: compare HR for C_E7_unadjusted against each\n",
    "C_E7_adjusted_for_* row. Substantial movement toward 1.0 would mean the\n",
    "immune axis mediates the effect; an unchanged HR rules it out as the\n",
    "mechanism. Do NOT read a significant immune score on its own as support.\n",
    sep = "")

## ===========================================================================
## 6. session
## ===========================================================================
ensure_dir(RES_DIR, "session")
writeLines(c("## 05_mechanism.R", paste("## run:", Sys.time()),
             paste("## seed:", SEED, " N_PERM:", N_PERM, " bins:", N_BINS),
             paste("## recount3:", as.character(utils::packageVersion("recount3")),
                   " singscore:", as.character(utils::packageVersion("singscore")),
                   " survival:", as.character(utils::packageVersion("survival")),
                   " msigdbr:", as.character(utils::packageVersion("msigdbr"))),
             "", capture.output(sessionInfo())),
           file.path(RES_DIR, "session", "sessionInfo_05_mechanism.txt"))
saveRDS(list(arms = arms, D = D, aimA = Atab, aimA_HNSC = Htab,
             aimB = Btab, aimB_joint = jtab, aimC = Ctab,
             gatekeeper = cm),
        file.path(OUT, "mechanism_objects.rds"))
message("\nDone. Results under ", OUT)
