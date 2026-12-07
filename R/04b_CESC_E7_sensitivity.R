## ---------------------------------------------------------------------------
## 04b_CESC_E7_sensitivity.R
##
## Stress tests for the one positive survival result: the E7 signature is
## protective in TCGA-CESC (HR 0.630 per SD, z = -3.433, matched-null
## empirical p at the 1/1001 floor), while every other Aim 2 model is null.
##
## The question each block answers:
##   A  replicate the frozen primary model                        (sanity)
##   B  is PROLIFERATION itself protective in CESC?               (the key test)
##   C  does E7 add anything beyond proliferation?
##   D  does it hold on DSS, which removes non-cancer deaths?
##   E  is it monotone, or a single low-score tail?
##   F  does it survive trimming and clinical subgroups?
##   G  proportional hazards
##   H  is any single patient driving it?
##   I  is E7 independent of E6, OnTarget and proliferation?
##   J  what distinguishes the low-E7 stratum? (the HPV-inactive question)
##   K  Aim 1 re-specified: does the score predict HPV status in HNSC beyond
##      the sample's own proliferation score? The gene-matched null in script
##      04 asks a narrower question and fails; this one is the detection test.
##
## Reads the score files script 04 already wrote, so 04 does NOT need re-running.
## Output: results/04b_cesc_e7/
## ---------------------------------------------------------------------------

if (!exists("PROJ")) PROJ <- getwd()
source(file.path(PROJ, "R", "00_common.R"))
need(c("survival"))
suppressPackageStartupMessages(library(survival))

OUT  <- ensure_dir(RES_DIR, "04b_cesc_e7")
SCORES_DIR <- file.path(RES_DIR, "04_tcga", "scores")
MF_DIR     <- file.path(RES_DIR, "04_tcga", "qc")
SIGS <- c("E6", "E7", "OnTarget")
R3_URL <- getOption("recount3_url",
  "https://recount-opendata.s3.amazonaws.com/recount3/release")

## ---- stage collapsing: mirrors the helper in 04_TCGA_validation.R ---------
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

## In the raw recount3 metadata file the colData names are NOT source-prefixed
## (the `tcga.` prefix only appears on the rse object), so plain names work here.
fetch_md <- function(project) {
  dest <- file.path(DATA_DIR, sprintf("recount3_tcga_%s_MD.tsv.gz", project))
  if (!file.exists(dest)) {
    shard <- substr(project, nchar(project) - 1, nchar(project))
    url <- sprintf("%s/human/data_sources/tcga/metadata/%s/%s/tcga.tcga.%s.MD.gz",
                   R3_URL, shard, project, project)
    message("  downloading metadata: ", url)
    old <- getOption("timeout"); options(timeout = max(600, old))
    utils::download.file(url, dest, mode = "wb", quiet = TRUE)
    options(timeout = old)
  }
  read.delim(dest, stringsAsFactors = FALSE, check.names = FALSE)
}

## ---- assemble the analysis frame ------------------------------------------
load_cohort <- function(project) {
  sf <- file.path(SCORES_DIR, sprintf("TCGA_%s_signature_scores.csv", project))
  if (!file.exists(sf)) stop("Missing ", sf, " (run 04_TCGA_validation.R)")
  sc <- read.csv(sf, stringsAsFactors = FALSE)

  mf <- file.path(MF_DIR, sprintf("TCGA_%s_model_frame.csv", project))
  if (file.exists(mf)) {
    cl <- read.csv(mf, stringsAsFactors = FALSE)
    message("  using model frame from script 04")
  } else {
    message("  model frame absent, rebuilding from clinical + recount3 metadata")
    cl <- read.delim(file.path(DATA_DIR, sprintf(
      "TCGA_%s_clinical_patient_pancanatlas.txt", project)),
      comment.char = "#", stringsAsFactors = FALSE, check.names = FALSE)
    md <- fetch_md(project)
    md <- md[!is.na(md$`gdc_cases.samples.sample_type`) &
               md$`gdc_cases.samples.sample_type` == "Primary Tumor", ]
    md$PATIENT_ID <- as.character(md$`gdc_cases.submitter_id`)
    st <- collapse_stage(md$cgc_case_clinical_stage[match(cl$PATIENT_ID,
                                                          md$PATIENT_ID)])
    fb <- if ("AJCC_PATHOLOGIC_TUMOR_STAGE" %in% names(cl))
      collapse_stage(cl$AJCC_PATHOLOGIC_TUMOR_STAGE) else NA_character_
    cl$stage <- ifelse(is.na(st), fb, st)
    cl$age <- suppressWarnings(as.numeric(cl$AGE))
    cl$sex <- cl$SEX
    for (ep in c("OS", "PFS", "DSS")) {
      cl[[paste0(ep, "_event")]] <-
        as.integer(substr(as.character(cl[[paste0(ep, "_STATUS")]]), 1, 1) == "1")
      cl[[paste0(ep, "_time")]] <-
        suppressWarnings(as.numeric(cl[[paste0(ep, "_MONTHS")]]))
    }
    if (project == "HNSC") {
      s <- as.character(cl$SUBTYPE)
      cl$HPV <- ifelse(grepl("HPV\\+", s), "HPV_pos",
                ifelse(grepl("HPV-", s), "HPV_neg", NA))
    } else {
      cl$histology <- ifelse(grepl("Adeno", as.character(cl$SUBTYPE)),
                             "Adeno", "Squamous")
    }
  }
  d <- merge(sc, cl, by = "PATIENT_ID")
  d$stage <- factor(d$stage, levels = c("I", "II", "III", "IV"))
  if ("histology" %in% names(d)) d$histology <- factor(d$histology)
  if ("HPV" %in% names(d))       d$HPV <- factor(d$HPV,
                                      levels = c("HPV_neg", "HPV_pos"))
  d
}

message("\n== Loading ==")
CE <- load_cohort("CESC")
HN <- load_cohort("HNSC")
message("  CESC n=", nrow(CE), "   HNSC n=", nrow(HN))

## ---- one Cox helper, used everywhere --------------------------------------
cox1 <- function(d, terms, ep, label, focus = terms[1]) {
  tt <- paste0(ep, "_time"); ee <- paste0(ep, "_event")
  vars <- unique(unlist(strsplit(terms, "[:*]")))
  vars <- trimws(vars)
  d2 <- d[!is.na(d[[tt]]) & d[[tt]] > 0 & !is.na(d[[ee]]), , drop = FALSE]
  d2 <- d2[stats::complete.cases(d2[, c(tt, ee, vars), drop = FALSE]), ,
           drop = FALSE]
  f <- stats::as.formula(paste0("Surv(", tt, ", ", ee, ") ~ ",
                                paste(terms, collapse = " + ")))
  m <- coxph(f, data = d2)
  s <- summary(m)
  if (!focus %in% rownames(s$coefficients)) focus <- rownames(s$coefficients)[1]
  data.frame(analysis = label, endpoint = ep,
             model = paste(terms, collapse = " + "),
             term = focus, n = m$n, events = m$nevent,
             HR = round(s$coefficients[focus, "exp(coef)"], 3),
             CI_low = round(s$conf.int[focus, "lower .95"], 3),
             CI_high = round(s$conf.int[focus, "upper .95"], 3),
             z = round(s$coefficients[focus, "z"], 3),
             p = s$coefficients[focus, "Pr(>|z|)"],
             stringsAsFactors = FALSE)
}

BASE_CE <- c("age", "stage", "histology")
rows <- list()

## ===========================================================================
## A. Replicate the frozen primary model
## ===========================================================================
message("\n== A. Replicate primary models (expect E7 OS z = -3.433) ==")
for (sg in SIGS)
  rows[[paste("A", sg)]] <- cox1(CE, c(sg, BASE_CE), "OS",
                                 "A_replicate_primary")

## ===========================================================================
## B. THE KEY TEST: is proliferation itself protective in CESC?
## ===========================================================================
message("== B. Proliferation alone ==")
for (ep in c("OS", "PFS", "DSS"))
  rows[[paste("B", ep)]] <- cox1(CE, c("proliferation", BASE_CE), ep,
                                 "B_proliferation_alone")

## ===========================================================================
## C. Does E7 add anything beyond proliferation?
## ===========================================================================
message("== C. E7 adjusted for proliferation ==")
for (ep in c("OS", "PFS", "DSS"))
  rows[[paste("C", ep)]] <- cox1(CE, c("E7", "proliferation", BASE_CE), ep,
                                 "C_E7_adj_proliferation", focus = "E7")

## ===========================================================================
## D. Disease-specific survival
## ===========================================================================
message("== D. DSS ==")
for (sg in SIGS)
  rows[[paste("D", sg)]] <- cox1(CE, c(sg, BASE_CE), "DSS", "D_DSS")

## ===========================================================================
## E. Functional form: monotone, or a low-score tail?
## ===========================================================================
message("== E. Quartile gradient ==")
CE$E7_q <- cut(CE$E7, breaks = quantile(CE$E7, probs = seq(0, 1, .25),
                                        na.rm = TRUE),
               include.lowest = TRUE,
               labels = c("Q1_low", "Q2", "Q3", "Q4_high"))
qsum <- do.call(rbind, lapply(levels(CE$E7_q), function(lv) {
  s <- CE[!is.na(CE$E7_q) & CE$E7_q == lv & !is.na(CE$OS_event), ]
  data.frame(quartile = lv, n = nrow(s), OS_events = sum(s$OS_event == 1),
             median_E7 = round(median(s$E7), 3))
}))
write_tab(qsum, OUT, "E_quartile_event_counts.csv")
print(qsum)

qfit <- coxph(Surv(OS_time, OS_event) ~ E7_q + age + stage + histology,
              data = CE[!is.na(CE$E7_q), ])
qs <- summary(qfit)
qtab <- data.frame(term = rownames(qs$coefficients),
                   HR = round(qs$coefficients[, "exp(coef)"], 3),
                   CI_low = round(qs$conf.int[, "lower .95"], 3),
                   CI_high = round(qs$conf.int[, "upper .95"], 3),
                   p = qs$coefficients[, "Pr(>|z|)"])
qtab <- qtab[grepl("^E7_q", qtab$term), ]
write_tab(qtab, OUT, "E_quartile_hazard_ratios.csv")
print(qtab)

## ===========================================================================
## F. Trimming and clinical subgroups
## ===========================================================================
message("== F. Trimming and subgroups ==")
q <- quantile(CE$E7, c(.10, .20, .90), na.rm = TRUE)
subsets <- list(
  full                   = CE,
  drop_bottom_decile     = CE[CE$E7 >  q[1], ],
  drop_bottom_quintile   = CE[CE$E7 >  q[2], ],
  drop_top_decile        = CE[CE$E7 <  q[3], ],
  squamous_only          = CE[!is.na(CE$histology) & CE$histology == "Squamous", ],
  stage_I_II             = CE[!is.na(CE$stage) & CE$stage %in% c("I", "II"), ],
  stage_III_IV           = CE[!is.na(CE$stage) & CE$stage %in% c("III", "IV"), ])
for (nm in names(subsets)) {
  s <- subsets[[nm]]
  tr <- if (nm %in% c("squamous_only")) c("E7", "age", "stage") else
        if (nm %in% c("stage_I_II", "stage_III_IV")) c("E7", "age", "histology")
        else c("E7", BASE_CE)
  r <- try(cox1(s, tr, "OS", paste0("F_", nm)), silent = TRUE)
  if (!inherits(r, "try-error")) rows[[paste("F", nm)]] <- r
}

## ===========================================================================
## G. Proportional hazards
## ===========================================================================
message("== G. Proportional hazards ==")
phfit <- coxph(Surv(OS_time, OS_event) ~ E7 + age + stage + histology, data = CE)
zph <- cox.zph(phfit)
ph <- data.frame(term = rownames(zph$table), chisq = round(zph$table[, "chisq"], 4),
                 df = zph$table[, "df"], p = round(zph$table[, "p"], 4))
write_tab(ph, OUT, "G_proportional_hazards.csv")
print(ph)

## ===========================================================================
## H. Jackknife: can any single patient be responsible?
## ===========================================================================
message("== H. Jackknife (", nrow(CE), " refits) ==")
dj <- CE[!is.na(CE$OS_time) & CE$OS_time > 0 & !is.na(CE$OS_event), ]
dj <- dj[stats::complete.cases(dj[, c("E7", "age", "stage", "histology")]), ]
z0 <- summary(coxph(Surv(OS_time, OS_event) ~ E7 + age + stage + histology,
                    data = dj))$coefficients["E7", "z"]
zs <- vapply(seq_len(nrow(dj)), function(i) {
  m <- try(coxph(Surv(OS_time, OS_event) ~ E7 + age + stage + histology,
                 data = dj[-i, ]), silent = TRUE)
  if (inherits(m, "try-error")) NA_real_ else
    summary(m)$coefficients["E7", "z"]
}, numeric(1))
jk <- data.frame(n_refits = nrow(dj), full_z = round(z0, 3),
                 min_z = round(min(zs, na.rm = TRUE), 3),
                 max_z = round(max(zs, na.rm = TRUE), 3),
                 n_removals_losing_significance = sum(zs > -1.96, na.rm = TRUE))
write_tab(jk, OUT, "H_jackknife.csv")
print(jk)

## ===========================================================================
## I. Is E7 independent of the other scores?
## ===========================================================================
message("== I. Multivariable with all scores ==")
mv <- coxph(Surv(OS_time, OS_event) ~ E7 + E6 + OnTarget + proliferation +
              age + stage + histology, data = CE)
ms <- summary(mv)
keep <- c("E7", "E6", "OnTarget", "proliferation")
mvt <- data.frame(term = keep, n = mv$n, events = mv$nevent,
                  HR = round(ms$coefficients[keep, "exp(coef)"], 3),
                  CI_low = round(ms$conf.int[keep, "lower .95"], 3),
                  CI_high = round(ms$conf.int[keep, "upper .95"], 3),
                  z = round(ms$coefficients[keep, "z"], 3),
                  p = ms$coefficients[keep, "Pr(>|z|)"])
write_tab(mvt, OUT, "I_multivariable_all_scores.csv")
print(mvt)

## ===========================================================================
## J. What is the low-E7 stratum? The HPV-inactive question.
## ===========================================================================
message("== J. Low-E7 stratum phenotype ==")
CE$low_E7 <- CE$E7 <= quantile(CE$E7, .20, na.rm = TRUE)
num_vars <- intersect(c("E6", "OnTarget", "proliferation", "age"), names(CE))
jtab <- do.call(rbind, lapply(num_vars, function(v) {
  a <- CE[[v]][CE$low_E7]; b <- CE[[v]][!CE$low_E7]
  w <- suppressWarnings(wilcox.test(a, b))
  data.frame(variable = v, n_low_E7 = sum(CE$low_E7), n_rest = sum(!CE$low_E7),
             median_low_E7 = round(median(a, na.rm = TRUE), 3),
             median_rest = round(median(b, na.rm = TRUE), 3),
             wilcox_p = w$p.value)
}))
write_tab(jtab, OUT, "J_low_E7_phenotype_numeric.csv")
print(jtab)

for (v in intersect(c("histology", "stage"), names(CE))) {
  ct <- as.data.frame.matrix(table(CE$low_E7, CE[[v]]))
  ct$low_E7 <- rownames(ct)
  write_tab(ct, OUT, paste0("J_low_E7_by_", v, ".csv"))
  cat("\n", v, " by low_E7:\n", sep = ""); print(table(CE$low_E7, CE[[v]]))
}
## survival of the low-E7 stratum itself
rows[["J_lowE7_indicator"]] <- cox1(CE, c("low_E7", "age", "stage", "histology"),
                                    "OS", "J_low_E7_indicator",
                                    focus = "low_E7TRUE")

## ===========================================================================
## K. Aim 1 re-specified at the sample level (HNSC)
## ===========================================================================
## The gene-matched null in script 04 asks whether a random gene set with the
## same expression and proliferation profile could separate HPV+ from HPV-
## just as well, and the answer is yes. That is a specificity test, and it
## fails. This asks the detection question instead: does the score carry HPV
## information beyond the sample's own proliferation score?
message("== K. Aim 1 re-specified (logistic, HNSC) ==")
auc <- function(score, label) {
  r <- rank(score); n1 <- sum(label == 1); n0 <- sum(label == 0)
  (sum(r[label == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
hh <- HN[!is.na(HN$HPV), ]
hh$y <- as.integer(hh$HPV == "HPV_pos")
ktab <- do.call(rbind, lapply(c(SIGS, "proliferation"), function(sg) {
  ## build the formula from the name; get() inside a formula would be
  ## evaluated in the calling frame rather than in `data`
  m0 <- glm(stats::as.formula(paste("y ~", sg)), data = hh, family = binomial)
  s0 <- summary(m0)$coefficients
  r <- data.frame(score = sg, n = nrow(hh), n_HPV_pos = sum(hh$y),
                  AUC = round(auc(hh[[sg]], hh$y), 3),
                  OR_per_SD_unadj = round(exp(s0[sg, "Estimate"]), 3),
                  p_unadj = s0[sg, "Pr(>|z|)"],
                  OR_per_SD_adj_prolif = NA_real_, p_adj_prolif = NA_real_)
  if (sg != "proliferation") {
    m1 <- glm(stats::as.formula(paste("y ~", sg, "+ proliferation")),
              data = hh, family = binomial)
    s1 <- summary(m1)$coefficients
    r$OR_per_SD_adj_prolif <- round(exp(s1[sg, "Estimate"]), 3)
    r$p_adj_prolif <- s1[sg, "Pr(>|z|)"]
  }
  r
}))
write_tab(ktab, OUT, "K_aim1_respecified_logistic_HNSC.csv")
print(ktab)

cmat <- round(cor(HN[, c(SIGS, "proliferation")], method = "spearman"), 3)
write_tab(as.data.frame(cmat), OUT, "K_HNSC_score_correlations.csv",
          row.names = TRUE)
print(cmat)

## ===========================================================================
## L. Viral status: is the low-E7 stratum transcriptionally HPV-inactive?
## ===========================================================================
## Per-sample HPV type and viral reads-per-million for TCGA-CESC, from
## supplementary table S9 of PLoS Pathogens 10.1371/journal.ppat.1008468
## (CC BY 4.0). Place as data/TCGA_CESC_HPV_status_ppat1008468_S9.xlsx
##
## This block was written to test the hypothesis that the low-E7 stratum is
## HPV-inactive. Read the output carefully: HPV-negative cases ARE enriched in
## the low-E7 stratum, but they do NOT explain the survival effect, and the
## score does NOT track viral load among HPV-positive tumours. The hypothesis
## is only partly supported and must not be stated as the mechanism.
vfile <- file.path(DATA_DIR, "TCGA_CESC_HPV_status_ppat1008468_S9.xlsx")
if (!file.exists(vfile)) {
  message("\n== L. SKIPPED: missing ", basename(vfile), " ==")
} else {
  need("readxl")
  message("\n== L. Viral status ==")
  hv <- as.data.frame(readxl::read_excel(vfile))
  names(hv) <- trimws(names(hv))
  hv <- hv[hv$`HPV status` != "Final type (hierarchical)", ]
  hv$PATIENT_ID <- substr(as.character(hv$Sample), 1, 12)
  hv <- hv[!duplicated(hv$PATIENT_ID), ]
  V <- merge(CE, hv[, c("PATIENT_ID", "HPV status", "HPV_rpm")],
             by = "PATIENT_ID", all.x = TRUE)
  names(V)[names(V) == "HPV status"] <- "HPV_type"
  V$hpv_neg  <- V$HPV_type == "negative"
  V$log_rpm  <- log10(V$HPV_rpm)
  V$low_E7   <- V$E7 <= quantile(V$E7, .20, na.rm = TRUE)
  message("  merged HPV calls for ", sum(!is.na(V$HPV_type)), " of ", nrow(V))

  ## L1: HPV-negative enrichment in the low-E7 stratum
  ct <- table(low_E7 = V$low_E7, hpv_neg = V$hpv_neg)
  ft <- fisher.test(ct)
  l1 <- data.frame(test = "HPV-negative enrichment in low-E7 stratum",
                   low_E7_neg = ct["TRUE", "TRUE"], low_E7_pos = ct["TRUE", "FALSE"],
                   rest_neg = ct["FALSE", "TRUE"], rest_pos = ct["FALSE", "FALSE"],
                   odds_ratio = round(unname(ft$estimate), 2), p = ft$p.value)
  write_tab(l1, OUT, "L1_HPVneg_enrichment_in_lowE7.csv"); print(l1)

  ## L2: scores by HPV status
  l2 <- do.call(rbind, lapply(c(SIGS, "proliferation"), function(s) {
    a <- V[[s]][which(V$hpv_neg)]; b <- V[[s]][which(!V$hpv_neg)]
    w <- suppressWarnings(wilcox.test(a, b))
    data.frame(score = s, n_HPV_neg = length(a), n_HPV_pos = length(b),
               median_HPV_neg = round(median(a), 3),
               median_HPV_pos = round(median(b), 3), wilcox_p = w$p.value)
  }))
  write_tab(l2, OUT, "L2_scores_by_HPV_status.csv"); print(l2)

  ## L3: does the score grade QUANTITATIVE viral load?
  l3 <- do.call(rbind, lapply(c(SIGS, "proliferation"), function(s) {
    k <- !is.na(V$HPV_rpm)
    k16 <- k & !is.na(V$HPV_type) & V$HPV_type == "HPV16"
    ca <- suppressWarnings(cor.test(V[[s]][k], V$log_rpm[k], method = "spearman"))
    c6 <- suppressWarnings(cor.test(V[[s]][k16], V$log_rpm[k16], method = "spearman"))
    data.frame(score = s, n_with_rpm = sum(k),
               rho_vs_log_rpm = round(unname(ca$estimate), 3), p = ca$p.value,
               n_HPV16 = sum(k16),
               rho_HPV16_only = round(unname(c6$estimate), 3), p_HPV16 = c6$p.value)
  }))
  write_tab(l3, OUT, "L3_score_vs_viral_load.csv"); print(l3)

  ## L4: viral load across E7 quartiles
  V$E7_q <- cut(V$E7, breaks = quantile(V$E7, probs = seq(0, 1, .25), na.rm = TRUE),
                include.lowest = TRUE, labels = c("Q1_low", "Q2", "Q3", "Q4_high"))
  l4 <- do.call(rbind, lapply(levels(V$E7_q), function(lv) {
    s <- V$HPV_rpm[which(V$E7_q == lv & !is.na(V$HPV_rpm))]
    data.frame(quartile = lv, n = length(s), median_rpm = round(median(s), 1),
               mean_rpm = round(mean(s), 1))
  }))
  write_tab(l4, OUT, "L4_viral_load_by_E7_quartile.csv"); print(l4)

  ## L5: the decisive question. Does HPV status explain the survival effect?
  vr <- list()
  vr[["ref"]]        <- cox1(V, c("E7", BASE_CE), "OS", "L5_E7_full_cohort")
  vr[["excl_neg"]]   <- cox1(V[which(!V$hpv_neg), ], c("E7", BASE_CE), "OS",
                             "L5_E7_excluding_HPV_negative")
  vr[["adj_neg"]]    <- cox1(V[!is.na(V$HPV_type), ], c("E7", "hpv_neg", BASE_CE),
                             "OS", "L5_E7_adjusted_for_HPV_negative", focus = "E7")
  vr[["neg_alone"]]  <- cox1(V[!is.na(V$HPV_type), ], c("hpv_neg", BASE_CE), "OS",
                             "L5_HPV_negative_indicator_alone",
                             focus = "hpv_negTRUE")
  vr[["rpm_alone"]]  <- cox1(V, c("log_rpm", BASE_CE), "OS", "L5_viral_load_alone")
  vr[["adj_rpm"]]    <- cox1(V, c("E7", "log_rpm", BASE_CE), "OS",
                             "L5_E7_adjusted_for_viral_load", focus = "E7")
  vr[["hpv16"]]      <- cox1(V[which(V$HPV_type == "HPV16"), ], c("E7", BASE_CE),
                             "OS", "L5_E7_HPV16_only")
  vr[["dss_excl"]]   <- cox1(V[which(!V$hpv_neg), ], c("E7", BASE_CE), "DSS",
                             "L5_E7_DSS_excluding_HPV_negative")
  l5 <- do.call(rbind, vr); rownames(l5) <- NULL
  write_tab(l5, OUT, "L5_E7_survival_vs_HPV_status.csv"); print(l5)
  rows <- c(rows, vr)
}

## ===========================================================================
## Collected Cox results and session
## ===========================================================================
allrows <- do.call(rbind, rows); rownames(allrows) <- NULL
write_tab(allrows, OUT, "ALL_cox_models.csv")
cat("\n===== collected Cox models =====\n")
print(allrows)

ensure_dir(RES_DIR, "session")
writeLines(c("## 04b_CESC_E7_sensitivity.R", paste("## run:", Sys.time()),
             paste("## survival:", as.character(utils::packageVersion("survival"))),
             "", capture.output(sessionInfo())),
           file.path(RES_DIR, "session", "sessionInfo_04b_CESC_E7.txt"))
message("\nDone. Results under ", OUT)
