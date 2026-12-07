## ============================================================================
## R/08_revision_sensitivity.R
## Targeted sensitivity analyses for final manuscript revision (non-destructive)
##
## Performs four rapid checks:
##   1. 10,000-draw Monte Carlo matched-null in TCGA-CESC OS (E7 & e7_down)
##   2. singscore weighting sensitivity (TotalScore, UpScore, DownScore,
##      and size-weighted combined E7 score) in TCGA-CESC
##   3. 30-gene shared e7_down sensitivity across TCGA-CESC & GSE44001
##      (eliminates NEAT1 / MIR503 platform coverage difference)
##   4. GSE235662 per-donor canonical marker consistency (rep1-rep4) and
##      C4 interaction precision / approximate detectable effect size
##
## Writes all outputs to results/08_revision_sensitivity/
## ============================================================================

setwd("D:/medical virology/HPV-transcriptomics/hpv-reanalysis")
PROJ <- getwd()
DATA <- file.path(PROJ, "data")
RES  <- file.path(PROJ, "results")
OUT  <- file.path(RES, "08_revision_sensitivity")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(survival)
  library(recount3)
  library(SummarizedExperiment)
})

summary_txt <- file.path(OUT, "08_sensitivity_summary.txt")
writeLines(paste("=== 08 REVISION SENSITIVITY ANALYSES ===", Sys.time()), summary_txt)

log_out <- function(...) {
  txt <- paste0(..., collapse = "")
  cat(txt, "\n")
  cat(txt, "\n", file = summary_txt, append = TRUE)
}
log_tbl <- function(df, title = NULL) {
  if (!is.null(title)) log_out("\n--- ", title, " ---")
  for (l in capture.output(print(df, row.names = FALSE))) log_out(l)
}

## ============================================================================
## Helper: Load cached TCGA-CESC expression matrix aligned to script 05b frame
## ============================================================================
log_out("\n================ LOADING CACHED TCGA-CESC EXPRESSION ================")
ce_df <- read.csv(file.path(RES, "05b_e7down", "00_analysis_frame_with_new_scores.csv"),
                  stringsAsFactors = FALSE)
ce_df$stage     <- factor(ce_df$stage)
ce_df$stage2    <- factor(ce_df$stage2)
ce_df$histology <- factor(ce_df$histology)
ce_df$RT        <- factor(ce_df$RT, levels = c("No", "Yes"))

## Load TCGA-CESC from local recount3 cache
rse_ce <- tryCatch({
  recount3::create_rse_manual(
    project      = "CESC",
    project_home = "data_sources/tcga",
    organism     = "human",
    annotation   = "gencode_v26",
    type         = "gene"
  )
}, error = function(e) {
  projs <- recount3::available_projects()
  info  <- subset(projs, project == "CESC" & file_source == "tcga")
  recount3::create_rse(info[1, , drop = FALSE])
})

## Transform to read counts, match primary tumours to ce_df$PATIENT_ID
counts_ce <- recount3::transform_counts(rse_ce)
cd_ce     <- as.data.frame(SummarizedExperiment::colData(rse_ce))
rd_ce     <- as.data.frame(SummarizedExperiment::rowData(rse_ce))

## Identify TCGA barcode column
bc_col <- intersect(c("tcga.tcga_barcode", "tcga_barcode", "external_id"), colnames(cd_ce))[1]
barcodes <- if (!is.na(bc_col)) as.character(cd_ce[[bc_col]]) else colnames(counts_ce)
pat_id   <- substr(barcodes, 1, 12)
samp_type <- substr(barcodes, 14, 15)

## Keep primary tumours ("01") matching ce_df$PATIENT_ID; deduplicate by highest lib size
keep_s <- which(pat_id %in% ce_df$PATIENT_ID & samp_type == "01")
if (length(unique(pat_id[keep_s])) < nrow(ce_df)) {
  keep_s <- which(pat_id %in% ce_df$PATIENT_ID)
}
libs <- colSums(counts_ce[, keep_s, drop = FALSE])
ord_s <- order(libs, decreasing = TRUE)
keep_s <- keep_s[ord_s]
pat_k  <- pat_id[keep_s]
dedup_s <- !duplicated(pat_k)
keep_s  <- keep_s[dedup_s]
pat_k   <- pat_k[dedup_s]

## Align sample order exactly to ce_df$PATIENT_ID
m_idx <- match(ce_df$PATIENT_ID, pat_k)
stopifnot(!any(is.na(m_idx)))
counts_ce <- counts_ce[, keep_s[m_idx], drop = FALSE]
colnames(counts_ce) <- ce_df$PATIENT_ID

## Filter (CPM > 1 in >= 10% of samples), log-CPM, and map to unique HGNC symbols
dge_ce <- DGEList(counts = counts_ce)
dge_ce <- calcNormFactors(dge_ce)
cpm_ce <- cpm(dge_ce)
keep_g <- rowSums(cpm_ce > 1) >= ceiling(0.10 * ncol(cpm_ce))
E_ce   <- cpm(dge_ce[keep_g, , keep.lib.sizes = FALSE], log = TRUE, prior.count = 1)

sym_col <- intersect(c("gene_name", "symbol", "SYMBOL"), colnames(rd_ce))[1]
syms_ce <- as.character(rd_ce[[sym_col]][keep_g])
ok_sym  <- !is.na(syms_ce) & syms_ce != ""
means_ce <- rowMeans(E_ce[ok_sym, , drop = FALSE])
ord_g    <- order(means_ce, decreasing = TRUE)
idx_g    <- which(ok_sym)[ord_g]
sym_o    <- syms_ce[idx_g]
dedup_g  <- !duplicated(sym_o)
EX_ce    <- E_ce[idx_g[dedup_g], , drop = FALSE]
rownames(EX_ce) <- sym_o[dedup_g]
log_out(sprintf("Loaded TCGA-CESC expression matrix: %d genes x %d patients", nrow(EX_ce), ncol(EX_ce)))

## Precompute column-wise ranks ONCE (1 = lowest, G = highest)
G_ce  <- nrow(EX_ce)
RK_ce <- apply(EX_ce, 2, rank, ties.method = "average")
rownames(RK_ce) <- rownames(EX_ce)

## Exact fast singscore formulas (vectorised on rank matrix)
fast_sing_up <- function(rk, idx) {
  n <- length(idx)
  (colMeans(rk[idx, , drop = FALSE]) - (n + 1) / 2) / (nrow(rk) - n) - 0.5
}
fast_sing_dn <- function(rk, idx) {
  n <- length(idx)
  G <- nrow(rk)
  (colMeans((G + 1) - rk[idx, , drop = FALSE]) - (n + 1) / 2) / (G - n) - 0.5
}

## Retrieve frozen E7_UP and E7_DOWN from script 05
memb    <- read.csv(file.path(RES, "05_mechanism", "aimB_subarms", "arm_gene_membership.csv"),
                    stringsAsFactors = FALSE)
E7_DOWN <- unique(memb$gene[memb$arm == "e7_down"])
E7_UP   <- unique(memb$gene[memb$arm != "e7_down"])

up_idx_ce <- match(intersect(E7_UP, rownames(EX_ce)), rownames(EX_ce))
dn_idx_ce <- match(intersect(E7_DOWN, rownames(EX_ce)), rownames(EX_ce))

up_raw <- fast_sing_up(RK_ce, up_idx_ce)
dn_raw <- fast_sing_dn(RK_ce, dn_idx_ce)
tot_raw <- up_raw + dn_raw

## Self-verification against frozen script 04/05b scores
cor_parent <- cor(as.numeric(scale(tot_raw)), ce_df$E7_parent)
cor_e7dn   <- cor(as.numeric(scale(dn_raw)),  ce_df$e7_down)
log_out(sprintf("Verification vs frozen scores: r(E7_parent) = %.5f, r(e7_down) = %.5f",
                cor_parent, cor_e7dn))
stopifnot(cor_parent > 0.99, cor_e7dn > 0.99)

## ============================================================================
## 1. 10,000-DRAW MONTE CARLO MATCHED-NULL FOR TCGA-CESC OS
## ============================================================================
log_out("\n================ 1. 10,000-DRAW MONTE CARLO MATCHED-NULL ================")
N_MC <- 10000L
set.seed(42)

## Build 10x10 (mean-expression decile x proliferation-correlation decile) grid
expr_mean <- rowMeans(EX_ce)
prol_cor  <- apply(EX_ce, 1, function(x) suppressWarnings(cor(x, ce_df$proliferation, method = "spearman")))
prol_cor[is.na(prol_cor)] <- 0
b_expr <- cut(expr_mean, breaks = quantile(expr_mean, probs = seq(0, 1, 0.1), na.rm = TRUE),
              include.lowest = TRUE, labels = FALSE)
b_prol <- cut(prol_cor,  breaks = quantile(prol_cor,  probs = seq(0, 1, 0.1), na.rm = TRUE),
              include.lowest = TRUE, labels = FALSE)
bin_id <- paste0(b_expr, "_", b_prol)
names(bin_id) <- rownames(EX_ce)

## Fast Cox Wald z extractor using survival::coxph.fit (exact match to coxph, ~15x faster)
prep_cox_fast <- function(df, covars, time_col = "OS_time", event_col = "OS_event") {
  cols <- unique(c(time_col, event_col, covars))
  ok   <- complete.cases(df[, cols, drop = FALSE])
  sub  <- df[ok, , drop = FALSE]
  y    <- Surv(sub[[time_col]], sub[[event_col]])
  Xcov <- model.matrix(as.formula(paste("~", paste(covars, collapse = " + "))), data = sub)[, -1, drop = FALSE]
  list(ok = ok, y = y, Xcov = Xcov, n = nrow(sub), events = sum(sub[[event_col]] == 1))
}

cox_z_fast <- function(score_full, prep) {
  x <- as.numeric(scale(score_full[prep$ok]))
  X <- cbind(sc = x, prep$Xcov)
  fit <- tryCatch(
    suppressWarnings(coxph.fit(X, prep$y, strata = NULL, offset = NULL,
                               init = NULL, control = coxph.control(),
                               weights = rep(1, prep$n), method = "efron", rownames = NULL)),
    error = function(e) NULL
  )
  if (is.null(fit) || is.na(fit$coefficients[1]) || is.na(fit$var[1, 1]) || fit$var[1, 1] <= 0)
    return(NA_real_)
  unname(fit$coefficients[1] / sqrt(fit$var[1, 1]))
}

run_mc_null <- function(up_idx, dn_idx, prep, label, n_draws = N_MC) {
  excl <- c(up_idx, dn_idx)
  avail <- setdiff(seq_len(G_ce), excl)
  pool_by_bin <- split(avail, bin_id[avail])

  up_tab <- if (length(up_idx)) table(bin_id[up_idx]) else integer(0)
  dn_tab <- if (length(dn_idx)) table(bin_id[dn_idx]) else integer(0)

  ## Real statistic
  real_sc <- if (length(up_idx) && length(dn_idx)) {
    fast_sing_up(RK_ce, up_idx) + fast_sing_dn(RK_ce, dn_idx)
  } else if (length(dn_idx)) {
    fast_sing_dn(RK_ce, dn_idx)
  } else {
    fast_sing_up(RK_ce, up_idx)
  }
  real_z <- cox_z_fast(real_sc, prep)

  draw_from_tab <- function(tab) {
    if (!length(tab)) return(integer(0))
    unlist(lapply(names(tab), function(bn) {
      p <- pool_by_bin[[bn]]
      k <- as.integer(tab[[bn]])
      sample(p, k, replace = length(p) < k)
    }), use.names = FALSE)
  }

  null_z <- numeric(n_draws)
  for (i in seq_len(n_draws)) {
    ru <- draw_from_tab(up_tab)
    rd <- draw_from_tab(dn_tab)
    sc_i <- if (length(ru) && length(rd)) {
      fast_sing_up(RK_ce, ru) + fast_sing_dn(RK_ce, rd)
    } else if (length(rd)) {
      fast_sing_dn(RK_ce, rd)
    } else {
      fast_sing_up(RK_ce, ru)
    }
    null_z[i] <- cox_z_fast(sc_i, prep)
    if (i %% 2500L == 0L) message(sprintf("  [%s] %d / %d draws completed", label, i, n_draws))
  }
  valid <- null_z[!is.na(null_z)]
  r_ext <- sum(abs(valid) >= abs(real_z))
  data.frame(
    analysis      = label,
    n_patients    = prep$n,
    events        = prep$events,
    observed_z    = round(real_z, 4),
    n_draws_valid = length(valid),
    null_mean     = round(mean(valid), 4),
    null_sd       = round(sd(valid), 4),
    n_more_extreme = r_ext,
    mc_empirical_p = signif((r_ext + 1) / (length(valid) + 1), 4),
    stringsAsFactors = FALSE
  )
}

prep_base4  <- prep_cox_fast(ce_df, c("age", "stage", "histology"))
prep_bin2   <- prep_cox_fast(ce_df, c("age", "stage2", "histology"))
ce_rt_yes   <- ce_df[which(ce_df$RT == "Yes"), ]
## For irradiated arm, build index aligned to ce_df rows
prep_rtyes  <- prep_cox_fast(ce_df, c("age", "stage2", "histology"))
prep_rtyes$ok <- prep_rtyes$ok & !is.na(ce_df$RT) & ce_df$RT == "Yes"
sub_rt <- ce_df[prep_rtyes$ok, , drop = FALSE]
prep_rtyes$y    <- Surv(sub_rt$OS_time, sub_rt$OS_event)
prep_rtyes$Xcov <- model.matrix(~ age + stage2 + histology, data = sub_rt)[, -1, drop = FALSE]
prep_rtyes$n    <- nrow(sub_rt)
prep_rtyes$events <- sum(sub_rt$OS_event == 1)

mc_res <- rbind(
  run_mc_null(up_idx_ce, dn_idx_ce, prep_base4, "CESC_OS_E7_base4_stage",  N_MC),
  run_mc_null(up_idx_ce, dn_idx_ce, prep_rtyes, "CESC_OS_E7_irradiated",   N_MC),
  run_mc_null(integer(0), dn_idx_ce, prep_bin2, "CESC_OS_e7down_all",      N_MC)
)
write.csv(mc_res, file.path(OUT, "01_TCGA_CESC_matched_null_10k.csv"), row.names = FALSE)
log_tbl(mc_res, "1. 10,000-draw Monte Carlo matched-null results (TCGA-CESC OS)")

## ============================================================================
## 2. SINGSCORE WEIGHTING SENSITIVITY IN TCGA-CESC
## ============================================================================
log_out("\n================ 2. SINGSCORE WEIGHTING SENSITIVITY ================")
n_u <- length(up_idx_ce)
n_d <- length(dn_idx_ce)
## Size-weighted score: weights UpScore and DownScore proportionally to gene counts
w_raw <- (n_u * up_raw + n_d * dn_raw) / (n_u + n_d)
## Pooled mean-rank score across all 353 genes (up ranks + sign-flipped down ranks)
rk_dn_rev <- (G_ce + 1) - RK_ce[dn_idx_ce, , drop = FALSE]
pooled_raw <- colMeans(rbind(RK_ce[up_idx_ce, , drop = FALSE], rk_dn_rev))

ce_df$E7_unweighted_singscore <- as.numeric(scale(tot_raw))
ce_df$E7_UpScore_only         <- as.numeric(scale(up_raw))
ce_df$E7_DownScore_only       <- as.numeric(scale(dn_raw))
ce_df$E7_size_weighted        <- as.numeric(scale(w_raw))
ce_df$E7_pooled_mean_rank     <- as.numeric(scale(pooled_raw))

fit_one_cox <- function(df, var, covars, label, stratum) {
  f <- as.formula(paste("Surv(OS_time, OS_event) ~", paste(c(var, covars), collapse = " + ")))
  m <- coxph(f, data = df)
  s <- summary(m)
  cf <- s$coefficients[1, ]
  ci <- s$conf.int[1, ]
  data.frame(
    stratum = stratum,
    scoring_method = label,
    n_genes_up = ifelse(grepl("DownScore", label), 0L, n_u),
    n_genes_down = ifelse(grepl("UpScore", label), 0L, n_d),
    n = m$n, events = m$nevent,
    HR = round(ci["exp(coef)"], 3),
    CI_low = round(ci["lower .95"], 3),
    CI_high = round(ci["upper .95"], 3),
    z = round(cf["z"], 3),
    p = signif(cf["Pr(>|z|)"], 3),
    stringsAsFactors = FALSE
  )
}

score_vars <- c("E7_unweighted_singscore", "E7_UpScore_only", "E7_DownScore_only",
                "E7_size_weighted", "E7_pooled_mean_rank")
wt_res <- rbind(
  do.call(rbind, lapply(score_vars, function(v)
    fit_one_cox(ce_df, v, c("age", "stage", "histology"), v, "All_patients_base4"))),
  do.call(rbind, lapply(score_vars, function(v)
    fit_one_cox(ce_df[which(ce_df$RT == "Yes"), ], v, c("age", "stage2", "histology"), v, "Irradiated_binary_stage")))
)
write.csv(wt_res, file.path(OUT, "02_CESC_singscore_weighting_sensitivity.csv"), row.names = FALSE)
log_tbl(wt_res, "2. singscore weighting sensitivity (TCGA-CESC OS)")

## ============================================================================
## 3. 30-GENE SHARED e7_down SENSITIVITY (TCGA-CESC vs GSE44001)
## ============================================================================
log_out("\n================ 3. 30-GENE SHARED e7_down SENSITIVITY ================")
## Load GSE44001 expression matrix & GPL14951 annotation (same logic as 05c)
cl44 <- read.csv(file.path(RES, "05c_GSE44001", "05_clinical_with_scores.csv"),
                 stringsAsFactors = FALSE)
mfile44 <- file.path(DATA, "GSE44001_series_matrix.txt.gz")
L44     <- readLines(gzfile(mfile44), warn = FALSE)
tb_beg  <- grep("^!series_matrix_table_begin", L44)[1]
tb_end  <- grep("^!series_matrix_table_end",   L44)[1]
X44_df  <- read.delim(textConnection(L44[(tb_beg + 1):(tb_end - 1)]),
                      check.names = FALSE, stringsAsFactors = FALSE)
rownames(X44_df) <- X44_df[[1]]
X44_mat <- as.matrix(X44_df[, cl44$gsm, drop = FALSE])
storage.mode(X44_mat) <- "numeric"

## GPL14951 probe -> symbol mapping
AL44   <- readLines(file.path(DATA, "GPL14951_annotation.txt"), warn = FALSE)
hstart <- grep("^ID\t", AL44)[1]
ah44   <- strsplit(AL44[hstart], "\t")[[1]]
sym_i  <- which(ah44 %in% c("Symbol", "SYMBOL", "ILMN_Gene"))[1]
body44 <- AL44[(hstart + 1):length(AL44)]
body44 <- body44[startsWith(body44, "ILMN_")]
sp44   <- strsplit(body44, "\t", fixed = TRUE)
pr_id  <- vapply(sp44, function(x) x[1], character(1))
pr_sym <- vapply(sp44, function(x) if (length(x) >= sym_i) x[sym_i] else "", character(1))
map44  <- setNames(pr_sym, pr_id)

sy44   <- unname(map44[rownames(X44_mat)])
ok44   <- !is.na(sy44) & sy44 != ""
mn44   <- rowMeans(X44_mat[ok44, , drop = FALSE], na.rm = TRUE)
ord44  <- order(mn44, decreasing = TRUE)
ik44   <- which(ok44)[ord44]
so44   <- sy44[ik44]
dd44   <- !duplicated(so44)
EX_44  <- X44_mat[ik44[dd44], , drop = FALSE]
rownames(EX_44) <- so44[dd44]
RK_44  <- apply(EX_44, 2, rank, ties.method = "average")
rownames(RK_44) <- rownames(EX_44)

## Verify GSE44001 e7_down score reproduction
dn31_44_idx <- match(intersect(E7_DOWN, rownames(EX_44)), rownames(EX_44))
rebuilt_44  <- as.numeric(scale(-colMeans(RK_44[dn31_44_idx, , drop = FALSE])))
cor_44 <- cor(rebuilt_44, cl44$e7_down)
log_out(sprintf("GSE44001 verification: %d genes x %d patients; r(e7_down) = %.5f",
                nrow(EX_44), ncol(EX_44), cor_44))
stopifnot(cor_44 > 0.99)

## Exact 30-gene intersection present in BOTH TCGA-CESC and GSE44001
genes_cesc31 <- sort(intersect(E7_DOWN, rownames(EX_ce)))
genes_44001  <- sort(intersect(E7_DOWN, rownames(EX_44)))
shared30     <- sort(intersect(genes_cesc31, genes_44001))
log_out(sprintf("e7_down coverage: CESC = %d, GSE44001 = %d, Shared = %d",
                length(genes_cesc31), length(genes_44001), length(shared30)))
log_out("  Only in CESC:     ", paste(setdiff(genes_cesc31, shared30), collapse = ", "))
log_out("  Only in GSE44001: ", paste(setdiff(genes_44001, shared30), collapse = ", "))

## Score shared 30 genes in both cohorts
ce_df$e7_down_shared30 <- as.numeric(scale(-colMeans(RK_ce[match(shared30, rownames(RK_ce)), , drop = FALSE])))
cl44$e7_down_shared30  <- as.numeric(scale(-colMeans(RK_44[match(shared30, rownames(RK_44)), , drop = FALSE])))
log_out(sprintf("Correlation 30-gene vs 31-gene: CESC r = %.5f, GSE44001 r = %.5f",
                cor(ce_df$e7_down_shared30, ce_df$e7_down),
                cor(cl44$e7_down_shared30,  cl44$e7_down)))

cox_extract <- function(m, cohort, label) {
  s <- summary(m)
  cf <- s$coefficients[1, ]; ci <- s$conf.int[1, ]
  data.frame(
    cohort = cohort, analysis = label, n = m$n, events = m$nevent,
    HR = round(ci["exp(coef)"], 3), CI_low = round(ci["lower .95"], 3),
    CI_high = round(ci["upper .95"], 3), logHR = cf["coef"], SE = cf["se(coef)"],
    z = round(cf["z"], 3), p = signif(cf["Pr(>|z|)"], 3),
    stringsAsFactors = FALSE
  )
}

sh30_tab <- rbind(
  cox_extract(coxph(Surv(OS_time, OS_event) ~ e7_down_shared30 + age + stage2 + histology, data = ce_df),
              "TCGA-CESC", "OS_all_shared30"),
  cox_extract(coxph(Surv(OS_time, OS_event) ~ e7_down_shared30 + age + stage2 + histology,
                    data = ce_df[which(ce_df$RT == "Yes"), ]),
              "TCGA-CESC", "OS_irradiated_shared30"),
  cox_extract(coxph(Surv(OS_time, OS_event) ~ e7_down_shared30 + age + stage2 + histology,
                    data = ce_df[which(ce_df$RT == "No"), ]),
              "TCGA-CESC", "OS_not_irradiated_shared30"),
  cox_extract(coxph(Surv(dfs_time, dfs_event) ~ e7_down_shared30 + stage_grp + diameter, data = cl44),
              "GSE44001",  "DFS_adjusted_shared30"),
  cox_extract(coxph(Surv(dfs_time, dfs_event) ~ e7_down_shared30, data = cl44),
              "GSE44001",  "DFS_unadjusted_shared30")
)

## Wald heterogeneity on shared 30-gene scores
ext30 <- sh30_tab[sh30_tab$analysis == "DFS_adjusted_shared30", ]
het30 <- do.call(rbind, lapply(c("OS_all_shared30", "OS_irradiated_shared30", "OS_not_irradiated_shared30"), function(nm) {
  r <- sh30_tab[sh30_tab$analysis == nm, ]
  se_d <- sqrt(r$SE^2 + ext30$SE^2)
  z_h  <- (ext30$logHR - r$logHR) / se_d
  data.frame(
    cesc_stratum = nm, cesc_HR = r$HR, gse44001_HR = ext30$HR,
    het_z = round(z_h, 3), het_p = signif(2 * pnorm(-abs(z_h)), 3),
    stringsAsFactors = FALSE
  )
}))
write.csv(sh30_tab[, c("cohort", "analysis", "n", "events", "HR", "CI_low", "CI_high", "z", "p")],
          file.path(OUT, "03a_shared30_e7down_cox.csv"), row.names = FALSE)
write.csv(het30, file.path(OUT, "03b_shared30_heterogeneity.csv"), row.names = FALSE)
log_tbl(sh30_tab[, c("cohort", "analysis", "n", "events", "HR", "CI_low", "CI_high", "z", "p")],
        "3a. Shared 30-gene e7_down Cox models")
log_tbl(het30, "3b. Shared 30-gene heterogeneity (GSE44001 vs TCGA-CESC)")

## ============================================================================
## 4. GSE235662: PER-DONOR CANONICAL MARKERS & C4 INTERACTION PRECISION/POWER
## ============================================================================
log_out("\n================ 4. GSE235662 DONOR CONSISTENCY & C4 POWER ================")
core_rds <- readRDS(file.path(RES, "01_core", "GSE235662_core_objects.rds"))
v235     <- core_rds$v
meta235  <- core_rds$meta
des235   <- core_rds$design
mp235    <- core_rds$mapping
sym235   <- if (!is.null(mp235$symbol)) mp235$symbol else mp235$symbols

E_sym235 <- v235$E[mp235$index, , drop = FALSE]
rownames(E_sym235) <- sym235

key_mk <- c("MDM2", "NOTCH1", "CDKN1A", "BTG2", "FAS",
            "E2F1", "RBL1", "MCM2", "CCNE1", "CDK2")
donors <- c("rep1", "rep2", "rep3", "rep4")

donor_tab <- do.call(rbind, lapply(key_mk, function(g) {
  if (!g %in% rownames(E_sym235)) return(NULL)
  e6_d <- sapply(donors, function(dn) {
    s_t <- meta235$sample[meta235$group == "E6"    & meta235$donor == dn]
    s_c <- meta235$sample[meta235$group == "pLXSN" & meta235$donor == dn]
    E_sym235[g, s_t] - E_sym235[g, s_c]
  })
  e7_d <- sapply(donors, function(dn) {
    s_t <- meta235$sample[meta235$group == "E7"    & meta235$donor == dn]
    s_c <- meta235$sample[meta235$group == "pLXSN" & meta235$donor == dn]
    E_sym235[g, s_t] - E_sym235[g, s_c]
  })
  data.frame(
    gene = g,
    E6_rep1 = round(e6_d[1], 2), E6_rep2 = round(e6_d[2], 2),
    E6_rep3 = round(e6_d[3], 2), E6_rep4 = round(e6_d[4], 2),
    E7_rep1 = round(e7_d[1], 2), E7_rep2 = round(e7_d[2], 2),
    E7_rep3 = round(e7_d[3], 2), E7_rep4 = round(e7_d[4], 2),
    stringsAsFactors = FALSE
  )
}))
write.csv(donor_tab, file.path(OUT, "04a_GSE235662_per_donor_canonical_logFC.csv"), row.names = FALSE)
log_tbl(donor_tab, "4a. Per-donor paired logFC (E6-pLXSN and E7-pLXSN) for canonical markers")

## C4 interaction standard error, 95% CI width, and approximate 80% power MDE vs C1/C2
cm_235 <- makeContrasts(
  C1_E6_vs_pLXSN   = E6 - pLXSN,
  C2_E7_vs_pLXSN   = E7 - pLXSN,
  C4_synergy       = E6E7 - E6 - E7 + pLXSN,
  C5_E6E7_vs_pLXSN = E6E7 - pLXSN,
  levels = des235
)
efit235 <- eBayes(contrasts.fit(lmFit(v235, des235), cm_235))
df_tot  <- median(efit235$df.total)
t_crit  <- qt(0.975, df = df_tot)
## Approximate 80% power minimum detectable |logFC| at nominal alpha = 0.05 and genome-wide alpha = 1e-4
z_nom   <- qt(0.975, df = df_tot) + qt(0.80, df = df_tot)
z_gw    <- qt(1 - 1e-4 / 2, df = df_tot) + qt(0.80, df = df_tot)

se_mat <- sqrt(efit235$s2.post) * efit235$stdev.unscaled
c4_pow <- do.call(rbind, lapply(colnames(cm_235), function(cn) {
  se <- se_mat[, cn]
  med_se <- median(se)
  data.frame(
    contrast = cn,
    df_total_median = round(df_tot, 1),
    median_SE_logFC = round(med_se, 3),
    IQR_SE_logFC    = sprintf("%.3f-%.3f", quantile(se, 0.25), quantile(se, 0.75)),
    median_95CI_halfwidth = round(t_crit * med_se, 3),
    MDE80_nominal_p05_logFC = round(z_nom * med_se, 3),
    MDE80_genomewide_1e4_logFC = round(z_gw * med_se, 3),
    stringsAsFactors = FALSE
  )
}))
write.csv(c4_pow, file.path(OUT, "04b_GSE235662_contrast_SE_and_power.csv"), row.names = FALSE)
log_tbl(c4_pow, "4b. GSE235662 moderated SE, 95% CI half-width, and 80%-power MDE across contrasts")

writeLines(capture.output(sessionInfo()), file.path(RES, "session", "sessionInfo_08_revision_sensitivity.txt"))
log_out("\nDone! Summary written to: ", summary_txt)
