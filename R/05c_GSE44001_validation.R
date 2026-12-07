## ---------------------------------------------------------------------------
## 05c_GSE44001_validation.R
##
## Pre-specified external test of the TCGA-CESC e7_down association, and its
## failure. This is the exploratory figure's second panel.
##
## GSE44001: 300 early cervical cancers (FIGO IA2 to IIA) treated by radical
## hysterectomy with or without adjuvant therapy, with disease-free survival.
## Illumina HumanHT-12 WG-DASL v4 (GPL14951).
##
## The prediction from TCGA-CESC was HR < 1 for e7_down and for the 20-gene
## "other" block. It does not hold. The point estimate is above 1, and the
## result is formally incompatible with the CESC estimate rather than merely
## underpowered: with 38 events, power to detect HR 0.653 was about 75% and
## to detect the irradiated-arm HR 0.511 about 99%, and the CESC point
## estimate falls below this cohort's confidence interval.
##
## The one reading that reconciles them is that GSE44001 is a surgical cohort
## and the CESC association was radiation-specific; this cohort's estimate
## matches the CESC NON-irradiated stratum almost exactly. That is reported
## here because it is true, but it is a post-hoc reconciliation in a cohort
## with no treatment field, so it cannot test the conditional claim. Section 4
## computes the heterogeneity statistics that make both points quantitative.
##
## Inputs cached into data/ on first run:
##   GSE44001_series_matrix.txt.gz
##   GPL14951_annotation.txt       (via the accession viewer, ~60 MB; the
##                                  full platform SOFT family file is 2.4 GB
##                                  and must not be used)
## Also reads the frozen e7_down estimates from script 05b.
##
## Output: results/05c_GSE44001/
## ---------------------------------------------------------------------------

if (!exists("PROJ")) PROJ <- getwd()
source(file.path(PROJ, "R", "00_common.R"))
need(c("survival"))
suppressPackageStartupMessages(library(survival))

OUT <- ensure_dir(RES_DIR, "05c_GSE44001")
options(timeout = max(1200, getOption("timeout")))

fetch_cached <- function(url, dest) {
  p <- file.path(DATA_DIR, dest)
  if (!file.exists(p)) {
    message("  downloading ", dest, " (this one is large)")
    utils::download.file(url, p, mode = "wb", quiet = TRUE)
  }
  p
}

## ===========================================================================
## 1. Clinical, from the series matrix header
## ===========================================================================
message("\n== 1. Load GSE44001 ==")
mfile <- fetch_cached(paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/",
  "GSE44nnn/GSE44001/matrix/GSE44001_series_matrix.txt.gz"),
  "GSE44001_series_matrix.txt.gz")

L <- readLines(gzfile(mfile), warn = FALSE)
tab_start <- grep("^!series_matrix_table_begin", L)
hdr <- L[seq_len(tab_start - 1)]
spl <- function(line) {
  x <- strsplit(line, "\t")[[1]][-1]
  gsub('^"|"$', "", x)
}
gsm <- spl(grep("^!Sample_geo_accession", hdr, value = TRUE)[1])
char_lines <- grep("^!Sample_characteristics_ch1", hdr, value = TRUE)
chars <- lapply(char_lines, function(l) {
  v <- spl(l)
  key <- trimws(sub(":.*$", "", v[1]))
  list(key = key, val = trimws(sub("^[^:]*:\\s*", "", v)))
})
getc <- function(pat) {
  i <- which(vapply(chars, function(c) grepl(pat, c$key, ignore.case = TRUE),
                    logical(1)))[1]
  if (is.na(i)) stop("clinical field not found: ", pat)
  chars[[i]]$val
}
cl <- data.frame(
  gsm        = gsm,
  stage      = getc("^Stage$"),
  diameter   = suppressWarnings(as.numeric(getc("largest diameter"))),
  dfs_time   = suppressWarnings(as.numeric(getc("disease_free_survival"))),
  dfs_event  = suppressWarnings(as.numeric(getc("status_of_dfs"))),
  stringsAsFactors = FALSE)
## IB1 dominates; collapse to IB versus IIA-and-above for an identifiable term
cl$stage_grp <- factor(ifelse(grepl("^IB", cl$stage), "IB", "other"),
                       levels = c("IB", "other"))
write_tab(cl, OUT, "01_clinical.csv")
message("  n = ", nrow(cl), ", DFS events = ", sum(cl$dfs_event == 1),
        ", median follow-up = ", round(median(cl$dfs_time, na.rm = TRUE), 1),
        " months")
print(table(cl$stage))

## ===========================================================================
## 2. Expression and probe annotation
## ===========================================================================
message("\n== 2. Expression ==")
X <- read.delim(gzfile(mfile), skip = tab_start - 1, comment.char = "!",
                row.names = 1, check.names = FALSE)
X <- as.matrix(X[, intersect(colnames(X), cl$gsm), drop = FALSE])
X <- X[, cl$gsm, drop = FALSE]
message("  matrix: ", nrow(X), " probes x ", ncol(X), " samples")

## The GPL annot.gz is a 404 for this platform and the SOFT family file is
## 2.4 GB because it embeds every sample. The accession viewer returns the
## platform table alone, which is what we want.
afile <- fetch_cached(paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi",
  "?acc=GPL14951&targ=self&form=text&view=data"), "GPL14951_annotation.txt")
AL <- readLines(afile, warn = FALSE)
hstart <- grep("^ID\t", AL)[1]
ah <- strsplit(AL[hstart], "\t")[[1]]
sym_i <- match("Symbol", ah)
if (is.na(sym_i)) stop("no Symbol column in the GPL14951 table")
body <- AL[(hstart + 1):length(AL)]
body <- body[startsWith(body, "ILMN_")]
pp <- strsplit(body, "\t", fixed = TRUE)
p2s <- data.frame(
  probe = vapply(pp, `[`, character(1), 1),
  symbol = vapply(pp, function(x)
    if (length(x) >= sym_i) x[sym_i] else NA_character_, character(1)),
  stringsAsFactors = FALSE)
p2s <- p2s[!is.na(p2s$symbol) & nzchar(p2s$symbol), ]
message("  probes with a symbol: ", nrow(p2s))

sy <- p2s$symbol[match(rownames(X), p2s$probe)]
ok <- !is.na(sy)
X <- X[ok, , drop = FALSE]; sy <- sy[ok]
o <- order(sy, -rowMeans(X)); fi <- o[!duplicated(sy[o])]
X <- X[fi, , drop = FALSE]; rownames(X) <- sy[fi]
message("  collapsed to ", nrow(X), " genes")

## ===========================================================================
## 3. Scores and the Cox models
## ===========================================================================
message("\n== 3. Scores ==")
memb <- read.csv(file.path(RES_DIR, "05_mechanism", "aimB_subarms",
                           "arm_gene_membership.csv"), stringsAsFactors = FALSE)
E7_DOWN <- unique(memb$gene[memb$arm == "e7_down"])
E7_UP   <- unique(memb$gene[memb$arm != "e7_down"])
ECM_CORE <- c("COL1A2", "COL3A1", "COL6A3", "TNC", "HSPG2", "CCDC80", "PDGFRB")
PCDH <- grep("^PCDH", E7_DOWN, value = TRUE)
SETS <- list(
  e7_down      = list(g = E7_DOWN, flip = TRUE),
  ECM_core     = list(g = intersect(ECM_CORE, E7_DOWN), flip = TRUE),
  PCDH_cluster = list(g = PCDH, flip = TRUE),
  other        = list(g = setdiff(E7_DOWN, c(ECM_CORE, PCDH)), flip = TRUE),
  E7_up        = list(g = E7_UP, flip = FALSE))

RK <- apply(X, 2, rank)          # rank genes within each sample
mean_rank_score <- function(genes, flip) {
  g <- intersect(genes, rownames(RK))
  if (length(g) < 3) return(NULL)
  v <- colMeans(RK[g, , drop = FALSE]); if (flip) v <- -v
  list(score = as.numeric(scale(v)), n = length(g), genes = g)
}
cov_rows <- list()
for (nm in names(SETS)) {
  r <- mean_rank_score(SETS[[nm]]$g, SETS[[nm]]$flip)
  if (is.null(r)) { warning("unscoreable on this platform: ", nm); next }
  cl[[nm]] <- r$score
  cov_rows[[nm]] <- data.frame(score = nm, n_defined = length(SETS[[nm]]$g),
    n_on_platform = r$n,
    missing = paste(sort(setdiff(SETS[[nm]]$g, r$genes))[1:min(10,
      length(setdiff(SETS[[nm]]$g, r$genes)))], collapse = ", "))
}
covt <- do.call(rbind, cov_rows); rownames(covt) <- NULL
write_tab(covt, OUT, "02_platform_coverage.csv")
print(covt[, c("score", "n_defined", "n_on_platform")])

cox1 <- function(d, focus, covars, label) {
  dd <- d[!is.na(d$dfs_time) & d$dfs_time > 0 & !is.na(d$dfs_event), ]
  vars <- intersect(c(focus, covars), names(dd))
  dd <- dd[stats::complete.cases(dd[, c("dfs_time", "dfs_event", vars)]), ]
  f <- stats::as.formula(paste("Surv(dfs_time, dfs_event) ~",
                               paste(vars, collapse = " + ")))
  m <- coxph(f, data = droplevels(dd)); s <- summary(m)
  data.frame(analysis = label, model = paste(vars, collapse = " + "),
             n = m$n, events = m$nevent,
             HR = round(s$coefficients[focus, "exp(coef)"], 3),
             CI_low = round(s$conf.int[focus, "lower .95"], 3),
             CI_high = round(s$conf.int[focus, "upper .95"], 3),
             z = round(s$coefficients[focus, "z"], 3),
             p = s$coefficients[focus, "Pr(>|z|)"], stringsAsFactors = FALSE)
}
scs <- intersect(names(SETS), names(cl))
V <- rbind(
  do.call(rbind, lapply(scs, function(s)
    cox1(cl, s, c("stage_grp", "diameter"), paste0("V_", s, "_adjusted")))),
  do.call(rbind, lapply(scs, function(s)
    cox1(cl, s, character(0), paste0("V_", s, "_unadjusted")))))
rownames(V) <- NULL
write_tab(V, OUT, "03_validation_cox.csv")
print(V)
cat("\nPrediction from TCGA-CESC was HR < 1 for e7_down and for 'other'.\n")

## ===========================================================================
## 4. Is this a failed replication, or an underpowered one?
## ===========================================================================
message("\n== 4. Heterogeneity and power ==")
bf <- file.path(RES_DIR, "05b_e7down", "03_block_cox_models.csv")
if (!file.exists(bf)) stop("Missing ", bf, " (run 05b first)")
B <- read.csv(bf, stringsAsFactors = FALSE)
pull <- function(lab) {
  r <- B[B$analysis == lab & B$endpoint == "OS", ][1, ]
  if (is.na(r$HR)) return(NULL)
  list(label = lab, b = log(r$HR), se = abs(log(r$HR) / r$z))
}
cesc <- Filter(Negate(is.null), list(
  pull("BLK_e7_down_all_patients"),
  pull("BLK_e7_down_irradiated"),
  pull("BLK_e7_down_NOT_irradiated")))
ext <- V[V$analysis == "V_e7_down_adjusted", ]
b2 <- log(ext$HR); se2 <- abs(b2 / ext$z)

het <- do.call(rbind, lapply(cesc, function(x) {
  d <- b2 - x$b; sd <- sqrt(x$se^2 + se2^2); z <- d / sd
  data.frame(cesc_stratum = x$label,
             cesc_HR = round(exp(x$b), 3), cesc_logHR_SE = round(x$se, 3),
             gse44001_HR = round(exp(b2), 3), gse44001_logHR_SE = round(se2, 3),
             het_z = round(z, 3), het_p = 2 * stats::pnorm(-abs(z)),
             stringsAsFactors = FALSE)
}))
write_tab(het, OUT, "04_heterogeneity_vs_CESC.csv")
print(het)

## power, using the standard approximation SE(log HR) ~ 1/sqrt(events) for a
## standardised continuous covariate
ev <- ext$events
pw <- do.call(rbind, lapply(c(0.653, 0.511, 0.75, 0.85), function(hr) {
  z <- abs(log(hr)) * sqrt(ev)
  data.frame(assumed_true_HR = hr, events = ev, expected_abs_z = round(z, 2),
             power_at_alpha_0.05 = round(stats::pnorm(z - 1.96) +
                                         stats::pnorm(-1.96 - z), 3))
}))
write_tab(pw, OUT, "04_power.csv")
print(pw)

cat("\n", strrep("-", 72), "\n", sep = "")
cat("INTERPRETATION. The estimate here is incompatible with the CESC overall\n",
    "and irradiated strata and indistinguishable from the CESC NON-irradiated\n",
    "stratum. That is consistent with a radiation-specific effect, but\n",
    "GSE44001 records no treatment, so it cannot test that. The conditional\n",
    "claim remains untested and needs a chemoradiotherapy cohort with\n",
    "outcome data. Report the non-replication as a non-replication.\n",
    strrep("-", 72), "\n", sep = "")

## ===========================================================================
## 5. session
## ===========================================================================
ensure_dir(RES_DIR, "session")
writeLines(c("## 05c_GSE44001_validation.R", paste("## run:", Sys.time()),
             paste("## survival:", as.character(utils::packageVersion("survival"))),
             "", capture.output(sessionInfo())),
           file.path(RES_DIR, "session", "sessionInfo_05c_GSE44001.txt"))
write_tab(cl, OUT, "05_clinical_with_scores.csv")
saveRDS(list(cl = cl, cox = V, het = het, power = pw, coverage = covt),
        file.path(OUT, "GSE44001_validation_objects.rds"))
message("\nDone. Results under ", OUT)
