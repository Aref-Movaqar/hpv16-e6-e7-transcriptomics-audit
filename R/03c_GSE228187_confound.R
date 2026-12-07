## ---------------------------------------------------------------------------
## 03c_GSE228187_confound.R
##
## A failed replication attempt, and why it failed. This is Figure 2D.
##
## GSE228187 looked like the ideal independent test of the GSE235662
## programmes: HaCaT keratinocytes expressing HPV16 E5, E6 or E7 and low-risk
## HPV84 E5, E6 or E7, three replicates each, against a pLVX-puro control.
##
## Tested against that empty-vector control the E7-up signature appears to
## replicate beautifully, with p from 1e-8 to 1e-13. It also appears to
## replicate in the E5 arms and in both low-risk HPV84 arms, which it should
## not. The control is a single empty-vector triplicate with no blocking
## factor, so every transduced-and-selected arm differs from it in the same
## systematic way, and any proliferation-associated signature scores as
## replicated.
##
## Using E5 as the internal control removes the confound, and the E7
## programme then shows nothing. The E6-repressed programme does replicate,
## but equally in high-risk and low-risk arms, so it carries no high-risk
## specificity either.
##
## Likely reason the oncoprotein programmes are not recoverable here: HaCaT is
## spontaneously immortalised and carries TP53 p.His179Tyr and p.Arg282Trp
## (Cellosaurus CVCL_0038), with cell-cycle control already bypassed, so
## neither E6's p53 axis nor E7's Rb axis has headroom to perturb. Stated as
## the most plausible explanation, not as a demonstrated one.
##
## Inputs are downloaded and cached into data/ on first run:
##   GSE228187_raw_counts_GRCh38.p13_NCBI.tsv.gz   (NCBI-generated counts)
##   GSE235662_diff_gene_expr_paired.txt.gz        (original authors' DESeq2)
## Also reads the frozen script 01 symbol-level statistics.
##
## Output: results/03c_GSE228187/
## ---------------------------------------------------------------------------

if (!exists("PROJ")) PROJ <- getwd()
source(file.path(PROJ, "R", "00_common.R"))

need(c("edgeR", "limma", "org.Hs.eg.db", "AnnotationDbi"))
suppressPackageStartupMessages({ library(edgeR); library(limma) })

OUT <- ensure_dir(RES_DIR, "03c_GSE228187")
options(timeout = max(600, getOption("timeout")))

fetch_cached <- function(url, dest) {
  p <- file.path(DATA_DIR, dest)
  if (!file.exists(p)) {
    message("  downloading ", dest)
    utils::download.file(url, p, mode = "wb", quiet = TRUE)
  }
  p
}

## ===========================================================================
## 1. Counts and sample annotation
## ===========================================================================
message("\n== 1. Load GSE228187 ==")
## NCBI generates raw gene-level counts for human GEO RNA-seq series, which is
## why this needs neither SRA nor the StringTie GTFs in the supplementary.
cfile <- fetch_cached(paste0("https://www.ncbi.nlm.nih.gov/geo/download/",
  "?type=rnaseq_counts&acc=GSE228187&format=file",
  "&file=GSE228187_raw_counts_GRCh38.p13_NCBI.tsv.gz"),
  "GSE228187_raw_counts_GRCh38.p13_NCBI.tsv.gz")
cnt <- as.matrix(read.delim(gzfile(cfile), row.names = 1, check.names = FALSE))
message("  counts: ", nrow(cnt), " genes x ", ncol(cnt), " samples")

## sample titles carry the construct; columns are GSM ids
gsm_txt <- tempfile(fileext = ".txt")
utils::download.file(paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi",
  "?acc=GSE228187&targ=gsm&form=text&view=brief"), gsm_txt, quiet = TRUE)
L <- readLines(gsm_txt, warn = FALSE)
ids <- sub("^\\^SAMPLE = ", "", grep("^\\^SAMPLE = ", L, value = TRUE))
tit <- sub("^!Sample_title = ", "", grep("^!Sample_title = ", L, value = TRUE))
stopifnot(length(ids) == length(tit))
map <- setNames(tit, ids)

ti <- unname(map[colnames(cnt)])
if (any(is.na(ti))) stop("could not match count columns to GSM titles")
grp <- ifelse(grepl("puro", ti, ignore.case = TRUE), "Control",
              sub("^.*pLVX[-_]?([0-9]{2}E[0-9]).*$", "\\1", ti))
## R formulas cannot take names starting with a digit
grp <- ifelse(grp == "Control", "Control", paste0("g", grp))
meta <- data.frame(sample = colnames(cnt), title = ti,
                   group = factor(grp, levels = c("Control", "g16E5", "g16E6",
                                  "g16E7", "g84E5", "g84E6", "g84E7")),
                   stringsAsFactors = FALSE)
if (any(is.na(meta$group))) {
  print(unique(ti)); stop("group parsing failed; see titles above")
}
write_tab(meta, OUT, "01_sample_annotation.csv")
print(table(meta$group))
stopifnot(all(table(meta$group) == 3))

## ===========================================================================
## 2. limma-voom, every arm against the empty vector AND against its own E5
## ===========================================================================
message("\n== 2. limma-voom ==")
design <- model.matrix(~ 0 + group, data = meta)
colnames(design) <- sub("^group", "", colnames(design))
dge <- DGEList(counts = cnt, samples = meta, group = meta$group)
dge <- dge[filterByExpr(dge, group = meta$group), , keep.lib.sizes = FALSE]
dge <- calcNormFactors(dge, method = "TMM")
message("  genes retained: ", nrow(dge), "; residual df = ",
        nrow(design) - qr(design)$rank)
v <- voom(dge, design, plot = FALSE)

cm <- makeContrasts(
  ## against the empty-vector control: the comparison that misleads
  g16E5_vs_Ctrl = g16E5 - Control,
  g16E6_vs_Ctrl = g16E6 - Control,
  g16E7_vs_Ctrl = g16E7 - Control,
  g84E5_vs_Ctrl = g84E5 - Control,
  g84E6_vs_Ctrl = g84E6 - Control,
  g84E7_vs_Ctrl = g84E7 - Control,
  ## against the matched E5 arm: transduced and selected, so the confound
  ## cancels and only the oncoprotein-specific effect remains
  g16E6_vs_g16E5 = g16E6 - g16E5,
  g16E7_vs_g16E5 = g16E7 - g16E5,
  g84E6_vs_g84E5 = g84E6 - g84E5,
  g84E7_vs_g84E5 = g84E7 - g84E5,
  ## high-risk against low-risk, matched on oncoprotein
  g16E5_vs_g84E5 = g16E5 - g84E5,
  g16E6_vs_g84E6 = g16E6 - g84E6,
  g16E7_vs_g84E7 = g16E7 - g84E7,
  levels = design)

fit <- eBayes(contrasts.fit(lmFit(v, design), cm))

## Entrez GeneID to symbol; the NCBI count matrix is keyed on Entrez, which is
## org.Hs.eg.db's primary key and therefore the cleanest of the three mappings
## used anywhere in this pipeline
ent <- rownames(v$E)
sym <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db,
  keys = ent, keytype = "ENTREZID", column = "SYMBOL", multiVals = "first"))
sym <- unname(sym)
keep <- !is.na(sym) & nzchar(sym)
amean <- rowMeans(v$E)
o <- order(sym[keep], -amean[keep]); idx <- which(keep)[o]
idx <- idx[!duplicated(sym[idx])]
SYM <- sym[idx]
message("  symbol mapping: ", length(ent), " in, ", length(idx), " out")

LFC <- do.call(cbind, lapply(colnames(cm), function(cn)
  topTable(fit, coef = cn, number = Inf, sort.by = "none")$logFC))
colnames(LFC) <- colnames(cm); rownames(LFC) <- rownames(v$E)
LFC <- LFC[idx, , drop = FALSE]; rownames(LFC) <- SYM
write_tab(data.frame(symbol = rownames(LFC), LFC), OUT,
          "02_logFC_all_contrasts.csv")

## ===========================================================================
## 3. Signatures
## ===========================================================================
message("\n== 3. Signatures ==")
## Primary: our own frozen script 01 output, so the test uses exactly the
## signatures the rest of the paper rests on.
core <- read.csv(file.path(RES_DIR, "01_core", "de",
                           "symbol_level_stats_all_contrasts.csv"),
                 stringsAsFactors = FALSE)
pick <- function(d, up) {
  ok <- !is.na(d$adj.P.Val) & d$adj.P.Val < 0.05
  unique(d$symbol[ok & if (up) d$logFC > 0 else d$logFC < 0])
}
c1 <- core[core$contrast == "C1_E6_vs_pLXSN", ]
c2 <- core[core$contrast == "C2_E7_vs_pLXSN", ]
SIGS <- list(E6_UP = pick(c1, TRUE), E6_DOWN = pick(c1, FALSE),
             E7_UP = pick(c2, TRUE), E7_DOWN = pick(c2, FALSE))

## Secondary, for sensitivity: the ORIGINAL authors' DESeq2 result for
## GSE235662, which is independent of our own analysis entirely.
afile <- fetch_cached(paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/",
  "GSE235nnn/GSE235662/suppl/GSE235662_diff_gene_expr_paired.txt.gz"),
  "GSE235662_diff_gene_expr_paired.txt.gz")
A <- read.delim(gzfile(afile), stringsAsFactors = FALSE)
auth <- function(fc, p, up, n = 200) {
  ok <- !is.na(A[[p]]) & A[[p]] < 0.05 &
        (if (up) A[[fc]] > 0.585 else A[[fc]] < -0.585)
  s <- A[ok, ]; s <- s[order(-abs(s[[fc]])), ]
  unique(s$SYMBOL[!is.na(s$SYMBOL)])[seq_len(min(n, sum(ok)))]
}
SIGS_AUTH <- list(
  E6_UP = auth("log2FC_singleE6", "padj_singleE6", TRUE),
  E6_DOWN = auth("log2FC_singleE6", "padj_singleE6", FALSE),
  E7_UP = auth("log2FC_singleE7", "padj_singleE7", TRUE),
  E7_DOWN = auth("log2FC_singleE7", "padj_singleE7", FALSE))

sigtab <- rbind(
  data.frame(source = "script01_frozen", signature = names(SIGS),
             n_defined = lengths(SIGS),
             n_in_GSE228187 = vapply(SIGS, function(g)
               length(intersect(g, rownames(LFC))), numeric(1))),
  data.frame(source = "original_authors_DESeq2", signature = names(SIGS_AUTH),
             n_defined = lengths(SIGS_AUTH),
             n_in_GSE228187 = vapply(SIGS_AUTH, function(g)
               length(intersect(g, rownames(LFC))), numeric(1))))
rownames(sigtab) <- NULL
write_tab(sigtab, OUT, "03_signature_sizes.csv")
print(sigtab)

## ===========================================================================
## 4. The confound, and the fix
## ===========================================================================
message("\n== 4. PropUp by contrast ==")
## PropUp is the fraction of signature genes with logFC > 0 in that contrast.
## Assumption-free: a binomial test against 0.5, plus a competitive
## Mann-Whitney of the signature's logFCs against all other genes.
prop_tab <- function(sigs, tag) {
  do.call(rbind, lapply(colnames(LFC), function(cn) {
    do.call(rbind, lapply(names(sigs), function(sn) {
      g <- intersect(sigs[[sn]], rownames(LFC))
      if (length(g) < 10) return(NULL)
      x <- LFC[g, cn]; rest <- LFC[setdiff(rownames(LFC), g), cn]
      up <- sum(x > 0)
      bt <- stats::binom.test(up, length(x), 0.5)
      wt <- suppressWarnings(stats::wilcox.test(x, rest))
      data.frame(signature_source = tag, contrast = cn, signature = sn,
                 n_genes = length(x), PropUp = round(up / length(x), 3),
                 median_logFC = round(median(x), 3),
                 binom_p = bt$p.value, competitive_p = wt$p.value,
                 stringsAsFactors = FALSE)
    }))
  }))
}
P1 <- prop_tab(SIGS, "script01_frozen")
P2 <- prop_tab(SIGS_AUTH, "original_authors_DESeq2")
P <- rbind(P1, P2); rownames(P) <- NULL
write_tab(P, OUT, "04_PropUp_by_contrast.csv")

show <- function(src, sn) {
  s <- P[P$signature_source == src & P$signature == sn, ]
  cat("\n--", src, "/", sn, "\n")
  print(s[, c("contrast", "n_genes", "PropUp", "median_logFC", "binom_p")],
        row.names = FALSE)
}
for (sn in c("E7_UP", "E7_DOWN", "E6_DOWN", "E6_UP")) show("script01_frozen", sn)

cat("\n", strrep("-", 72), "\n", sep = "")
cat("READ IT LIKE THIS. Against pLVX-puro, every arm including both E5 arms\n",
    "and both low-risk HPV84 arms shows the E7-up signature going up. That\n",
    "is a transduction and selection effect, not replication. Against the\n",
    "matched E5 arm the E7 contrasts collapse to PropUp near 0.5, while the\n",
    "E6-repressed programme survives but shows no high-risk specificity.\n",
    strrep("-", 72), "\n", sep = "")

## compact verdict table: the three comparisons that matter
key <- P[P$signature_source == "script01_frozen" &
         P$contrast %in% c("g16E7_vs_Ctrl", "g16E5_vs_Ctrl", "g84E7_vs_Ctrl",
                           "g16E7_vs_g16E5", "g84E7_vs_g84E5",
                           "g16E6_vs_g16E5", "g84E6_vs_g84E5"), ]
write_tab(key, OUT, "04_key_comparisons.csv")

## ===========================================================================
## 5. The one axis that does replicate: keratinocyte differentiation
## ===========================================================================
message("\n== 5. Keratinization panel ==")
KRT <- c("KRT1", "KRT10", "KRT2", "IVL", "LOR", "FLG", "TGM1", "SBSN",
         "SPINK5", "CDSN")
kg <- intersect(KRT, rownames(LFC))
K <- data.frame(gene = kg, round(LFC[kg, grep("_vs_Ctrl$", colnames(LFC))], 2),
                check.names = FALSE)
write_tab(K, OUT, "05_keratinization_logFC.csv")
print(K)
cat("\nKRT1 under 16E6 is the clearest high-risk-specific effect in the\n",
    "dataset, but TGM1 moves in the E5 arms too, so the differentiation axis\n",
    "is partly confounded by transduction as well. Do not over-read it.\n",
    sep = "")

## ===========================================================================
## 6. session
## ===========================================================================
ensure_dir(RES_DIR, "session")
writeLines(c("## 03c_GSE228187_confound.R", paste("## run:", Sys.time()),
             paste("## limma:", as.character(utils::packageVersion("limma")),
                   " edgeR:", as.character(utils::packageVersion("edgeR"))),
             "", capture.output(sessionInfo())),
           file.path(RES_DIR, "session", "sessionInfo_03c_GSE228187.txt"))
saveRDS(list(meta = meta, LFC = LFC, PropUp = P, keratin = K, sigs = SIGS),
        file.path(OUT, "GSE228187_confound_objects.rds"))
message("\nDone. Results under ", OUT)
