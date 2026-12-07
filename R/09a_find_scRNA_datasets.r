## ============================================================================
## R/09a_find_scRNA_datasets.R
## Query NCBI GEO for human cervical cancer scRNA-seq datasets and inspect
## supplementary files to identify pre-annotated, multi-patient cohorts.
## ============================================================================

setwd("D:/medical virology/HPV-transcriptomics/hpv-reanalysis")
OUT <- file.path(getwd(), "results", "09_scrna")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

if (!requireNamespace("jsonlite", quietly = TRUE)) install.packages("jsonlite", type = "binary")
library(jsonlite)

out_txt <- file.path(OUT, "geo_cesc_scrna_candidates.txt")
writeLines(paste("=== CERVICAL CANCER scRNA-seq CANDIDATES ON GEO ===", Sys.time()), out_txt)
log_l <- function(...) {
  s <- paste0(..., collapse = "")
  cat(s, "\n")
  cat(s, "\n", file = out_txt, append = TRUE)
}

## 1. Search GEO Series (GSE) for human cervical cancer single-cell RNA-seq
term <- URLencode(
  '("cervical cancer"[All Fields] OR "cervical squamous"[All Fields]) AND ("single-cell"[All Fields] OR "single cell"[All Fields] OR "scRNA-seq"[All Fields]) AND "Homo sapiens"[Organism] AND "GSE"[Entry Type]'
)
search_url <- paste0(
  "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&term=",
  term, "&retmax=40&sort=relevance&retmode=json"
)

res_s <- fromJSON(search_url)
uids  <- res_s$esearchresult$idlist
log_l("Total GEO hits found: ", res_s$esearchresult$count, " (inspecting top ", length(uids), ")")

if (length(uids) == 0) stop("No GEO hits returned; check internet connection.")

## 2. Fetch metadata summaries in batches of 20
rows <- list()
for (i in seq(1, length(uids), by = 20)) {
  batch <- uids[i:min(i + 19, length(uids))]
  sum_url <- paste0(
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&id=",
    paste(batch, collapse = ","), "&retmode=json"
  )
  Sys.sleep(0.4)
  js <- fromJSON(sum_url)
  for (id in batch) {
    rec <- js$result[[id]]
    if (is.null(rec) || is.null(rec$accession)) next
    acc <- rec$accession
    if (!grepl("^GSE", acc)) next
    n_s <- suppressWarnings(as.integer(rec$n_samples))
    if (is.na(n_s)) n_s <- 0L
    rows[[acc]] <- data.frame(
      accession = acc,
      n_samples = n_s,
      pdat      = if (!is.null(rec$pdat)) rec$pdat else "",
      suppfile  = if (!is.null(rec$suppfile)) rec$suppfile else "",
      title     = if (!is.null(rec$title)) rec$title else "",
      summary   = if (!is.null(rec$summary)) substr(rec$summary, 1, 260) else "",
      stringsAsFactors = FALSE
    )
  }
}

df <- do.call(rbind, rows)
df <- df[order(-df$n_samples), ]
rownames(df) <- NULL
write.csv(df, file.path(OUT, "geo_cesc_scrna_candidates.csv"), row.names = FALSE)

## 3. Inspect exact supplementary files for candidates with >= 5 samples
cands <- df[df$n_samples >= 5, ]
log_l("\nCandidates with >= 5 samples: ", nrow(cands))

get_suppl_listing <- function(gse) {
  prefix <- paste0(substr(gse, 1, nchar(gse) - 3), "nnn")
  url <- sprintf("https://ftp.ncbi.nlm.nih.gov/geo/series/%s/%s/suppl/", prefix, gse)
  lines <- tryCatch(readLines(url, warn = FALSE), error = function(e) character(0))
  if (!length(lines)) return(character(0))
  ## Extract filenames from HTML anchor tags
  m <- regmatches(lines, gregexpr('href="([^"]+)"', lines))
  hrefs <- unlist(m)
  files <- sub('^href="([^"]+)"$', "\\1", hrefs)
  files <- files[!grepl("^(/|\\?|\\.\\.)", files)]
  files
}

for (k in seq_len(min(nrow(cands), 20))) {
  r <- cands[k, ]
  Sys.sleep(0.35)
  files <- get_suppl_listing(r$accession)
  has_meta <- any(grepl("meta|annot|celltype|cell_type|cluster|rds|h5ad|seurat", files, ignore.case = TRUE))
  log_l("\n------------------------------------------------------------------------")
  log_l(sprintf("[%s] n_samples=%d | date=%s | pre-annotated/rds=%s",
                r$accession, r$n_samples, r$pdat, ifelse(has_meta, "YES", "check")))
  log_l("  Title: ", r$title)
  log_l("  Summary: ", r$summary)
  if (length(files) > 0) {
    log_l("  Suppl files (", length(files), "): ", paste(head(files, 12), collapse = ", "))
  } else {
    log_l("  Suppl files: (none listed at series level; check sample-level files)")
  }
}

## 4. Check which scRNA packages are already installed locally
pkgs <- c("Matrix", "Seurat", "SeuratObject", "UCell", "AUCell", "SingleCellExperiment", "zellkonverter", "hdf5r")
inst <- sapply(pkgs, function(p) requireNamespace(p, quietly = TRUE))
log_l("\n========================================================================")
log_l("LOCAL R PACKAGES STATUS:")
for (p in names(inst)) log_l(sprintf("  %-22s : %s", p, ifelse(inst[[p]], "INSTALLED", "missing")))
log_l("\nDone! Saved to: ", out_txt)