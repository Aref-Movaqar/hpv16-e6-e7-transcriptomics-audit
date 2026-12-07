## ---------------------------------------------------------------------------
## 00_install.R  -- run once
## ---------------------------------------------------------------------------

cran <- c("readxl", "msigdbr", "BiocManager")
bioc <- c("edgeR", "limma", "org.Hs.eg.db", "AnnotationDbi", "decoupleR")

for (p in cran)
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)

BiocManager::install(setdiff(bioc, rownames(installed.packages())),
                     ask = FALSE, update = FALSE)

missing <- c(cran, bioc)[!vapply(c(cran, bioc), requireNamespace,
                                 logical(1), quietly = TRUE)]
if (length(missing)) {
  stop("Still missing: ", paste(missing, collapse = ", "))
} else {
  message("All packages available.")
}

## Notes
## - decoupleR pulls PROGENy and DoRothEA networks over the network on first
##   use (OmniPath). If your machine is behind a proxy, set it before running.
## - msigdbr >= 10 renamed category/subcategory to collection/subcollection.
##   R/00_common.R handles both, so either version works.
## - On Windows, Rtools must match your R version for any source builds.
