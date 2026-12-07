## ---------------------------------------------------------------------------
## 00_common.R
## Shared helpers for the HPV E6/E7 re-analysis.
## Sourced by 01_GSE235662_core.R and 02_GSE308563_mirror.R.
## ---------------------------------------------------------------------------

## ---- paths ----------------------------------------------------------------
## PROJ is the repository root. Set it before sourcing, or let it default to
## the working directory (open the .Rproj or setwd() to the repo root).
if (!exists("PROJ")) PROJ <- getwd()

DATA_DIR <- file.path(PROJ, "data")
RES_DIR  <- file.path(PROJ, "results")

ensure_dir <- function(...) {
  p <- file.path(...)
  if (!dir.exists(p)) dir.create(p, recursive = TRUE, showWarnings = FALSE)
  p
}

write_tab <- function(x, ..., row.names = FALSE) {
  p <- file.path(...)
  ensure_dir(dirname(p))
  utils::write.csv(x, p, row.names = row.names)
  message("  wrote ", sub(paste0("^", PROJ, "/?"), "", p),
          "  (", nrow(x), " rows)")
  invisible(p)
}

## ---- package check --------------------------------------------------------
need <- function(pkgs) {
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss))
    stop("Missing packages: ", paste(miss, collapse = ", "),
         "\nRun R/00_install.R first.", call. = FALSE)
  invisible(TRUE)
}

## ---- MSigDB ---------------------------------------------------------------
## msigdbr renamed its arguments at version 10 (category/subcategory became
## collection/subcollection). This wrapper works with either.
msig <- function(collection, subcollection = NULL) {
  f <- msigdbr::msigdbr
  args <- names(formals(f))
  if ("collection" %in% args) {
    a <- list(species = "Homo sapiens", collection = collection)
    if (!is.null(subcollection)) a$subcollection <- subcollection
  } else {
    a <- list(species = "Homo sapiens", category = collection)
    if (!is.null(subcollection)) a$subcategory <- subcollection
  }
  df <- do.call(f, a)
  ## the gene-symbol column was also renamed in v10
  sym_col <- intersect(c("gene_symbol", "gs_symbol"), colnames(df))[1]
  split(df[[sym_col]], df$gs_name)
}

get_gene_sets <- function() {
  need("msigdbr")
  message("Loading MSigDB Hallmark and Reactome ...")
  list(
    HALLMARK = msig("H"),
    REACTOME = msig("C2", "CP:REACTOME")
  )
}

## ---- Ensembl -> HGNC symbol ----------------------------------------------
## Strips the version suffix, maps via org.Hs.eg.db, drops unmapped genes, and
## resolves many-to-one collisions by keeping the gene with the highest mean
## expression (the usual convention, and it has to be deterministic).
map_to_symbol <- function(ensembl_ids, expr_matrix) {
  need(c("org.Hs.eg.db", "AnnotationDbi"))
  stopifnot(length(ensembl_ids) == nrow(expr_matrix))
  ens <- sub("\\.\\d+$", "", ensembl_ids)
  sym <- suppressMessages(AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db, keys = ens, keytype = "ENSEMBL",
    column = "SYMBOL", multiVals = "first"))
  sym <- unname(sym)

  keep <- !is.na(sym) & nzchar(sym)
  n_unmapped <- sum(!keep)

  amean <- rowMeans(expr_matrix)
  ord <- order(sym[keep], -amean[keep])      # within symbol, highest mean first
  idx <- which(keep)[ord]
  first_of_symbol <- !duplicated(sym[idx])
  final_idx <- idx[first_of_symbol]
  n_collapsed <- sum(keep) - length(final_idx)

  message(sprintf(
    "  symbol mapping: %d in, %d unmapped, %d collapsed duplicates, %d out",
    length(ens), n_unmapped, n_collapsed, length(final_idx)))

  list(index = final_idx, symbol = sym[final_idx],
       stats = data.frame(n_in = length(ens), n_unmapped = n_unmapped,
                          n_collapsed = n_collapsed, n_out = length(final_idx)))
}

## ---- PCA: how much of each PC is group, how much is donor/batch -----------
row_vars <- function(x) {
  m <- rowMeans(x)
  rowSums((x - m)^2) / (ncol(x) - 1)
}

pca_variance_table <- function(E, meta, factors, n_top = 1000, n_pc = 6) {
  v <- row_vars(E)
  top <- order(v, decreasing = TRUE)[seq_len(min(n_top, length(v)))]
  M <- E[top, , drop = FALSE]
  p <- stats::prcomp(t(M), center = TRUE, scale. = FALSE)
  pct <- p$sdev^2 / sum(p$sdev^2) * 100
  n_pc <- min(n_pc, ncol(p$x))

  out <- data.frame(PC = paste0("PC", seq_len(n_pc)),
                    variance_explained_pct = round(pct[seq_len(n_pc)], 2))
  for (f in factors) {
    r2 <- vapply(seq_len(n_pc), function(i) {
      fit <- stats::lm(p$x[, i] ~ meta[[f]])
      summary(fit)$r.squared * 100
    }, numeric(1))
    out[[paste0("pct_of_PC_explained_by_", f)]] <- round(r2, 1)
  }
  list(table = out, scores = p$x, pct = pct, top_index = top)
}

## ---- limma::treat across versions -----------------------------------------
## Recent limma takes fc=; older versions only take lfc=.
treat_fc <- function(fit, fc) {
  if ("fc" %in% names(formals(limma::treat))) limma::treat(fit, fc = fc)
  else limma::treat(fit, lfc = log2(fc))
}

## ---- contrast summary -----------------------------------------------------
## One row per contrast: plain eBayes counts plus treat at two thresholds.
summarise_contrasts <- function(efit, tfit_list, contrast_names) {
  rows <- lapply(contrast_names, function(cn) {
    tt <- limma::topTable(efit, coef = cn, number = Inf, sort.by = "none")
    row <- data.frame(
      contrast   = cn,
      n_tested   = nrow(tt),
      eBayes_up  = sum(tt$adj.P.Val < 0.05 & tt$logFC > 0),
      eBayes_down = sum(tt$adj.P.Val < 0.05 & tt$logFC < 0))
    for (tag in names(tfit_list)) {
      tr <- limma::topTreat(tfit_list[[tag]], coef = cn, number = Inf,
                            sort.by = "none")
      row[[paste0(tag, "_up")]]   <- sum(tr$adj.P.Val < 0.05 & tr$logFC > 0)
      row[[paste0(tag, "_down")]] <- sum(tr$adj.P.Val < 0.05 & tr$logFC < 0)
    }
    row
  })
  do.call(rbind, rows)
}

## ---- decoupleR: PROGENy pathway and DoRothEA TF activity ------------------
## Both are run on the moderated t statistics, one column per contrast, which
## is what the decoupleR vignettes recommend for differential statistics.
run_decoupler <- function(stat_matrix, outdir, tag) {
  need("decoupleR")
  ensure_dir(outdir)
  res <- list()

  ## PROGENy, multivariate linear model (handles correlated pathways)
  progeny_net <- tryCatch(
    decoupleR::get_progeny(organism = "human", top = 500),
    error = function(e) { warning("get_progeny failed: ", conditionMessage(e));
                          NULL })
  if (!is.null(progeny_net)) {
    res$progeny <- decoupleR::run_mlm(
      mat = stat_matrix, network = progeny_net,
      .source = "source", .target = "target", .mor = "weight", minsize = 5)
    write_tab(as.data.frame(res$progeny), outdir,
              paste0(tag, "_progeny_mlm.csv"))
  }

  ## DoRothEA confidence levels A-C, univariate linear model
  dor_net <- tryCatch(
    decoupleR::get_dorothea(organism = "human", levels = c("A", "B", "C")),
    error = function(e) {
      message("  get_dorothea unavailable, falling back to CollecTRI")
      tryCatch(decoupleR::get_collectri(organism = "human", split_complexes = FALSE),
               error = function(e2) NULL)
    })
  if (!is.null(dor_net)) {
    res$tf <- decoupleR::run_ulm(
      mat = stat_matrix, network = dor_net,
      .source = "source", .target = "target", .mor = "mor", minsize = 5)
    write_tab(as.data.frame(res$tf), outdir, paste0(tag, "_tf_ulm.csv"))
  }
  res
}

## ---- camera over several gene-set collections and contrasts ---------------
run_camera <- function(vobj, symbols, design, contrast_matrix, gene_sets,
                       outdir, tag) {
  ensure_dir(outdir)
  all_res <- list()
  for (coll in names(gene_sets)) {
    idx <- limma::ids2indices(gene_sets[[coll]], symbols, remove.empty = TRUE)
    for (cn in colnames(contrast_matrix)) {
      cam <- limma::camera(vobj, index = idx, design = design,
                           contrast = contrast_matrix[, cn])
      cam$gene_set   <- rownames(cam)
      cam$collection <- coll
      cam$contrast   <- cn
      rownames(cam) <- NULL
      all_res[[paste(coll, cn)]] <- cam
    }
  }
  out <- do.call(rbind, all_res)
  rownames(out) <- NULL
  out <- out[order(out$collection, out$contrast, out$PValue), ]
  write_tab(out, outdir, paste0(tag, "_camera.csv"))
  out
}

## ---- signed score used for cross-dataset gene-set concordance -------------
camera_signed_score <- function(cam) {
  s <- -log10(pmax(cam$PValue, .Machine$double.xmin))
  s * ifelse(cam$Direction == "Up", 1, -1)
}
