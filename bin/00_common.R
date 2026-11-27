## 00_common.R -----------------------------------------------------------
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(matrixStats); library(pheatmap)
})
set.seed(12345)

ROOT <- normalizePath(".", mustWork = FALSE)
RES  <- file.path(ROOT, "ML_Results")
dir.create(RES, recursive = TRUE, showWarnings = FALSE)
msg  <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

## count-matrix column names: basename, then strip the .star* suffix
norm_ids <- function(x) sub("\\.star.*$", "", basename(x))

as_expr_matrix <- function(x) {
  m <- if (inherits(x, c("DESeqTransform", "DESeqDataSet"))) {
    SummarizedExperiment::assay(x)
  } else as.matrix(x)
  storage.mode(m) <- "double"
  colnames(m) <- norm_ids(colnames(m))
  m
}

## Load a log-scale expression matrix (genes x samples) from a results folder.
## Order: vst_data.rds > rld_data.rds > CPM_Matrix.tsv (log2) > normalized_counts.tsv (log2)
load_expr <- function(sub_res) {
  for (f in c("vst_data.rds", "rld_data.rds")) {
    p <- file.path(sub_res, f)
    if (file.exists(p)) { cat("-> expression file:", p, "\n"); return(as_expr_matrix(readRDS(p))) }
  }
  for (f in c("CPM_Matrix.tsv", "normalized_counts.tsv")) {
    p <- file.path(sub_res, f)
    if (file.exists(p)) {
      cat("-> expression file:", p, "(log2(x+1) applied)\n")
      d <- fread(p, data.table = FALSE)
      m <- as.matrix(d[, -1, drop = FALSE]); rownames(m) <- d[[1]]
      storage.mode(m) <- "double"; colnames(m) <- norm_ids(colnames(m))
      return(log2(m + 1))
    }
  }
  stop("No vst_data.rds / rld_data.rds / CPM_Matrix.tsv / normalized_counts.tsv in ", sub_res)
}
read_counts <- function(path) {
  fc  <- fread(path, data.table = FALSE)
  ann <- intersect(c("Geneid","Chr","Start","End","Strand","Length"), colnames(fc))
  m   <- as.matrix(fc[, setdiff(colnames(fc), ann), drop = FALSE])
  rownames(m) <- fc$Geneid
  colnames(m) <- norm_ids(colnames(m))
  storage.mode(m) <- "double"; m
}
## Ensembl (or Entrez) rownames -> HGNC symbols, duplicates collapsed by median
collapse_median <- function(m) {
  if (!anyDuplicated(rownames(m))) return(m)
  g  <- factor(rownames(m), levels = unique(rownames(m)))
  ix <- split(seq_len(nrow(m)), g)
  out <- t(vapply(ix, function(i) if (length(i) == 1) m[i, ] else colMedians(m[i, , drop = FALSE], na.rm = TRUE),
                  numeric(ncol(m))))
  colnames(out) <- colnames(m); out
}

to_symbols <- function(m) {
  rn <- rownames(m)
  if (any(grepl("^ENS", rn))) {
    suppressPackageStartupMessages({ library(AnnotationDbi); library(org.Hs.eg.db) })
    k <- sub("\\..*$", "", rn)
    s <- suppressMessages(suppressWarnings(AnnotationDbi::mapIds(
      org.Hs.eg.db, keys = unique(k), column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")))[k]
    ok <- !is.na(s) & nzchar(s); m <- m[ok, , drop = FALSE]; rownames(m) <- unname(s[ok])
  } else if (all(grepl("^[0-9]+$", rn))) {
    suppressPackageStartupMessages({ library(AnnotationDbi); library(org.Hs.eg.db) })
    s <- suppressMessages(suppressWarnings(AnnotationDbi::mapIds(
      org.Hs.eg.db, keys = unique(rn), column = "SYMBOL", keytype = "ENTREZID", multiVals = "first")))[rn]
    ok <- !is.na(s) & nzchar(s); m <- m[ok, , drop = FALSE]; rownames(m) <- unname(s[ok])
  }
  m <- m[!is.na(rownames(m)) & nzchar(rownames(m)), , drop = FALSE]
  collapse_median(m)
}
load_expr_symbols <- function(sub_res) to_symbols(load_expr(sub_res))


read_meta <- function(path = file.path(ROOT, "sample_groups.tsv")) {
  d <- fread(path, data.table = FALSE)
  names(d)[1] <- "SampleName"
  d$SampleName <- norm_ids(d$SampleName); d
}

save_png <- function(p, f, dir, w = 9, h = 6, dpi = 300)
  ggsave(file.path(dir, f), p, width = w, height = h, dpi = dpi)