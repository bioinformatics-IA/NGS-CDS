## =====================================================================
## A2_immune_deconvolution.R -- v2
## Consumes : CombinedCounts.featureCounts (preferred, keeps gene Length)
##            or <SUB_RES>/normalized_counts.tsv
##            + sample_groups.tsv
## Produces : <OUT>/ per-method matrices, harmonisation template, cross-method
##            agreement, group statistics, composition plots, diagnostics
## Args     : [1] workDir [2] rLib [3] binPath [4] results subfolder
##            [5] output base dir (default "ML_Results")
##            [6] allow runtime GitHub install ("TRUE"/"FALSE", default FALSE)
## =====================================================================

myargs <- commandArgs(trailingOnly = TRUE)
cat("====================================================\n")
cat("A2_immune_deconvolution.R v2: Starting Execution\n")
cat("----------------------------------------------------\n")
labels <- c("Working Directory","R Libraries Path","Bin Path","Results Subfolder",
            "Output Base Dir","Allow Runtime Install")
for (i in seq_along(myargs)) {
  lab <- if (i <= length(labels)) labels[i] else paste0("arg", i)
  cat("myargs[", i, "] (", lab, ") : ", myargs[i], "\n", sep = "")
}
cat("====================================================\n")

if (length(myargs) < 4) stop("Usage: Rscript A2_immune_deconvolution.R <workDir> <rLib> <binPath> <resultsSubfolder> [outBaseDir] [allowInstall]")

workDir    <- myargs[1]
rLib       <- myargs[2]
binPath    <- myargs[3]
subResName <- myargs[4]
OUT_BASE   <- if (length(myargs) >= 5) myargs[5] else "ML_Results"
ALLOW_INSTALL <- if (length(myargs) >= 6) isTRUE(as.logical(myargs[6])) else FALSE

setwd(workDir)
cat("-> Working directory set to:", getwd(), "\n")
print(Sys.getenv("R_LIBS_USER"))
.libPaths(c(rLib, .libPaths()))
print(.libPaths())

common_path <- file.path(binPath, "00_common.R")
cat("-> Sourcing common utilities from:", common_path, "\n")
source(common_path)   # msg(), save_png(), read_counts(), read_meta(), norm_ids()

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(reshape2)
  library(AnnotationDbi); library(org.Hs.eg.db)
})

## ---- 1. optional packages: never fatal, never silently installed -------
required_deconv_pkgs <- c("MCPcounter", "immunedeconv")
if (ALLOW_INSTALL) {
  if (!requireNamespace("remotes", quietly = TRUE))
    install.packages("remotes", lib = rLib, repos = "https://cloud.r-project.org")
  for (pkg in required_deconv_pkgs) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      cat("-> Installing", pkg, "(runtime install is ON - pin versions for publication)\n")
      tryCatch({
        if (pkg == "MCPcounter")
          remotes::install_github("ebecht/MCPcounter", ref = "master", subdir = "Source",
                                  lib = rLib, upgrade = "never")
        else
          remotes::install_github("omnideconv/immunedeconv", lib = rLib, upgrade = "never")
      }, error = function(e) cat("-> install failed for", pkg, ":", conditionMessage(e), "\n"))
    }
  }
}
has_mcp  <- requireNamespace("MCPcounter", quietly = TRUE)
has_imd  <- requireNamespace("immunedeconv", quietly = TRUE)
has_xcell<- requireNamespace("xCell", quietly = TRUE)
cat("-> MCPcounter:", has_mcp, " immunedeconv:", has_imd, " xCell:", has_xcell, "\n")
if (!has_mcp && !has_imd) stop("Neither MCPcounter nor immunedeconv is available - nothing to run.")

SUB_RES <- file.path(workDir, subResName)
OUT <- file.path(workDir, OUT_BASE, "A2_immune")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
cat("-> SUB_RES (input)  :", SUB_RES, "\n")
cat("-> OUT (results)    :", OUT, "\n")
cat("----------------------------------------------------\n")

## ---- 2. inputs, keeping gene length for TPM ---------------------------
read_counts_full <- function(path) {
  fc <- fread(path, data.table = FALSE)
  ann_cols <- intersect(c("Geneid","Chr","Start","End","Strand","Length"), colnames(fc))
  ids <- fc$Geneid
  m <- as.matrix(fc[, setdiff(colnames(fc), ann_cols), drop = FALSE])
  rownames(m) <- ids
  colnames(m) <- norm_ids(colnames(m))
  storage.mode(m) <- "double"
  len <- if ("Length" %in% colnames(fc)) as.numeric(fc$Length) else rep(NA_real_, nrow(m))
  list(counts = m, length = len, source = basename(path))
}

fc_path <- file.path(workDir, "CombinedCounts.featureCounts")
if (file.exists(fc_path)) {
  inp <- read_counts_full(fc_path)
} else {
  ntsv <- file.path(SUB_RES, "normalized_counts.tsv")
  if (!file.exists(ntsv)) stop("Neither CombinedCounts.featureCounts nor ", ntsv, " found.")
  m <- as.matrix(read.delim(ntsv, row.names = 1, check.names = FALSE))
  storage.mode(m) <- "double"
  colnames(m) <- norm_ids(colnames(m))
  inp <- list(counts = m, length = rep(NA_real_, nrow(m)), source = basename(ntsv))
}
cat("-> Input source:", inp$source, "|", nrow(inp$counts), "genes x",
    ncol(inp$counts), "samples\n")
if (all(is.na(inp$length)))
  cat("-> NOTE: no gene Length available, TPM cannot be computed (xCell/EPIC need it).\n")

## ---- 3. robust ID harmonisation ---------------------------------------
harmonise_ids <- function(counts, len) {
  rn <- rownames(counts)
  kind <- if (any(grepl("^ENS", rn))) "ensembl" else if (all(grepl("^[0-9]+$", rn))) "entrez" else "symbol"
  cat("-> Detected row-name type:", kind, "\n")
  if (kind == "symbol") {
    sym <- rn
  } else {
    ids <- if (kind == "ensembl") sub("\\..*$", "", rn) else rn
    keytype <- if (kind == "ensembl") "ENSEMBL" else "ENTREZID"
    sym <- suppressMessages(unname(AnnotationDbi::mapIds(
      org.Hs.eg.db, keys = unique(ids), column = "SYMBOL",
      keytype = keytype, multiVals = "first")[ids]))
  }
  keep <- !is.na(sym) & nzchar(sym)
  cat("-> Mapped to symbols:", sum(keep), "of", length(keep),
      "(dropped", sum(!keep), ")\n")
  counts <- counts[keep, , drop = FALSE]
  len    <- len[keep]
  sym    <- sym[keep]
  if (anyDuplicated(sym)) {
    n_dup <- sum(duplicated(sym))
    cat("-> Collapsing", n_dup, "duplicate symbols by summed counts\n")
    counts <- rowsum(counts, group = sym, reorder = TRUE)
    len    <- as.numeric(tapply(len, sym, function(z) mean(z, na.rm = TRUE))[rownames(counts)])
    sym    <- rownames(counts)
  } else {
    rownames(counts) <- sym
  }
  list(counts = counts, length = len, symbols = sym, id_type = kind)
}

h <- harmonise_ids(inp$counts, inp$length)
counts <- h$counts
gene_len <- h$length
counts <- counts[rowSums(counts) > 0, , drop = FALSE]
gene_len <- gene_len[match(rownames(counts), h$symbols)]
cat("-> Final matrix:", nrow(counts), "unique symbols x", ncol(counts), "samples\n")

## ---- 4. scale variants -------------------------------------------------
## xCell documents FPKM/TPM input; EPIC is fitted on linear library-size-
## normalised data; quanTIseq takes counts; MCPcounter takes log2.
gene_len[is.na(gene_len) | gene_len <= 0] <-
  median(gene_len[gene_len > 0], na.rm = TRUE)

tpm <- if (all(is.na(gene_len))) NULL else {
  eff <- counts / gene_len
  sweep(eff, 2, colSums(eff), "/") * 1e6
}
log2tpm <- if (!is.null(tpm)) log2(tpm + 1) else NULL
cpm     <- sweep(counts, 2, colSums(counts), "/") * 1e6
log2cpm <- log2(cpm + 1)

scales <- list(counts = counts, tpm = tpm, log2tpm = log2tpm,
               log2cpm = log2cpm)[!vapply(list(counts, tpm, log2tpm, log2cpm),
                                          is.null, logical(1))]

preferred_scale <- list(
  quantiseq     = c("counts", "tpm"),
  epic          = c("tpm", "counts"),
  xcell         = c("tpm", "counts"),
  cibersort_abs = c("counts", "tpm")
)

## ---- 5. method runner with scale retry + diagnostics -------------------
tidy_deconv <- function(r) {
  if (is.null(r)) return(NULL)
  df <- as.data.frame(r, check.names = FALSE)
  rn <- rownames(df)
  if (is.null(rn) || identical(rn, as.character(seq_len(nrow(df))))) {
    if (ncol(df) < 2) return(NULL)
    rn <- as.character(df[[1]])
    df <- df[, -1, drop = FALSE]
  }
  m <- as.matrix(df)
  storage.mode(m) <- "double"
  rownames(m) <- make.unique(rn)
  m
}

reference_genes <- function(method) {
  tryCatch({
    if (method == "xcell" && requireNamespace("xCell", quietly = TRUE))
      return(unname(xCell::xCell.data$genes))
    if (method == "mcp_counter" && requireNamespace("MCPcounter", quietly = TRUE))
      return(unname(MCPcounter::genes))
    NULL
  }, error = function(e) NULL)
}

res <- list(); diag_rows <- list()

run_method <- function(method, scale_order) {
  avail <- intersect(scale_order, names(scales))
  for (sc in avail) {
    mat <- scales[[sc]]
    cat("   >>> ", method, " on ", sc, " (", nrow(mat), " genes x ",
        ncol(mat), " samples)\n", sep = "")
    err <- NA_character_
    raw <- tryCatch({
      if (method == "mcp_counter")
        MCPcounter::MCPcounter.estimate(mat, featuresType = "HUGO_symbols")
      else
        immunedeconv::deconvolute(mat, method)
    }, error = function(e) { err <<- conditionMessage(e); NULL },
    warning = function(w) { err <<- paste("WARNING:", conditionMessage(w)); NULL })
    m <- tidy_deconv(raw)
    if (is.null(m)) {
      diag_rows[[length(diag_rows) + 1L]] <<- data.table(
        method = method, scale = sc, status = "FAILED",
        n_genes_input = nrow(mat), n_genes_reference = NA_integer_,
        n_genes_overlap = NA_integer_, n_cell_types = NA_integer_,
        n_nonfinite = NA_integer_, n_negative = NA_integer_,
        min_value = NA_real_, max_value = NA_real_,
        message = if (is.na(err)) "no output / unrecognised shape" else err)
      next
    }
    ref <- reference_genes(method)
    ov  <- if (is.null(ref)) NA_integer_ else sum(rownames(mat) %in% ref)
    nf  <- sum(!is.finite(m))
    diag_rows[[length(diag_rows) + 1L]] <<- data.table(
      method = method, scale = sc, status = "OK",
      n_genes_input = nrow(mat),
      n_genes_reference = if (is.null(ref)) NA_integer_ else length(ref),
      n_genes_overlap = ov, n_cell_types = nrow(m),
      n_nonfinite = nf, n_negative = sum(m < 0, na.rm = TRUE),
      min_value = suppressWarnings(min(m, na.rm = TRUE)),
      max_value = suppressWarnings(max(m, na.rm = TRUE)),
      message = if (is.na(err)) "" else err)
    if (nf > 0) cat("   ! ", nf, " non-finite values returned by ", method, "\n", sep = "")
    if (!is.null(ref)) {
      cat("   > ", method, ": ", ov, " of ", length(ref),
          " reference genes present", sep = "")
      if (method == "xcell" && !is.na(ov) && ov < 5000)
        cat("  <-- BELOW the 5000-gene minimum xCell requires\n") else cat("\n")
    }
    return(list(matrix = m, scale = sc))
  }
  NULL
}

cat("-> Running deconvolution methods...\n")
if (has_mcp) {
  r <- run_method("mcp_counter", c("log2tpm", "log2cpm", "tpm", "counts"))
  if (!is.null(r)) res$mcp_counter <- r$matrix else
    cat("   WARNING: MCPcounter failed on every scale - continuing.\n")
}
if (has_imd) {
  for (mth in c("quantiseq", "epic", "xcell", "cibersort_abs")) {
    r <- run_method(mth, preferred_scale[[mth]])
    if (!is.null(r)) res[[mth]] <- r$matrix else
      cat("   WARNING: ", mth, " failed on every scale.\n", sep = "")
  }
}
diag_dt <- if (length(diag_rows)) rbindlist(diag_rows, fill = TRUE) else data.table()
fwrite(diag_dt, file.path(OUT, "method_diagnostics.csv"))

if (length(res) == 0) {
  fwrite(diag_dt, file.path(OUT, "method_diagnostics.csv"))
  stop("Every deconvolution method failed. Read method_diagnostics.csv - ",
       "the 'message' column now contains the real error for each method and scale.")
}

## save each method separately - never overwrite with a mislabelled consensus
for (nm in names(res)) {
  fwrite(data.frame(cell_type = rownames(res[[nm]]), res[[nm]], check.names = FALSE),
         file.path(OUT, paste0("deconv_", nm, ".tsv")), sep = "\t")
  cat("-> Saved deconv_", nm, ".tsv (", nrow(res[[nm]]), " cell types)\n", sep = "")
}

## ---- 6. harmonisation template + optional curated consensus ------------
tmpl <- rbindlist(lapply(names(res), function(nm)
  data.table(method = nm, cell_type = rownames(res[[nm]]), harmonised_label = "")))
fwrite(tmpl, file.path(OUT, "celltype_harmonisation_template.csv"))

map_file <- file.path(OUT, "celltype_harmonisation.csv")
if (file.exists(map_file)) {
  mp <- fread(map_file)
  mp <- mp[nzchar(harmonised_label)]
  zs <- lapply(names(res), function(nm) {
    m <- res[[nm]]
    mm <- mp[method == nm]
    if (nrow(mm) == 0) return(NULL)
    m <- m[mm$cell_type[mm$cell_type %in% rownames(m)], , drop = FALSE]
    if (nrow(m) == 0) return(NULL)
    rownames(m) <- mm$harmonised_label[match(rownames(m), mm$cell_type)]
    z <- t(scale(t(m)))
    z[!is.finite(z)] <- NA_real_          # keep the method, flag the value
    z
  })
  zs <- zs[!vapply(zs, is.null, logical(1))]
  shared <- if (length(zs)) Reduce(intersect, lapply(zs, rownames)) else character(0)
  if (length(shared) > 0) {
    stack <- simplify2array(lapply(zs, function(z) z[shared, , drop = FALSE]))
    consensus <- apply(stack, c(1, 2), function(v) mean(v, na.rm = TRUE))
    consensus[!is.finite(consensus)] <- NA_real_
    fwrite(data.frame(cell_type = rownames(consensus), consensus, check.names = FALSE),
           file.path(OUT, "immune_scores_consensus.tsv"), sep = "\t")
    cat("-> Consensus written over", length(shared), "harmonised cell types from",
        length(zs), "methods\n")
  } else {
    cat("-> Curated mapping produced no shared labels; consensus skipped (not faked).\n")
  }
} else {
  cat("-> No curated celltype_harmonisation.csv yet. Fill in the 'harmonised_label'\n")
  cat("   column of celltype_harmonisation_template.csv, save it as\n")
  cat("   celltype_harmonisation.csv, and re-run to obtain a real consensus.\n")
}

## ---- 7. cross-method agreement (fixed sample-score extraction) ------
if (length(res) >= 2) {
  common_samples <- Reduce(intersect, lapply(res, colnames))
  
  if (length(common_samples) >= 4) {
    pc1 <- sapply(res, function(m) {
      m_sub <- m[, common_samples, drop = FALSE]
      z <- t(scale(t(as.matrix(m_sub))))
      z[!is.finite(z)] <- 0
      pr <- try(prcomp(t(z), center = TRUE, scale. = FALSE), silent = TRUE)
      if (inherits(pr, "try-error")) return(rep(NA_real_, length(common_samples)))
      
      # FIXED: Use pr$x[, 1] (sample scores) instead of pr$rotation[, 1] (cell type loadings)
      v <- pr$x[, 1]
      if (cor(v, colMeans(z, na.rm = TRUE)) < 0) v <- -v
      v
    })
    
    if (is.matrix(pc1) && nrow(pc1) == length(common_samples)) {
      rownames(pc1) <- common_samples
      ok <- apply(pc1, 2, function(v) all(is.finite(v)))
      
      if (sum(ok) >= 2) {
        co <- cor(pc1[, ok, drop = FALSE], method = "spearman", use = "pairwise.complete.obs")
        fwrite(data.frame(method = rownames(co), co, check.names = FALSE),
               file.path(OUT, "cross_method_agreement.csv"))
        png(file.path(OUT, "cross_method_agreement.png"), width = 1800, height = 1600, res = 300)
        pheatmap::pheatmap(co, display_numbers = TRUE, number_format = "%.2f",
                           main = "Cross-method agreement (Spearman rho of PC1 immune score)")
        dev.off()
        cat("-> Cross-method agreement written successfully.\n")
      } else {
        cat("-> Cross-method agreement skipped: insufficient valid PC1 vectors.\n")
      }
    } else {
      cat("-> Cross-method agreement skipped: dimension mismatch across method outputs.\n")
    }
  } else {
    cat("-> Cross-method agreement skipped: fewer than 4 common samples across methods.\n")
  }
}
## ---- 8. composition plot: fraction-type methods ONLY ------------------
frac_methods <- c("quantiseq", "epic", "cibersort_abs")
frac_src <- intersect(frac_methods, names(res))[1]
if (!is.na(frac_src)) {
  frac <- res[[frac_src]]
  neg  <- sum(frac < 0, na.rm = TRUE)
  if (neg > 0) cat("-> NOTE:", neg, "negative values in", frac_src,
                   "- composition plot may be unreliable\n")
  frac[frac < 0] <- 0
  rs <- colSums(frac, na.rm = TRUE); rs[rs == 0] <- 1
  frac <- sweep(frac, 2, rs, "/")
  df_frac <- as.data.frame(frac, check.names = FALSE)
  df_frac$CellType <- rownames(frac)
  df_melt <- melt(as.data.table(df_frac), id.vars = "CellType",
                  variable.name = "Sample", value.name = "Fraction")
  p <- ggplot(df_melt, aes(Sample, Fraction, fill = CellType)) +
    geom_col(width = 0.8) +
    labs(title = paste0("Estimated composition (", frac_src, ")"),
         subtitle = "Fractions of RNA contributed by each cell type, not cell counts",
         y = "Fraction", x = "Sample") +
    theme_bw() +
    theme(plot.title = element_text(face = "bold", hjust = 0.5),
          axis.text.x = element_text(angle = 90, hjust = 1, size = 6))
  save_png(p, "immune_composition_stackedbar.png", OUT, w = 12, h = 6)
  cat("-> Composition plot from", frac_src, "(fraction-type method)\n")
} else {
  cat("-> No fraction-type method succeeded; composition plot skipped.\n")
  cat("   MCPcounter and xCell scores are NOT fractions and must not be plotted as such.\n")
}

## ---- 9. tumor purity from EPIC's uncharacterised compartment ----------
if (!is.null(res$epic)) {
  pu <- grep("otherCells|uncharacterized|uncharacterised", rownames(res$epic),
             ignore.case = TRUE, value = TRUE)
  if (length(pu)) {
    pur <- res$epic[pu, , drop = FALSE]
    fwrite(data.frame(SampleName = colnames(pur),
                      uncharacterised_fraction = as.numeric(pur[1, ]),
                      purity_estimate = 1 - as.numeric(pur[1, ])),
           file.path(OUT, "tumor_purity_from_epic.tsv"), sep = "\t")
    cat("-> tumor_purity_from_epic.tsv written from EPIC's", pu[1], "compartment\n")
  }
}

## ---- 10. group statistics ---------------------------------------------
sub <- try(read_meta(), silent = TRUE)
if (inherits(sub, "try-error")) sub <- read_meta(file.path(SUB_RES, "sample_groups.tsv"))
names(sub)[1] <- "SampleName"
lbl <- setdiff(names(sub), "SampleName")[1]

stat_rows <- list()
for (nm in names(res)) {
  m  <- res[[nm]]
  cs <- intersect(colnames(m), sub$SampleName)
  if (length(cs) < 4) {
    cat("-> ", nm, ": only ", length(cs), " samples matched sample_groups.tsv - skipped\n", sep = "")
    next
  }
  grp <- factor(sub[[lbl]][match(cs, sub$SampleName)])
  keep <- !is.na(grp) & table(grp)[as.character(grp)] >= 3
  cs <- cs[keep]; grp <- droplevels(grp[keep])
  if (nlevels(grp) < 2 || length(cs) < 6) next
  for (ct in rownames(m)) {
    v <- as.numeric(m[ct, cs])
    if (all(is.na(v)) || length(unique(v[is.finite(v)])) < 2) next
    pv <- tryCatch({
      if (nlevels(grp) == 2) wilcox.test(v ~ grp)$p.value
      else kruskal.test(v ~ grp)$p.value
    }, error = function(e) NA_real_)
    stat_rows[[length(stat_rows) + 1L]] <- data.table(
      method = nm, cell_type = ct, test = if (nlevels(grp) == 2) "wilcox" else "kruskal",
      p_value = pv)
  }
}
if (length(stat_rows)) {
  st <- rbindlist(stat_rows)
  st[, fdr_bh := p.adjust(p_value, method = "BH")]
  setorder(st, p_value)
  fwrite(st, file.path(OUT, "celltype_group_statistics.csv"))
  cat("-> celltype_group_statistics.csv (", nrow(st), " tests)\n", sep = "")
}

## ---- 11. group heatmap -------------------------------------------------
agg_done <- FALSE
for (nm in names(res)) {
  m  <- res[[nm]]
  cs <- intersect(colnames(m), sub$SampleName)
  if (length(cs) < 5) next
  grp <- factor(sub[[lbl]][match(cs, sub$SampleName)])
  if (nlevels(droplevels(grp)) < 2) next
  agg <- t(apply(m[, cs, drop = FALSE], 1, function(v) tapply(v, grp, mean, na.rm = TRUE)))
  agg <- agg[apply(agg, 1, function(v) all(is.finite(v)) & sd(v) > 0), , drop = FALSE]
  if (nrow(agg) < 2) next
  png(file.path(OUT, paste0("immune_by_group_heatmap_", nm, ".png")),
      width = 2000, height = 1800, res = 300)
  pheatmap::pheatmap(agg, cluster_rows = TRUE, cluster_cols = TRUE,
                     main = paste0("Mean score by group (", nm, ")"))
  dev.off()
  fwrite(data.frame(cell_type = rownames(agg), agg, check.names = FALSE),
         file.path(OUT, paste0("immune_by_group_", nm, ".tsv")), sep = "\t")
  agg_done <- TRUE
  break
}
if (!agg_done) cat("-> Group heatmap skipped: no method had enough matched samples.\n")

## ---- 12. summary -------------------------------------------------------
writeLines(c(
  "A2 immune / stromal deconvolution summary",
  paste0("generated           : ", Sys.time()),
  paste0("input               : ", inp$source),
  paste0("id type detected    : ", h$id_type, " -> ", nrow(counts), " unique symbols"),
  paste0("samples             : ", ncol(counts)),
  paste0("TPM computable      : ", !all(is.na(inp$length))),
  paste0("methods succeeded   : ", paste(names(res), collapse = ", ")),
  paste0("methods failed      : ",
         paste(unique(diag_dt[status == "FAILED", method]), collapse = ", ")),
  "",
  "Read method_diagnostics.csv first: it records, per method and per input scale,",
  "the real error message, the number of reference genes present, the number of",
  "non-finite values and the value range. The 5000-gene minimum applies to xCell.",
  "",
  "Per-method outputs are saved separately (deconv_*.tsv). A consensus is written",
  "only when celltype_harmonisation.csv supplies a curated cross-method mapping;",
  "it is never substituted by a single method's scores."
), file.path(OUT, "A2_summary.txt"))
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))

## ---- 13. Export all results into a single multi-sheet Excel workbook ---
cat("-> Exporting consolidated Excel report for A2 Immune Deconvolution...\n")

if (exists("rLib") && nzchar(rLib)) {
  .libPaths(c(rLib, .libPaths()))
}

if (!requireNamespace("openxlsx", quietly = TRUE, lib.loc = .libPaths())) {
  install.packages("openxlsx", lib = rLib, repos = "https://cloud.r-project.org", quiet = TRUE)
}

library("openxlsx", character.only = TRUE, lib.loc = .libPaths())

wb_a2 <- createWorkbook()
header_style <- createStyle(textDecoration = "bold", fontColour = "#FFFFFF", fgFill = "#4F81BD")

add_sheet_a2 <- function(wb, sheet_name, df) {
  if (!is.null(df)) {
    dt <- as.data.frame(df)
    if (nrow(dt) > 0) {
      addWorksheet(wb, sheet_name)
      writeData(wb, sheet = sheet_name, x = dt, headerStyle = header_style)
    }
  }
}

# 1. Method Diagnostics & Execution Status
if (exists("diag_dt")) add_sheet_a2(wb_a2, "Method_Diagnostics", diag_dt)

# 2. Individual Deconvolution Method Scores
for (nm in names(res)) {
  m_df <- data.frame(CellType = rownames(res[[nm]]), res[[nm]], check.names = FALSE)
  add_sheet_a2(wb_a2, paste0("Deconv_", nm), m_df)
}

# 3. Consensus & Tumor Purity (if available)
if (file.exists(file.path(OUT, "immune_scores_consensus.tsv"))) {
  consensus_df <- read.delim(file.path(OUT, "immune_scores_consensus.tsv"), check.names = FALSE)
  add_sheet_a2(wb_a2, "Consensus_Scores", consensus_df)
}
if (file.exists(file.path(OUT, "tumor_purity_from_epic.tsv"))) {
  purity_df <- read.delim(file.path(OUT, "tumor_purity_from_epic.tsv"), check.names = FALSE)
  add_sheet_a2(wb_a2, "Tumor_Purity_EPIC", purity_df)
}

# 4. Cross-Method Agreement Matrix
if (exists("co") && is.matrix(co)) {
  co_df <- data.frame(Method = rownames(co), co, check.names = FALSE)
  add_sheet_a2(wb_a2, "Cross_Method_Agreement", co_df)
}

# 5. Group Statistics & Differential Testing
if (exists("st") && nrow(st) > 0) {
  add_sheet_a2(wb_a2, "Group_Statistics", st)
}

# 6. Summary Report Text Sheet
summary_txt_path <- file.path(OUT, "A2_summary.txt")
if (file.exists(summary_txt_path)) {
  sum_lines_a2 <- readLines(summary_txt_path)
  summary_df_a2 <- data.frame(A2_Immune_Deconvolution_Summary = sum_lines_a2, stringsAsFactors = FALSE)
  add_sheet_a2(wb_a2, "Summary_Report", summary_df_a2)
}

# Save the final A2 workbook
excel_a2_path <- file.path(OUT, "A2_immune_deconvolution_complete_results.xlsx")
saveWorkbook(wb_a2, excel_a2_path, overwrite = TRUE)
cat("-> Excel report saved successfully ->", excel_a2_path, "\n")

msg("A2: Immune deconvolution done -> ", OUT)
