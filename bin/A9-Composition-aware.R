#!/usr/bin/env Rscript
# A9_composition_de.R  -- DE with and without cell-composition covariates
# Consumes : readcounts.RDS (workDir or <SUB_RES>) | CombinedCounts.featureCounts, sample_groups.tsv,
#            A2 output  <OUT_BASE>/A2_immune/{immune_scores_consensus.tsv | deconv_<method>.tsv}  (cell types x samples)
# Produces : DE_standard.csv, DE_composition_adjusted.csv, dds_*.RDS, de_overlap.csv, de_overlap_venn.png,
#            composition_covariates.tsv, variance_partition.csv, variance_partition_plot.png, A9_summary.txt
# Args     : [1] workDir [2] rLib [3] binPath [4] results subfolder [5] optional group column name
myargs <- commandArgs(trailingOnly = TRUE)
if (length(myargs) < 4) stop("Usage: Rscript A9-Composition-aware.R <workDir> <rLib> <binPath> <resultsSubfolder> [groupCol]")
workDir <- myargs[1]; rLib <- myargs[2]; binPath <- myargs[3]; subResName <- myargs[4]
setwd(workDir); .libPaths(c(rLib, .libPaths()))
source(file.path(binPath, "00_common.R"))
suppressPackageStartupMessages({ library(DESeq2); library(data.table); library(ggplot2)
  library(variancePartition); library(BiocParallel) })

CFG <- list(var_explained = 0.80, max_pcs = 5, min_count = 10, min_samples = 3,
            sub_res = file.path(workDir, subResName),
            immune_dir = file.path(workDir, "ML_Results/A2_immune"),
            out_dir = file.path(workDir, "ML_Results/A9_composition_de"))
dir.create(CFG$out_dir, recursive = TRUE, showWarnings = FALSE)
LOG <- file(file.path(CFG$out_dir, "output.txt"), open = "wt")
say <- function(...) { m <- paste0(...); cat(m, "\n"); cat(m, "\n", file = LOG) }

## 1 ---- counts + metadata --------------------------------------------------
load_counts <- function() {
  for (f in c(file.path(workDir, "readcounts.RDS"), file.path(CFG$sub_res, "readcounts.RDS"),
              file.path(workDir, "readcounts.rds"))) if (file.exists(f)) {
                x <- readRDS(f)
                if (inherits(x, "DESeqDataSet")) x <- DESeq2::counts(x)
                if (inherits(x, "DGEList")) x <- x$counts
                if (is.data.frame(x)) {
                  if (!is.numeric(x[[1]])) { rn <- x[[1]]; x <- as.matrix(x[, -1, drop = FALSE]); rownames(x) <- rn } else x <- as.matrix(x)
                }
                m <- as.matrix(x); storage.mode(m) <- "double"; colnames(m) <- norm_ids(colnames(m))
                say("counts from ", f); return(m)
              }
  fc <- file.path(workDir, "CombinedCounts.featureCounts")
  if (file.exists(fc)) { say("counts from ", fc); return(read_counts(fc)) }
  stop("Neither readcounts.RDS nor CombinedCounts.featureCounts found")
}
counts <- round(load_counts())
meta <- read_meta(); rownames(meta) <- meta$SampleName
GROUP <- if (length(myargs) >= 5 && nzchar(myargs[5]) && myargs[5] %in% names(meta)) myargs[5] else setdiff(names(meta), "SampleName")[1]
BATCH <- intersect(c("batch", "Batch"), names(meta))[1]
common <- intersect(colnames(counts), rownames(meta))
if (length(common) < 6) stop("Fewer than 6 samples shared between counts and sample_groups.tsv")
meta <- meta[common, , drop = FALSE]; counts <- counts[, common, drop = FALSE]
meta[[GROUP]] <- factor(meta[[GROUP]])
if (nlevels(meta[[GROUP]]) != 2) say("NOTE: group '", GROUP, "' has ", nlevels(meta[[GROUP]]), " levels; first non-reference coefficient is used")
say("input: ", nrow(counts), " genes x ", ncol(counts), " samples; group column = ", GROUP)

## 2 ---- composition covariates from A2 ------------------------------------
imm_f <- c(file.path(CFG$immune_dir, "immune_scores_consensus.tsv"),
           file.path(CFG$immune_dir, paste0("deconv_", c("mcp_counter", "epic", "quantiseq", "xcell", "cibersort_abs"), ".tsv")))
imm_f <- imm_f[file.exists(imm_f)][1]
covs <- character(0)
if (!is.na(imm_f)) {
  imm <- fread(imm_f, data.table = FALSE, check.names = FALSE)
  rownames(imm) <- imm[[1]]; imm <- as.matrix(imm[, -1, drop = FALSE])      # cell types x samples
  colnames(imm) <- norm_ids(colnames(imm))
  sh <- intersect(colnames(imm), rownames(meta))
  X  <- t(imm[, sh, drop = FALSE])                                          # samples x cell types
  X  <- X[, apply(X, 2, function(v) isTRUE(sd(v, na.rm = TRUE) > 0)), drop = FALSE]
  X  <- X[complete.cases(X), , drop = FALSE]
  if (nrow(X) >= 6 && ncol(X) >= 2) {
    pc <- prcomp(X, center = TRUE, scale. = TRUE)
    ve <- cumsum(pc$sdev^2) / sum(pc$sdev^2)
    k  <- min(max(which(ve >= CFG$var_explained)[1], 2), CFG$max_pcs, ncol(pc$x), nrow(X) - 3)
    comp <- data.frame(sample = rownames(pc$x), pc$x[, seq_len(k), drop = FALSE])
    names(comp)[-1] <- paste0("compPC", seq_len(k))
    fwrite(comp, file.path(CFG$out_dir, "composition_covariates.tsv"), sep = "\t")
    meta <- merge(meta, comp, by.x = "row.names", by.y = "sample", all = FALSE)
    rownames(meta) <- meta$Row.names; meta$Row.names <- NULL
    counts <- counts[, rownames(meta), drop = FALSE]
    covs <- grep("^compPC", colnames(meta), value = TRUE)
    say("composition source: ", basename(imm_f), "; PCs retained: ", k, " (", round(100 * ve[k], 1), "% variance); samples: ", ncol(counts))
  } else say("WARNING: too few samples/cell types in ", basename(imm_f), " - composition adjustment skipped")
} else say("WARNING: no A2 immune output found in ", CFG$immune_dir, " - covariate-free comparison only")
if (!is.na(BATCH) && nlevels(factor(meta[[BATCH]])) > 1 &&
    nlevels(factor(meta[[BATCH]])) < nrow(meta) - 2) { meta[[BATCH]] <- factor(meta[[BATCH]]); covs <- c(BATCH, covs) }

## 3 ---- two-pass DE -------------------------------------------------------
fit_de <- function(form, tag) {
  dds <- DESeqDataSetFromMatrix(counts, meta, design = form)
  keep <- rowSums(counts(dds) >= CFG$min_count) >= max(CFG$min_samples, floor(0.25 * ncol(dds)))
  dds <- dds[keep, ]; say(tag, ": ", nrow(dds), " genes retained after filtering")
  dds <- DESeq(dds, quiet = TRUE)
  cf  <- grep(GROUP, resultsNames(dds), value = TRUE)[1]
  res <- if (requireNamespace("ashr", quietly = TRUE)) lfcShrink(dds, coef = cf, type = "ashr", quiet = TRUE) else results(dds, name = cf)
  r <- as.data.frame(res); r$gene <- rownames(r)
  fwrite(r, file.path(CFG$out_dir, paste0("DE_", tag, ".csv")))
  saveRDS(dds, file.path(CFG$out_dir, paste0("dds_", tag, ".RDS")))
  r
}
f1 <- as.formula(paste0("~ ", GROUP))
f2 <- as.formula(paste0("~ ", paste(c(covs, GROUP), collapse = " + ")))   # group last = tested coefficient
say("standard design: ", deparse(f1)); say("adjusted design: ", deparse(f2))
r1 <- fit_de(f1, "standard")
r2 <- if (length(covs)) tryCatch(fit_de(f2, "composition_adjusted"),
                                 error = function(e) { say("adjusted model FAILED: ", conditionMessage(e), " (rank-deficient design?)"); NULL }) else NULL
if (is.null(r2)) r2 <- r1

## 4 ---- overlap -----------------------------------------------------------
sig <- function(r) r$gene[which(r$padj < 0.05)]
s1 <- sig(r1); s2 <- sig(r2); sh <- intersect(s1, s2)
dir_agree <- if (length(sh)) mean(sign(r1$log2FoldChange[match(sh, r1$gene)]) == sign(r2$log2FoldChange[match(sh, r2$gene)])) else NA_real_
ov <- data.frame(metric = c("n_sig_standard", "n_sig_composition_adjusted", "n_shared", "jaccard", "direction_agreement"),
                 value = c(length(s1), length(s2), length(sh),
                           if (length(union(s1, s2))) length(sh) / length(union(s1, s2)) else NA_real_, dir_agree))
fwrite(ov, file.path(CFG$out_dir, "de_overlap.csv"))
say("sig standard / adjusted / shared: ", length(s1), " / ", length(s2), " / ", length(sh))
if (requireNamespace("VennDiagram", quietly = TRUE) && length(union(s1, s2)) > 0) {
  futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger")
  v <- VennDiagram::venn.diagram(x = list('Standard DE' = s1, 'Composition-adjusted' = s2), 
                                 filename = NULL,
                                 fill = c("#8DA0CB", "#FC8D62"), main = "Differential Expression Overlap\n(Standard vs. Immune-Adjusted Models)",
                                 main.fontfamily = "sans",
                                 main.cex = 1.4)
  png(file.path(CFG$out_dir, "de_overlap_venn.png"), width = 900, height = 900, res = 130)
  grid::grid.newpage(); grid::grid.draw(v); dev.off()
}

## 5 ---- variance partition (categorical = random effect, numeric = fixed) --
dds0 <- DESeqDataSetFromMatrix(counts, meta, design = ~ 1)
expr_vp <- log2(counts(estimateSizeFactors(dds0), normalized = TRUE) + 1)
expr_vp <- expr_vp[rowSums(expr_vp > 0) > 0, , drop = FALSE]
top <- head(order(apply(expr_vp, 1, var), decreasing = TRUE), 5000)
terms <- c(sprintf("(1|%s)", c(GROUP, covs[!grepl("^compPC", covs)])), covs[grepl("^compPC", covs)])
fvp <- as.formula(paste0("~ ", paste(terms, collapse = " + ")))
nc <- suppressWarnings(parallel::detectCores()); nc <- if (is.na(nc)) 1 else max(1, nc - 1)
BPPARAM <- if (.Platform$OS.type == "windows" || nc == 1) SerialParam() else MulticoreParam(nc)
vp <- tryCatch(variancePartition::fitExtractVarPartModel(expr_vp[top, ], fvp, as.data.frame(meta), BPPARAM = BPPARAM),
               error = function(e) { say("variancePartition FAILED: ", conditionMessage(e)); NULL })
comp_var <- NA_real_
if (!is.null(vp)) {
  fwrite(data.frame(gene = rownames(vp), as.data.frame(vp)), file.path(CFG$out_dir, "variance_partition.csv"))
  png(file.path(CFG$out_dir, "variance_partition_plot.png"), width = 1100, height = 800, res = 130)
  print(variancePartition::plotVarPart(variancePartition::sortCols(vp), 
                                       main = "Variance explained (top 5000 variable genes)"))
  dev.off()
  cc <- intersect(grep("^compPC", covs, value = TRUE), colnames(vp))
  if (length(cc)) comp_var <- 100 * mean(rowSums(as.data.frame(vp)[, cc, drop = FALSE]))
}

sink(file.path(CFG$out_dir, "A9_summary.txt"))
cat("A9 composition-aware differential expression\n")
cat("group column      : ", GROUP, "\n")
cat("standard design   : ", deparse(f1), "\n")
cat("adjusted design   : ", deparse(f2), "\n")
cat("composition source: ", ifelse(is.na(imm_f), "none", imm_f), "\n")
cat("significant genes : standard ", length(s1), " | adjusted ", length(s2), " | shared ", length(sh), "\n")
cat("direction agreement on shared genes: ", round(dir_agree, 3), "\n")
cat("Mean variance explained by composition PCs: ", round(comp_var, 2), "%\n", sep = "")
sink()
writeLines(capture.output(sessionInfo()), file.path(CFG$out_dir, "sessionInfo.txt"))

## 7 ---- Export all results into a single multi-sheet Excel workbook ---
say("Exporting consolidated Excel report for A9 Composition-Aware DE...")

if (exists("rLib") && nzchar(rLib)) {
  .libPaths(c(rLib, .libPaths()))
}

if (!requireNamespace("openxlsx", quietly = TRUE, lib.loc = .libPaths())) {
  install.packages("openxlsx", lib = rLib, repos = "https://cloud.r-project.org", quiet = TRUE)
}

library("openxlsx", character.only = TRUE, lib.loc = .libPaths())

wb_a9 <- openxlsx::createWorkbook()
header_style <- openxlsx::createStyle(textDecoration = "bold", fontColour = "#FFFFFF", fgFill = "#4F81BD")

add_sheet_a9 <- function(wb, sheet_name, df) {
  if (!is.null(df)) {
    dt <- as.data.frame(df)
    if (nrow(dt) > 0) {
      openxlsx::addWorksheet(wb, sheet_name)
      openxlsx::writeData(wb, sheet = sheet_name, x = dt, headerStyle = header_style)
    }
  }
}

# 1. Standard Differential Expression Results
de_std_path <- file.path(CFG$out_dir, "DE_standard.csv")
if (file.exists(de_std_path)) {
  add_sheet_a9(wb_a9, "DE_Standard", data.table::fread(de_std_path))
}

# 2. Composition-Adjusted Differential Expression Results
de_adj_path <- file.path(CFG$out_dir, "DE_composition_adjusted.csv")
if (file.exists(de_adj_path)) {
  add_sheet_a9(wb_a9, "DE_Composition_Adjusted", data.table::fread(de_adj_path))
}

# 3. Model Overlap & Metrics Comparison
de_ov_path <- file.path(CFG$out_dir, "de_overlap.csv")
if (file.exists(de_ov_path)) {
  add_sheet_a9(wb_a9, "DE_Overlap_Metrics", data.table::fread(de_ov_path))
}

# 4. Composition Covariates (Eigen-vectors / Principal Components)
comp_cov_path <- file.path(CFG$out_dir, "composition_covariates.tsv")
if (file.exists(comp_cov_path)) {
  add_sheet_a9(wb_a9, "Composition_Covariates", data.table::fread(comp_cov_path))
}

# 5. Variance Partitioning Results
var_part_path <- file.path(CFG$out_dir, "variance_partition.csv")
if (file.exists(var_part_path)) {
  add_sheet_a9(wb_a9, "Variance_Partition", data.table::fread(var_part_path))
}

# 6. Summary Report Sheet
summary_txt_path <- file.path(CFG$out_dir, "A9_summary.txt")
if (file.exists(summary_txt_path)) {
  sum_lines_a9 <- readLines(summary_txt_path)
  summary_df_a9 <- data.frame(A9_Composition_DE_Summary = sum_lines_a9, stringsAsFactors = FALSE)
  add_sheet_a9(wb_a9, "Summary_Report", summary_df_a9)
}

# Save final workbook
excel_a9_path <- file.path(CFG$out_dir, "A9_composition_de_complete_results.xlsx")
openxlsx::saveWorkbook(wb_a9, excel_a9_path, overwrite = TRUE)
say("Excel report saved successfully -> ", excel_a9_path)
close(LOG)






# #!/usr/bin/env Rscript
# # A9_composition_de.R
# # Consumes : readcounts.RDS, sample_groups.tsv, A2 immune scores
# # Produces : DE_standard.csv, DE_composition_adjusted.csv, dds_*.RDS,
# #            de_overlap.csv, de_overlap_venn.png, composition_covariates.tsv,
# #            variance_partition.csv, variance_partition_plot.png,
# #            A9_summary.txt, sessionInfo.txt
# 
# suppressPackageStartupMessages({
#   library(DESeq2); library(data.table); library(ggplot2)
#   library(variancePartition); library(BiocParallel)
# })
# 
# CFG <- list(
#   counts_rds   = "readcounts.RDS",
#   meta_tsv     = "sample_groups.tsv",
#   group_col    = "group",
#   batch_col    = "batch",
#   immune_files = c("DownstreamAnalysis/A2_immune/immune_scores.tsv",
#                    "DownstreamAnalysis/A2_immune/immune_by_group_mcp_counter.tsv"),
#   var_explained= 0.80,     # PCs of composition matrix to retain
#   max_pcs      = 5,
#   min_count    = 10,
#   min_samples  = 3,
#   out_dir      = "DownstreamAnalysis/A9_composition_de"
# )
# dir.create(CFG$out_dir, recursive = TRUE, showWarnings = FALSE)
# LOG <- file(file.path(CFG$out_dir, "output.txt"), open = "wt")
# say <- function(...) { m <- paste0(...); cat(m, "\n"); cat(m, "\n", file = LOG) }
# 
# ## 1 ---- input ------------------------------------------------------------
# counts <- readRDS(CFG$counts_rds)
# counts <- as.matrix(counts)
# meta   <- fread(CFG$meta_tsv, data.table = FALSE)
# rownames(meta) <- meta[[1]]
# meta <- meta[intersect(colnames(counts), rownames(meta)), , drop = FALSE]
# counts <- counts[, rownames(meta), drop = FALSE]
# say("input: ", nrow(counts), " genes x ", ncol(counts), " samples")
# 
# ## 2 ---- composition covariates from A2 ----------------------------------
# imm_f <- CFG$immune_files[file.exists(CFG$immune_files)][1]
# covs  <- character(0)
# if (!is.na(imm_f)) {
#   imm <- fread(imm_f, data.table = FALSE)
#   rownames(imm) <- imm[[1]]; imm <- as.matrix(imm[, -1, drop = FALSE])
#   sh  <- intersect(rownames(imm), rownames(meta))
#   X   <- t(imm[sh, , drop = FALSE])
#   X   <- X[, apply(X, 2, sd, na.rm = TRUE) > 0, drop = FALSE]
#   X   <- X[complete.cases(X), , drop = FALSE]
#   pc  <- prcomp(X, center = TRUE, scale. = TRUE)
#   ve  <- cumsum(pc$sdev^2) / sum(pc$sdev^2)
#   k   <- min(max(which(ve >= CFG$var_explained)[1], 2), CFG$max_pcs, ncol(pc$x))
#   comp <- data.frame(sample = rownames(pc$x), pc$x[, seq_len(k), drop = FALSE])
#   names(comp)[-1] <- paste0("compPC", seq_len(k))
#   fwrite(comp, file.path(CFG$out_dir, "composition_covariates.tsv"), sep = "\t")
#   meta <- merge(meta, comp, by.x = "row.names", by.y = "sample", all.x = TRUE)
#   rownames(meta) <- meta$Row.names; meta$Row.names <- NULL
#   meta <- meta[colnames(counts), , drop = FALSE]
#   covs <- grep("^compPC", colnames(meta), value = TRUE)
#   say("composition PCs retained: ", k, " (", round(100 * ve[k], 1), "% variance)")
# } else {
#   say("WARNING: no A2 immune output found - running covariate-free comparison only")
# }
# if (CFG$batch_col %in% colnames(meta)) covs <- c(CFG$batch_col, covs)
# 
# ## 3 ---- two-pass DE -----------------------------------------------------
# fit_de <- function(form, tag) {
#   dds <- DESeqDataSetFromMatrix(counts, meta, design = form)
#   keep <- rowSums(counts(dds) >= CFG$min_count) >=
#     max(CFG$min_samples, floor(0.25 * ncol(dds)))
#   dds <- dds[keep, ]
#   say(tag, ": ", nrow(dds), " genes retained after filtering")
#   dds <- DESeq(dds, quiet = TRUE)
#   rn  <- resultsNames(dds)
#   cf  <- rn[grep(CFG$group_col, rn)][1]
#   res <- lfcShrink(dds, coef = cf, type = "ashr", quiet = TRUE)
#   r   <- as.data.frame(res); r$gene <- rownames(r)
#   fwrite(r, file.path(CFG$out_dir, paste0("DE_", tag, ".csv")))
#   saveRDS(dds, file.path(CFG$out_dir, paste0("dds_", tag, ".RDS")))
#   r
# }
# f1 <- as.formula(paste0("~ ", CFG$group_col))
# f2 <- as.formula(paste0("~ ", paste(c(CFG$group_col, covs), collapse = " + ")))
# say("standard design    : ", deparse(f1))
# say("adjusted design    : ", deparse(f2))
# 
# r1 <- fit_de(f1, "standard")
# r2 <- if (length(covs)) fit_de(f2, "composition_adjusted") else r1
# 
# ## 4 ---- overlap ---------------------------------------------------------
# s1 <- r1$gene[r1$padj < 0.05 & abs(r1$log2FoldChange) > 0]
# s2 <- r2$gene[r2$padj < 0.05 & abs(r2$log2FoldChange) > 0]
# sh <- intersect(s1, s2)
# dir_agree <- if (length(sh)) mean(sign(r1$log2FoldChange[match(sh, r1$gene)]) ==
#                                     sign(r2$log2FoldChange[match(sh, r2$gene)])) else NA
# ov <- data.frame(
#   metric = c("n_sig_standard", "n_sig_composition_adjusted", "n_shared",
#              "jaccard", "direction_agreement"),
#   value  = c(length(s1), length(s2), length(sh),
#              if (length(union(s1, s2))) length(sh) / length(union(s1, s2)) else NA,
#              dir_agree))
# fwrite(ov, file.path(CFG$out_dir, "de_overlap.csv"))
# say("sig standard / adjusted / shared: ", length(s1), " / ", length(s2), " / ", length(sh))
# say("direction agreement: ", round(dir_agree, 3))
# 
# if (requireNamespace("VennDiagram", quietly = TRUE)) {
#   VennDiagram::venn.diagram(x = list(standard = s1, adjusted = s2), filename = NULL,
#                             fill = c("#8DA0CB", "#FC8D62"), main = "Significant genes: standard vs adjusted") |>
#     (\(p) png(file.path(CFG$out_dir, "de_overlap_venn.png"), width = 900, height = 900, res = 130))()
# }
# 
# ## 5 ---- variance partition ---------------------------------------------
# dds0 <- DESeqDataSetFromMatrix(counts, meta, design = ~ 1)
# expr_vp <- log2(counts(dds0, normalized = TRUE) + 1)
# top <- head(order(apply(expr_vp, 1, var), decreasing = TRUE), 5000)
# fvp <- as.formula(paste0("~ ", paste(c(CFG$group_col, covs), collapse = " + ")))
# BPPARAM <- BiocParallel::MulticoreParam(max(1, parallel::detectCores() - 1))
# vp <- variancePartition::fitExtractVarPartModel(expr_vp[top, ], fvp, meta, BPPARAM = BPPARAM)
# fwrite(data.frame(gene = rownames(vp), as.data.frame(vp)),
#        file.path(CFG$out_dir, "variance_partition.csv"))
# png(file.path(CFG$out_dir, "variance_partition_plot.png"), width = 1100, height = 800, res = 130)
# print(variancePartition::plotVarPart(variancePartition::sortCols(vp),
#                                      main = "Variance explained (top 5000 variable genes)"))
# dev.off()
# 
# sink(file.path(CFG$out_dir, "A9_summary.txt"))
# cat("A9 composition-aware differential expression\n")
# cat("standard design   : ", deparse(f1), "\n")
# cat("adjusted design   : ", deparse(f2), "\n")
# cat("composition source: ", ifelse(is.na(imm_f), "none", imm_f), "\n")
# cat("significant genes : standard ", length(s1), " | adjusted ", length(s2),
#     " | shared ", length(sh), "\n")
# cat("direction agreement on shared genes: ", round(dir_agree, 3), "\n\n")
# cat("Mean variance explained by composition PCs: ",
#     round(100 * mean(rowSums(vp[, covs[grepl("^compPC", covs)], drop = FALSE])), 2),
#     "%\n", sep = "")
# sink()
# writeLines(capture.output(sessionInfo()), file.path(CFG$out_dir, "sessionInfo.txt"))
# close(LOG)