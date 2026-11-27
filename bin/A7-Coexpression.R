#!/usr/bin/env Rscript
# A7_coexpression.R  (WGCNA)
# Consumes : <SUB_RES>/vst_data.rds | rld_data.rds | CPM_Matrix.tsv, sample_groups.tsv,
#            optional <OUT_BASE>/A3_pathways/pathway_activity_matrix.tsv
# Produces : module_eigengenes.tsv, module_trait_correlation.csv, module_dendrogram.png, module_assignment.tsv,
#            module_membership_kME.tsv, module_pathway_correlation.csv, soft_threshold_fit.csv,
#            module_trait_heatmap.png, sample_dendrogram.png, A7_summary.txt, sessionInfo.txt
# Args     : [1] workDir [2] rLib [3] binPath [4] results subfolder
# One-time install (not run here):
#   BiocManager::install(c("WGCNA","pheatmap","AnnotationDbi","org.Hs.eg.db"))
myargs <- commandArgs(trailingOnly = TRUE)
if (length(myargs) < 4) stop("Usage: Rscript A7-Coexpression.R <workDir> <rLib> <binPath> <resultsSubfolder>")
workDir <- myargs[1]; 
rLib <- myargs[2]; 
binPath <- myargs[3]; 
subResName <- myargs[4]
setwd(workDir); 
.libPaths(c(rLib, .libPaths()))
source(file.path(binPath, "00_common.R"))
suppressPackageStartupMessages({ library(WGCNA); library(data.table); library(pheatmap); library(ggplot2) })
# >>> Explicitly assign WGCNA::cor to global environment <<<
# This ensures internal calls in blockwiseModules and pickSoftThreshold use WGCNA's cor
cor <- WGCNA::cor
WGCNA::allowWGCNAThreads(2); 
options(stringsAsFactors = FALSE)

CFG <- list(
  top_n_genes = 8000, max_block_size = 10000, min_module_size = 30,
  merge_cut_height = 0.25, r2_target = 0.80, soft_power = NULL,
  sub_res = file.path(workDir, subResName),
  out_dir = file.path(workDir, "ML_Results/A7_coexpression"),
  pathway_matrix = file.path(workDir, "ML_Results/A3_pathways", "pathway_activity_matrix.tsv"))
dir.create(CFG$out_dir, recursive = TRUE, showWarnings = FALSE)
LOG <- file(file.path(CFG$out_dir, "output.txt"), open = "wt")
say <- function(...) { m <- paste0(...); cat(m, "\n"); cat(m, "\n", file = LOG) }

## 1 ---- load -----------------------------------------------------------
expr <- load_expr_symbols(CFG$sub_res)
say("input: ", nrow(expr), " genes x ", ncol(expr), " samples")
meta <- read_meta(); rownames(meta) <- meta$SampleName
common <- intersect(colnames(expr), rownames(meta))
if (length(common) < 6) stop("Fewer than 6 samples shared between expression and sample_groups.tsv")
expr <- expr[, common, drop = FALSE]; meta <- meta[common, , drop = FALSE]
if (length(common) < 15) say("WARNING: WGCNA recommends >= 15 samples; n = ", length(common), " - modules will be unstable")
datExpr <- t(expr)

## 2 ---- variance filter ------------------------------------------------
if (!is.null(CFG$top_n_genes) && CFG$top_n_genes < ncol(datExpr)) {
  keep <- order(apply(datExpr, 2, stats::mad), decreasing = TRUE)[seq_len(CFG$top_n_genes)]
  datExpr <- datExpr[, keep, drop = FALSE]; say("Retained top ", CFG$top_n_genes, " genes by MAD")
}

## 3 ---- QC ---------------------------------------------------------------
gsg <-WGCNA:: goodSamplesGenes(datExpr, verbose = 0)
if (!gsg$allOK) {
  say("removing ", sum(!gsg$goodGenes), " genes and ", sum(!gsg$goodSamples), " samples flagged by goodSamplesGenes")
  datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes, drop = FALSE]
}
meta <- meta[rownames(datExpr), , drop = FALSE]          # keep metadata aligned with surviving samples
png(file.path(CFG$out_dir, "sample_dendrogram.png"), width = 2000, height = 1000, res = 150)
par(mar = c(7, 5, 3, 2))
plot(hclust(dist(datExpr), method = "average"), main = "Sample clustering to detect outliers", sub = "", xlab = "", cex = 0.45, las=2)
dev.off()

## 4 ---- soft threshold ---------------------------------------------------
if (is.null(CFG$soft_power)) {
  sft <- WGCNA::pickSoftThreshold(datExpr, powerVector = 1:20, networkType = "signed hybrid",
                           RsquaredCut = CFG$r2_target, verbose = 0)
  tab <- sft$fitIndices
  fit <- -sign(tab$slope) * tab$SFT.R.sq
  ok  <- which(fit >= CFG$r2_target)
  CFG$soft_power <- if (length(ok)) min(tab$Power[ok]) else tab$Power[which.max(fit)]
  fwrite(tab, file.path(CFG$out_dir, "soft_threshold_fit.csv"))
  png(file.path(CFG$out_dir, "soft_threshold_plot.png"), width = 1600, height = 800, res = 150)
  par(mfrow = c(1, 2), mar = c(5, 5, 3, 2))
  plot(tab$Power, fit, type = "b", pch = 19, col = "darkblue", 
       xlab = "Soft Threshold (power)", ylab = "Scale Free Topology Model Fit (R^2)"); abline(h = CFG$r2_target, col = "red", lty = 2, lwd = 2)
  plot(tab$Power, tab$mean.k., type = "b", xlab = "Soft Threshold (power)", ylab = "Mean Connectivity", main = "Mean Connectivity vs. Power")
  dev.off()
}
say("Selected soft power = ", CFG$soft_power)

## 5 ---- network ----------------------------------------------------------
net <- WGCNA::blockwiseModules(datExpr, power = CFG$soft_power, networkType = "signed hybrid", TOMType = "signed",
                        minModuleSize = CFG$min_module_size, reassignThreshold = 0,
                        mergeCutHeight = CFG$merge_cut_height, numericLabels = TRUE,
                        pamRespectsDendro = FALSE, maxBlockSize = CFG$max_block_size,
                        saveTOMs = FALSE, verbose = 0)
colors <- labels2colors(net$colors)
say("modules detected (incl. grey): ", length(unique(colors)))
png(file.path(CFG$out_dir, "module_dendrogram.png"), width = 2000, height = 1100, res = 150)
WGCNA::plotDendroAndColors(net$dendrograms[[1]], colors[net$blockGenes[[1]]], "Module colours",
                    dendroLabels = FALSE, hang = 0.03, addGuide = TRUE, guideHang = 0.05,
                    main = "Gene Clustering Dendrogram & Co-Expression Modules")
dev.off()

## 6 ---- eigengenes & Hubgenes / kME / assignment -------------------------------------
MEs <- WGCNA::orderMEs(moduleEigengenes(datExpr, colors)$eigengenes)
colnames(MEs) <- sub("^ME", "ME_", colnames(MEs))
fwrite(data.frame(sample = rownames(MEs), MEs), file.path(CFG$out_dir, "module_eigengenes.tsv"), sep = "\t")
kME <- WGCNA::signedKME(datExpr, MEs, corFnc = "cor", corOptions = "use = 'p'")
fwrite(data.frame(gene = rownames(kME), kME), file.path(CFG$out_dir, "module_membership_kME.tsv"), sep = "\t")
mod_assign <- data.frame(gene = colnames(datExpr), module_colour = colors, module_label = paste0("ME_", colors))
fwrite(mod_assign, file.path(CFG$out_dir, "module_assignment.tsv"), sep = "\t")

# Hub gene identification (highest kME per module)
hub_list <- list()
for (m in unique(colors)) {
  if (m == "grey") next
  m_genes <- mod_assign$gene[mod_assign$module_colour == m]
  kme_col <- paste0("kME_ME_", m)
  if (kme_col %in% colnames(kME)) {
    sub_kme <- kME[m_genes, kme_col, drop = FALSE]
    top_hubs <- rownames(sub_kme)[order(sub_kme[, 1], decreasing = TRUE)[1:min(10, nrow(sub_kme))]]
    hub_list[[m]] <- data.frame(module = m, rank = 1:length(top_hubs), gene = top_hubs, kME = sub_kme[top_hubs, 1])
  }
}
hub_df <- do.call(rbind, hub_list)

## 7 ---- module-trait: every sample_groups.tsv column; factors -> 0/1 dummies
tr_list <- list()
for (cn in setdiff(names(meta), "SampleName")) {
  v <- meta[[cn]]
  if (is.numeric(v) && length(unique(v)) > 2) { tr_list[[cn]] <- v; next }
  f <- factor(v); if (nlevels(f) < 2 || nlevels(f) > 8) next
  for (lv in (if (nlevels(f) == 2) levels(f)[2] else levels(f)))
    tr_list[[paste0(cn, "_", lv)]] <- as.numeric(f == lv)
}
if (!length(tr_list)) stop("No usable trait columns in sample_groups.tsv")
traits <- as.data.frame(tr_list, check.names = FALSE)
MEcor  <- WGCNA::cor(MEs, traits, use = "p")
MEpval <- WGCNA::corPvalueStudent(MEcor, nrow(datExpr))
MEpadj <- matrix(p.adjust(MEpval, "BH"), nrow = nrow(MEpval), dimnames = dimnames(MEpval))
long <- data.frame(module = rep(rownames(MEcor), times = ncol(MEcor)), trait = rep(colnames(MEcor), each = nrow(MEcor)),
                   r = as.vector(MEcor), p = as.vector(MEpval), padj = as.vector(MEpadj))
long <- long[order(long$padj), ]
fwrite(long, file.path(CFG$out_dir, "module_trait_correlation.csv"))
txt <- matrix(sprintf("%.2f\n(%.1e)", MEcor, MEpadj), nrow = nrow(MEcor))
png(file.path(CFG$out_dir, "module_trait_heatmap.png"), width = 1600, height = 1800, res = 150)
pheatmap(MEcor, display_numbers = txt, cluster_rows = nrow(MEcor) > 1, cluster_cols = ncol(MEcor) > 1,
         main = "Module eigengene - trait relationships (Pearson r, BH-adjusted p)")
dev.off()

## 8 ---- module vs A3 pathways ---------------------------------------------
if (file.exists(CFG$pathway_matrix)) {
  pw <- fread(CFG$pathway_matrix, data.table = FALSE, check.names = FALSE)
  rownames(pw) <- pw[[1]]; pw <- as.matrix(pw[, -1, drop = FALSE])
  sh <- intersect(rownames(MEs), colnames(pw))
  if (length(sh) > 3) {
    rc <- WGCNA::cor(MEs[sh, , drop = FALSE], t(pw[, sh, drop = FALSE]), use = "p")
    pc <- WGCNA::corPvalueStudent(rc, length(sh))
    pa <- matrix(p.adjust(pc, "BH"), nrow = nrow(pc), dimnames = dimnames(pc))
    lp <- data.frame(module = rep(rownames(rc), times = ncol(rc)), pathway = rep(colnames(rc), each = nrow(rc)),
                     r = as.vector(rc), p = as.vector(pc), padj = as.vector(pa))
    fwrite(lp[order(lp$padj), ], file.path(CFG$out_dir, "module_pathway_correlation.csv"))
    say("module-pathway correlations written for ", length(sh), " shared samples")
  }
} else say("A3 pathway matrix not found - module/pathway step skipped")

## 9 ---- summary -----------------------------------------------------------
sz <- sort(table(colors), decreasing = TRUE)
sig <- long[!is.na(long$padj) & long$padj < 0.05, ]
sink(file.path(CFG$out_dir, "A7_summary.txt"))
cat("A7 co-expression module summary\n")
cat("input matrix      : ", nrow(expr), "genes x", ncol(expr), "samples\n")
cat("genes in network  : ", ncol(datExpr), "\n")
cat("soft power        : ", CFG$soft_power, "\n")
cat("min module size   : ", CFG$min_module_size, "\n")
cat("merge cut height  : ", CFG$merge_cut_height, " (eigengene r > ", 1 - CFG$merge_cut_height, ")\n", sep = "")
cat("modules detected  : ", length(sz), "\n\n")
print(sz)
cat("\nTop module-trait associations (BH padj < 0.05):\n")
print(head(sig, 25))
sink()
writeLines(capture.output(sessionInfo()), file.path(CFG$out_dir, "sessionInfo.txt"))

## ---- 10. Export all results into a single multi-sheet Excel workbook ---
say("Exporting consolidated Excel report for A7 Co-expression...")

if (!requireNamespace("openxlsx", quietly = TRUE, lib.loc = .libPaths())) {
  install.packages("openxlsx", lib = rLib, repos = "https://cloud.r-project.org", quiet = TRUE)
}

library("openxlsx", character.only = TRUE, lib.loc = .libPaths())

wb_a7 <- createWorkbook()
header_style <- createStyle(textDecoration = "bold", fontColour = "#FFFFFF", fgFill = "#4F81BD")

add_sheet_a7 <- function(wb, sheet_name, df) {
  if (!is.null(df)) {
    dt <- as.data.frame(df)
    if (nrow(dt) > 0) {
      addWorksheet(wb, sheet_name)
      writeData(wb, sheet = sheet_name, x = dt, headerStyle = header_style)
    }
  }
}

# 1. Soft Threshold Fit Table
sft_fit_path <- file.path(CFG$out_dir, "soft_threshold_fit.csv")
if (file.exists(sft_fit_path)) add_sheet_a7(wb_a7, "Soft_Threshold_Fit", fread(sft_fit_path))

# 2. Module Assignments
mod_assign_path <- file.path(CFG$out_dir, "module_assignment.tsv")
if (file.exists(mod_assign_path)) add_sheet_a7(wb_a7, "Module_Assignment", fread(mod_assign_path))

# 3. Module Eigengenes
mes_path <- file.path(CFG$out_dir, "module_eigengenes.tsv")
if (file.exists(mes_path)) add_sheet_a7(wb_a7, "Module_Eigengenes", fread(mes_path))

# 4. Module Membership (kME)
kme_path <- file.path(CFG$out_dir, "module_membership_kME.tsv")
if (file.exists(kme_path)) add_sheet_a7(wb_a7, "Module_Membership_kME", fread(kme_path))

# 5. Module-Trait Correlations
mod_trait_path <- file.path(CFG$out_dir, "module_trait_correlation.csv")
if (file.exists(mod_trait_path)) add_sheet_a7(wb_a7, "Module_Trait_Correlation", fread(mod_trait_path))

# 6. Module-Pathway Correlations (if run)
mod_pw_path <- file.path(CFG$out_dir, "module_pathway_correlation.csv")
if (file.exists(mod_pw_path)) add_sheet_a7(wb_a7, "Module_Pathway_Correlation", fread(mod_pw_path))
add_sheet_a7(wb_a7, "Top_Hub_Genes", hub_df)
# 7. Summary Report Sheet
summary_txt_path <- file.path(CFG$out_dir, "A7_summary.txt")
if (file.exists(summary_txt_path)) {
  sum_lines_a7 <- readLines(summary_txt_path)
  summary_df_a7 <- data.frame(A7_Coexpression_Summary = sum_lines_a7, stringsAsFactors = FALSE)
  add_sheet_a7(wb_a7, "Summary_Report", summary_df_a7)
}

# Save final workbook
excel_a7_path <- file.path(CFG$out_dir, "A7_coexpression_complete_results.xlsx")
saveWorkbook(wb_a7, excel_a7_path, overwrite = TRUE)
say("Excel report saved successfully -> ", excel_a7_path)

close(LOG)


















# BiocManager::install(c("WGCNA", "decoupleR", "dorothea", "viper", "variancePartition",
#                        "DESeq2", "apeglm", "ashr", "org.Hs.eg.db", "AnnotationDbi",
#                        "pheatmap", "limma"))
# remotes::install_github("chikinalab/CellCODE")   # optional, for A9 path 3
# 
# 
# # R/utils_expr.R
# suppressPackageStartupMessages({ library(AnnotationDbi); library(org.Hs.eg.db) })
# 
# collapse_median <- function(m) {
#   if (!anyDuplicated(rownames(m))) return(m)
#   s <- sort(unique(rownames(m)))
#   out <- matrix(NA_real_, length(s), ncol(m), dimnames = list(s, colnames(m)))
#   for (i in s) {
#     r <- m[rownames(m) == i, , drop = FALSE]
#     out[i, ] <- if (nrow(r) == 1) r[1, ] else apply(r, 2, median, na.rm = TRUE)
#   }
#   out
# }
# 
# load_expr_symbols <- function(rds = c("vst_data.rds", "rld_data.rds")) {
#   f <- rds[file.exists(rds)][1]
#   if (is.na(f)) stop("No expression rds found in working directory")
#   e <- readRDS(f)
#   if (methods::is(e, "DESeqTransform")) e <- SummarizedExperiment::assay(e)
#   e <- as.matrix(e)
#   if (any(grepl("^ENS", rownames(e)))) {
#     k  <- sub("\\..*$", "", rownames(e))                    # strip version suffix
#     s  <- suppressWarnings(AnnotationDbi::mapIds(
#       org.Hs.eg.db, keys = k, column = "SYMBOL",
#       keytype = "ENSEMBL", multiVals = "first"))
#     ok <- !is.na(s); e <- e[ok, , drop = FALSE]; rownames(e) <- s[ok]
#   }
#   e <- e[!is.na(rownames(e)) & rownames(e) != "", , drop = FALSE]
#   collapse_median(e)                                        # median, per A3 convention
# }
# 
# ####################################################################################
# 
# #!/usr/bin/env Rscript
# # A7_coexpression.R
# # Consumes : vst_data.rds | rld_data.rds, sample_groups.tsv, A3 pathway matrix
# # Produces : module_eigengenes.tsv, module_trait_correlation.csv, module_dendrogram.png,
# #            module_assignment.tsv, module_membership_kME.tsv,
# #            module_pathway_correlation.csv, soft_threshold_fit.csv,
# #            module_trait_heatmap.png, sample_dendrogram.png, A7_summary.txt, sessionInfo.txt
# 
# suppressPackageStartupMessages({
#   library(WGCNA); library(data.table); library(pheatmap); library(ggplot2)
# })
# source("R/utils_expr.R")
# allowWGCNAThreads(); options(stringsAsFactors = FALSE)
# 
# CFG <- list(
#   meta_tsv         = "sample_groups.tsv",
#   group_col        = "group",
#   batch_col        = "batch",
#   trait_cols       = c("group", "batch", "sex", "age", "RIN"),
#   out_dir          = "DownstreamAnalysis/A7_coexpression",
#   top_n_genes      = 8000,      # by MAD; 5000 keeps it inside one block
#   max_block_size   = 10000,     # raise only if RAM allows
#   min_module_size  = 30,
#   merge_cut_height = 0.25,      # 1 - 0.75  -> merges at eigengene r > 0.75
#   r2_target        = 0.80,
#   soft_power       = NULL,      # NULL = auto-select
#   pathway_matrix   = "DownstreamAnalysis/A3_pathways/pathway_activity_matrix.tsv"
# )
# dir.create(CFG$out_dir, recursive = TRUE, showWarnings = FALSE)
# LOG <- file(file.path(CFG$out_dir, "output.txt"), open = "wt")
# say <- function(...) { m <- paste0(...); cat(m, "\n"); cat(m, "\n", file = LOG) }
# 
# ## 1 ---- load, symbol-map, samples x genes ---------------------------------
# expr    <- load_expr_symbols()
# say("input: ", nrow(expr), " genes x ", ncol(expr), " samples")
# datExpr <- t(expr)
# 
# meta <- fread(CFG$meta_tsv, data.table = FALSE)
# rownames(meta) <- meta[[1]]
# meta <- meta[colnames(expr), , drop = FALSE]
# stopifnot(identical(rownames(meta), rownames(datExpr)))
# 
# ## 2 ---- variance filter (MAD) --------------------------------------------
# if (!is.null(CFG$top_n_genes) && CFG$top_n_genes < ncol(datExpr)) {
#   keep <- order(apply(datExpr, 2, mad), decreasing = TRUE)[seq_len(CFG$top_n_genes)]
#   datExpr <- datExpr[, keep, drop = FALSE]
#   say("retained top ", CFG$top_n_genes, " genes by MAD")
# }
# 
# ## 3 ---- sample / gene QC + outlier dendrogram ----------------------------
# gsg <- goodSamplesGenes(datExpr, verbose = 3)
# if (!gsg$allOK) {
#   say("removing ", sum(!gsg$goodGenes), " genes and ",
#       sum(!gsg$goodSamples), " samples flagged by goodSamplesGenes")
#   datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes, drop = FALSE]
# }
# png(file.path(CFG$out_dir, "sample_dendrogram.png"), width = 1500, height = 750, res = 120)
# plot(hclust(dist(datExpr), method = "average"),
#      main = "Sample clustering to detect outliers", sub = "", xlab = "", cex = 0.6)
# dev.off()
# 
# ## 4 ---- soft-threshold selection -----------------------------------------
# if (is.null(CFG$soft_power)) {
#   sft <- pickSoftThreshold(datExpr, powerVector = 1:20,
#                            networkType = "signed hybrid",
#                            RsquaredCut = CFG$r2_target, verbose = 3)
#   tab <- sft$fitIndices
#   fit <- -sign(tab$slope) * tab$SFT.R.sq          # signed scale-free R^2
#   ok  <- which(fit >= CFG$r2_target)
#   CFG$soft_power <- if (length(ok)) min(tab$Power[ok]) else tab$Power[which.max(fit)]
#   fwrite(tab, file.path(CFG$out_dir, "soft_threshold_fit.csv"))
#   png(file.path(CFG$out_dir, "soft_threshold_plot.png"), width = 1200, height = 600, res = 120)
#   par(mfrow = c(1, 2))
#   plot(tab$Power, fit, type = "b", xlab = "soft power",
#        ylab = "scale-free R^2"); abline(h = CFG$r2_target, col = "red")
#   plot(tab$Power, tab$mean.k., type = "b", xlab = "soft power",
#        ylab = "mean connectivity")
#   dev.off()
# }
# say("selected soft power = ", CFG$soft_power)
# 
# ## 5 ---- network construction + module detection --------------------------
# net <- blockwiseModules(
#   datExpr, power = CFG$soft_power,
#   networkType = "signed hybrid", TOMType = "signed",
#   minModuleSize = CFG$min_module_size, reassignThreshold = 0,
#   mergeCutHeight = CFG$merge_cut_height, numericLabels = TRUE,
#   pamRespectsDendro = FALSE, maxBlockSize = CFG$max_block_size,
#   saveTOMs = FALSE, verbose = 3)
# 
# colors <- labels2colors(net$colors)
# say("modules detected (incl. grey): ", length(unique(colors)))
# 
# png(file.path(CFG$out_dir, "module_dendrogram.png"), width = 1700, height = 950, res = 130)
# plotDendroAndColors(net$dendrograms[[1]], colors[net$blockGenes[[1]]],
#                     "Module colours", dendroLabels = FALSE, hang = 0.03,
#                     addGuide = TRUE, guideHang = 0.05)
# dev.off()
# 
# ## 6 ---- eigengenes, kME, module assignment -------------------------------
# MEs0 <- moduleEigengenes(datExpr, colors)$eigengenes
# MEs  <- orderMEs(MEs0)
# colnames(MEs) <- sub("^ME", "ME_", colnames(MEs))
# fwrite(data.frame(sample = rownames(MEs), MEs),
#        file.path(CFG$out_dir, "module_eigengenes.tsv"), sep = "\t")
# 
# kME <- signedKME(datExpr, MEs, corFnc = "cor", corOptions = "use = 'p'")
# fwrite(data.frame(gene = rownames(kME), kME),
#        file.path(CFG$out_dir, "module_membership_kME.tsv"), sep = "\t")
# 
# fwrite(data.frame(gene = colnames(datExpr), module_colour = colors,
#                   module_label = paste0("ME_", net$colors)),
#        file.path(CFG$out_dir, "module_assignment.tsv"), sep = "\t")
# 
# ## 7 ---- module-trait correlation (Wald-equivalent p-values) --------------
# tcols <- intersect(CFG$trait_cols, colnames(meta))
# if (length(tcols) == 0) { tcols <- CFG$group_col; say("WARNING: only group found in metadata") }
# traits <- data.frame(lapply(meta[, tcols, drop = FALSE], function(x)
#   if (is.numeric(x)) x else as.numeric(as.factor(x)) - 1))
# names(traits) <- tcols
# 
# MEcor  <- cor(MEs, traits, use = "p")
# MEpval <- corPvalueStudent(MEcor, nrow(datExpr))
# MEpadj <- matrix(p.adjust(MEpval, "BH"), nrow = nrow(MEpval),
#                  dimnames = dimnames(MEpval))
# 
# long <- data.frame(
#   module = rep(rownames(MEcor), times = ncol(MEcor)),
#   trait  = rep(colnames(MEcor), each  = nrow(MEcor)),
#   r      = as.vector(MEcor), p = as.vector(MEpval), padj = as.vector(MEpadj))
# fwrite(long[order(long$padj), ], file.path(CFG$out_dir, "module_trait_correlation.csv"))
# 
# txt <- matrix(sprintf("%.2f\n(%.1e)", MEcor, MEpadj), nrow = nrow(MEcor))
# png(file.path(CFG$out_dir, "module_trait_heatmap.png"), width = 1300, height = 1700, res = 130)
# pheatmap(MEcor, display_numbers = txt, cluster_rows = TRUE, cluster_cols = TRUE,
#          main = "Module eigengene - trait relationships (r, BH-adjusted p)")
# dev.off()
# 
# ## 8 ---- module vs A3 pathway activity -----------------------------------
# if (file.exists(CFG$pathway_matrix)) {
#   pw <- fread(CFG$pathway_matrix, data.table = FALSE)
#   rownames(pw) <- pw[[1]]; pw <- as.matrix(pw[, -1, drop = FALSE])
#   sh <- intersect(rownames(MEs), colnames(pw))
#   if (length(sh) > 3) {
#     rc <- cor(MEs[sh, , drop = FALSE], t(pw[, sh, drop = FALSE]), use = "p")
#     pc <- corPvalueStudent(rc, length(sh))
#     pa <- matrix(p.adjust(pc, "BH"), nrow = nrow(pc), dimnames = dimnames(pc))
#     lp <- data.frame(module = rep(rownames(rc), times = ncol(rc)),
#                      pathway = rep(colnames(rc), each = nrow(rc)),
#                      r = as.vector(rc), p = as.vector(pc), padj = as.vector(pa))
#     fwrite(lp[order(lp$padj), ], file.path(CFG$out_dir, "module_pathway_correlation.csv"))
#     say("module-pathway correlations written for ", length(sh), " shared samples")
#   }
# }
# 
# ## 9 ---- summary ---------------------------------------------------------
# sz <- sort(table(colors), decreasing = TRUE)
# sink(file.path(CFG$out_dir, "A7_summary.txt"))
# cat("A7 co-expression module summary\n")
# cat("input matrix      : ", nrow(expr), "genes x", ncol(expr), "samples\n")
# cat("genes in network  : ", ncol(datExpr), "\n")
# cat("soft power        : ", CFG$soft_power, "\n")
# cat("min module size   : ", CFG$min_module_size, "\n")
# cat("merge cut height  : ", CFG$merge_cut_height, " (eigengene r > ",
#     1 - CFG$merge_cut_height, ")\n", sep = "")
# cat("modules detected  : ", length(sz), "\n\n")
# print(sz)
# cat("\nTop module-trait associations (BH padj < 0.05):\n")
# print(head(long[long$padj < 0.05, ][order(long$padj[long$padj < 0.05]), ], 25))
# sink()
# writeLines(capture.output(sessionInfo()),
#            file.path(CFG$out_dir, "sessionInfo.txt"))
# close(LOG)
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
# 
