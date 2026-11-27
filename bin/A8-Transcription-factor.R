#!/usr/bin/env Rscript
# A8_tf_activity.R  (decoupleR: ulm / wmean / mlm / viper / gsva, consensus z-score)
# Consumes : <SUB_RES>/vst_data.rds | rld | CPM, sample_groups.tsv, optional A3 pathway matrix
# EXTRA    : regulons - the 'dorothea' package (offline) OR internet access for decoupleR::get_collectri()
# Args     : [1] workDir [2] rLib [3] binPath [4] results subfolder
myargs <- commandArgs(trailingOnly = TRUE)
if (length(myargs) < 4) stop("Usage: Rscript A8-Transcription-factor.R <workDir> <rLib> <binPath> <resultsSubfolder>")
workDir <- myargs[1]; rLib <- myargs[2]; binPath <- myargs[3]; subResName <- myargs[4]
setwd(workDir); .libPaths(c(rLib, .libPaths()))
source(file.path(binPath, "00_common.R"))
suppressPackageStartupMessages({ library(decoupleR); library(data.table); library(pheatmap); library(ggplot2);library(dorothea) })

CFG <- list(confidence = c("A", "B", "C"), regulon_src = "dorothea", minsize = 5,
            methods = c("ulm", "wmean", "mlm", "viper", "gsva"), padj_cut = 0.01,
            sub_res = file.path(workDir, subResName),
            pathway_matrix = file.path(workDir, "ML_Results/A3_pathways", "pathway_activity_matrix.tsv"),
            out_dir = file.path(workDir, "ML_Results/A8_tf_activity"))
dir.create(CFG$out_dir, recursive = TRUE, showWarnings = FALSE)
LOG <- file(file.path(CFG$out_dir, "output.txt"), open = "wt")
say <- function(...) { m <- paste0(...); cat(m, "\n"); cat(m, "\n", file = LOG) }

## 1 ---- input -------------------------------------------------------------
expr <- load_expr_symbols(CFG$sub_res)
meta <- read_meta(); rownames(meta) <- meta$SampleName
common <- intersect(colnames(expr), rownames(meta))
expr <- expr[, common, drop = FALSE]; meta <- meta[common, , drop = FALSE]
lbl  <- setdiff(names(meta), "SampleName")[1]
grp  <- factor(meta[[lbl]])
say("input: ", nrow(expr), " genes x ", ncol(expr), " samples; group column = ", lbl)

## 2 ---- regulons (decoupleR wants columns source / target / mor) ----------
get_regs <- function(src) {
  if (src == "dorothea" && requireNamespace("dorothea", quietly = TRUE)) {
    e <- new.env(); data("dorothea_hs", package = "dorothea", envir = e)
    d <- e$dorothea_hs; d <- d[d$confidence %in% CFG$confidence, ]
    return(data.frame(source = d$tf, target = d$target, mor = d$mor))
  }
  d <- decoupleR::get_collectri(organism = "human", split_complexes = FALSE)
  data.frame(source = d$source, target = d$target, mor = d$mor)
}
regs <- tryCatch(get_regs(CFG$regulon_src), error = function(e) {
  stop("Could not obtain TF regulons (install 'dorothea' or allow internet for CollecTRI): ", conditionMessage(e)) })
say("regulon: ", nrow(regs), " interactions, ", length(unique(regs$source)), " TFs")

## 3 ---- multi-method activity (each method isolated so one failure is not fatal)
acts <- list()
for (m in CFG$methods) {
  if (!exists(paste0("run_", m), where = asNamespace("decoupleR"))) next
  fn <- getExportedValue("decoupleR", paste0("run_", m))
  r <- tryCatch(as.data.frame(fn(mat = expr, network = regs, minsize = CFG$minsize)),
                error = function(e) { say("method ", m, " FAILED: ", conditionMessage(e)); NULL })
  if (!is.null(r) && nrow(r)) acts[[m]] <- r
}
if (!length(acts)) stop("All decoupleR methods failed")

#acts <- do.call(rbind, acts); rownames(acts) <- NULL
# FIXED: use rbindlist with fill=TRUE to safely combine outputs with different columns
acts <- as.data.frame(data.table::rbindlist(acts, fill = TRUE))
rownames(acts) <- NULL

## keep one primary statistic per method (drop norm_/corr_ variants of wmean)
if ("statistic" %in% names(acts)) {
  acts <- acts[acts$statistic %in% CFG$methods, ]
}

fwrite(acts, file.path(CFG$out_dir, "tf_activity_by_method.tsv"), sep = "\t")
mat_list <- lapply(split(acts, acts$statistic), function(d) {
  m <- tapply(d$score, list(d$source, d$condition), mean); m[, colnames(expr), drop = FALSE] })
say("methods returned: ", paste(names(mat_list), collapse = ", "))

## 4 ---- consensus z-score -----------------------------------------------
z_list <- lapply(mat_list, function(m) { z <- t(scale(t(m))); z[!is.finite(z)] <- 0; z })
tf_c <- Reduce(intersect, lapply(z_list, rownames))
if (!length(tf_c)) stop("No TFs shared across methods")
Z    <- simplify2array(lapply(z_list, function(z) z[tf_c, colnames(expr), drop = FALSE]))
cons <- apply(Z, c(1, 2), mean, na.rm = TRUE)
fwrite(data.frame(tf = rownames(cons), cons, check.names = FALSE), file.path(CFG$out_dir, "tf_activity_matrix.tsv"), sep = "\t")
say("consensus TF activity matrix: ", nrow(cons), " TFs x ", ncol(cons), " samples")

## 5 ---- cross-method agreement -------------------------------------------
if (length(z_list) >= 2) {
  pr <- combn(names(z_list), 2, simplify = FALSE)
  agree <- do.call(rbind, lapply(pr, function(p) {
    a <- z_list[[p[1]]][tf_c, ]; b <- z_list[[p[2]]][tf_c, ]
    data.frame(method_a = p[1], method_b = p[2], spearman = WGCNA::cor(as.vector(a), as.vector(b), method = "spearman"),
               mean_abs_diff = mean(abs(a - b)))}))
  fwrite(agree, file.path(CFG$out_dir, "tf_method_agreement.csv"))
  med_rho <- median(agree$spearman, na.rm = TRUE)
} else med_rho <- NA_real_
say("median cross-method Spearman = ", round(med_rho, 3))

## 6 ---- group statistics (t-test for 2 groups, Kruskal otherwise) -------
grp <- droplevels(grp)
stat <- if (nlevels(grp) >= 2) do.call(rbind, lapply(rownames(cons), function(tf) {
  x <- cons[tf, ]
  pv <- tryCatch(if (nlevels(grp) == 2) t.test(x ~ grp)$p.value else kruskal.test(x ~ grp)$p.value, error = function(e) NA_real_)
  tv <- tryCatch(if (nlevels(grp) == 2) unname(t.test(x ~ grp)$statistic) else NA_real_, error = function(e) NA_real_)
  data.frame(tf = tf, setNames(as.list(tapply(x, grp, mean)), paste0("mean_", levels(grp))), t = tv, p = pv)
})) else data.frame(tf = rownames(cons), t = NA_real_, p = NA_real_)
stat$padj <- p.adjust(stat$p, "BH")
stat <- stat[order(stat$padj), ]
fwrite(stat, file.path(CFG$out_dir, "tf_group_statistics.csv"))
say("TFs enriched at padj < ", CFG$padj_cut, ": ", sum(stat$padj < CFG$padj_cut, na.rm = TRUE))

## 7 ---- plots -------------------------------------------------------------
top_var <- head(order(apply(cons, 1, var), decreasing = TRUE), 50)
ann <- data.frame(group = grp, row.names = colnames(cons))
png(file.path(CFG$out_dir, "tf_activity_heatmap.png"), width = 1500, height = 1700, res = 130)
pheatmap(cons[top_var, ], scale = "row", cluster_rows = TRUE, cluster_cols = TRUE, show_colnames = FALSE,
         annotation_col = ann, main = "Top 50 variable TF activities (consensus z-score)")
dev.off()
sv <- stat[!is.na(stat$t), ]
if (nrow(sv)) {
  p <- ggplot(head(sv, 25), aes(x = reorder(tf, t), y = t, fill = padj < CFG$padj_cut)) +
    geom_col() + coord_flip() + labs(x = NULL, y = "t statistic", title = "Top differential TF activities") + theme_minimal()
  ggsave(file.path(CFG$out_dir, "top_tfs_barplot.png"), p, width = 8, height = 7, dpi = 150)
}

## 8 ---- TF vs pathway ------------------------------------------------------
if (file.exists(CFG$pathway_matrix)) {
  pw <- fread(CFG$pathway_matrix, data.table = FALSE, check.names = FALSE)
  rownames(pw) <- pw[[1]]; pw <- as.matrix(pw[, -1, drop = FALSE])
  sh <- intersect(colnames(cons), colnames(pw))
  if (length(sh) > 3) {
    rc <- WGCNA::cor(t(cons[, sh, drop = FALSE]), t(pw[, sh, drop = FALSE]), use = "p")
    pc <- WGCNA::corPvalueStudent(rc, length(sh))
    pa <- matrix(p.adjust(pc, "BH"), nrow = nrow(pc), dimnames = dimnames(pc))
    lp <- data.frame(tf = rep(rownames(rc), times = ncol(rc)), pathway = rep(colnames(rc), each = nrow(rc)),
                     r = as.vector(rc), p = as.vector(pc), padj = as.vector(pa))
    fwrite(lp[order(lp$padj), ], file.path(CFG$out_dir, "tf_activity_vs_pathways.csv"))
  }
} else say("A3 pathway matrix not found - TF/pathway step skipped")

sink(file.path(CFG$out_dir, "A8_summary.txt"))
cat("A8 transcription-factor activity summary\n")
cat("regulon source     : ", CFG$regulon_src, " (confidence ", paste(CFG$confidence, collapse = "/"), ")\n", sep = "")
cat("interactions       : ", nrow(regs), "\n")
cat("TFs in consensus   : ", nrow(cons), "\n")
cat("methods combined   : ", paste(names(z_list), collapse = ", "), "\n")
cat("median method rho  : ", round(med_rho, 3), "\n")
cat("TFs at padj<", CFG$padj_cut, ": ", sum(stat$padj < CFG$padj_cut, na.rm = TRUE), "\n", sep = "")
sink()
writeLines(capture.output(sessionInfo()), file.path(CFG$out_dir, "sessionInfo.txt"))
## ---- 10. Export all results into a single multi-sheet Excel workbook ---
say("Exporting consolidated Excel report for A8 TF Activity...")

if (!requireNamespace("openxlsx", quietly = TRUE, lib.loc = .libPaths())) {
  install.packages("openxlsx", lib = rLib, repos = "https://cloud.r-project.org", quiet = TRUE)
}

library("openxlsx", character.only = TRUE, lib.loc = .libPaths())

wb_a8 <- openxlsx::createWorkbook()
header_style <- openxlsx::createStyle(textDecoration = "bold", fontColour = "#FFFFFF", fgFill = "#4F81BD")

add_sheet_a8 <- function(wb, sheet_name, df) {
  if (!is.null(df)) {
    dt <- as.data.frame(df)
    if (nrow(dt) > 0) {
      openxlsx::addWorksheet(wb, sheet_name)
      openxlsx::writeData(wb, sheet = sheet_name, x = dt, headerStyle = header_style)
    }
  }
}

# 1. Consensus TF Activity Matrix
add_sheet_a8(wb_a8, "TF_Consensus_Matrix", data.frame(TF = rownames(cons), cons, check.names = FALSE))

# 2. Group Statistics & Differential Activity
if (exists("stat") && nrow(stat) > 0) {
  add_sheet_a8(wb_a8, "TF_Group_Statistics", stat)
}

# 3. Multi-Method Raw Scores
tf_by_method_path <- file.path(CFG$out_dir, "tf_activity_by_method.tsv")
if (file.exists(tf_by_method_path)) {
  add_sheet_a8(wb_a8, "TF_Activity_By_Method", data.table::fread(tf_by_method_path))
}

# 4. Method Agreement Correlations
if (exists("agree") && nrow(agree) > 0) {
  add_sheet_a8(wb_a8, "Method_Agreement", agree)
}

# 5. TF Activity vs. Pathway Correlations
tf_pw_path <- file.path(CFG$out_dir, "tf_activity_vs_pathways.csv")
if (file.exists(tf_pw_path)) {
  add_sheet_a8(wb_a8, "TF_Pathway_Correlations", data.table::fread(tf_pw_path))
}

# 6. Summary Report Sheet
summary_txt_path <- file.path(CFG$out_dir, "A8_summary.txt")
if (file.exists(summary_txt_path)) {
  sum_lines_a8 <- readLines(summary_txt_path)
  summary_df_a8 <- data.frame(A8_TF_Activity_Summary = sum_lines_a8, stringsAsFactors = FALSE)
  add_sheet_a8(wb_a8, "Summary_Report", summary_df_a8)
}

# Save final workbook
excel_a8_path <- file.path(CFG$out_dir, "A8_tf_activity_complete_results.xlsx")
openxlsx::saveWorkbook(wb_a8, excel_a8_path, overwrite = TRUE)
say("Excel report saved successfully -> ", excel_a8_path)
close(LOG)






# #!/usr/bin/env Rscript
# # A8_tf_activity.R
# # Consumes : vst_data.rds | rld_data.rds, sample_groups.tsv
# # Produces : tf_activity_matrix.tsv, tf_activity_by_method.tsv, tf_method_agreement.csv,
# #            tf_group_statistics.csv, tf_activity_heatmap.png, top_tfs_barplot.png,
# #            tf_activity_vs_pathways.csv, A8_summary.txt, sessionInfo.txt
# 
# suppressPackageStartupMessages({
#   library(decoupleR); library(dorothea); library(viper)
#   library(data.table); library(pheatmap); library(ggplot2)
# })
# source("R/utils_expr.R")
# 
# CFG <- list(
#   meta_tsv      = "sample_groups.tsv",
#   group_col     = "group",
#   confidence    = c("A", "B", "C"),          # c("A","B","C","D") = high coverage
#   regulon_src   = "dorothea",                # "dorothea" | "collectri"
#   minsize       = 5,                         # min targets per TF
#   methods       = c("ulm", "wmean", "viper", "gsva", "mlm"),
#   padj_cut      = 0.01,                      # per A8 source: enriched TFs at p < 0.01
#   pathway_matrix= "DownstreamAnalysis/A3_pathways/pathway_activity_matrix.tsv",
#   out_dir       = "DownstreamAnalysis/A8_tf_activity"
# )
# dir.create(CFG$out_dir, recursive = TRUE, showWarnings = FALSE)
# LOG <- file(file.path(CFG$out_dir, "output.txt"), open = "wt")
# say <- function(...) { m <- paste0(...); cat(m, "\n"); cat(m, "\n", file = LOG) }
# 
# ## 1 ---- input ------------------------------------------------------------
# expr <- load_expr_symbols()
# meta <- fread(CFG$meta_tsv, data.table = FALSE)
# rownames(meta) <- meta[[1]]; meta <- meta[colnames(expr), , drop = FALSE]
# grp  <- factor(meta[[CFG$group_col]])
# say("input: ", nrow(expr), " genes x ", ncol(expr), " samples")
# 
# ## 2 ---- regulons ---------------------------------------------------------
# regs <- switch(CFG$regulon_src,
#                dorothea = {
#                  data("dorothea_hs", package = "dorothea")
#                  d <- dorothea_hs[dorothea_hs$confidence %in% CFG$confidence, ]
#                  d[, c("tf", "target", "mor")]
#                },
#                collectri = {
#                  d <- decoupleR::get_collectri(organism = "human", split_complexes = FALSE)
#                  d[, c("source", "target", "mor")] |> setNames(c("tf", "target", "mor"))
#                })
# regs <- as.data.frame(regs)
# say("regulon (", CFG$regulon_src, ", confidence ",
#     paste(CFG$confidence, collapse = "/"), "): ",
#     nrow(regs), " interactions, ", length(unique(regs$tf)), " TFs")
# 
# ## 3 ---- multi-method activity estimation --------------------------------
# acts <- decoupleR::decouple(
#   mat = expr, network = regs,
#   .source = "tf", .target = "target", .mor = "mor",
#   statistics = CFG$methods, minsize = CFG$minsize)
# acts <- as.data.frame(acts)
# fwrite(acts, file.path(CFG$out_dir, "tf_activity_by_method.tsv"), sep = "\t")
# 
# mat_list <- lapply(split(acts, acts$statistic), function(d) {
#   m <- reshape(d[, c("source", "condition", "score")], idvar = "source",
#                timevar = "condition", direction = "wide")
#   rownames(m) <- m$source; m$source <- NULL
#   colnames(m) <- sub("^score\\.", "", colnames(m))
#   as.matrix(m)
# })
# say("methods returned: ", paste(names(mat_list), collapse = ", "))
# 
# ## 4 ---- VIPER aREA cross-check ------------------------------------------
# reg_list <- split(regs[, c("target", "mor")], regs$tf)
# reg_list <- lapply(reg_list, function(d) setNames(d$mor, d$target))
# reg_list <- reg_list[vapply(reg_list, length, 0L) >= CFG$minsize]
# vip <- viper::viper(expr, reg_list, method = "scale",
#                     minsize = CFG$minsize, eset.filter = FALSE)
# mat_list$viper_areA <- vip
# 
# ## 5 ---- consensus z-score (per A3 convention) ---------------------------
# z_list <- lapply(mat_list, function(m) {
#   z <- t(scale(t(m))); z[!is.finite(z)] <- 0; z })
# tf_c <- Reduce(intersect, lapply(z_list, rownames))
# sm_c <- Reduce(intersect, lapply(z_list, colnames))
# Z    <- simplify2array(lapply(z_list, function(z) z[tf_c, sm_c, drop = FALSE]))
# cons <- apply(Z, c(1, 2), mean, na.rm = TRUE)
# cons <- cons[, colnames(expr), drop = FALSE]
# fwrite(data.frame(tf = rownames(cons), cons),
#        file.path(CFG$out_dir, "tf_activity_matrix.tsv"), sep = "\t")
# say("consensus TF activity matrix: ", nrow(cons), " TFs x ", ncol(cons), " samples")
# 
# ## 6 ---- cross-method agreement -----------------------------------------
# pr <- combn(names(z_list), 2, simplify = FALSE)
# agree <- do.call(rbind, lapply(pr, function(p) {
#   a <- z_list[[p[1]]][tf_c, sm_c]; b <- z_list[[p[2]]][tf_c, sm_c]
#   data.frame(method_a = p[1], method_b = p[2],
#              spearman = cor(as.vector(a), as.vector(b), method = "spearman"),
#              mean_abs_diff = mean(abs(a - b)))}))
# fwrite(agree, file.path(CFG$out_dir, "tf_method_agreement.csv"))
# say("median cross-method Spearman = ", round(median(agree$spearman, na.rm = TRUE), 3))
# 
# ## 7 ---- group statistics ------------------------------------------------
# stat <- do.call(rbind, lapply(rownames(cons), function(tf) {
#   x <- cons[tf, ]; tt <- tryCatch(t.test(x ~ grp), error = function(e) NULL)
#   data.frame(tf = tf, mean_grp1 = mean(x[grp == levels(grp)[1]]),
#              mean_grp2 = mean(x[grp == levels(grp)[2]]),
#              t = if (is.null(tt)) NA else unname(tt$statistic),
#              p = if (is.null(tt)) NA else tt$p.value)}))
# stat$padj <- p.adjust(stat$p, "BH")
# stat <- stat[order(stat$padj), ]
# fwrite(stat, file.path(CFG$out_dir, "tf_group_statistics.csv"))
# say("TFs enriched at padj < ", CFG$padj_cut, ": ", sum(stat$padj < CFG$padj_cut, na.rm = TRUE))
# 
# ## 8 ---- plots -----------------------------------------------------------
# top_var <- head(order(apply(cons, 1, var), decreasing = TRUE), 50)
# png(file.path(CFG$out_dir, "tf_activity_heatmap.png"), width = 1500, height = 1700, res = 130)
# pheatmap(cons[top_var, ], scale = "row", cluster_rows = TRUE, cluster_cols = TRUE,
#          show_colnames = FALSE, main = "Top 50 variable TF activities (consensus z-score)")
# dev.off()
# 
# p <- ggplot(head(stat[!is.na(stat$t), ], 25),
#             aes(x = reorder(tf, t), y = t, fill = padj < CFG$padj_cut)) +
#   geom_col() + coord_flip() + labs(x = NULL, y = "t statistic",
#                                    title = "Top differential TF activities") + theme_minimal()
# ggsave(file.path(CFG$out_dir, "top_tfs_barplot.png"), p, width = 8, height = 7, dpi = 150)
# 
# ## 9 ---- TF vs pathway ---------------------------------------------------
# if (file.exists(CFG$pathway_matrix)) {
#   pw <- fread(CFG$pathway_matrix, data.table = FALSE)
#   rownames(pw) <- pw[[1]]; pw <- as.matrix(pw[, -1, drop = FALSE])
#   sh <- intersect(colnames(cons), colnames(pw))
#   rc <- cor(t(cons[, sh, drop = FALSE]), t(pw[, sh, drop = FALSE]), use = "p")
#   pc <- corPvalueStudent(rc, length(sh))
#   pa <- matrix(p.adjust(pc, "BH"), nrow = nrow(pc), dimnames = dimnames(pc))
#   lp <- data.frame(tf = rep(rownames(rc), times = ncol(rc)),
#                    pathway = rep(colnames(rc), each = nrow(rc)),
#                    r = as.vector(rc), p = as.vector(pc), padj = as.vector(pa))
#   fwrite(lp[order(lp$padj), ], file.path(CFG$out_dir, "tf_activity_vs_pathways.csv"))
# }
# 
# sink(file.path(CFG$out_dir, "A8_summary.txt"))
# cat("A8 transcription-factor activity summary\n")
# cat("regulon source     : ", CFG$regulon_src, " (confidence ",
#     paste(CFG$confidence, collapse = "/"), ")\n", sep = "")
# cat("interactions       : ", nrow(regs), "\n")
# cat("TFs in consensus   : ", nrow(cons), "\n")
# cat("methods combined   : ", paste(names(z_list), collapse = ", "), "\n")
# cat("median method rho  : ", round(median(agree$spearman, na.rm = TRUE), 3), "\n")
# cat("TFs at padj<", CFG$padj_cut, ": ", sum(stat$padj < CFG$padj_cut, na.rm = TRUE), "\n", sep = "")
# sink()
# writeLines(capture.output(sessionInfo()), file.path(CFG$out_dir, "sessionInfo.txt"))
# close(LOG)