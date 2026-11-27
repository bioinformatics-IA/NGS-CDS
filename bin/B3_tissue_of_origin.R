## =====================================================================
## B3_tissue_of_origin.R  (revised)
## Purpose : infer tissue/tumour type from the gene-level mutation profile.
##   supervised   : random forest trained on a labelled reference set (CUPLR-style, gene features)
##   unsupervised : cohort-internal mutation-profile clustering (fallback)
## Input   : mergedLong_{vep_}annM_sift_all.tsv  (somatic; REQUIRED for a valid tissue-of-origin call)
##           NEW for supervised mode: training/tumor_type_training.rds  (env VP_TOO_TRAINING)
##             list(features = genes x samples matrix, labels = factor/character per sample)
## Usage   : Rscript B3_tissue_of_origin.R <workDir> <rLib> <binPath>
## Output  : ML_Results/B3_too/  (too_calls.csv, plots, gene_mutation_matrix.tsv for C2)
## =====================================================================
args <- commandArgs(trailingOnly = TRUE)
workDir <- if (length(args) >= 1) args[1] else getwd()
rLib    <- if (length(args) >= 2) args[2] else NA_character_
binPath <- if (length(args) >= 3) args[3] else {
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd() }
setwd(workDir)
cat("-> Setting R library paths...\n")
# Ensure custom library path comes first
.libPaths(c(rLib, .libPaths()))

if (file.exists(file.path(binPath, "00_common.R"))) source(file.path(binPath, "00_common.R"))
source(file.path(binPath, "00_variant_utils.R"))
ROOT <- normalizePath(workDir); RES <- file.path(ROOT, "ML_Results")
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
OUT <- file.path(RES, "B3_too"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

V <- vp_load_variants("auto", annot = "vep"); d <- V$data; SET <- V$set
cav <- vp_caveat(SET)
if (nzchar(cav)) { msg(cav); writeLines(cav, file.path(OUT, "B3_CAVEAT.txt")) }
if (any(!is.na(d$vp_pos))) d <- unique(d, by = c("vp_sample", "vp_key"))
if (SET == "germline" && any(!is.na(d$vp_af))) d <- d[is.na(vp_af) | vp_af < 1e-3]

## ---- sample x gene binary matrix (non-synonymous coding hits) -------------
g <- unique(d[vp_class %in% NONSYN & !is.na(vp_gene), .(gene = vp_gene, sample = vp_sample)])
if (nrow(g) == 0) stop("No non-synonymous coding variants with a gene symbol were found.")
g[, v := 1L]
Mw <- dcast(g, gene ~ sample, value.var = "v", fill = 0)
Mfull <- as.matrix(Mw[, -1]); rownames(Mfull) <- Mw$gene
Mfull <- 1 * (Mfull > 0)
msg("full matrix: ", nrow(Mfull), " genes x ", ncol(Mfull), " samples")

min_n <- max(2, ceiling(0.02 * ncol(Mfull)))                  # at least 2 samples AND >= 2%
M <- Mfull[rowSums(Mfull) >= min_n, , drop = FALSE]
fwrite(data.frame(gene = rownames(M), M, check.names = FALSE), file.path(OUT, "gene_mutation_matrix.tsv"), sep = "\t")

TRAIN <- Sys.getenv("VP_TOO_TRAINING", file.path(ROOT, "training", "tumor_type_training.rds"))

## =======================  SUPERVISED  =====================================
if (file.exists(TRAIN) && SET == "somatic" && all(vp_require(c("caret", "randomForest"), rLib, required = FALSE))) {
  suppressPackageStartupMessages(library(caret))
  tr <- readRDS(TRAIN)
  X0 <- 1 * (t(tr$features) > 0)                               # samples x genes
  lab_raw <- as.character(tr$labels)
  if (length(lab_raw) != nrow(X0)) stop("training labels (", length(lab_raw), ") != training samples (", nrow(X0), ")")
  y <- factor(make.names(lab_raw)); lab_map <- setNames(lab_raw, make.names(lab_raw))
  X0 <- X0[, colSums(X0) >= 2, drop = FALSE]
  if (ncol(X0) > 2000) X0 <- X0[, order(colSums(X0), decreasing = TRUE)[1:2000], drop = FALSE]
  gn <- colnames(X0); colnames(X0) <- make.names(gn, unique = TRUE)
  folds <- min(5, min(table(y)))
  if (folds < 2) stop("Each tumour type needs >= 2 training samples (smallest class has ", min(table(y)), ")")
  ctrl <- trainControl(method = "repeatedcv", number = folds, repeats = 3, classProbs = TRUE, savePredictions = "final")
  mt <- sort(unique(pmin(ncol(X0), pmax(1, round(sqrt(ncol(X0)) * c(0.5, 1, 2))))))
  fit <- train(x = as.data.frame(X0), y = y, method = "rf", trControl = ctrl, metric = "Accuracy",
               tuneGrid = data.frame(mtry = mt))
  saveRDS(fit, file.path(OUT, "tissue_of_origin_model.rds"))
  fwrite(fit$results, file.path(OUT, "too_model_cv_results.csv"))
  
  Q <- matrix(0, nrow = ncol(Mfull), ncol = length(gn), dimnames = list(colnames(Mfull), colnames(X0)))
  common <- intersect(gn, rownames(Mfull))
  Q[, match(common, gn)] <- t(Mfull[common, , drop = FALSE])  # genes absent from the query = not mutated
  msg("query samples: ", nrow(Q), "; training features present in query table: ", length(common), "/", length(gn))
  pr <- predict(fit, as.data.frame(Q), type = "prob")
  colnames(pr) <- lab_map[colnames(pr)]
  calls <- data.frame(sample = rownames(Q), predicted = colnames(pr)[max.col(pr, ties.method = "first")],
                      confidence = apply(pr, 1, max))
  calls$flag <- ifelse(calls$confidence < 0.5, "low_confidence", "ok")
  fwrite(data.frame(sample = rownames(Q), pr, check.names = FALSE), file.path(OUT, "too_predictions.csv"))
  fwrite(calls, file.path(OUT, "too_calls.csv"))
  
  ## plots: probability heatmap, confidence, CV confusion matrix, importance
  if (nrow(pr) >= 2 && ncol(pr) >= 2) vp_heatmap(t(as.matrix(pr)), "too_probability_heatmap", OUT, w = 9, h = 6,
                                                 main = "Tissue-of-origin class probabilities", show_colnames = nrow(pr) <= 60)
  p1 <- ggplot(calls, aes(reorder(sample, confidence), confidence, fill = predicted)) + geom_col() + coord_flip() +
    geom_hline(yintercept = 0.5, linetype = 2) + theme_bw() + labs(title = "Predicted tissue of origin", x = NULL, y = "Top-class probability")
  vp_save(p1, "too_confidence", OUT, w = 8, h = max(4, 0.2 * nrow(calls) + 2))
  cm <- as.data.frame(table(Observed = fit$pred$obs, Predicted = fit$pred$pred))
  cm$Observed <- lab_map[as.character(cm$Observed)]; cm$Predicted <- lab_map[as.character(cm$Predicted)]
  cm <- cm[order(cm$Observed), ]; cm$Frac <- ave(cm$Freq, cm$Observed, FUN = function(z) z / max(1, sum(z)))
  p2 <- ggplot(cm, aes(Predicted, Observed, fill = Frac)) + geom_tile() + scale_fill_viridis_c(limits = c(0, 1)) +
    theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(title = sprintf("Cross-validated confusion matrix (accuracy %.2f)", max(fit$results$Accuracy)), fill = "Row fraction")
  vp_save(p2, "too_cv_confusion", OUT, w = 8, h = 7)
  vi <- tryCatch(varImp(fit)$importance, error = function(e) NULL)
  if (!is.null(vi)) {
    vi$gene <- gn[match(rownames(vi), colnames(X0))]; vi$imp <- rowMeans(vi[, setdiff(names(vi), "gene"), drop = FALSE])
    vi <- head(vi[order(-vi$imp), ], 25)
    p3 <- ggplot(vi, aes(reorder(gene, imp), imp)) + geom_col(fill = "steelblue4") + coord_flip() + theme_bw() +
      labs(title = "Top discriminating genes", x = NULL, y = "Importance")
    vp_save(p3, "too_gene_importance", OUT, w = 6, h = 7)
  }
} else {
  ## =======================  UNSUPERVISED FALLBACK  ===========================
  why <- if (SET == "germline") "germline-only input (a supervised tumour-type classifier is not valid on inherited variants)"
  else "no labelled training set found"
  msg(why, " -> cohort-internal mutation-profile clustering only")
  Mf <- M[, colSums(M) > 0, drop = FALSE]
  if (ncol(Mf) < 4 || nrow(Mf) < 3) {
    writeLines(c("Too few samples/genes for clustering.", sprintf("samples with a recurrent mutated gene: %d, genes: %d", ncol(Mf), nrow(Mf))),
               file.path(OUT, "B3_STATUS.txt")); msg("B3 stopped: too few samples"); quit(save = "no")
  }
  dd <- dist(t(Mf), method = "binary")
  hc <- hclust(dd, method = "ward.D2")
  ks <- 2:min(6, ncol(Mf) - 1)
  sil <- if (requireNamespace("cluster", quietly = TRUE))
    sapply(ks, function(kk) mean(cluster::silhouette(cutree(hc, kk), dd)[, 3])) else rep(NA_real_, length(ks))
  best_k <- if (all(is.na(sil))) 2 else ks[which.max(sil)]
  cl <- cutree(hc, best_k)
  fwrite(data.frame(sample = names(cl), mutation_profile_cluster = as.integer(cl)), file.path(OUT, "too_calls.csv"))
  fwrite(data.frame(k = ks, silhouette = sil), file.path(OUT, "too_silhouette.csv"))
  
  vp_base("too_dendrogram", OUT, {
    plot(hc, hang = -1, cex = 0.6, main = paste0("Mutation-profile clustering (k = ", best_k, ")"), xlab = "", sub = "")
    rect.hclust(hc, k = best_k, border = seq_len(best_k) + 1) }, w = 10, h = 6)
  p1 <- ggplot(data.frame(k = ks, silhouette = sil), aes(k, silhouette)) + geom_line() + geom_point(size = 2) +
    geom_vline(xintercept = best_k, linetype = 2, colour = "firebrick") + theme_bw() +
    labs(title = "Choice of k (mean silhouette)", x = "k", y = "Silhouette width")
  vp_save(p1, "too_silhouette", OUT, w = 6, h = 4)
  mds <- as.data.frame(cmdscale(dd, k = 2)); names(mds) <- c("MDS1", "MDS2"); mds$cluster <- factor(cl[rownames(mds)])
  p2 <- ggplot(mds, aes(MDS1, MDS2, colour = cluster)) + geom_point(size = 3) + theme_bw() +
    labs(title = "Mutation-profile MDS (Jaccard distance)", subtitle = if (SET == "germline") "germline variants: structure reflects relatedness/ancestry" else NULL)
  vp_save(p2, "too_mds", OUT, w = 6.5, h = 5)
  top <- Mf[order(rowSums(Mf), decreasing = TRUE)[seq_len(min(50, nrow(Mf)))], names(sort(cl)), drop = FALSE]
  vp_heatmap(top, "too_gene_heatmap", OUT, w = 9, h = 9, color = c("grey92", "firebrick"), breaks = c(-0.5, 0.5, 1.5),
             legend = FALSE, cluster_cols = FALSE, annotation_col = data.frame(cluster = factor(cl[colnames(top)]), row.names = colnames(top)),
             show_colnames = ncol(top) <= 60, main = "Most frequently mutated genes by cluster")
}
msg("B3 done -> ", OUT)







# ## B3_tissue_of_origin.R
# ## Consumes: mergedWide_vep_annH_sift_all.tsv (+ training/tumor_type_training.rds for supervised mode)
# suppressPackageStartupMessages({library(caret); library(data.table); library(ggplot2)})
# source("00_common.R")
# OUT <- file.path(RES, "B3_too"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
# 
# v <- fread(file.path(ROOT, "mergedWide_vep_annH_sift_all.tsv"), data.table = FALSE)
# samp_col <- intersect(c("Tumor_Sample_Barcode","Sample","sample"), names(v))[1]
# gene_col <- intersect(c("SYMBOL","Gene","gene","SYMBOL_SIMPLE"), names(v))[1]
# 
# bin <- dcast(as.data.table(v)[, .(sample = get(samp_col), gene = get(gene_col), n = .N)],
#              gene ~ sample, value.var = "n", fill = 0)
# M <- as.matrix(bin[, -1]); rownames(M) <- bin$gene
# M <- 1 * (M > 0)
# M <- M[rowMeans(M) >= 0.02, , drop = FALSE]          # compact, CUPLR-style feature set
# msg("feature matrix: ", nrow(M), " genes x ", ncol(M), " samples")
# 
# TRAIN <- file.path(ROOT, "training/tumor_type_training.rds")
# if (file.exists(TRAIN)) {
#   tr <- readRDS(TRAIN)                               # list(features = matrix, labels = factor)
#   gg <- intersect(rownames(M), rownames(tr$features))
#   Xtr <- as.data.frame(t(tr$features[gg, , drop = FALSE])); Xtr$Class <- tr$labels
#   ctrl <- trainControl(method = "repeatedcv", number = 5, repeats = 3,
#                        classProbs = TRUE, summaryFunction = multiClassSummary)
#   fit <- train(Class ~ ., data = Xtr, method = "rf", trControl = ctrl, metric = "Accuracy",
#                tuneGrid = expand.grid(mtry = unique(pmax(1, floor(sqrt(ncol(Xtr) - 1)) * c(0.5, 1, 2)))))
#   saveRDS(fit, file.path(OUT, "tissue_of_origin_model.rds"))
#   Xq <- as.data.frame(t(M[gg, , drop = FALSE]))
#   pr <- predict(fit, Xq, type = "prob")
#   fwrite(data.frame(sample = rownames(Xq), pr), file.path(OUT, "too_predictions.csv"))
#   fwrite(data.frame(sample = rownames(Xq), predicted = predict(fit, Xq),
#                     confidence = apply(pr, 1, max)), file.path(OUT, "too_calls.csv"))
# } else {
#   ## unsupervised fallback: cohort-internal mutation-profile clusters
#   d  <- dist(t(M), method = "binary")
#   hc <- hclust(d, method = "ward.D2")
#   ks <- 2:min(6, ncol(M) - 1)
#   sil <- sapply(ks, function(kk) mean(cluster::silhouette(cutree(hc, kk), d)[, 3]))
#   best_k <- ks[which.max(sil)]
#   fwrite(data.frame(sample = names(cutree(hc, best_k)),
#                     mutation_profile_cluster = cutree(hc, best_k)),
#          file.path(OUT, "too_calls.csv"))
#   fwrite(data.frame(k = ks, silhouette = sil), file.path(OUT, "too_silhouette.csv"))
#   png(file.path(OUT, "too_dendrogram.png"), width = 2000, height = 1400, res = 300)
#   plot(hc, main = paste0("Mutation-profile clustering (k = ", best_k, ")")); dev.off()
#   msg("no labelled training set -> cohort-internal mutation-profile clusters only")
# }
# msg("B3 done -> ", OUT)