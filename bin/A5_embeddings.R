## A5_embeddings.R
## Consumes: vst_data.rds. Uses BulkFormer via reticulate if configured;
## otherwise falls back to a PCA embedding that runs fully offline.

myargs <- commandArgs(trailingOnly = TRUE)

cat("====================================================\n")
cat("A5_embeddings.R: Starting Execution\n")
cat("----------------------------------------------------\n")
cat("myargs[1] (Working Directory)  : ", myargs[1], "\n", sep="")
cat("myargs[2] (R Libraries Path)   : ", myargs[2], "\n", sep="")
cat("myargs[3] (Bin Path)           : ", myargs[3], "\n", sep="")
cat("myargs[4] (Results Subfolder)  : ", myargs[4], "\n", sep="")
cat("====================================================\n")

Sys.getenv("R_LIBS_USER")
setwd(file.path(myargs[1]))
cat("-> Working directory successfully set to:", getwd(), "\n")

cat("-> Setting R library paths...\n")
.libPaths(c(myargs[2], .libPaths()))
print(.libPaths())

common_path <- file.path(myargs[3], "00_common.R")
cat("-> Sourcing common utilities from:", common_path, "\n")
source(common_path)
rLib <- myargs[2]

cat("Loading Libraries...\n")
required_libs <- c("data.table", "ggplot2")
for (pkg in required_libs) {
  ok <- tryCatch({
    suppressPackageStartupMessages(library(pkg, character.only = TRUE, lib.loc = rLib))
    TRUE
  }, error = function(e) {
    tryCatch({
      suppressPackageStartupMessages(library(pkg, character.only = TRUE))
      TRUE
    }, error = function(e2) {
      cat("ERROR: Failed to load", pkg, "--", conditionMessage(e2), "\n")
      FALSE
    })
  })
  if (!ok) quit(status = 1)
  cat("Loaded", pkg, "\n")
}


SUB_RES <- file.path(myargs[1], myargs[4])

 OUT <- file.path(myargs[1], "ML_Results/A5_embeddings")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

cat("-> SUB_RES (Data Input Directory) :", SUB_RES, "\n")
cat("-> OUT (Model Results Directory)   :", OUT, "\n")
cat("----------------------------------------------------\n")

expr <- load_expr(SUB_RES)
## choose variable genes BEFORE z-scoring (after per-gene z-scoring every variance is 1)
gene_var <- rowVars(expr)
expr <- expr[is.finite(gene_var) & gene_var > 0, , drop = FALSE]
X <- t(scale(t(expr))); X[!is.finite(X)] <- 0; X <- t(X)      # samples x genes
gene_var <- rowVars(expr)

PRE <- file.path(myargs[1], "bulkformer_embeddings.tsv")

if (file.exists(PRE)) {
  emb <- as.matrix(fread(PRE, data.table = FALSE, row.names = 1))
  cat("-> Using pre-computed BulkFormer embeddings\n")
} else if (requireNamespace("reticulate", quietly = TRUE) &&
           reticulate::py_module_available("bulkformer")) {
  bf  <- reticulate::import("bulkformer")
  emb <- as.matrix(bf$embed(X)); rownames(emb) <- rownames(X)
  cat("-> BulkFormer embeddings computed via Python\n")
} else {
  cat("-> BulkFormer not available. Running PCA fallback embedding...\n")
  keep <- head(order(gene_var, decreasing = TRUE), min(3000, ncol(X)))
  pc   <- prcomp(X[, keep, drop = FALSE], center = TRUE, scale. = FALSE)
  k    <- min(50, sum(pc$sdev > 0))
  emb  <- pc$x[, seq_len(k), drop = FALSE]
  colnames(emb) <- paste0("PC", seq_len(k))
  
  # Save variance and generate Scree Plot
  var_explained <- (pc$sdev^2 / sum(pc$sdev^2))[seq_len(k)]
  fwrite(data.frame(explained_variance = (pc$sdev^2 / sum(pc$sdev^2))[seq_len(k)]),
         file.path(OUT, "embedding_variance.csv"))
  
  # Scree Plot Generation
  scree_df <- data.frame(PC = seq_len(min(20, k)), Variance = var_explained[seq_len(min(20, k))] * 100)
  p_scree <- ggplot(scree_df, aes(x = PC, y = Variance)) +
    geom_bar(stat = "identity", fill = "#2b83ba", color = "black", width = 0.7) +
    geom_line(color = "#d7191c", linewidth = 1) +
    geom_point(color = "#d7191c", size = 2) +
    labs(title = "PCA Scree Plot", subtitle = "Percentage of Variance Explained by Principal Components",
         x = "Principal Component", y = "Variance Explained (%)") +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey40"))
  ggsave(file.path(OUT, "pca_scree_plot.png"), plot = p_scree, width = 8, height = 5, dpi = 300)
  cat("-> PCA Scree plot saved to:", file.path(OUT, "pca_scree_plot.png"), "\n")
  
  msg("PCA fallback embedding (BulkFormer not available in this environment)")
}
fwrite(data.frame(sample = rownames(emb), emb),
       file.path(OUT, "sample_embeddings.tsv"), sep = "\t")

co <- NULL
if (requireNamespace("umap", quietly = TRUE) && nrow(emb) >= 6) {
  cfg <- umap::umap.defaults; cfg$n_neighbors <- max(2, min(15, nrow(emb) - 1))
  co <- tryCatch(umap::umap(emb, config = cfg)$layout, error = function(e) NULL)
}
if (is.null(co)) {
  cat("-> UMAP unavailable / too few samples. Using first 2 embedding dimensions.\n")
  co <- emb[, 1:min(2, ncol(emb)), drop = FALSE]
  if (ncol(co) < 2) co <- cbind(co, 0)
}
sub <- read_meta(); lbl <- setdiff(names(sub), "SampleName")[1]
df <- data.frame(D1 = co[, 1], D2 = co[, 2], sample = rownames(emb))
df$Group <- sub[[lbl]][match(df$sample, sub$SampleName)]

p <- ggplot(df, aes(D1, D2, colour = Group)) + geom_point(size = 2.5) +
  labs(title = "Sample Embedding (2D UMAP / PCA)", x = "Dim 1", y = "Dim 2") + theme_bw()
save_png(p, "embedding_2D.png", OUT, w = 9, h = 7)
msg("A5: Embeddings done -> ", OUT)

# ## A5_embeddings.R
# ## Consumes: vst_data.rds. Uses BulkFormer via reticulate if configured;
# ## otherwise falls back to a PCA embedding that runs fully offline.
# 
# myargs <- commandArgs(trailingOnly = TRUE)
# 
# cat("====================================================\n")
# cat("A5_embeddings.R: Starting Execution\n")
# cat("----------------------------------------------------\n")
# cat("myargs[1] (Working Directory)  : ", myargs[1], "\n", sep="")
# cat("myargs[2] (R Libraries Path)   : ", myargs[2], "\n", sep="")
# cat("myargs[3] (Bin Path)           : ", myargs[3], "\n", sep="")
# cat("myargs[4] (Results Subfolder)  : ", myargs[4], "\n", sep="")
# cat("====================================================\n")
# 
# Sys.getenv("R_LIBS_USER")
# setwd(file.path(myargs[1]))
# cat("-> Working directory successfully set to:", getwd(), "\n")
# 
# cat("-> Setting R library paths...\n")
# .libPaths(c(myargs[2], .libPaths()))
# print(.libPaths())
# 
# common_path <- file.path(myargs[3], "00_common.R")
# cat("-> Sourcing common utilities from:", common_path, "\n")
# source(common_path)
# rLib <- myargs[2]
# 
# cat("Loading Libraries...\n")
# required_libs <- c("data.table", "ggplot2")
# for (pkg in required_libs) {
#   ok <- tryCatch({
#     suppressPackageStartupMessages(library(pkg, character.only = TRUE, lib.loc = rLib))
#     TRUE
#   }, error = function(e) {
#     tryCatch({
#       suppressPackageStartupMessages(library(pkg, character.only = TRUE))
#       TRUE
#     }, error = function(e2) {
#       cat("ERROR: Failed to load", pkg, "--", conditionMessage(e2), "\n")
#       FALSE
#     })
#   })
#   if (!ok) quit(status = 1)
#   cat("Loaded", pkg, "\n")
# }
# 
# 
# SUB_RES <- file.path(myargs[1], myargs[4])
# OUT <- file.path(myargs[1], "ML_Results/A5_embeddings")
# dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
# 
# cat("-> SUB_RES (Data Input Directory) :", SUB_RES, "\n")
# cat("-> OUT (Model Results Directory)   :", OUT, "\n")
# cat("----------------------------------------------------\n")
# 
# vst_file <- file.path(SUB_RES, "vst_data.rds")
# if (!file.exists(vst_file)) vst_file <- file.path(SUB_RES, "rld_data.rds")
# cat("-> Checking expression data file:", vst_file, "\n")
# stopifnot(file.exists(vst_file))
# 
# expr <- as_expr_matrix(readRDS(vst_file))
# 
# X <- t(scale(t(expr))); X[!is.finite(X)] <- 0; X <- t(X)      # samples x genes
# 
# PRE <- file.path(myargs[1], "bulkformer_embeddings.tsv")
# 
# if (file.exists(PRE)) {
#   emb <- as.matrix(fread(PRE, data.table = FALSE, row.names = 1))
#   cat("-> Using pre-computed BulkFormer embeddings\n")
# } else if (requireNamespace("reticulate", quietly = TRUE) &&
#            reticulate::py_module_available("bulkformer")) {
#   bf  <- reticulate::import("bulkformer")
#   emb <- as.matrix(bf$embed(X)); rownames(emb) <- rownames(X)
#   cat("-> BulkFormer embeddings computed via Python\n")
# } else {
#   cat("-> BulkFormer not available. Running PCA fallback embedding...\n")
#   keep <- head(order(rowVars(t(X)), decreasing = TRUE), min(3000, ncol(X)))
#   pc   <- prcomp(X[, keep, drop = FALSE], center = TRUE, scale. = FALSE)
#   k    <- min(50, sum(pc$sdev > 0))
#   emb  <- pc$x[, seq_len(k), drop = FALSE]
#   colnames(emb) <- paste0("PC", seq_len(k))
#   
#   # Save variance and generate Scree Plot
#   var_explained <- (pc$sdev^2 / sum(pc$sdev^2))[seq_len(k)]
#   fwrite(data.frame(explained_variance = (pc$sdev^2 / sum(pc$sdev^2))[seq_len(k)]),
#          file.path(OUT, "embedding_variance.csv"))
#   
#   # Scree Plot Generation
#   scree_df <- data.frame(PC = seq_len(min(20, k)), Variance = var_explained[seq_len(min(20, k))] * 100)
#   p_scree <- ggplot(scree_df, aes(x = PC, y = Variance)) +
#     geom_bar(stat = "identity", fill = "#2b83ba", color = "black", width = 0.7) +
#     geom_line(color = "#d7191c", linewidth = 1) +
#     geom_point(color = "#d7191c", size = 2) +
#     labs(title = "PCA Scree Plot", subtitle = "Percentage of Variance Explained by Principal Components",
#          x = "Principal Component", y = "Variance Explained (%)") +
#     theme_minimal(base_size = 12) +
#     theme(plot.title = element_text(face = "bold", hjust = 0.5),
#           plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey40"))
#   ggsave(file.path(OUT, "pca_scree_plot.png"), plot = p_scree, width = 8, height = 5, dpi = 300)
#   cat("-> PCA Scree plot saved to:", file.path(OUT, "pca_scree_plot.png"), "\n")
#   
#   msg("PCA fallback embedding (BulkFormer not available in this environment)")
# }
# fwrite(data.frame(sample = rownames(emb), emb),
#        file.path(OUT, "sample_embeddings.tsv"), sep = "\t")
# 
# co <- if (requireNamespace("umap", quietly = TRUE))
#   {
#     umap::umap(emb)$layout
# }else{
#   cat("-> UMAP package not found. Falling back to first 2 dimensions/PCs for scatter plot.\n")  
#   emb[, 1:2]
#   } 
# sub <- read_meta(); lbl <- setdiff(names(sub), "SampleName")[1]
# df <- data.frame(D1 = co[, 1], D2 = co[, 2], sample = rownames(emb))
# df$Group <- sub[[lbl]][match(df$sample, sub$SampleName)]
# 
# p <- ggplot(df, aes(D1, D2, colour = Group)) + geom_point(size = 2.5) +
#   labs(title = "Sample Embedding (2D UMAP / PCA)", x = "Dim 1", y = "Dim 2") + theme_bw()
# save_png(p, "embedding_2D.png", OUT, w = 9, h = 7)
# msg("A5: Embeddings done -> ", OUT)