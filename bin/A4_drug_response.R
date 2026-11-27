## A4_drug_response.R
## Mode 1 (model): needs training/GDSC_expr.rds + training/GDSC_IC50.tsv
## Mode 2 (signature): needs training/drug_signatures.gmt

myargs <- commandArgs(trailingOnly = TRUE)
cat("====================================================\n")
cat("A4_drug_response.R: Starting Execution\n")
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
cat("Loading Libraries...\n")
required_libs <- c("caret", "glmnet", "data.table", "ggplot2")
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
SUB_RES <- file.path(myargs[1], subResName)
OUT <- file.path(myargs[1], "ML_Results/A4_drug"); 
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

cat("-> SUB_RES (Data Input Directory) :", SUB_RES, "\n")
cat("-> OUT (Model Results Directory)  :", OUT, "\n")
cat("----------------------------------------------------\n")

vst_file <- file.path(SUB_RES, "vst_data.rds")
if (!file.exists(vst_file)) vst_file <- file.path(SUB_RES, "rld_data.rds")
cat("-> Checking expression data file:", vst_file, "\n")
stopifnot(file.exists(vst_file))

cat("-> Reading expression matrix and metadata...\n")
expr <- as_expr_matrix(readRDS(vst_file))
expr <- t(scale(t(expr))); expr[!is.finite(expr)] <- 0

TRAIN_EXPR <- file.path(ROOT, "training/GDSC_expr.rds")
TRAIN_IC50 <- file.path(ROOT, "training/GDSC_IC50.tsv")

if (file.exists(TRAIN_EXPR) && file.exists(TRAIN_IC50)) {
  tr <- as_expr_matrix(readRDS(TRAIN_EXPR))
  ic <- fread(TRAIN_IC50, data.table = FALSE, row.names = 1)
  genes <- intersect(rownames(expr), rownames(tr))
  msg("training on ", length(genes), " shared genes, ", ncol(ic), " drugs")
  preds <- list(); perf <- list()
  for (drug in colnames(ic)) {
    y <- ic[[drug]]; ok <- is.finite(y); if (sum(ok) < 30) next
    x  <- t(tr[genes, ok, drop = FALSE])
    mu <- colMeans(x); sd_ <- apply(x, 2, sd); sd_[sd_ == 0] <- 1
    xs <- scale(x, center = mu, scale = sd_); y <- y[ok]
    cv <- cv.glmnet(xs, y, family = "gaussian", alpha = 0.5, nfolds = 5, standardize = FALSE)
    xt <- scale(t(expr[genes, , drop = FALSE]), center = mu, scale = sd_)
    preds[[drug]] <- as.numeric(predict(cv, newx = xt))
    perf[[drug]]  <- data.frame(drug = drug, lambda_min = cv$lambda.min,
                                train_cor = cor(predict(cv, newx = xs), y))
  }
  P <- as.data.frame(do.call(cbind, preds)); rownames(P) <- colnames(expr)
  fwrite(data.frame(sample = rownames(P), P),
         file.path(OUT, "drug_sensitivity_predictions.tsv"), sep = "\t")
  fwrite(do.call(rbind, perf), file.path(OUT, "drug_model_performance.csv"))
} else {
  SIG <- file.path(ROOT, "training/drug_signatures.gmt")
  if (!file.exists(SIG))
    stop("A4 needs training/GDSC_expr.rds + training/GDSC_IC50.tsv, or training/drug_signatures.gmt")
  gs <- lapply(GSEABase::getGmt(SIG), GSEABase::geneIds)
  s  <- GSVA::gsva(expr, gs, method = "ssgsea", kcdf = "Gaussian")
  P  <- as.data.frame(t(s))
  fwrite(data.frame(sample = rownames(P), P),
         file.path(OUT, "drug_sensitivity_predictions.tsv"), sep = "\t")
}

means <- sort(colMeans(P), decreasing = TRUE)
p <- ggplot(data.frame(drug = factor(names(means), levels = names(means)), score = means),
            aes(drug, score)) + geom_col(fill = "darkcyan") + coord_flip() +
  labs(title = "Predicted drug sensitivity (cohort mean)", x = NULL,
       y = "Predicted response") + theme_bw()
save_png(p, "drug_ranking_barplot.png", OUT, w = 8, h = max(4, 0.25 * length(means)))

sub <- read_meta(); lbl <- setdiff(names(sub), "SampleName")[1]
cs  <- intersect(rownames(P), sub$SampleName)
if (length(cs) > 4) {
  grp <- sub[[lbl]][match(cs, sub$SampleName)]
  agg <- t(apply(P[cs, , drop = FALSE], 2, function(v) tapply(v, grp, mean)))
  png(file.path(OUT, "drug_subtype_heatmap.png"), width = 2400, height = 2200, res = 300)
  pheatmap(agg, cluster_rows = TRUE, cluster_cols = TRUE,
           main = "Predicted sensitivity by group"); dev.off()
}
msg("A4 done -> ", OUT)