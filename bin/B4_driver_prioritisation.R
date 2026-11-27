## =====================================================================
## B4_driver_prioritisation.R  (revised)
## Purpose : rank genes by evidence of positive selection / functional impact.
##   features per gene: recurrence (samples), truncating fraction, hotspot recurrence,
##   mean deleteriousness (CADD/REVEL/...), optional mutation-rate (obs/exp) from CDS length.
##   supervised : random forest vs a known-driver list, scored OUT-OF-FOLD (no in-sample leakage)
##   fallback   : composite recurrence + impact score
## Input   : mergedLong_{vep_}annM_sift_all.tsv (somatic, preferred) or annH (germline: exploratory)
##           optional NEW: reference/gene_lengths.tsv (SYMBOL, cds_len), reference/known_drivers.txt
## Usage   : Rscript B4_driver_prioritisation.R <workDir> <rLib> <binPath>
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
OUT <- file.path(RES, "B4_drivers"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

V <- vp_load_variants("auto", annot = "vep"); d <- V$data; SET <- V$set
cav <- vp_caveat(SET)
if (nzchar(cav)) { msg(cav); writeLines(cav, file.path(OUT, "B4_CAVEAT.txt")) }
ttl <- if (SET == "germline") "Recurrently damaged genes (germline, exploratory)" else "Prioritised driver genes"
d <- d[!is.na(vp_gene)]
if (any(!is.na(d$vp_pos))) d <- unique(d, by = c("vp_sample", "vp_key"))
if (SET == "germline" && any(!is.na(d$vp_af))) d <- d[is.na(vp_af) | vp_af < 0.01]
nonsyn <- d[vp_class %in% NONSYN]
if (nrow(nonsyn) == 0) stop("no non-synonymous variants with gene symbols")

## ---- per-gene features --------------------------------------------------
maxrec <- function(k) { k <- k[!is.na(k)]; if (length(k)) max(tabulate(match(k, unique(k)))) else 1L }
rec <- nonsyn[, .(n_samples = uniqueN(vp_sample), n_muts = .N,
                  n_truncating = sum(vp_class %in% TRUNC), n_missense = sum(vp_class == "missense"),
                  max_recurrence = maxrec(vp_key)), by = vp_gene]
rec[, frac_truncating := n_truncating / n_muts]
sc <- vp_scores(nonsyn)
if (length(sc$columns)) {
  S <- copy(sc$scores); S[, vp_gene := nonsyn$vp_gene]
  gm <- S[, lapply(.SD, function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)), by = vp_gene]
  setnames(gm, setdiff(names(gm), "vp_gene"), paste0("mean_", setdiff(names(gm), "vp_gene")))
  rec <- merge(rec, gm, by = "vp_gene", all.x = TRUE)
  msg("deleteriousness scores used: ", paste(names(sc$columns), collapse = ", "))
} else msg("no deleteriousness score columns found (add SnpSift dbNSFP annotation or VEP CADD/REVEL plugins)")
setnames(rec, "vp_gene", "SYMBOL")

## ---- background mutation-rate model (Poisson) -----------------------------
LEN <- file.path(ROOT, "reference", "gene_lengths.tsv")
if (file.exists(LEN)) {
  gl <- fread(LEN); setnames(gl, 1:2, c("SYMBOL", "cds_len")); gl <- gl[is.finite(cds_len) & cds_len > 0]
  rate <- sum(rec$n_muts) / sum(gl$cds_len)                        # whole-exome rate, not only mutated genes
  rec <- merge(rec, gl[, .(SYMBOL, cds_len)], by = "SYMBOL", all.x = TRUE)
  rec[, expected := rate * cds_len]
  rec[, obs_exp := n_muts / expected]
  rec[, p_poisson := ppois(n_muts - 1, expected, lower.tail = FALSE)]
  rec[, q_poisson := p.adjust(p_poisson, method = "BH")]
} else msg("no reference/gene_lengths.tsv -> mutation-rate correction skipped")

zs <- function(x) { s <- sd(x, na.rm = TRUE); if (!is.finite(s) || s == 0) rep(0, length(x)) else (x - mean(x, na.rm = TRUE)) / s }
imp_cols <- intersect(c("mean_CADD", "mean_REVEL", "mean_MetaSVM", "mean_PolyPhen2", "mean_MutationAssessor"), names(rec))

## ---- supervised, out-of-fold ----------------------------------------------
DRIVERS <- file.path(ROOT, "reference", "known_drivers.txt")
done_sup <- FALSE
if (file.exists(DRIVERS) && all(vp_require(c("caret", "randomForest"), rLib, required = FALSE))) {
  suppressPackageStartupMessages(library(caret))
  known <- unique(trimws(readLines(DRIVERS)))
  lab <- rec$SYMBOL %in% known
  feats <- setdiff(names(rec), c("SYMBOL", "expected", "p_poisson", "q_poisson"))
  feats <- feats[vapply(feats, function(f) is.numeric(rec[[f]]) && sum(is.finite(rec[[f]])) > 10 && sd(rec[[f]], na.rm = TRUE) > 0, logical(1))]
  if (sum(lab) >= 10 && sum(!lab) >= 10 && length(feats) >= 2) {
    X <- as.data.frame(rec[, ..feats])
    for (f in feats) { X[[f]][!is.finite(X[[f]])] <- median(X[[f]][is.finite(X[[f]])], na.rm = TRUE) }   # median imputation
    y <- factor(ifelse(lab, "driver", "non_driver"), levels = c("driver", "non_driver"))
    folds <- min(5, sum(lab))
    ctrl <- trainControl(method = "repeatedcv", number = folds, repeats = 3, classProbs = TRUE,
                         summaryFunction = twoClassSummary, savePredictions = "final")
    fit <- train(x = X, y = y, method = "rf", trControl = ctrl, metric = "ROC",
                 tuneGrid = data.frame(mtry = max(1, floor(sqrt(length(feats))))))
    saveRDS(fit, file.path(OUT, "driver_model.rds"))
    oof <- aggregate(driver ~ rowIndex, data = fit$pred, FUN = mean)     # held-out probability, averaged over repeats
    rec[, driver_score := NA_real_]; rec[oof$rowIndex, driver_score := oof$driver]
    rec[, known_driver := lab]
    done_sup <- TRUE
    roc <- vp_roc(rec$driver_score, as.integer(lab)); auc <- vp_auc(rec$driver_score, as.integer(lab))
    p_roc <- ggplot(roc, aes(fpr, tpr)) + geom_line(linewidth = 1, colour = "darkorange3") +
      geom_abline(linetype = 2, colour = "grey50") + coord_equal() + theme_bw() +
      labs(title = sprintf("Out-of-fold ROC vs known drivers (AUC = %.2f)", auc), x = "False-positive rate", y = "True-positive rate",
           subtitle = "'non-driver' = not in the curated list; high-scoring novel genes are candidates")
    vp_save(p_roc, "driver_roc", OUT, w = 5.5, h = 5.5)
    vi <- varImp(fit)$importance; vi$feature <- rownames(vi)
    p_vi <- ggplot(vi, aes(reorder(feature, Overall), Overall)) + geom_col(fill = "steelblue4") + coord_flip() + theme_bw() +
      labs(title = "Feature importance", x = NULL, y = "Importance")
    vp_save(p_vi, "driver_feature_importance", OUT, w = 6, h = 4.5)
  } else msg("known-driver list too small/overlapping (", sum(lab), " drivers in table) -> composite score")
}
if (!done_sup) {
  rec[, driver_score := zs(log1p(n_samples)) + zs(log1p(max_recurrence)) + 0.5 * zs(frac_truncating)]
  if (length(imp_cols)) rec[, driver_score := driver_score + zs(rowMeans(as.matrix(.SD), na.rm = TRUE)), .SDcols = imp_cols]
  if ("obs_exp" %in% names(rec)) rec[, driver_score := driver_score + zs(log1p(obs_exp))]
  msg("composite recurrence + hotspot + truncation + impact (+ rate) score")
}
setorder(rec, -driver_score, na.last = TRUE)
fwrite(rec, file.path(OUT, "driver_ranking.csv"))

## ---- plots ---------------------------------------------------------------
top <- head(rec[!is.na(driver_score)], 30)
p1 <- ggplot(top, aes(reorder(SYMBOL, driver_score), driver_score, fill = n_samples)) + geom_col() + coord_flip() +
  scale_fill_viridis_c(option = "C", direction = -1) + theme_bw() +
  labs(title = ttl, subtitle = if (done_sup) "out-of-fold random-forest probability" else "composite score (z-units)",
       x = NULL, y = "Score", fill = "Samples")
vp_save(p1, "driver_score_plot", OUT, w = 7, h = 8)
ycol <- if (length(imp_cols)) imp_cols[1] else "frac_truncating"
p2 <- ggplot(rec[!is.na(get(ycol))], aes(n_samples, get(ycol), size = n_muts, colour = driver_score)) + geom_point(alpha = 0.7) +
  geom_text(data = head(rec[!is.na(get(ycol))], 15), aes(label = SYMBOL), size = 3, vjust = -1, check_overlap = TRUE, colour = "black") +
  scale_colour_viridis_c(option = "C") + theme_bw() +
  labs(title = "Recurrence vs functional impact", x = "Samples with a hit", y = ycol, size = "Variants", colour = "Score")
vp_save(p2, "driver_recurrence_vs_impact", OUT, w = 8, h = 6)
if ("obs_exp" %in% names(rec) && any(is.finite(rec$p_poisson))) {
  q <- rec[is.finite(p_poisson)]
  p3 <- ggplot(q, aes(obs_exp, -log10(pmax(q_poisson, 1e-300)))) + geom_point(alpha = 0.5) +
    geom_hline(yintercept = -log10(0.05), linetype = 2, colour = "firebrick") + scale_x_log10() +
    geom_text(data = head(q[order(q_poisson)], 12), aes(label = SYMBOL), size = 3, vjust = -0.6, check_overlap = TRUE) + theme_bw() +
    labs(title = "Mutation enrichment vs coding-length background", x = "Observed / expected (log10)", y = "-log10 q (Poisson, BH)")
  vp_save(p3, "driver_obs_exp_volcano", OUT, w = 7, h = 5.5)
}
msg("B4 done -> ", OUT)





# ## B4_driver_prioritisation.R
# ## Consumes: mergedWide_*_sift_all.tsv + *.annH.genes.txt
# suppressPackageStartupMessages({library(caret); library(data.table); library(ggplot2)})
# source("00_common.R")
# OUT <- file.path(RES, "B4_drivers"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
# 
# v <- fread(file.path(ROOT, "mergedWide_vep_annH_sift_all.tsv"), data.table = FALSE)
# samp_col <- intersect(c("Tumor_Sample_Barcode","Sample","sample"), names(v))[1]
# gene_col <- intersect(c("SYMBOL","Gene","gene"), names(v))[1]
# 
# rec <- as.data.table(v)[, .(n_samples = uniqueN(get(samp_col)), n_muts = .N), by = gene_col]
# setnames(rec, gene_col, "SYMBOL")
# 
# ## functional impact: mean of whatever scores your annotation step wrote
# score_cols <- intersect(c("CADD_PHRED","CADD_phred","REVEL","MetaSVM_score","SIFT_score",
#                           "PolyPhen_Score","GERP++_RS","phyloP100way_vertebrate"), names(v))
# if (length(score_cols)) {
#   num <- as.data.table(v)[, lapply(.SD, function(x) suppressWarnings(as.numeric(x))),
#                           .SDcols = score_cols]
#   num[, SYMBOL := v[[gene_col]]]
#   rec <- merge(rec, num[, lapply(.SD, function(x) mean(x, na.rm = TRUE)), by = SYMBOL],
#                by = "SYMBOL", all.x = TRUE)
# }
# 
# ## background rate correction from coding length, if available
# LEN <- file.path(ROOT, "reference/gene_lengths.tsv")     # SYMBOL, cds_len
# if (file.exists(LEN)) {
#   rec <- merge(rec, fread(LEN, data.table = FALSE), by = "SYMBOL", all.x = TRUE)
#   rec[, obs_exp := (n_muts / cds_len) / (sum(n_muts) / sum(cds_len, na.rm = TRUE))]
# }
# 
# ## supervised ranking against a curated driver list
# DRIVERS <- file.path(ROOT, "reference/known_drivers.txt")
# if (file.exists(DRIVERS)) {
#   known <- trimws(readLines(DRIVERS))
#   rec[, label := factor(ifelse(SYMBOL %in% known, "driver", "non_driver"))]
#   feats <- setdiff(names(rec), c("SYMBOL", "label"))
#   feats <- feats[vapply(feats, function(f) is.numeric(rec[[f]]) && sum(is.finite(rec[[f]])) > 10, logical(1))]
#   d <- rec[complete.cases(rec[, ..feats])]
#   ctrl <- trainControl(method = "repeatedcv", number = 5, repeats = 3,
#                        classProbs = TRUE, summaryFunction = twoClassSummary)
#   fit <- train(x = d[, ..feats], y = d$label, method = "rf", trControl = ctrl, metric = "ROC",
#                tuneGrid = expand.grid(mtry = max(1, floor(sqrt(length(feats))))))
#   saveRDS(fit, file.path(OUT, "driver_model.rds"))
#   rec$driver_score <- predict(fit, newdata = rec[, ..feats], type = "prob")[, "driver"]
# } else {
#   z <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
#   rec[, driver_score := z(log1p(n_samples))]
#   if ("CADD_PHRED" %in% names(rec)) rec[, driver_score := driver_score + z(CADD_PHRED)]
#   if ("obs_exp" %in% names(rec))     rec[, driver_score := driver_score + z(log1p(obs_exp))]
#   msg("no known-driver list -> composite recurrence + impact score")
# }
# setorder(rec, -driver_score)
# fwrite(rec, file.path(OUT, "driver_ranking.csv"))
# 
# top <- head(rec[!is.na(driver_score)], 30)
# p <- ggplot(top, aes(reorder(SYMBOL, driver_score), driver_score)) + geom_col(fill = "darkorange") +
#   coord_flip() + labs(title = "Prioritised driver genes", x = NULL, y = "Score") + theme_bw()
# save_png(p, "driver_score_plot.png", OUT, w = 7, h = 8)
# msg("B4 done -> ", OUT)