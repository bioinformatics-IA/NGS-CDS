## =====================================================================
## A1_supervised_classifier.R  --  v3 (leakage-free nested CV, readable log)
## Consumes : <SUB_RES>/vst_data.rds   (falls back to rld_data.rds)
##            <SUB_RES>/sample_groups.tsv  (via read_meta() in 00_common.R)
## Produces : <workDir>/ML_Results/A1_classifier/   (see A1_summary.txt)
## Args     : [1] workDir  [2] rLib  [3] binPath  [4] results subfolder
##            [5] group column (any column of sample_groups.tsv)
##            [6] outer repeats (default 3)   [7] n top MAD genes (default 1000)
##            [8] outer folds   (default 5)    [9] label-permutation runs (default 50)
## Every feature-selection, tuning and model-choice decision is made inside the
## training part of each outer fold, so the reported performance is not
## contaminated by the samples used to measure it.
## =====================================================================



myargs <- commandArgs(trailingOnly = TRUE)

## ---- logging helpers (defined first so everything below can use them) --
say     <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")
banner  <- function(txt) cat("\n", strrep("=", 72), "\n  ", txt, "\n", strrep("=", 72), "\n", sep = "")
fmt_dur <- function(s) {
  s <- round(as.numeric(s))
  if (!is.finite(s)) return("?")
  if (s >= 3600) sprintf("%dh%02dm", s %/% 3600, (s %% 3600) %/% 60)
  else if (s >= 60) sprintf("%dm%02ds", s %/% 60, s %% 60)
  else sprintf("%ds", s)
}
fmt_num <- function(x, d = 3) if (length(x) == 1 && is.finite(x)) formatC(x, format = "f", digits = d) else "NA"
fmt_p   <- function(x) if (length(x) == 1 && is.finite(x)) format.pval(x, digits = 2, eps = 1e-4) else "NA"
tab_str <- function(y) { t <- table(y); paste(names(t), as.integer(t), sep = "=", collapse = ", ") }

banner("A1 supervised sample classifier  (v3)")
arg_labels <- c("Working Directory", "R Libraries Path", "Bin Path", "Results Subfolder",
                "Group Column", "Outer Repeats", "Top MAD Genes", "Outer Folds",
                "Label-permutation runs")
for (i in seq_along(myargs)) {
  lab <- if (i <= length(arg_labels)) arg_labels[i] else paste0("arg", i)
  cat(sprintf("  arg[%d] %-24s : %s\n", i, lab, myargs[i]))
}

if (length(myargs) < 4)
  stop("Usage: Rscript A1_supervised_classifier.R <workDir> <rLib> <binPath> <resultsSubfolder> ",
       "[groupColumn] [outerRepeats] [nTopGenes] [outerFolds] [nullRuns]")

workDir    <- myargs[1]
rLib       <- myargs[2]
binPath    <- myargs[3]
subResName <- myargs[4]
arg_or <- function(i, default) if (length(myargs) >= i && nzchar(myargs[i])) myargs[i] else default
target_group_col <- if (length(myargs) >= 5 && nzchar(myargs[5])) myargs[5] else NULL
OUTER_REPEATS <- as.integer(arg_or(6, 3L))
N_TOP         <- as.integer(arg_or(7, 1000L))
OUTER_FOLDS   <- as.integer(arg_or(8, 5L))
N_NULL_RUNS   <- as.integer(arg_or(9, 50L))     # label-permutation control runs

.libPaths(c(rLib, .libPaths()))

INNER_FOLDS   <- 5L
INNER_REPEATS <- 2L
PERM_B        <- 50L      # permutations per gene / block in the importance step
PERM_TOP      <- 100L     # genes that get permutation importance (top by training-fold F statistic)
TOPK          <- 20L      # "stable" = gene is in the top-K importance of a fold model
SHAP_TOP      <- 50L      # genes explained with SHAP per fold model
SHAP_NSIM     <- 30L      # Monte-Carlo repetitions per SHAP value
SHAP_BG       <- 50L      # background rows (taken from the TRAINING part of the fold)
SEED          <- 20240501L

setwd(workDir)
dir.create(rLib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(rLib, .libPaths()))
if (!normalizePath(rLib, mustWork = FALSE) %in% normalizePath(.libPaths(), mustWork = FALSE))
  warning("rLib is not on .libPaths(): ", rLib, " - packages will not be installed there")
say("working directory : ", getwd())
say("library paths     : ", paste(.libPaths(), collapse = " | "))

## ---- collect every warning instead of "There were 50 or more warnings" --
.warn_log <- character()
has_gch <- exists("globalCallingHandlers")   # R >= 4.0
if (has_gch) try(globalCallingHandlers(warning = function(w) {
  cl <- tryCatch(substr(paste(deparse(conditionCall(w)), collapse = " "), 1, 60), error = function(e) "")
  .warn_log <<- c(.warn_log, paste0(conditionMessage(w), "   @ ", cl))
  invokeRestart("muffleWarning")
}), silent = TRUE)
if (!has_gch) cat("NOTE: this R has no globalCallingHandlers (needs R >= 4.0); run_warnings.csv will be empty\n")

common_path <- file.path(binPath, "00_common.R")
say("sourcing common utilities: ", common_path)
source(common_path)

## ---- packages ----------------------------------------------------------
ensure_pkg <- function(pkg) {
  if (requireNamespace(pkg, quietly = TRUE)) return(TRUE)
  say("package '", pkg, "' not found - trying to install into ", rLib)
  try({
    if (!requireNamespace("BiocManager", quietly = TRUE))
      install.packages("BiocManager", lib = rLib, repos = "https://cloud.r-project.org", quiet = TRUE)
    BiocManager::install(pkg, lib = rLib, update = FALSE, ask = FALSE, quiet = TRUE)
  }, silent = TRUE)
  ok <- requireNamespace(pkg, quietly = TRUE)
  if (!ok && pkg == "fastshap") {
    try({
      if (!requireNamespace("remotes", quietly = TRUE))
        install.packages("remotes", lib = rLib, repos = "https://cloud.r-project.org", quiet = TRUE)
      remotes::install_github("bgreenwell/fastshap", lib = rLib, upgrade = "never", quiet = TRUE)
    }, silent = TRUE)
    ok <- requireNamespace(pkg, quietly = TRUE)
  }
  say("  -> ", pkg, if (ok) " installed" else " NOT available")
  ok
}
core_pkgs <- c("caret", "pROC", "data.table", "ggplot2", "matrixStats",
               "glmnet", "e1071", "randomForest", "kernlab", "plyr","org.Hs.eg.db", "openxlsx")
for (p in core_pkgs) if (!ensure_pkg(p)) stop("Required package missing: ", p)
has_xgb  <- ensure_pkg("xgboost")
has_shap <- ensure_pkg("fastshap")
for (p in c("caret", "data.table", "ggplot2", "glmnet", "e1071", "randomForest", "kernlab", "org.Hs.eg.db", "openxlsx"))
  suppressPackageStartupMessages(library(p, character.only = TRUE))
say("packages ready (xgboost: ", has_xgb, ", fastshap: ", has_shap, ")")

SUB_RES <- file.path(workDir, subResName)
OUT     <- file.path(workDir, "ML_Results", "A1_classifier")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
say("input  directory : ", SUB_RES)
say("output directory : ", OUT)

## ---- 1. inputs ---------------------------------------------------------
banner("1. Loading data")
vst_file <- file.path(SUB_RES, "vst_data.rds")
if (!file.exists(vst_file)) vst_file <- file.path(SUB_RES, "rld_data.rds")
stopifnot(file.exists(vst_file))
say("expression file : ", vst_file)
expr <- as_expr_matrix(readRDS(vst_file))
storage.mode(expr) <- "double"
say("expression matrix: ", nrow(expr), " genes x ", ncol(expr), " samples")

meta <- try(read_meta(), silent = TRUE)
if (inherits(meta, "try-error")) {
  say("read_meta() failed - reading ", file.path(SUB_RES, "sample_groups.tsv"))
  meta <- read_meta(file.path(SUB_RES, "sample_groups.tsv"))
}
names(meta)[1] <- "SampleName"

if (!is.null(target_group_col) && target_group_col %in% names(meta)) {
  lbl <- target_group_col
} else {
  lbl <- setdiff(names(meta), "SampleName")[1]
  say("WARNING: group column '", ifelse(is.null(target_group_col), "<none>", target_group_col),
      "' not found - falling back to '", lbl, "'")
}
if (is.na(lbl)) stop("sample_groups.tsv must contain a grouping column besides the sample names")
say("grouping column : ", lbl)

g_raw <- trimws(as.character(meta[[lbl]]))
g_raw[g_raw == "" | g_raw == "NA"] <- NA
meta$Group <- factor(g_raw)
meta <- meta[!is.na(meta$Group), , drop = FALSE]

cnt   <- table(meta$Group)
small <- names(cnt)[cnt < 3]
if (length(small)) {
  say("dropping classes with < 3 samples: ", paste(small, collapse = ", "))
  meta <- meta[!(as.character(meta$Group) %in% small), , drop = FALSE]
}
meta$Group <- droplevels(meta$Group)
if (nlevels(meta$Group) < 2) stop("Need at least 2 classes with >= 3 samples in column '", lbl, "'")

common <- intersect(colnames(expr), meta$SampleName)
say("samples in expression AND metadata: ", length(common))
stopifnot(length(common) >= 12)
expr <- expr[, common, drop = FALSE]
meta <- meta[match(common, meta$SampleName), , drop = FALSE]

## clean the matrix: drop all-zero genes, repair non-finite cells
expr <- expr[rowSums(expr > 0, na.rm = TRUE) > 0, , drop = FALSE]
bad <- !is.finite(expr)
if (any(bad)) {
  say("WARNING: ", sum(bad), " non-finite values - replaced by per-gene medians")
  for (i in which(rowSums(bad) > 0)) {
    v <- expr[i, ]; b <- !is.finite(v)
    if (!all(b)) expr[i, b] <- median(v[!b])
  }
}
expr <- expr[is.finite(rowSums(expr)), , drop = FALSE]
say("cleaned matrix  : ", nrow(expr), " genes x ", ncol(expr), " samples")

cnt <- table(meta$Group)
say("classes         : ", nlevels(meta$Group), "   (", tab_str(meta$Group), ")")
if (min(cnt) < 5) say("WARNING: smallest class has only ", min(cnt), " samples - CV estimates will be unstable")
OUTER_FOLDS <- max(2L, min(OUTER_FOLDS, as.integer(min(cnt))))
say("outer folds used: ", OUTER_FOLDS)
if (nlevels(meta$Group) > 5) say("WARNING: more than 5 classes with n = ", length(common))

## sanitise class names for caret, keep the originals for reporting
y_all <- factor(meta$Group)
original_classes <- levels(y_all)
levels(y_all) <- make.names(original_classes, unique = TRUE)
lev_named <- levels(y_all)
say("class labels    : ", paste(original_classes, collapse = " | "),
    if (!identical(original_classes, lev_named)) paste0("   (internal: ", paste(lev_named, collapse = " | "), ")") else "")
N_FEAT <- min(N_TOP, nrow(expr))

## ---- 2. helpers --------------------------------------------------------
## ---- map Ensembl IDs to HGNC symbols with diagnostics ----
get_gene_symbols <- function(ensembl_ids) {
  # Clean version strings if present (e.g., "ENSG00000129824.16" -> "ENSG00000129824")
  clean_ids <- sub("\\..*", "", ensembl_ids)
  
  symbols <- ensembl_ids  # fallback default
  
  tryCatch({
    if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
      message("[INFO] 'org.Hs.eg.db' not found in session. Trying to load from .libPaths()...")
    }
    
    # Explicitly load using library paths
    library("org.Hs.eg.db", character.only = TRUE, lib.loc = .libPaths())
    
    message("[INFO] Attempting to map ", length(clean_ids), " Ensembl IDs to HGNC symbols...")
    
    mapped <- suppressWarnings(
      AnnotationDbi::mapIds(
        org.Hs.eg.db,
        keys = clean_ids,
        keytype = "ENSEMBL",
        column = "SYMBOL",
        multiVals = "first"
      )
    )
    
    n_total <- length(clean_ids)
    n_mapped <- sum(!is.na(mapped) & mapped != "")
    n_unmapped <- n_total - n_mapped
    
    message(sprintf("[RESULT] Successfully mapped: %d / %d genes. Unmapped: %d", n_mapped, n_total, n_unmapped))
    
    # Combine symbol and ensembl ID (e.g., "RPS4Y1 (ENSG00000129824.16)")
    valid_map <- !is.na(mapped) & mapped != ""
    symbols[valid_map] <- paste0(mapped[valid_map], " (", ensembl_ids[valid_map], ")")
    
  }, error = function(e) {
    message("[ERROR] Gene symbol mapping failed completely: ", conditionMessage(e))
  })
  
  names(symbols) <- ensembl_ids
  return(symbols)
}


top_mad_genes <- function(mat, n_top) {
  m <- setNames(as.numeric(matrixStats::rowMads(mat)), rownames(mat))
  m[!is.finite(m)] <- -Inf
  names(sort(m, decreasing = TRUE))[seq_len(min(n_top, length(m)))]
}

scale_by_train <- function(tr, te) {
  mu  <- setNames(rowMeans(tr), rownames(tr))
  sds <- setNames(as.numeric(matrixStats::rowSds(tr)), rownames(tr))
  sds[!is.finite(sds) | sds == 0] <- 1
  list(train = (tr - mu) / sds, test = (te - mu) / sds, mu = mu, sds = sds)
}

## one-way ANOVA F per column (samples x genes) - used only on TRAINING folds
anova_F <- function(X, y) {
  y <- droplevels(factor(y)); n <- nrow(X); k <- nlevels(y)
  gm <- colMeans(X); ssb <- numeric(ncol(X)); ssw <- numeric(ncol(X))
  for (lv in levels(y)) {
    Xi <- X[y == lv, , drop = FALSE]; mi <- colMeans(Xi)
    ssb <- ssb + nrow(Xi) * (mi - gm)^2
    ssw <- ssw + colSums(sweep(Xi, 2, mi)^2)
  }
  Fv <- (ssb / max(k - 1, 1)) / (ssw / max(n - k, 1) + 1e-12)
  Fv[!is.finite(Fv)] <- 0
  Fv
}

prob_of <- function(fit, newdata) {
  p <- try(predict(fit, newdata = newdata, type = "prob"), silent = TRUE)
  if (inherits(p, "try-error"))
    p <- predict(fit, newdata = as.data.frame(newdata), type = "prob")
  as.matrix(p)
}

auc_of <- function(obs_named, score, pos_named) {
  r <- try(suppressWarnings(pROC::roc(response = as.integer(obs_named == pos_named), predictor = score,
                                      levels = c(0L, 1L), direction = "<", quiet = TRUE)), silent = TRUE)
  if (inherits(r, "try-error")) return(c(auc = NA_real_, lo = NA_real_, hi = NA_real_))
  ci <- try(suppressWarnings(pROC::ci.auc(r)), silent = TRUE)
  c(auc = as.numeric(pROC::auc(r)),
    lo  = if (inherits(ci, "try-error")) NA_real_ else as.numeric(ci[1]),
    hi  = if (inherits(ci, "try-error")) NA_real_ else as.numeric(ci[3]))
}

aggregate_oof <- function(oof_dt, lev_named) {
  prob_cols <- intersect(lev_named, names(oof_dt))
  agg <- oof_dt[, c(lapply(.SD, mean), list(n_runs = .N)),
                by = .(SampleName, obs), .SDcols = prob_cols]
  agg[, pred := factor(lev_named[max.col(as.matrix(.SD), ties.method = "first")],
                       levels = lev_named), .SDcols = prob_cols]
  setorder(agg, SampleName)
  agg[]
}

## caret::train with its console chatter captured (glmnet prints
## "maximum number of iterations reached ..." straight to stdout)
train_quiet <- function(args) {
  fit <- NULL
  console <- utils::capture.output(fit <- do.call(caret::train, args))
  list(fit = fit, console = console)
}
n_noconv <- function(console) {
  txt <- paste(console, collapse = " ")
  sum(lengths(regmatches(txt, gregexpr("maximum number of iterations reached", txt))))
}
console_leftover <- function(console) {
  txt <- paste(console, collapse = " ")
  txt <- gsub("maximum number of iterations reached\\s*[-0-9.e+]+\\s+[-0-9.e+]+", "", txt)
  trimws(gsub("\\s+", " ", txt))
}

## ---- 3. models ---------------------------------------------------------
## caret's built-in "xgbTree" was written for the old xgboost 1.x R API and
## fails on current xgboost releases (every resample returns NA, caret then
## stops with the message "Stopping"). This wrapper calls xgboost directly,
## so it does not depend on caret's wrapper code.
xgb_caret_model <- list(
  label   = "XGBoost (direct xgboost API)",
  library = "xgboost",
  type    = "Classification",
  parameters = data.frame(
    parameter = c("nrounds", "max_depth", "eta", "gamma", "colsample_bytree", "min_child_weight", "subsample"),
    class     = rep("numeric", 7),
    label     = c("# Boosting Iterations", "Max Tree Depth", "Shrinkage", "Min Loss Reduction",
                  "Subsample Ratio of Columns", "Min Sum of Instance Weight", "Subsample Percentage"),
    stringsAsFactors = FALSE),
  grid = function(x, y, len = NULL, search = "grid")
    expand.grid(nrounds = 100, max_depth = 3, eta = 0.1, gamma = 0,
                colsample_bytree = 0.8, min_child_weight = 1, subsample = 0.8),
  loop = NULL,
  fit = function(x, y, wts, param, lev, last, classProbs, ...) {
    x <- as.matrix(x); storage.mode(x) <- "double"
    k <- length(lev)
    lab <- as.numeric(factor(y, levels = lev)) - 1
    dtrain <- xgboost::xgb.DMatrix(data = x, label = lab)
    p <- list(eta = param$eta, max_depth = param$max_depth, gamma = param$gamma,
              colsample_bytree = param$colsample_bytree,
              min_child_weight = param$min_child_weight,
              subsample = param$subsample, nthread = 1)
    if (k == 2) { p$objective <- "binary:logistic"; p$eval_metric <- "logloss" }
    else        { p$objective <- "multi:softprob"; p$num_class <- k; p$eval_metric <- "mlogloss" }
    bst <- xgboost::xgb.train(params = p, data = dtrain, nrounds = param$nrounds, verbose = 0)
    list(bst = bst, raw = xgboost::xgb.save.raw(bst), obsLevels = lev, k = k)
  },
  predict = function(modelFit, newdata, submodels = NULL) {
    dm <- xgboost::xgb.DMatrix(data = as.matrix(newdata))
    p  <- tryCatch(stats::predict(modelFit$bst, dm),
                   error = function(e) stats::predict(xgboost::xgb.load.raw(modelFit$raw), dm))
    lev <- modelFit$obsLevels
    if (modelFit$k == 2) {
      factor(lev[as.integer(p > 0.5) + 1L], levels = lev)
    } else {
      if (is.null(dim(p))) p <- matrix(p, ncol = modelFit$k, byrow = TRUE)
      factor(lev[max.col(p, ties.method = "first")], levels = lev)
    }
  },
  prob = function(modelFit, newdata, submodels = NULL) {
    dm <- xgboost::xgb.DMatrix(data = as.matrix(newdata))
    p  <- tryCatch(stats::predict(modelFit$bst, dm),
                   error = function(e) stats::predict(xgboost::xgb.load.raw(modelFit$raw), dm))
    lev <- modelFit$obsLevels
    if (modelFit$k == 2) {
      out <- data.frame(1 - p, p)
    } else {
      if (is.null(dim(p))) p <- matrix(p, ncol = modelFit$k, byrow = TRUE)
      out <- as.data.frame(p)
    }
    names(out) <- lev
    out
  },
  levels = function(x) x$obsLevels,
  sort   = function(x) x[order(x$nrounds, x$max_depth, x$eta), ]
)
resolve_method <- function(m) if (m == "xgbTree") xgb_caret_model else m

mtry_vals <- sort(unique(pmax(1L, as.integer(round(sqrt(N_FEAT) * c(0.5, 1, 2))))))
mtry_vals <- mtry_vals[mtry_vals <= N_FEAT]
grids <- list(
  svmRadial = expand.grid(C = 2^seq(-3, 3, 2), sigma = signif((1 / N_FEAT) * c(0.1, 0.3, 1, 3), 3)),
  svmLinear = expand.grid(C = 2^seq(-3, 3, 2)),
  rf        = expand.grid(mtry = mtry_vals),
  glmnet    = expand.grid(alpha = c(0, 0.5, 1), lambda = 10^seq(-2.5, 1, length.out = 15))
)
if (has_xgb) {
  grids$xgbTree <- expand.grid(nrounds = c(100, 300), max_depth = c(3, 6),
                               eta = c(0.05, 0.2), gamma = 0, colsample_bytree = 0.8,
                               min_child_weight = 1, subsample = 0.8)
}
extra_args <- list(glmnet = list(maxit = 100000, thresh = 1e-7))   # glmnet-only arguments

## ---- 4. nested CV engine ----------------------------------------------
nested_cv_run <- function(expr, y_all, methods, grids, n_top, outer_repeats, outer_folds,
                          inner_folds, inner_repeats, seed_base,
                          do_importance = FALSE, perm_top = 100L, perm_b = 10L,
                          tag = "main", keep_fits = FALSE, extra_args = list(),
                          verbose = TRUE) {
  multi      <- nlevels(y_all) > 2
  metric     <- if (multi) "Accuracy" else "ROC"
  lev_named  <- levels(y_all)
  n          <- ncol(expr)
  total_runs <- outer_repeats * outer_folds
  if (verbose) {
    say("nested CV: ", outer_folds, " outer folds x ", outer_repeats, " repeats, ",
        length(methods), " algorithms (", paste(methods, collapse = ", "), ")")
    say("tuning metric: ", metric, if (multi) "  (multi-class)" else "  (binary)",
        "   features/fold: top ", n_top, " by MAD")
  }
  
  inner_ctrl <- caret::trainControl(
    method = "repeatedcv", number = inner_folds, repeats = inner_repeats,
    classProbs = TRUE, savePredictions = "none", allowParallel = FALSE,
    summaryFunction = if (multi) caret::multiClassSummary else caret::twoClassSummary)
  
  oof <- list(); folds_tab <- list(); sel_tab <- list(); imp_tab <- list()
  inner_tab <- list(); warns <- list(); fit_store <- list(); blk_tab <- list()
  k <- 0L; attempt <- 0L; t_start <- Sys.time()
  
  for (r in seq_len(outer_repeats)) {
    set.seed(seed_base + r)
    fold_list <- caret::createFolds(y_all, k = outer_folds, list = TRUE, returnTrain = FALSE)
    
    for (f in seq_along(fold_list)) {
      attempt <- attempt + 1L
      t_fold  <- Sys.time()
      te_idx  <- fold_list[[f]]
      tr_idx  <- setdiff(seq_len(n), te_idx)
      ytr <- factor(y_all[tr_idx], levels = lev_named)
      yte <- factor(y_all[te_idx], levels = lev_named)
      
      if (verbose) {
        cat("\n")
        say(sprintf("RUN %d/%d  (repeat %d/%d, fold %d/%d)   train = %d, test = %d",
                    attempt, total_runs, r, outer_repeats, f, length(fold_list),
                    length(tr_idx), length(te_idx)))
        cat("           train classes: ", tab_str(ytr), "   |   test classes: ", tab_str(yte), "\n", sep = "")
      }
      if (any(table(ytr) == 0)) {
        if (verbose) say("   SKIPPED: training part is missing a class")
        next
      }
      k <- k + 1L
      
      ## --- feature selection on TRAINING samples only ---
      mad_tr <- setNames(as.numeric(matrixStats::rowMads(expr[, tr_idx, drop = FALSE])), rownames(expr))
      mad_tr[!is.finite(mad_tr)] <- -Inf
      sel <- names(sort(mad_tr, decreasing = TRUE))[seq_len(min(n_top, length(mad_tr)))]
      sc  <- scale_by_train(expr[sel, tr_idx, drop = FALSE], expr[sel, te_idx, drop = FALSE])
      Xtr <- t(sc$train); Xte <- t(sc$test)
      colnames(Xtr) <- colnames(Xte) <- paste0("g", seq_len(ncol(Xtr)))
      if (k == 1L) {
        if (verbose) say(sprintf("   input check: Xtr %d x %d, non-finite cells = %d",
                                 nrow(Xtr), ncol(Xtr), sum(!is.finite(Xtr))))
        if (nrow(Xtr) != length(ytr)) stop("X and y disagree: ", nrow(Xtr), " rows vs ", length(ytr), " labels")
        if (any(!is.finite(Xtr))) stop("Non-finite values reached the model matrix - fix the input matrix")
      }
      sel_tab[[length(sel_tab) + 1L]] <- data.table(
        tag = tag, run = k, repeat_id = r, fold = f, gene = sel,
        mad_train = as.numeric(mad_tr[sel]), rank_in_fold = seq_along(sel))
      
      ## --- tune every algorithm on the training part (inner CV) ---
      fits <- list(); mv <- numeric(0)
      for (m in methods) {
        t_m <- Sys.time()
        set.seed(seed_base + 1000L * r + 10L * f + match(m, methods))
        w_local <- character(); err_local <- NULL; console <- character()
        args_m <- list(x = Xtr, y = ytr, method = resolve_method(m), trControl = inner_ctrl,
                       tuneGrid = grids[[m]], metric = metric)
        if (!is.null(extra_args[[m]])) args_m <- c(args_m, extra_args[[m]])
        fit <- tryCatch(
          withCallingHandlers({
            res <- train_quiet(args_m)
            console <- res$console
            res$fit
          }, warning = function(w) {
            w_local <<- c(w_local, conditionMessage(w)); invokeRestart("muffleWarning")
          }),
          error = function(e) { err_local <<- conditionMessage(e); NULL })
        
        nc   <- n_noconv(console)
        left <- console_leftover(console)
        if (nzchar(left)) w_local <- c(w_local, paste("console:", substr(left, 1, 300)))
        if (nc > 0) w_local <- c(w_local, paste0(nc, " glmnet non-convergence messages (separable data / tiny lambda)"))
        if (!is.null(err_local)) w_local <- c(w_local, paste("ERROR:", err_local))
        secs <- fmt_dur(difftime(Sys.time(), t_m, units = "secs"))
        
        v <- if (is.null(fit)) NA_real_ else suppressWarnings(max(fit$results[[metric]], na.rm = TRUE))
        if (is.null(fit) || !is.finite(v)) {
          reason <- if (!is.null(err_local)) err_local else "no finite metric"
          fw <- grep("model fit failed", w_local, value = TRUE)
          if (length(fw)) reason <- paste0(reason, " | ", substr(fw[1], 1, 220))
          if (verbose) cat(sprintf("      %-10s FAILED  (%s)  %s\n", m, secs, reason))
        } else {
          fits[[m]] <- fit; mv[m] <- v
          rr <- as.data.table(fit$results)
          rr[, c("model", "tag", "run", "repeat_id", "fold") := list(m, tag, k, r, f)]
          inner_tab[[length(inner_tab) + 1L]] <- rr
          if (verbose) cat(sprintf("      %-10s inner %s = %.3f   (%s)%s\n", m, metric, v, secs,
                                   if (nc > 0) paste0("   [", nc, " glmnet non-convergence msgs muffled]") else ""))
        }
        if (length(w_local))
          warns[[length(warns) + 1L]] <- data.table(tag = tag, run = k, model = m,
                                                    message = paste(unique(w_local), collapse = " | "))
      }
      if (length(fits) == 0) {
        if (verbose) say("   no model trained in this fold - skipped (see fit_warnings.txt)")
        next
      }
      
      best_name  <- names(mv)[which.max(mv)]
      best_local <- fits[[best_name]]
      true_named <- as.character(yte)
      
      Pte <- prob_of(best_local, Xte)
      if (!all(lev_named %in% colnames(Pte))) {
        if (verbose) say("   prediction columns do not match class levels - fold skipped")
        next
      }
      Pte <- Pte[, lev_named, drop = FALSE]
      pred_class <- factor(lev_named[max.col(Pte, ties.method = "first")], levels = lev_named)
      
      oof[[length(oof) + 1L]] <- cbind(
        data.table(tag = tag, run = k, repeat_id = r, fold = f, model = best_name,
                   SampleName = colnames(expr)[te_idx], obs = true_named,
                   pred = as.character(pred_class)),
        as.data.table(Pte))
      
      acc_f <- mean(pred_class == true_named)
      auc_f <- NA_real_; auc_lo <- NA_real_; auc_hi <- NA_real_
      if (!multi) {
        a_f <- auc_of(true_named, Pte[, lev_named[2]], lev_named[2])
        auc_f <- unname(a_f["auc"]); auc_lo <- unname(a_f["lo"]); auc_hi <- unname(a_f["hi"])
      }
      folds_tab[[length(folds_tab) + 1L]] <- data.table(
        tag = tag, run = k, repeat_id = r, fold = f, model = best_name,
        test_accuracy = acc_f, test_auc = auc_f, test_auc_lo = auc_lo, test_auc_hi = auc_hi,
        metric = metric, inner_metric = unname(mv[best_name]),
        best_tune = paste(names(best_local$bestTune), unlist(best_local$bestTune), sep = "=", collapse = ","),
        n_train = length(tr_idx), n_test = length(te_idx), n_genes_selected = length(sel))
      
      ## genes ranked by a training-fold F statistic (label-aware, but TRAINING data only)
      perm_idx <- integer(0)
      if (do_importance || keep_fits)
        perm_idx <- order(anova_F(Xtr, ytr), decreasing = TRUE)[seq_len(min(perm_top, ncol(Xtr)))]
      
      if (keep_fits)
        fit_store[[length(fit_store) + 1L]] <- list(
          run = k, fold = f, repeat_id = r, model = best_name, fit = best_local,
          Xtr = Xtr, Xte = Xte, yte = true_named, genes = sel, top_idx = perm_idx)
      
      ## --- permutation importance on the held-out fold ---
      if (do_importance) {
        t_imp      <- Sys.time()
        perm_genes <- sel[perm_idx]
        var_cols   <- colnames(Xtr)[perm_idx]
        true_col   <- match(true_named, lev_named)
        base_p     <- Pte[cbind(seq_len(nrow(Pte)), true_col)]
        ir <- vector("list", length(var_cols))
        for (j in seq_along(var_cols)) {
          v_col <- var_cols[j]
          dp <- numeric(perm_b); da <- numeric(perm_b)
          for (bb in seq_len(perm_b)) {
            Xp <- Xte
            Xp[, v_col] <- sample(Xp[, v_col])
            Pp <- prob_of(best_local, Xp)[, lev_named, drop = FALSE]
            dp[bb] <- mean(base_p) - mean(Pp[cbind(seq_len(nrow(Pp)), true_col)])
            pc <- factor(lev_named[max.col(Pp, ties.method = "first")], levels = lev_named)
            da[bb] <- acc_f - mean(pc == true_named)
          }
          ir[[j]] <- data.table(tag = tag, run = k, repeat_id = r, fold = f,
                                gene = perm_genes[j], drop_prob = mean(dp),
                                drop_accuracy = mean(da), B = perm_b)
        }
        imp_tab[[length(imp_tab) + 1L]] <- rbindlist(ir)
        
        ## grouped permutation: permute correlated gene BLOCKS jointly
        if (length(var_cols) >= 2) {
          Cg <- suppressWarnings(cor(Xtr[, var_cols, drop = FALSE]))
          Cg[!is.finite(Cg)] <- 0
          hc <- hclust(as.dist(1 - abs(Cg)), method = "average")
          blocks <- split(var_cols, cutree(hc, h = 0.3))       # h = 0.3  <=>  |r| > 0.7
          blk_rows <- vector("list", length(blocks))
          for (g in seq_along(blocks)) {
            cols <- blocks[[g]]
            dp <- numeric(perm_b); da <- numeric(perm_b)
            for (bb in seq_len(perm_b)) {
              Xp <- Xte
              ord <- sample.int(nrow(Xp))
              Xp[, cols] <- Xp[ord, cols, drop = FALSE]
              Pp <- prob_of(best_local, Xp)[, lev_named, drop = FALSE]
              dp[bb] <- mean(base_p) - mean(Pp[cbind(seq_len(nrow(Pp)), true_col)])
              pc <- factor(lev_named[max.col(Pp, ties.method = "first")], levels = lev_named)
              da[bb] <- acc_f - mean(pc == true_named)
            }
            blk_rows[[g]] <- data.table(
              tag = tag, run = k, repeat_id = r, fold = f, block_id = g, n_genes = length(cols),
              genes = paste(perm_genes[match(cols, var_cols)], collapse = "|"),
              drop_prob = mean(dp), drop_accuracy = mean(da), B = perm_b)
          }
          blk_tab[[length(blk_tab) + 1L]] <- rbindlist(blk_rows)
        }
        if (verbose) say(sprintf("   permutation importance: %d genes + %d blocks x %d perms (%s)",
                                 length(var_cols), if (exists("blocks")) length(blocks) else 0L, perm_b,
                                 fmt_dur(difftime(Sys.time(), t_imp, units = "secs"))))
      }
      
      if (verbose) {
        elapsed <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))
        eta <- elapsed / attempt * (total_runs - attempt)
        say(sprintf("   => best algorithm: %s | held-out accuracy %.3f%s | fold %s | total %s | ETA %s",
                    best_name, acc_f, if (!multi) sprintf(", AUC %.3f", auc_f) else "",
                    fmt_dur(difftime(Sys.time(), t_fold, units = "secs")),
                    fmt_dur(elapsed), fmt_dur(eta)))
      }
    }
  }
  
  list(oof      = if (length(oof))       rbindlist(oof, fill = TRUE)       else data.table(),
       folds    = if (length(folds_tab)) rbindlist(folds_tab, fill = TRUE) else data.table(),
       sel      = if (length(sel_tab))   rbindlist(sel_tab, fill = TRUE)   else data.table(),
       imp      = if (length(imp_tab))   rbindlist(imp_tab, fill = TRUE)   else data.table(),
       inner    = if (length(inner_tab)) rbindlist(inner_tab, fill = TRUE) else data.table(),
       warnings = if (length(warns))     rbindlist(warns, fill = TRUE)     else data.table(),
       fits     = fit_store,
       block    = if (length(blk_tab))   rbindlist(blk_tab, fill = TRUE)   else data.table(),
       multi = multi, metric = metric, lev_named = lev_named, n_folds = k)
}

## ---- 5. main nested-CV run --------------------------------------------
banner("2. Nested cross-validation")
run_main <- nested_cv_run(expr, y_all, methods = names(grids), grids = grids,
                          n_top = N_FEAT, outer_repeats = OUTER_REPEATS,
                          outer_folds = OUTER_FOLDS, inner_folds = INNER_FOLDS,
                          inner_repeats = INNER_REPEATS, seed_base = SEED,
                          do_importance = TRUE, perm_top = PERM_TOP, perm_b = PERM_B,
                          tag = "main", keep_fits = TRUE, extra_args = extra_args, verbose = TRUE)

if (nrow(run_main$warnings)) {
  fwrite(run_main$warnings, file.path(OUT, "fit_warnings.txt"), sep = "\t")
} else {
  writeLines("no warnings or errors were recorded during model fitting", file.path(OUT, "fit_warnings.txt"))
}
if (nrow(run_main$folds) == 0)
  stop("No outer fold produced a model. Inspect ", file.path(OUT, "fit_warnings.txt"))

fwrite(run_main$inner, file.path(OUT, "cv_metrics.csv"))
fwrite(run_main$folds, file.path(OUT, "outer_fold_metrics.csv"))
fwrite(run_main$oof,   file.path(OUT, "oof_predictions.csv"))

## ---- 6. out-of-fold performance ---------------------------------------
banner("3. Out-of-fold performance")
lev_named <- run_main$lev_named
multi     <- run_main$multi
agg <- aggregate_oof(run_main$oof, lev_named)
fwrite(agg, file.path(OUT, "class_predictions.csv"))

cm <- caret::confusionMatrix(data = factor(agg$pred, levels = lev_named),
                             reference = factor(agg$obs, levels = lev_named))
fwrite(as.data.frame(cm$table), file.path(OUT, "confusion_matrix.csv"))
write.csv(as.data.frame(cm$byClass), file.path(OUT, "confusion_metrics.csv"), row.names = TRUE)
fwrite(data.frame(metric = names(cm$overall), value = as.numeric(cm$overall)),
       file.path(OUT, "confusion_overall.csv"))
cat("confusion matrix (rows = predicted, columns = observed):\n"); print(cm$table)

oof_acc <- as.numeric(cm$overall["Accuracy"])
oof_auc <- NA_real_; auc_ci <- c(NA_real_, NA_real_)
boot_auc <- numeric(0); ci_boot <- c(NA_real_, NA_real_)

if (!multi) {
  pos <- lev_named[2]
  a <- auc_of(agg$obs, agg[[pos]], pos)
  oof_auc <- unname(a["auc"]); auc_ci <- c(unname(a["lo"]), unname(a["hi"]))
  ## one row of `agg` = one sample (probabilities averaged over repeats), so
  ## resampling rows resamples SAMPLES and keeps the repeats clustered.
  B_BOOT <- 2000L
  set.seed(SEED + 4242L)
  boot_auc <- vapply(seq_len(B_BOOT), function(b) {
    idx <- sample.int(nrow(agg), replace = TRUE)
    unname(auc_of(agg$obs[idx], agg[[pos]][idx], pos)["auc"])
  }, numeric(1))
  boot_auc <- boot_auc[is.finite(boot_auc)]
  ci_boot  <- unname(quantile(boot_auc, c(0.025, 0.975), na.rm = TRUE))
  
  fwrite(data.frame(metric = "AUC", value = oof_auc,
                    ci_low_delong = auc_ci[1], ci_high_delong = auc_ci[2],
                    ci_low_boot = ci_boot[1], ci_high_boot = ci_boot[2],
                    n_boot = length(boot_auc), n_samples = nrow(agg),
                    n_runs_per_sample = mean(agg$n_runs)), file.path(OUT,"auc.csv"))
  
  ro <- suppressWarnings(pROC::roc(response = as.integer(agg$obs == pos), predictor = agg[[pos]],
                                   levels = c(0L, 1L), direction = "<", quiet = TRUE))
  png(file.path(OUT, "ROC_curve.png"), width = 1800, height = 1500, res = 300)
  plot(ro, print.auc = TRUE, print.thres = "best", cex.main = 0.8,
       main = paste0("Nested-CV ROC (out-of-fold, ", OUTER_REPEATS, " repeats averaged, n = ", nrow(agg), ")"))
  legend("bottomright", bty = "n", cex = 0.8,
         legend = c(sprintf("AUC %.3f", oof_auc),
                    sprintf("95%% CI (bootstrap) %.3f-%.3f", ci_boot[1], ci_boot[2])))
  dev.off()
  say(sprintf("out-of-fold AUC = %.4f   DeLong 95%% CI %.4f-%.4f   bootstrap 95%% CI %.4f-%.4f",
              oof_auc, auc_ci[1], auc_ci[2], ci_boot[1], ci_boot[2]))
  say(sprintf("out-of-fold accuracy = %.4f", oof_acc))
  if (is.finite(oof_auc) && oof_auc >= 0.9999)
    say("NOTE: AUC = 1 means the classes are perfectly separable - the CI collapses to 1-1 and calibration is not estimable.")
} else {
  aucs <- data.table(class = original_classes, auc = NA_real_, ci_low = NA_real_, ci_high = NA_real_)
  for (i in seq_along(lev_named)) {
    a <- auc_of(agg$obs, agg[[lev_named[i]]], lev_named[i])
    aucs[i, c("auc", "ci_low", "ci_high") := .(a["auc"], a["lo"], a["hi"])]
  }
  fwrite(aucs, file.path(OUT, "auc_per_class.csv"))
  png(file.path(OUT, "auc_per_class.png"), width = 1800, height = 1500, res = 300)
  barplot(aucs$auc, names.arg = aucs$class, las = 2, ylim = c(0, 1),
          main = "One-vs-rest AUC (out-of-fold)", col = "steelblue")
  dev.off()
  print(as.data.frame(aucs))
  say(sprintf("out-of-fold accuracy = %.4f", oof_acc))
}

## ---- 6b. calibration, Brier score and decision-curve analysis ----------
cal_slp <- NA_real_; cal_int <- NA_real_; brier <- NA_real_; brier_skill <- NA_real_; hl_p <- NA_real_
if (!multi) {
  banner("4. Calibration and decision curve")
  pos <- lev_named[2]; pos_label <- original_classes[2]
  p_pos <- agg[[pos]]
  obs01 <- as.integer(agg$obs == pos)
  
  brier       <- mean((p_pos - obs01)^2)
  brier_null  <- mean((mean(obs01) - obs01)^2)
  brier_skill <- 1 - brier / brier_null
  
  ## logistic recalibration: undefined when the classes are perfectly separated
  cal_note <- "ok"
  if (is.finite(oof_auc) && oof_auc >= 0.9999) {
    cal_note <- "not estimable: out-of-fold probabilities perfectly separate the classes (AUC = 1)"
  } else {
    eps <- 1e-6
    lp  <- qlogis(pmin(pmax(p_pos, eps), 1 - eps))
    cal_fit <- tryCatch(suppressWarnings(glm(obs01 ~ lp, family = binomial)), error = function(e) NULL)
    if (!is.null(cal_fit) && isTRUE(cal_fit$converged)) {
      cal_int <- unname(coef(cal_fit)[1]); cal_slp <- unname(coef(cal_fit)[2])
    } else cal_note <- "logistic recalibration did not converge"
  }
  
  ## descriptive only: rows are samples whose probabilities were averaged over repeats
  if (cal_note == "ok") {
    grp     <- cut(rank(p_pos, ties.method = "first"), breaks = 10, labels = FALSE)
    hl      <- aggregate(cbind(obs = obs01, pred = p_pos), by = list(g = grp), FUN = mean)
    hl_n    <- as.integer(table(grp))
    hl_stat <- sum((hl$obs - hl$pred)^2 * hl_n / pmax(hl$pred * (1 - hl$pred), 1e-9))
    hl_df   <- nrow(hl) - 2L
    hl_p    <- pchisq(hl_stat, df = hl_df, lower.tail = FALSE)
  } else {
    hl_stat <- NA_real_; hl_df <- NA_integer_; hl_p <- NA_real_
  }
  
  fwrite(data.frame(brier = brier, brier_null = brier_null, brier_skill_score = brier_skill,
                    calibration_intercept = cal_int, calibration_slope = cal_slp,
                    calibration_note = cal_note,
                    hl_statistic = hl_stat, hl_df = hl_df, hl_p = hl_p, n_samples = nrow(agg)),
         file.path(OUT, "brier_score.csv"))
  
  p_cal <- ggplot(data.frame(p = p_pos, obs = obs01), aes(x = p, y = obs)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
    geom_point(alpha = 0.5, colour = "steelblue") +
    geom_smooth(method = "loess", formula = y ~ x, span = 0.9, se = TRUE,
                colour = "darkred", fill = "darkred", alpha = 0.15) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(title = "Calibration of out-of-fold predictions",
         subtitle = paste0("Brier = ", fmt_num(brier, 4), "   slope = ", fmt_num(cal_slp),
                           "   intercept = ", fmt_num(cal_int)),
         x = paste0("Predicted probability of ", pos_label), y = "Observed proportion") +
    theme_bw()
  save_png(p_cal, "calibration_curve.png", OUT, w = 6, h = 6)
  
  dca_curve <- function(p, y01, thresholds = seq(0, 0.95, by = 0.01)) {
    n <- length(y01); prev <- mean(y01)
    res <- data.frame(threshold = thresholds, model = NA_real_, treat_all = NA_real_, treat_none = 0)
    for (i in seq_along(thresholds)) {
      pt <- thresholds[i]; pos_i <- p >= pt
      tp <- sum(pos_i & y01 == 1L); fp <- sum(pos_i & y01 == 0L)
      res$model[i]     <- tp / n - fp / n * (pt / (1 - pt))
      res$treat_all[i] <- prev - (1 - prev) * (pt / (1 - pt))
    }
    res
  }
  dca_df <- dca_curve(p_pos, obs01)
  fwrite(dca_df, file.path(OUT, "decision_curve.csv"))
  dca_long <- melt(as.data.table(dca_df), id.vars = "threshold",
                   variable.name = "strategy", value.name = "net_benefit")
  p_dca <- ggplot(dca_long, aes(x = threshold, y = net_benefit, colour = strategy)) +
    geom_line(linewidth = 0.9) +
    coord_cartesian(ylim = c(-0.1, max(dca_df$model, dca_df$treat_all, na.rm = TRUE) * 1.05)) +
    labs(title = "Decision-curve analysis", subtitle = paste0("treating = predicting ", pos_label),
         x = "Threshold probability", y = "Net benefit", colour = NULL) +
    theme_bw()
  save_png(p_dca, "decision_curve.png", OUT, w = 7, h = 5)
  
  say(sprintf("Brier = %.4f (skill %.3f)   calibration slope = %s   intercept = %s   HL p = %s",
              brier, brier_skill, fmt_num(cal_slp), fmt_num(cal_int), fmt_p(hl_p)))
  if (cal_note != "ok") say("calibration slope/intercept: ", cal_note)
  say(sprintf("max net benefit of the model = %.3f", max(dca_df$model, na.rm = TRUE)))
} else {
  say("multi-class run: calibration and decision-curve analysis skipped")
}

if (!multi && any(!is.na(run_main$folds$test_auc))) {
  p <- ggplot(run_main$folds, aes(x = model, y = test_auc)) +
    geom_boxplot(fill = "grey85") + geom_jitter(width = 0.15, height = 0, size = 1.6) +
    coord_cartesian(ylim = c(0, 1)) + labs(title = "Outer-fold test AUC by selected model",
                                           x = NULL, y = "AUC on held-out fold") + theme_bw()
  save_png(p, "per_fold_auc.png", OUT, w = 8, h = 5)
}

metric_col <- run_main$metric
per_model <- run_main$inner[, .(mean_inner = mean(get(metric_col), na.rm = TRUE),
                                max_inner  = max(get(metric_col), na.rm = TRUE),
                                n_fits     = .N), by = model][order(-mean_inner)]
fwrite(per_model, file.path(OUT, "model_comparison.csv"))
cat("\nalgorithm comparison on the INNER CV (tuning diagnostic, not the performance estimate):\n")
print(as.data.frame(per_model), row.names = FALSE)

## ---- 7. feature stability ---------------------------------------------
banner("5. Feature stability and importance")
ok_runs  <- unique(run_main$folds$run)
n_ok     <- length(ok_runs)
sel_ok   <- run_main$sel[run %in% ok_runs]
stab <- sel_ok[, .(n_selected = .N, selection_freq = .N / n_ok,
                   mean_mad = mean(mad_train), mean_rank = mean(rank_in_fold)), by = gene]
imp <- copy(run_main$imp)
if (nrow(imp)) {
  imp[, imp_rank := frank(-drop_prob, ties.method = "min"), by = run]
  imp_sum <- imp[, .(n_scored = .N,
                     mean_drop_prob = mean(drop_prob),
                     mean_drop_acc  = mean(drop_accuracy),
                     mean_imp_rank  = mean(imp_rank),
                     topk_freq      = sum(imp_rank <= TOPK) / n_ok), by = gene]
  stab <- merge(stab, imp_sum, by = "gene", all.x = TRUE)
  stab[is.na(topk_freq), topk_freq := 0]
} else {
  stab[, c("n_scored", "mean_drop_prob", "mean_drop_acc", "mean_imp_rank", "topk_freq") :=
         list(0L, NA_real_, NA_real_, NA_real_, 0)]
}


# >>> ADD THIS LINE HERE TO CONVERT ALL GENE IDs TO SYMBOL (ID) FORMAT <<<
stab[, gene := get_gene_symbols(gene)]

top_imp <- head(stab[is.finite(mean_drop_prob)][order(-mean_drop_prob)], 30)
if (nrow(top_imp) > 0) {
  p <- ggplot(top_imp, aes(x = factor(gene, levels = rev(gene)), y = mean_drop_prob)) +
    geom_col(fill = "darkred") + coord_flip() +
    labs(title = paste0("Permutation importance on held-out folds (top ", nrow(top_imp), " genes)"),
         subtitle = paste0("mean drop in P(true class) over ", n_ok, " fold-models, ", PERM_B, " permutations each"),
         x = NULL, y = "Drop in probability of true class") + theme_bw()
  save_png(p, "permutation_importance.png", OUT, w = 8, h = 8)
}
top_stab <- head(stab[order(-topk_freq, -mean_drop_prob)], 30)
if (nrow(top_stab) > 0 && any(top_stab$topk_freq > 0)) {
  p2 <- ggplot(top_stab, aes(x = factor(gene, levels = rev(gene)), y = topk_freq)) +
    geom_col(fill = "steelblue") + coord_flip() + ylim(0, 1) +
    labs(title = "Feature stability across fold-models",
         subtitle = paste0("fraction of fold-models in which the gene is in the top ", TOPK, " by permutation importance"),
         x = NULL, y = paste0("Top-", TOPK, " frequency")) + theme_bw()
  save_png(p2, "feature_stability.png", OUT, w = 8, h = 8)
}

## ---- 7b. SHAP and grouped importance -----------------------------------
## SHAP: the fold model explains its OWN held-out samples; the background is
## drawn from that fold's TRAINING rows. All model columns are passed in,
## only SHAP_TOP of them are explained (feature_names).
shap_dt <- NULL
if (!multi && length(run_main$fits) > 0 && has_shap) {
  say("computing SHAP for ", length(run_main$fits), " fold models (", SHAP_TOP, " genes, nsim = ", SHAP_NSIM, ") ...")
  pred_wrapper <- function(object, newdata)
    as.numeric(prob_of(object, newdata)[, lev_named[2]])
  shap_rows <- list()
  for (fs in run_main$fits) {
    idx  <- head(fs$top_idx, SHAP_TOP)
    feat <- colnames(fs$Xte)[idx]
    bgm  <- fs$Xtr[sample.int(nrow(fs$Xtr), min(SHAP_BG, nrow(fs$Xtr))), , drop = FALSE]
    newd <- as.data.frame(fs$Xte)
    sv <- tryCatch(
      suppressWarnings(fastshap::explain(object = fs$fit, feature_names = feat, X = as.data.frame(bgm),
                                         newdata = newd, pred_wrapper = pred_wrapper,
                                         nsim = SHAP_NSIM, adjust = TRUE)),
      error = function(e) { say("   SHAP failed on run ", fs$run, ": ", conditionMessage(e)); NULL })
    if (is.null(sv)) next
    sv <- as.data.frame(sv)
    real_names <- fs$genes[match(colnames(sv), colnames(fs$Xte))]
    shap_rows[[length(shap_rows) + 1L]] <- data.table(
      run = fs$run, fold = fs$fold, repeat_id = fs$repeat_id, model = fs$model,
      SampleName = rep(rownames(fs$Xte), times = ncol(sv)), y_true = rep(fs$yte, times = ncol(sv)),
      gene = rep(real_names, each = nrow(sv)),
      shap = as.numeric(as.matrix(sv)),
      feature_value = as.numeric(as.matrix(newd[, colnames(sv), drop = FALSE])))
  }
  if (length(shap_rows)) {
    shap_dt <- rbindlist(shap_rows, fill = TRUE)
    fwrite(shap_dt, file.path(OUT, "shap_values.tsv"), sep = "\t")
    rank_shap <- shap_dt[, .(mean_abs_shap = mean(abs(shap)), n_obs = .N), by = gene][order(-mean_abs_shap)]
    fwrite(rank_shap, file.path(OUT, "shap_gene_ranking.csv"))
    top_shap <- head(rank_shap$gene, 30)
    plot_dt <- shap_dt[gene %in% top_shap]
    plot_dt[, gene_f := factor(gene, levels = rev(top_shap))]
    plot_dt[, fv := pmax(pmin(feature_value, 3), -3)]
    p_shap <- ggplot(plot_dt, aes(x = shap, y = gene_f, colour = fv)) +
      geom_vline(xintercept = 0, colour = "grey60") +
      geom_jitter(width = 0, height = 0.22, size = 1.1, alpha = 0.7) +
      scale_colour_viridis_c(option = "C") +
      labs(title = "SHAP values on held-out folds",
           subtitle = paste0(SHAP_NSIM, " Monte-Carlo repeats per fold model; colour = standardised expression"),
           x = paste0("SHAP value (impact on P(", original_classes[2], "))"), y = NULL, colour = "Expression") +
      theme_bw()
    save_png(p_shap, "shap_beeswarm.png", OUT, w = 8, h = 9)
    stab <- merge(stab, rank_shap[, .(gene, mean_abs_shap)], by = "gene", all.x = TRUE)
    say("SHAP: ", nrow(shap_dt), " values over ", uniqueN(shap_dt$run), " fold models")
  }
} else if (!multi) {
  say("fastshap unavailable or no stored fits - SHAP skipped, permutation importance retained")
}

setorderv(stab, c("topk_freq", "mean_drop_prob"), order = c(-1L, -1L), na.last = TRUE)
fwrite(stab, file.path(OUT, "feature_stability.csv"))
cat("\nmost stable genes (top-", TOPK, " permutation-importance frequency):\n", sep = "")
print(as.data.frame(head(stab[, .(gene, topk_freq, mean_drop_prob, mean_imp_rank)], 10)), row.names = FALSE)

if (nrow(run_main$block) > 0) {
  short_lab <- function(g) {
    v <- strsplit(g, "|", fixed = TRUE)[[1]]
    if (length(v) > 3) paste0(paste(v[1:3], collapse = ", "), " +", length(v) - 3) else paste(v, collapse = ", ")
  }
  blk_sum <- run_main$block[, .(n_genes = n_genes[1], mean_drop_prob = mean(drop_prob),
                                mean_drop_acc = mean(drop_accuracy), n_folds_seen = .N),
                            by = genes][order(-mean_drop_prob)]
  blk_sum[, plot_label := make.unique(vapply(genes, short_lab, character(1)))]
  fwrite(blk_sum, file.path(OUT, "conditional_importance.csv"))
  top_blk <- head(blk_sum, 20)
  p_blk <- ggplot(top_blk, aes(x = factor(plot_label, levels = rev(plot_label)), y = mean_drop_prob)) +
    geom_col(fill = "darkorange") + coord_flip() +
    labs(title = "Grouped (conditional) permutation importance",
         subtitle = "correlated gene blocks permuted jointly; |r| > 0.7 grouped",
         x = NULL, y = "Mean drop in P(true class)") + theme_bw()
  save_png(p_blk, "conditional_importance.png", OUT, w = 8, h = 8)
}

## ---- 8. final model refit on all samples (for deployment only) --------
banner("6. Final model (deployment)")
win_tab <- run_main$folds[, .N, by = model][order(-N)]
final_method <- win_tab$model[1]
say("most frequently selected algorithm: ", final_method, " (", win_tab$N[1], "/", nrow(run_main$folds), " folds)")

sel_all <- top_mad_genes(expr, N_FEAT)
sc_all  <- scale_by_train(expr[sel_all, , drop = FALSE], expr[sel_all, , drop = FALSE])
Xall    <- t(sc_all$train)
colnames(Xall) <- paste0("g", seq_len(ncol(Xall)))

set.seed(SEED)
final_ctrl <- caret::trainControl(method = "repeatedcv", number = INNER_FOLDS, repeats = INNER_REPEATS,
                                  classProbs = TRUE, savePredictions = "none",
                                  summaryFunction = if (multi) caret::multiClassSummary else caret::twoClassSummary)
final_args <- list(x = Xall, y = factor(y_all, levels = lev_named), method = resolve_method(final_method),
                   trControl = final_ctrl, tuneGrid = grids[[final_method]], metric = run_main$metric)
if (!is.null(extra_args[[final_method]])) final_args <- c(final_args, extra_args[[final_method]])
final_fit <- train_quiet(final_args)$fit
saveRDS(final_fit, file.path(OUT, "classifier_model.rds"))
fwrite(data.frame(gene = sel_all,
                  mad = as.numeric(matrixStats::rowMads(expr[sel_all, , drop = FALSE])),
                  rank = seq_along(sel_all)),
       file.path(OUT, "final_model_genes.csv"))

bundle <- list(method = final_method, model = final_fit,
               genes = sel_all, gcolnames = colnames(Xall),
               mu = sc_all$mu, sds = sc_all$sds,
               classes = original_classes, lev_named = lev_named,
               positive_class = if (length(lev_named) == 2) original_classes[2] else NA_character_,
               grouping_column = lbl, n_top = N_FEAT, n_samples_trained = ncol(expr),
               oof_auc = oof_auc, oof_accuracy = oof_acc,
               calibration = if (!multi) list(slope = cal_slp, intercept = cal_int,
                                              brier = brier, brier_skill = brier_skill) else NULL,
               uncertainty = if (!multi) list(n_boot = length(boot_auc),
                                              ci_low = ci_boot[1], ci_high = ci_boot[2]) else NULL,
               created = as.character(Sys.time()))
saveRDS(bundle, file.path(OUT, "classifier_bundle.rds"))

apply_src <- c(
  "## A1_apply_classifier.R -- score new samples with a saved classifier bundle",
  "## source('A1_apply_classifier.R')",
  "## x <- score_new_samples('classifier_bundle.rds', 'vst_new.rds')",
  "score_new_samples <- function(bundle_file, expr) {",
  "  b <- readRDS(bundle_file)",
  "  if (is.character(expr)) expr <- readRDS(expr)",
  "  if (inherits(expr, c('DESeqTransform', 'DESeqDataSet')))",
  "    expr <- SummarizedExperiment::assay(expr)",
  "  expr <- as.matrix(expr); storage.mode(expr) <- 'double'",
  "  keep <- b$genes[b$genes %in% rownames(expr)]",
  "  missing_genes <- setdiff(b$genes, rownames(expr))",
  "  expr <- expr[keep, , drop = FALSE]",
  "  z <- (expr - b$mu[keep]) / b$sds[keep]",
  "  X <- matrix(0, nrow = ncol(z), ncol = length(b$genes),",
  "              dimnames = list(colnames(z), b$gcolnames))",
  "  X[, match(keep, b$genes)] <- t(z)",
  "  p <- tryCatch(predict(b$model, newdata = X, type = 'prob'),",
  "                error = function(e) predict(b$model, newdata = as.data.frame(X), type = 'prob'))",
  "  out <- data.frame(SampleName = rownames(X), p, check.names = FALSE)",
  "  out$predicted_class <- b$classes[max.col(as.matrix(p), ties.method = 'first')]",
  "  attr(out, 'missing_genes_zero_filled') <- missing_genes",
  "  out",
  "}")
writeLines(apply_src, file.path(OUT, "A1_apply_classifier.R"))

## self-test: scoring the training matrix through the bundle must reproduce final_fit
selftest <- tryCatch({
  e <- new.env(); source(file.path(OUT, "A1_apply_classifier.R"), local = e)
  sc <- e$score_new_samples(file.path(OUT, "classifier_bundle.rds"), expr)
  ref <- prob_of(final_fit, Xall)[, lev_named, drop = FALSE]
  max(abs(as.matrix(sc[, lev_named, drop = FALSE]) - ref))
}, error = function(e) { say("apply-script self-test ERROR: ", conditionMessage(e)); NA_real_ })
say("apply-script self-test: max |probability difference| = ", fmt_num(selftest, 6),
    if (is.finite(selftest) && selftest < 1e-6) "  (OK)" else "  (CHECK A1_apply_classifier.R)")

## ---- 9. label-permutation control -------------------------------------
banner("7. Label-permutation control")
emp_p <- NA_real_; null_v <- numeric(0); obs_val <- if (!multi) oof_auc else oof_acc
if (N_NULL_RUNS > 0) {
  say(N_NULL_RUNS, " runs with shuffled labels (deployed algorithm only: ", final_method, ")")
  null_rows <- list(); t0 <- Sys.time()
  for (b in seq_len(N_NULL_RUNS)) {
    set.seed(SEED + 7000L + b)
    y_perm <- sample(y_all)
    rn <- nested_cv_run(expr, y_perm, methods = final_method, grids = grids[final_method],
                        n_top = N_FEAT, outer_repeats = 1L, outer_folds = OUTER_FOLDS,
                        inner_folds = INNER_FOLDS, inner_repeats = 1L,
                        seed_base = SEED + 8000L + 100L * b, tag = paste0("null", b),
                        extra_args = extra_args, verbose = FALSE)
    if (nrow(rn$oof) == 0) {
      null_rows[[b]] <- data.table(run = b, metric = rn$metric, value = NA_real_)
    } else {
      ag <- aggregate_oof(rn$oof, rn$lev_named)
      if (!rn$multi) {
        v <- unname(auc_of(ag$obs, ag[[rn$lev_named[2]]], rn$lev_named[2])["auc"])
        null_rows[[b]] <- data.table(run = b, metric = "AUC", value = v)
      } else {
        null_rows[[b]] <- data.table(run = b, metric = "Accuracy", value = mean(ag$pred == ag$obs))
      }
    }
    el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    say(sprintf("   null %2d/%d  %s = %s   (elapsed %s, ETA %s)", b, N_NULL_RUNS,
                null_rows[[b]]$metric, fmt_num(null_rows[[b]]$value),
                fmt_dur(el), fmt_dur(el / b * (N_NULL_RUNS - b))))
  }
  null_dt <- rbindlist(null_rows, fill = TRUE)
  fwrite(null_dt, file.path(OUT, "label_permutation_control.csv"))
  null_v <- null_dt$value[is.finite(null_dt$value)]
  emp_p  <- (1 + sum(null_v >= obs_val)) / (1 + length(null_v))
  say(sprintf("observed %s = %.4f   null mean = %.4f   null max = %.4f   empirical p = %.4f",
              ifelse(multi, "accuracy", "AUC"), obs_val, mean(null_v), max(null_v), emp_p))
  png(file.path(OUT, "null_distribution.png"), width = 1800, height = 1200, res = 300)
  hist(null_v, breaks = 10, col = "grey80", xlim = range(c(null_v, obs_val, 0.5)),
       main = "Label-permutation control", xlab = ifelse(multi, "Accuracy", "AUC"),
       sub = paste0("empirical p = ", round(emp_p, 4)))
  abline(v = obs_val, col = "red", lwd = 3)
  legend("topleft", legend = "observed", col = "red", lwd = 3, bty = "n")
  dev.off()
} else {
  say("skipped (N_NULL_RUNS = 0)")
}

## ---- 10. summary ------------------------------------------------------
banner("8. Summary")
cnt2 <- table(y_all)
wlog <- if (length(.warn_log)) sort(table(substr(.warn_log, 1, 200)), decreasing = TRUE) else NULL
if (!is.null(wlog)) {
  fwrite(data.frame(count = as.integer(wlog), message = names(wlog)), file.path(OUT, "run_warnings.csv"))
}
sum_lines <- c(
  "A1 supervised sample classifier - nested cross-validation summary",
  paste0("generated              : ", Sys.time()),
  "",
  paste0("input expression file  : ", basename(vst_file)),
  paste0("grouping column        : ", lbl),
  paste0("samples used           : ", ncol(expr)),
  paste0("class counts           : ", paste(original_classes, as.integer(cnt2), sep = "=", collapse = ", ")),
  paste0("genes in matrix        : ", nrow(expr)),
  paste0("features per model     : top ", N_FEAT, " by MAD, reselected inside every training fold"),
  paste0("outer resampling       : ", OUTER_FOLDS, "-fold x ", OUTER_REPEATS, " repeats"),
  paste0("inner resampling       : ", INNER_FOLDS, "-fold x ", INNER_REPEATS, " repeats"),
  paste0("algorithms compared    : ", paste(names(grids), collapse = ", ")),
  paste0("primary metric         : ", run_main$metric),
  paste0("fold-models completed  : ", nrow(run_main$folds), " of ", OUTER_FOLDS * OUTER_REPEATS),
  "",
  "Out-of-fold performance (per-sample probabilities averaged over repeats):",
  paste0("  accuracy             : ", round(oof_acc, 4)),
  if (!multi) paste0("  AUC                  : ", round(oof_auc, 4)),
  if (!multi) paste0("  AUC 95% CI (DeLong)  : ", fmt_num(auc_ci[1], 4), "-", fmt_num(auc_ci[2], 4)),
  if (!multi) paste0("  AUC 95% CI (bootstrap over samples, ", length(boot_auc), " resamples) : ",
                     fmt_num(ci_boot[1], 4), "-", fmt_num(ci_boot[2], 4)),
  if (!multi) paste0("  Brier / skill score  : ", fmt_num(brier, 4), " / ", fmt_num(brier_skill, 4)),
  if (!multi) paste0("  calibration slope / intercept : ", fmt_num(cal_slp), " / ", fmt_num(cal_int),
                     if (is.na(cal_slp)) "   (not estimable - see brier_score.csv)" else ""),
  if (!multi) paste0("  Hosmer-Lemeshow p    : ", fmt_p(hl_p), "  (descriptive only)"),
  if (!multi) "  decision curve       : decision_curve.csv / decision_curve.png",
  if (!is.null(shap_dt)) paste0(" SHAP values written  : ", nrow(shap_dt), " rows over ", uniqueN(shap_dt$run), " fold models"),
  if (!multi) paste0("positive class       : ", original_classes[2]),  "confusion matrix     : confusion_matrix.csv",
  "",
  paste0("Algorithms chosen across folds: ", paste(win_tab$model, win_tab$N, sep = " x", collapse = ", ")),
  paste0("Deployed model: ", final_method, " refit on all ", ncol(expr)," samples (classifier_model.rds / classifier_bundle.rds)"),
  "",
  paste0("Most stable features (top-", TOPK, " permutation importance in >= 50% of fold-models): ",paste(head(stab$gene[stab$topk_freq >= 0.5], 15), collapse = ", ")),
  paste0("  topk_freq definition : fraction of the ", n_ok, " fold-models in which the gene is in the top ", TOPK," by permutation importance. Only the top ", PERM_TOP, " genes per fold (by training-fold F statistic)"),
  "are scored; a never-scored gene counts as a failure (denominator = all fold-models).",
  "Ties share a rank, so a fold can admit slightly more than the top-K genes.",
  " No null baseline column: MAD selection ignores labels, so a null selection frequency would equal the observed one.",
  "",
  if (length(null_v)) c(
    "Label-permutation control (deployed algorithm only):",
    paste0("  observed ", ifelse(multi, "accuracy", "AUC"), " : ", round(obs_val, 4)),
    paste0("  null mean / max      : ", round(mean(null_v), 4), " / ", round(max(null_v), 4)),
    paste0("  empirical p          : ", fmt_p(emp_p)),
    paste0("  smallest reportable p: ", fmt_num(1 / (1 + length(null_v)), 4), "  (= 1 / (runs + 1))"),
    "  caveat: null runs use only the deployed algorithm while the observed value picks among all algorithms per fold,",
    "          so the test is mildly anti-conservative.") else "Label-permutation control: not run",
  "",
  paste0("Fits with warnings or errors: ", nrow(run_main$warnings),
         ifelse(nrow(run_main$warnings) > 0, " (see fit_warnings.txt)", "")),
  paste0("R warnings during the run   : ", length(.warn_log),
         ifelse(length(.warn_log) > 0, " (see run_warnings.csv)", "")),
  "  (fit_warnings.txt = fitting-time messages; run_warnings.csv = all other R warnings)",
  "",
  "Note: the numbers above come from the nested loop. classifier_model.rds is",
  "refit on all samples for deployment and its in-sample fit is NOT a valid",
  "performance estimate - quote the out-of-fold values."
)
writeLines(sum_lines, file.path(OUT, "A1_summary.txt"))
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
cat(paste(sum_lines, collapse = "\n"), "\n", sep = "")

if (!is.null(wlog)) {
  cat("\nR warnings (distinct messages, most frequent first):\n")
  for (i in seq_len(min(8, length(wlog)))) cat(sprintf("  %4dx  %s\n", wlog[i], names(wlog)[i]))
}
cat("\nfiles written to ", OUT, ":\n  ", paste(sort(list.files(OUT)), collapse = "\n  "), "\n", sep = "")

## ---- Export all analysis results into a single multi-sheet Excel file ----
banner("Exporting consolidated Excel report")
library("openxlsx", character.only = TRUE, lib.loc = .libPaths())


wb <- createWorkbook()
header_style <- createStyle(textDecoration = "bold", fontColour = "#FFFFFF", fgFill = "#4F81BD")

# Helper to safely add sheets
add_sheet <- function(wb, sheet_name, df) {
  if (!is.null(df)) {
    dt <- as.data.frame(df)
    if (nrow(dt) > 0) {
      addWorksheet(wb, sheet_name)
      writeData(wb, sheet = sheet_name, x = dt, headerStyle = header_style)
    }
  }
}

# 1. Core Cross-Validation & Fold Performance
add_sheet(wb, "CV_Metrics", run_main$inner)
add_sheet(wb, "Outer_Fold_Metrics", run_main$folds)
add_sheet(wb, "Model_Comparison", if(exists("per_model")) per_model else NULL)

# 2. Predictions & Confusion Matrices
add_sheet(wb, "OOF_Predictions", run_main$oof)
add_sheet(wb, "Class_Predictions", if(exists("agg")) agg else NULL)
if (exists("cm") && !is.null(cm)) {
  add_sheet(wb, "Confusion_Matrix", as.data.frame(cm$table))
  cm_class_df <- as.data.frame(cm$byClass)
  cm_class_df$Class <- rownames(cm_class_df)
  rownames(cm_class_df) <- NULL
  add_sheet(wb, "Confusion_Metrics_ByClass", cm_class_df)
  add_sheet(wb, "Confusion_Overall", data.frame(Metric = names(cm$overall), Value = as.numeric(cm$overall)))
}

# 3. Performance Scores (AUC, Brier, Decision Curve)
if (exists("oof_auc")) {
  auc_summary_df <- data.frame(
    metric = "AUC", value = oof_auc,
    ci_low_delong = auc_ci[1], ci_high_delong = auc_ci[2],
    ci_low_boot = ci_boot[1], ci_high_boot = ci_boot[2],
    n_boot = length(boot_auc), n_samples = nrow(agg),
    n_runs_per_sample = mean(agg$n_runs)
  )
  add_sheet(wb, "AUC_Summary", auc_summary_df)
}
add_sheet(wb, "AUC_Per_Class", if(exists("aucs")) aucs else NULL)
if (exists("brier")) {
  brier_df <- data.frame(
    brier = brier, brier_null = brier_null, brier_skill_score = brier_skill,
    calibration_intercept = cal_int, calibration_slope = cal_slp,
    calibration_note = if(exists("cal_note")) cal_note else "",
    hl_statistic = if(exists("hl_stat")) hl_stat else NA,
    hl_df = if(exists("hl_df")) hl_df else NA,
    hl_p = if(exists("hl_p")) hl_p else NA,
    n_samples = nrow(agg)
  )
  add_sheet(wb, "Brier_Score", brier_df)
}
add_sheet(wb, "Decision_Curve", if(exists("dca_df")) dca_df else NULL)

# 4. Feature Stability, Importance & SHAP
add_sheet(wb, "Feature_Stability", if(exists("stab")) stab else NULL)
add_sheet(wb, "Conditional_Importance", if(exists("blk_sum")) blk_sum else NULL)
add_sheet(wb, "SHAP_Ranking", if(exists("rank_shap")) rank_shap else NULL)
if (exists("sel_all")) {
  final_genes_df <- data.frame(
    gene = sel_all,
    mad = as.numeric(matrixStats::rowMads(expr[sel_all, , drop = FALSE])),
    rank = seq_along(sel_all)
  )
  add_sheet(wb, "Final_Model_Genes", final_genes_df)
}

# 5. Controls & Warnings
add_sheet(wb, "Label_Permutation_Control", if(exists("null_dt")) null_dt else NULL)
if (exists("wlog") && !is.null(wlog)) {
  add_sheet(wb, "Run_Warnings", data.frame(count = as.integer(wlog), message = names(wlog)))
}

# 6. Summary Report Sheet (Converting sum_lines vector into a clean table)
if (exists("sum_lines")) {
  # Clean up lines to separate parameter names from values where possible, or put them as rows
  summary_df <- data.frame(Pipeline_Summary_Report = sum_lines, stringsAsFactors = FALSE)
  add_sheet(wb, "Summary_Report", summary_df)
}

# Save workbook to output directory
excel_output_path <- file.path(OUT, "A1_classifier_complete_results.xlsx")
saveWorkbook(wb, excel_output_path, overwrite = TRUE)
say("All results successfully written to single Excel workbook -> ", excel_output_path)

say("A1: Supervised Sample Classifier done -> ", OUT)


