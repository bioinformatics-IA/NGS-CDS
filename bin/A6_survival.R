#!/usr/bin/env Rscript
# =====================================================================
# A6_survival.R  --  Prognosis / survival modelling (RNA-seq axis)
# =====================================================================
# Consumes : <workDir>/deseq2results/vst_data.rds        (preferred)
#            <workDir>/deseq2results/rld_data.rds
#            <workDir>/deseq2results/normalized_counts.tsv
#            <workDir>/edgeR/CPM_Matrix.tsv
#            <workDir>/ML_Results/A3_pathways/pathway_activity_matrix.tsv  (optional, preferred feature space)
#            + a clinical table carrying ONE time column and ONE binary event column
# Produces : A6_STATUS.txt                     (RUN | BLOCKED + reason + required columns)
#            expression_features.tsv
#            survival_features.tsv
#            nested_cv_cindex.csv
#            nested_vs_naive_cindex.csv
#            model_comparison.csv
#            cox_coefficients.tsv
#            permutation_importance.csv
#            risk_scores.tsv
#            survival_model.rds
#            km_curves.png
#            risk_distribution.png
#            timeROC.png
#            nested_cv_cindex.png
#            permutation_importance.png
# Args     : [1] workDir [2] rLib [3] binPath [4] results subfolder
#            [5] optional: exact time column name
#            [6] optional: exact event column name
# =====================================================================

myargs <- commandArgs(trailingOnly = TRUE)
cat("====================================================\n")
cat("A6_survival: Starting Execution\n")
cat("----------------------------------------------------\n")
for (i in seq_along(myargs)) cat(sprintf("myargs[%d] : %s\n", i, myargs[i]))
cat("====================================================\n")
if (length(myargs) < 4) {
  stop("Usage: Rscript A6_survival.R <workDir> <rLib> <binPath> <resultsSubfolder> [timeCol] [eventCol]")
}

workDir          <- myargs[1]
rLib             <- myargs[2]
binPath          <- myargs[3]
subResName       <- myargs[4]
timeColOverride  <- if (length(myargs) >= 5 && nzchar(myargs[5])) myargs[5] else NA_character_
eventColOverride <- if (length(myargs) >= 6 && nzchar(myargs[6])) myargs[6] else NA_character_

setwd(workDir)
cat("-> Working directory set to:", getwd(), "\n")
.libPaths(c(rLib, .libPaths()))
common_path <- file.path(binPath, "00_common.R")
cat("Sourcing common utilities from:", common_path, "\n")
source(common_path)

## ---- defensive shim: 00_common.R may not define save_png --------------------
if (!exists("save_png", mode = "function")) {
  save_png <- function(p, fn, outdir, w = 10, h = 6) {
    png(file.path(outdir, fn), width = w, height = h, units = "in", res = 300)
    print(p); dev.off()
  }
}

## ---- package loader ---------------------------------------------------------
load_pkg <- function(pkg, required = FALSE) {
  ok <- tryCatch({
    suppressPackageStartupMessages(library(pkg, character.only = TRUE, lib.loc = rLib)); TRUE
  }, error = function(e) {
    tryCatch({
      suppressPackageStartupMessages(library(pkg, character.only = TRUE)); TRUE
    }, error = function(e2) FALSE)
  })
  if (!ok && required) stop(sprintf("Required package missing: %s", pkg))
  if (!ok) cat(sprintf("   [SKIP] optional package unavailable: %s\n", pkg))
  ok
}

cat("Loading libraries...\n")
load_pkg("data.table", required = TRUE)
load_pkg("ggplot2",    required = TRUE)
load_pkg("survival",   required = TRUE)
load_pkg("glmnet",     required = TRUE)
HAS_RSF    <- load_pkg("randomForestSRC")
HAS_TIMEROC<- load_pkg("timeROC")
HAS_SROC   <- load_pkg("survivalROC")
HAS_PHEAT  <- load_pkg("pheatmap")
load_pkg("Cairo")

OUT <- file.path(workDir, "ML_Results/A6_survival")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
STATUS_FILE <- file.path(OUT, "A6_STATUS.txt")

## ---- status logging ---------------------------------------------------------
status_lines <- character(0)
add_status <- function(...) {
  l <- paste0(...)
  status_lines <<- c(status_lines, l)
  cat("   ", l, "\n")
}
write_status <- function(state, reason = "") {
  writeLines(c(
    sprintf("STATUS\t%s", state),
    sprintf("TIMESTAMP\t%s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    sprintf("WORKDIR\t%s", workDir),
    sprintf("OUTDIR\t%s", OUT),
    if (nzchar(reason)) sprintf("REASON\t%s", reason) else character(0),
    "---- DETAIL ----",
    status_lines,
    "---- REQUIRED INPUT FOR A RUN ----",
    "1. An expression matrix, any of:",
    "     deseq2results/vst_data.rds | deseq2results/rld_data.rds |",
    "     deseq2results/normalized_counts.tsv | edgeR/CPM_Matrix.tsv",
    "   (rows = genes, columns = samples, first column may be the gene ID)",
    "2. A clinical table with ONE numeric follow-up time column and ONE binary event column.",
    "   Accepted time names  : OS_time, os.time, survival_time, surv_time, time,",
    "                          time_days, time_months, days, months, follow_up, followup,",
    "                          dss_time, pfs_time, dfs_time, rfs_time",
    "   Accepted event names : OS_event, os.event, event, status, vital_status, dead,",
    "                          death, os_status, dss, pfs, dfs, rfs, recurrence, censored",
    "   Accepted event coding: 0/1, TRUE/FALSE, Alive/Dead, Living/Deceased, Censored/Event",
    "   The event column must contain exactly two distinct values after normalisation.",
    "3. Optional: pass the exact column names as args 5 and 6 to bypass name detection.",
    "   Optional: place ML_Results/A3_pathways/pathway_activity_matrix.tsv to use",
    "   pathway scores instead of genes as the feature space (recommended at small n)."
  ), STATUS_FILE)
  cat(sprintf("-> A6_STATUS.txt written: %s\n", STATUS_FILE))
}

## =====================================================================
## 1. Expression matrix
## =====================================================================
cat("\n[1/9] Locating the expression matrix...\n")
read_expr_candidates <- c(
  file.path(workDir, "DeSeqResults", "vst_data.rds"),
  file.path(workDir, "DeSeqResults", "rld_data.rds"),
  file.path(workDir, "ML_Results", "A3_pathways", "pathway_activity_matrix.tsv"),
  file.path(workDir, "DeSeqResults", "normalized_counts.tsv"),
  file.path(workDir, "EdgeRResults", "CPM_Matrix.tsv")
)

read_matrix_file <- function(f) {
  if (grepl("\\.rds$", f, ignore.case = TRUE)) {
    obj <- readRDS(f)
    m <- tryCatch({
      if (inherits(obj, "DESeqTransform"))      SummarizedExperiment::assay(obj)
      else if (inherits(obj, "SummarizedExperiment")) SummarizedExperiment::assay(obj)
      else if (is.matrix(obj))                  obj
      else if (is.data.frame(obj))              as.matrix(obj)
      else stop("unsupported object class: ", paste(class(obj), collapse = "/"))
    }, error = function(e) NULL)
    if (is.null(m)) return(NULL)
    return(m)
  }
  dt <- tryCatch(fread(f, data.table = FALSE), error = function(e) NULL)
  if (is.null(dt) || ncol(dt) < 2) return(NULL)
  first_is_id <- !is.numeric(dt[[1]])
  if (first_is_id) {
    m <- as.matrix(dt[, -1, drop = FALSE]); rownames(m) <- dt[[1]]
  } else {
    m <- as.matrix(dt)
  }
  m
}

expr <- NULL; expr_source <- NA_character_
for (f in read_expr_candidates) {
  if (!file.exists(f)) next
  m <- read_matrix_file(f)
  if (!is.null(m) && nrow(m) > 10 && ncol(m) > 5) {
    expr <- m; expr_source <- sub(paste0("^", workDir, "/"), "", f)
    cat("   using:", expr_source, sprintf("(%d features x %d samples)\n", nrow(m), ncol(m)))
    break
  }
}
if (is.null(expr)) {
  add_status("expression matrix: NOT FOUND")
  add_status("searched: ", paste(read_expr_candidates, collapse = " | "))
  write_status("BLOCKED", "No expression matrix found. Run the RNA-seq route first.")
  quit(status = 0)
}
expr <- expr[!is.na(rownames(expr)) & rownames(expr) != "", , drop = FALSE]

## put linear-scale matrices on a log scale so MAD is not driven by magnitude
if (is.numeric(expr) && stats::quantile(expr, 0.99, na.rm = TRUE) > 50) {
  cat("   values look linear-scale -> log2(x + 1)\n")
  expr <- log2(expr + 1)
}
add_status("expression_source\t", expr_source)
add_status("expression_dims\t", sprintf("%d features x %d samples", nrow(expr), ncol(expr)))

## =====================================================================
## 2. Clinical table + column resolution
## =====================================================================
cat("\n[2/9] Locating the clinical / survival table...\n")
clin_candidates <- c(
  file.path(workDir, "clinical.tsv"), file.path(workDir, "clinical.csv"),
  file.path(workDir, "survival.tsv"), file.path(workDir, "survival.csv"),
  file.path(workDir, "sample_groups.tsv"), file.path(workDir, "sample_groups.csv"),
  list.files(workDir, pattern = "(clin|surv|follow|pheno)", full.names = TRUE,
             recursive = TRUE, ignore.case = TRUE)
)
clin_candidates <- unique(clin_candidates[file.exists(clin_candidates)])

norm_name <- function(x) gsub("[^a-z0-9]", "", tolower(x))

TIME_ALIASES <- c("ostime","survivaltime","survtime","time","timedays","timemonths",
                  "days","months","followup","followuptime","dsstime","pfstime",
                  "dfstime","rfstime","osdays","osmonths","timetodeath","timeofdeath")
EVENT_ALIASES <- c("osevent","event","status","vitalstatus","dead","death","osstatus",
                   "dss","pfs","dfs","rfs","recurrence","recurred","censored","eventos",
                   "death01","dead01")

resolve_columns <- function(df, time_override, event_override) {
  nm <- norm_name(names(df))
  tcol <- NA_character_; ecol <- NA_character_
  
  if (!is.na(time_override)) {
    hit <- which(norm_name(names(df)) == norm_name(time_override))
    if (length(hit)) tcol <- names(df)[hit[1]]
  }
  if (!is.na(event_override)) {
    hit <- which(norm_name(names(df)) == norm_name(event_override))
    if (length(hit)) ecol <- names(df)[hit[1]]
  }
  
  ## ---- event column: name match AND value plausibility -------------------
  event_ok <- function(v) {
    v <- v[!is.na(v)]
    if (length(v) == 0) return(FALSE)
    lv <- unique(as.character(v))
    if (length(lv) < 2 || length(lv) > 2) return(FALSE)
    ## must map onto 0/1 under a known vocabulary
    low <- tolower(trimws(lv))
    vocab <- c("0","1","false","true","no","yes","alive","dead","living","deceased",
               "censored","event","0/1","negative","positive")
    all(low %in% vocab)
  }
  if (is.na(ecol)) {
    named <- which(nm %in% EVENT_ALIASES)
    named <- named[vapply(named, function(i) event_ok(df[[i]]), logical(1))]
    if (length(named)) ecol <- names(df)[named[1]]
  }
  ## value-driven fallback: any two-level column that is not the time column
  if (is.na(ecol)) {
    twolev <- which(vapply(df, function(v) {
      v <- v[!is.na(v)]; length(unique(v)) == 2
    }, logical(1)))
    twolev <- setdiff(twolev, which(names(df) == tcol))
    if (length(twolev) == 1) ecol <- names(df)[twolev[1]]
  }
  
  ## ---- time column: numeric, >1 unique value, positive --------------------
  time_ok <- function(v) {
    v <- suppressWarnings(as.numeric(v)); v <- v[!is.na(v)]
    length(v) > 0 && length(unique(v)) > 1 && all(v >= 0)
  }
  if (is.na(tcol)) {
    named <- which(nm %in% TIME_ALIASES)
    named <- named[vapply(named, function(i) time_ok(df[[i]]), logical(1))]
    if (length(named)) tcol <- names(df)[named[1]]
  }
  if (is.na(tcol)) {
    num <- which(vapply(df, function(v) {
      v2 <- suppressWarnings(as.numeric(v))
      !all(is.na(v2)) && length(unique(v2[!is.na(v2)])) > 2 && all(v2[!is.na(v2)] >= 0)
    }, logical(1)))
    num <- setdiff(num, which(names(df) == ecol))
    if (length(num) == 1) tcol <- names(df)[num[1]]
  }
  list(time = tcol, event = ecol)
}

clin <- NULL; clin_source <- NA_character_; colmap <- NULL
for (f in clin_candidates) {
  dt <- tryCatch(fread(f, data.table = FALSE, check.names = FALSE), error = function(e) NULL)
  if (is.null(dt) || nrow(dt) < 5) next
  cm <- resolve_columns(dt, timeColOverride, eventColOverride)
  if (!is.na(cm$time) && !is.na(cm$event)) {
    clin <- dt; clin_source <- sub(paste0("^", workDir, "/"), "", f); colmap <- cm
    cat(sprintf("   using %s -> time = '%s', event = '%s'\n", clin_source, cm$time, cm$event))
    break
  }
}
if (is.null(clin)) {
  add_status("clinical table: no file supplied a usable time + event pair")
  add_status("searched: ", paste(clin_candidates, collapse = " | "))
  if (length(clin_candidates) == 0) add_status("no clinical-like file found at all")
  write_status("BLOCKED",
               "No clinical table with a numeric follow-up time column and a binary event column.")
  quit(status = 0)
}

## ---- coerce event to 0/1 and log the mapping -------------------------------
raw_event <- clin[[colmap$event]]
lv <- sort(unique(as.character(raw_event[!is.na(raw_event)])))
low <- tolower(trimws(lv))
map_event <- function(x) {
  x <- tolower(trimws(as.character(x)))
  out <- rep(NA_integer_, length(x))
  out[x %in% c("1","true","yes","dead","deceased","event","positive")] <- 1L
  out[x %in% c("0","false","no","alive","living","censored","negative")] <- 0L
  out
}
event01 <- map_event(raw_event)
if (all(is.na(event01))) {
  write_status("BLOCKED", sprintf("Event column '%s' could not be coerced to 0/1 (levels: %s)",
                                  colmap$event, paste(lv, collapse = ", ")))
  quit(status = 0)
}
time_raw <- suppressWarnings(as.numeric(clin[[colmap$time]]))

## ---- time unit -------------------------------------------------------------
cn <- tolower(colmap$time)
unit <- if (grepl("month", cn)) list(lab = "months", per_year = 12) else
  if (grepl("year",  cn)) list(lab = "years",  per_year = 1) else
    if (grepl("week",  cn)) list(lab = "weeks",  per_year = 52.1775) else
      if (grepl("day|date", cn)) list(lab = "days", per_year = 365.25) else {
        mx <- suppressWarnings(max(time_raw, na.rm = TRUE))
        if (mx <= 20)      list(lab = "years (inferred from magnitude)",  per_year = 1) else
          if (mx <= 200)     list(lab = "months (inferred from magnitude)", per_year = 12) else
            list(lab = "days (inferred from magnitude)",   per_year = 365.25)
      }

## ---- match clinical rows to expression columns -----------------------------
clin_id_col <- names(clin)[vapply(names(clin), function(n)
  any(norm_name(clin[[n]]) %in% norm_name(colnames(expr))), logical(1))]
if (length(clin_id_col) == 0) {
  ## fall back to a column literally named sample / samplename / id
  idc <- which(norm_name(names(clin)) %in% c("samplename","sample","sampleid","id","iid"))
  clin_id_col <- if (length(idc)) names(clin)[idc[1]] else character(0)
}
if (length(clin_id_col) == 0) {
  write_status("BLOCKED", "No clinical column could be matched to the expression column names.")
  quit(status = 0)
}
clin_id <- as.character(clin[[clin_id_col[1]]])
idx <- match(colnames(expr), clin_id)

keep <- !is.na(idx) & !is.na(time_raw[idx]) & !is.na(event01[idx])
if (sum(keep) < 20) {
  write_status("BLOCKED", sprintf("Only %d samples have both a usable time and event value (need >= 20).",
                                  sum(keep)))
  quit(status = 0)
}
X   <- t(expr[, keep, drop = FALSE])           # samples x features
tt  <- time_raw[idx[keep]]
ee  <- event01[idx[keep]]
rownames(X) <- colnames(expr)[keep]

n_events <- sum(ee == 1)
if (n_events < 10) {
  write_status("BLOCKED", sprintf("Only %d events observed; a survival model needs at least ~10.", n_events))
  quit(status = 0)
}
add_status("clinical_source\t", clin_source)
add_status("time_column\t", sprintf("%s  (unit: %s)", colmap$time, unit$lab))
add_status("event_column\t", sprintf("%s  (levels: %s -> 1 = event, 0 = censored)",
                                     colmap$event, paste(lv, collapse = "/")))
add_status("n_samples\t", nrow(X))
add_status("n_events\t", n_events)
add_status("followup_range\t", sprintf("%.1f - %.1f %s", min(tt), max(tt), unit$lab))

## =====================================================================
## 3. Feature space
## =====================================================================
cat("\n[3/9] Building the feature space...\n")
## drop zero-variance features
vr <- apply(X, 2, stats::var, na.rm = TRUE)
X  <- X[, is.finite(vr) & vr > 0, drop = FALSE]
## residual NAs -> column median
if (anyNA(X)) {
  for (j in seq_len(ncol(X))) {
    v <- X[, j]; v[is.na(v)] <- stats::median(v, na.rm = TRUE); X[, j] <- v
  }
}
N_TOP <- min(500L, ncol(X))
cat(sprintf("   features after filtering: %d | candidate set per fold: top %d by MAD\n",
            ncol(X), N_TOP))
add_status("n_features_after_filter\t", ncol(X))

## =====================================================================
## 4. Metric helpers
## =====================================================================
## Harrell's C-index, explicit orientation: higher risk => shorter survival
c_index <- function(time, event, risk) {
  ok <- is.finite(time) & is.finite(risk) & !is.na(event)
  time <- time[ok]; event <- event[ok]; risk <- risk[ok]
  n <- length(time)
  if (n < 5 || length(unique(event)) < 2) return(NA_real_)
  conc <- 0; disc <- 0
  for (i in seq_len(n - 1)) {
    for (j in (i + 1):n) {
      if (time[i] == time[j]) next
      if (event[i] == 1 && time[i] < time[j]) {
        if (risk[i] > risk[j]) conc <- conc + 1 else if (risk[i] < risk[j]) disc <- disc + 1
      } else if (event[j] == 1 && time[j] < time[i]) {
        if (risk[j] > risk[i]) conc <- conc + 1 else if (risk[j] < risk[i]) disc <- disc + 1
      }
    }
  }
  if ((conc + disc) == 0) return(NA_real_)
  conc / (conc + disc)
}

strat_folds <- function(event, k, seed = 20240101L) {
  set.seed(seed)
  f <- integer(length(event))
  for (lvl in sort(unique(event))) {
    idx <- which(event == lvl)
    idx <- sample(idx)
    f[idx] <- rep(seq_len(k), length.out = length(idx))
  }
  f
}

## feature selection: MAD ranking then univariate Cox screening, BH-adjusted.
## MUST be called with training data only.
select_features <- function(Xtr, ttr, etr, n_top = 500L, fdr = 0.25) {
  mads <- apply(Xtr, 2, stats::mad, na.rm = TRUE)
  cand <- names(sort(mads, decreasing = TRUE))[seq_len(min(n_top, ncol(Xtr)))]
  Xc <- Xtr[, cand, drop = FALSE]
  pv <- apply(Xc, 2, function(v) {
    if (!is.finite(stats::sd(v)) || stats::sd(v) == 0) return(NA_real_)
    fit <- tryCatch(survival::coxph(survival::Surv(ttr, etr) ~ v), error = function(e) NULL)
    if (is.null(fit)) return(NA_real_)
    s <- summary(fit)$coefficients
    if (nrow(s) < 1) return(NA_real_)
    s[1, "Pr(>|z|)"]
  })
  pv <- stats::p.adjust(pv, method = "BH")
  keep <- cand[!is.na(pv) & pv <= fdr]
  if (length(keep) < 5) keep <- cand[seq_len(min(50L, length(cand)))]
  keep
}

## ---- model wrappers: each returns a predict() closure on newx --------------
fit_cox_glmnet <- function(Xtr, ttr, etr, alpha, inner_k = 5L, seed = 1L) {
  set.seed(seed)
  nf <- max(3L, min(inner_k, max(3L, sum(etr))))
  cvfit <- tryCatch(
    glmnet::cv.glmnet(x = Xtr, y = survival::Surv(ttr, etr), family = "cox",
                      alpha = alpha, nfolds = nf, type.measure = "C",
                      standardize = TRUE),
    error = function(e) NULL)
  if (is.null(cvfit)) return(NULL)
  cf <- as.matrix(stats::coef(cvfit, s = "lambda.min"))
  v <- as.numeric(cf); names(v) <- rownames(cf); v <- v[v != 0]
  list(kind = "linear", alpha = alpha, lambda = cvfit$lambda.min,
       inner_c = suppressWarnings(max(cvfit$cvm, na.rm = TRUE)),
       coef = v,
       predict = function(Xte) as.numeric(predict(cvfit, newx = Xte,
                                                  s = "lambda.min", type = "link")))
}

fit_cox_pca <- function(Xtr, ttr, etr, npc = 10L, inner_k = 5L, seed = 1L) {
  npc <- max(1L, min(npc, ncol(Xtr), nrow(Xtr) - 2L))
  pc <- stats::prcomp(Xtr, center = TRUE, scale. = FALSE)
  Ztr <- pc$x[, seq_len(npc), drop = FALSE]
  set.seed(seed)
  nf <- max(3L, min(inner_k, max(3L, sum(etr))))
  cvfit <- tryCatch(
    glmnet::cv.glmnet(x = Ztr, y = survival::Surv(ttr, etr), family = "cox",
                      alpha = 0.5, nfolds = nf, type.measure = "C"),
    error = function(e) NULL)
  if (is.null(cvfit)) return(NULL)
  list(kind = "linear_pca", npc = npc, lambda = cvfit$lambda.min,
       inner_c = suppressWarnings(max(cvfit$cvm, na.rm = TRUE)),
       predict = function(Xte) {
         Zte <- scale(Xte, center = pc$center, scale = FALSE) %*%
           pc$rotation[, seq_len(npc), drop = FALSE]
         as.numeric(predict(cvfit, newx = Zte, s = "lambda.min", type = "link"))
       })
}

fit_rsf <- function(Xtr, ttr, etr, ntree = 1000L, seed = 1L) {
  if (!HAS_RSF) return(NULL)
  Xtr2 <- Xtr; colnames(Xtr2) <- paste0("g", seq_len(ncol(Xtr2)))
  df <- data.frame(time = ttr, event = etr, Xtr2, check.names = FALSE)
  fit <- tryCatch(randomForestSRC::rfsrc(survival::Surv(time, event) ~ ., data = df,
                                         ntree = ntree, importance = FALSE, seed = seed),
                  error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  list(kind = "nonlinear", model = fit,
       predict = function(Xte) {
         Xte2 <- Xte; colnames(Xte2) <- paste0("g", seq_len(ncol(Xte2)))
         as.numeric(predict(fit, newdata = as.data.frame(Xte2, check.names = FALSE))$predicted)
       })
}

## rank-normalise a risk vector so models on different scales can be averaged
rank01 <- function(v) {
  if (all(!is.finite(v))) return(v)
  r <- rank(v, na.last = "keep", ties.method = "average")
  (r - 1) / max(1, (sum(!is.na(r)) - 1))
}

## =====================================================================
## 5. Nested cross-validation
## =====================================================================
cat("\n[4/9] Nested cross-validation (feature selection and tuning inside folds)...\n")
MODELS <- c("cox_lasso", "cox_enet", "cox_ridge", "cox_pca", "rsf", "ensemble")
OUTER_K <- 5L; INNER_K <- 5L

fit_one <- function(name, Xtr, ttr, etr, seed) {
  switch(name,
         cox_lasso = fit_cox_glmnet(Xtr, ttr, etr, alpha = 1,   inner_k = INNER_K, seed = seed),
         cox_enet  = fit_cox_glmnet(Xtr, ttr, etr, alpha = 0.5, inner_k = INNER_K, seed = seed),
         cox_ridge = fit_cox_glmnet(Xtr, ttr, etr, alpha = 0,   inner_k = INNER_K, seed = seed),
         cox_pca   = fit_cox_pca(Xtr, ttr, etr, npc = 10L,      inner_k = INNER_K, seed = seed),
         rsf       = fit_rsf(Xtr, ttr, etr, ntree = 1000L,       seed = seed),
         NULL)
}

outer <- strat_folds(ee, OUTER_K, seed = 20240101L)
oof   <- matrix(NA_real_, nrow = length(tt), ncol = length(MODELS),
                dimnames = list(rownames(X), MODELS))
fold_c <- matrix(NA_real_, OUTER_K, length(MODELS), dimnames = list(NULL, MODELS))
fold_models <- vector("list", OUTER_K)
fold_sel    <- vector("list", OUTER_K)

for (f in seq_len(OUTER_K)) {
  tr <- outer != f; te <- !tr
  Xtr <- X[tr, , drop = FALSE]; Xte <- X[te, , drop = FALSE]
  ttr <- tt[tr]; etr <- ee[tr]; tte <- tt[te]; ete <- ee[te]
  
  sel <- select_features(Xtr, ttr, etr, n_top = N_TOP)
  fold_sel[[f]] <- sel
  Xtr_s <- Xtr[, sel, drop = FALSE]; Xte_s <- Xte[, sel, drop = FALSE]
  
  fold_models[[f]] <- list()
  risk_te <- list()
  for (m in MODELS) {
    if (m == "ensemble") next
    fit <- fit_one(m, Xtr_s, ttr, etr, seed = 1000L + f)
    if (is.null(fit)) next
    fold_models[[f]][[m]] <- fit
    r <- tryCatch(fit$predict(Xte_s), error = function(e) NULL)
    if (is.null(r)) next
    risk_te[[m]] <- r
    oof[te, m] <- r
    fold_c[f, m] <- c_index(tte, ete, r)
  }
  ## ensemble: equal-weight average of rank-normalised risks (weights fixed a priori)
  if (length(risk_te) >= 2) {
    rn <- vapply(risk_te, rank01, numeric(length(tte)))
    ens <- rowMeans(rn, na.rm = TRUE)
    oof[te, "ensemble"] <- ens
    fold_c[f, "ensemble"] <- c_index(tte, ete, ens)
  }
  cat(sprintf("   outer fold %d: %d train / %d test | %d features selected | events in test = %d\n",
              f, sum(tr), sum(te), length(sel), sum(ete == 1)))
}

nested_summary <- data.frame(
  model      = MODELS,
  nested_C   = colMeans(fold_c, na.rm = TRUE),
  nested_SD  = apply(fold_c, 2, stats::sd, na.rm = TRUE),
  n_folds_ok = colSums(!is.na(fold_c)),
  row.names  = NULL
)
nested_summary$nested_C_low  <- nested_summary$nested_C -
  qt(0.975, pmax(1, nested_summary$n_folds_ok - 1)) * nested_summary$nested_SD /
  sqrt(pmax(1, nested_summary$n_folds_ok))
nested_summary$nested_C_high <- nested_summary$nested_C +
  qt(0.975, pmax(1, nested_summary$n_folds_ok - 1)) * nested_summary$nested_SD /
  sqrt(pmax(1, nested_summary$n_folds_ok))
nested_summary <- nested_summary[order(-nested_summary$nested_C), ]
cat("\n   nested-CV C-index (mean over outer folds, 95% t-CI):\n")
print(nested_summary, row.names = FALSE)
fwrite(nested_summary, file.path(OUT, "nested_cv_cindex.csv"), sep = "\t")

## ---- naive comparator: feature selection done ONCE on all samples ----------
## this is the leaky design the nesting removes; the gap is reported as a result
cat("\n[5/9] Naive-CV comparator (selection performed on all samples)...\n")
sel_all  <- select_features(X, tt, ee, n_top = N_TOP)
Xs       <- X[, sel_all, drop = FALSE]
naive_f  <- strat_folds(ee, OUTER_K, seed = 20240101L)
naive_c  <- matrix(NA_real_, OUTER_K, length(MODELS), dimnames = list(NULL, MODELS))
for (f in seq_len(OUTER_K)) {
  tr <- naive_f != f; te <- !tr
  risk_te <- list()
  for (m in setdiff(MODELS, "ensemble")) {
    fit <- fit_one(m, Xs[tr, , drop = FALSE], tt[tr], ee[tr], seed = 2000L + f)
    if (is.null(fit)) next
    r <- tryCatch(fit$predict(Xs[te, , drop = FALSE]), error = function(e) NULL)
    if (is.null(r)) next
    risk_te[[m]] <- r; naive_c[f, m] <- c_index(tt[te], ee[te], r)
  }
  if (length(risk_te) >= 2) {
    rn <- vapply(risk_te, rank01, numeric(sum(te)))
    naive_c[f, "ensemble"] <- c_index(tt[te], ee[te], rowMeans(rn, na.rm = TRUE))
  }
}
cmp_df <- data.frame(
  model       = MODELS,
  nested_C    = colMeans(fold_c,  na.rm = TRUE),
  naive_C     = colMeans(naive_c, na.rm = TRUE),
  row.names   = NULL
)
cmp_df$optimism <- cmp_df$naive_C - cmp_df$nested_C
cmp_df <- cmp_df[order(-cmp_df$nested_C), ]
cat("\n   nested vs naive C-index:\n"); print(cmp_df, row.names = FALSE)
fwrite(cmp_df, file.path(OUT, "nested_vs_naive_cindex.csv"), sep = "\t")

## =====================================================================
## 6. Final models on all samples
## =====================================================================
cat("\n[6/9] Fitting final models on all samples...\n")
final_sel <- select_features(X, tt, ee, n_top = N_TOP)
Xf <- X[, final_sel, drop = FALSE]
final <- list(); final_risk <- list()
for (m in setdiff(MODELS, "ensemble")) {
  fit <- fit_one(m, Xf, tt, ee, seed = 20240101L)
  if (is.null(fit)) next
  final[[m]] <- fit
  r <- tryCatch(fit$predict(Xf), error = function(e) NULL)
  if (!is.null(r)) final_risk[[m]] <- r
}
if (length(final_risk) >= 2) {
  rn  <- vapply(final_risk, rank01, numeric(nrow(X)))
  final_risk[["ensemble"]] <- rowMeans(rn, na.rm = TRUE)
}
risk <- final_risk[["ensemble"]]
if (is.null(risk)) {
  risk <- final_risk[[1]]
  cat("   [NOTE] ensemble unavailable; reporting the first available model\n")
}
names(risk) <- rownames(X)

## ---- Cox coefficients of the lasso model -----------------------------------
coef_out <- NULL
if (!is.null(final[["cox_lasso"]]$coef) && length(final[["cox_lasso"]]$coef)) {
  cf <- final[["cox_lasso"]]$coef
  coef_out <- data.frame(feature = names(cf), coef = as.numeric(cf), row.names = NULL)
  coef_out <- coef_out[order(-abs(coef_out$coef)), ]
  fwrite(coef_out, file.path(OUT, "cox_coefficients.tsv"), sep = "\t")
}
sel_out <- data.frame(feature = final_sel, row.names = NULL)
fwrite(sel_out, file.path(OUT, "survival_features.tsv"), sep = "\t")

## univariate screening table on the final feature set (descriptive only)
uni <- do.call(rbind, lapply(final_sel, function(g) {
  v <- X[, g]
  fit <- tryCatch(survival::coxph(survival::Surv(tt, ee) ~ v), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  s <- summary(fit)$coefficients
  data.frame(feature = g, HR = exp(s[1, "coef"]),
             lower95 = exp(s[1, "coef"] - 1.96 * s[1, "se(coef)"]),
             upper95 = exp(s[1, "coef"] + 1.96 * s[1, "se(coef)"]),
             p = s[1, "Pr(>|z|)"], row.names = NULL)
}))
if (!is.null(uni)) {
  uni$BH <- stats::p.adjust(uni$p, method = "BH")
  uni <- uni[order(uni$BH), ]
  fwrite(uni, file.path(OUT, "expression_features.tsv"), sep = "\t")
}

## ---- risk tertiles ---------------------------------------------------------
q  <- stats::quantile(risk, probs = c(0, 1/3, 2/3, 1), na.rm = TRUE)
grp <- cut(risk, breaks = unique(q), labels = c("low", "mid", "high"),
           include.lowest = TRUE)
if (length(unique(grp)) < 3) grp <- cut(risk, breaks = 3, labels = c("low","mid","high"),
                                        include.lowest = TRUE)
km_df <- data.frame(SampleName = names(risk), risk = as.numeric(risk),
                    group = factor(grp, levels = c("low","mid","high")),
                    time = tt, event = ee)

sf  <- survival::survfit(survival::Surv(time, event) ~ group, data = km_df)
sd_ <- survival::survdiff(survival::Surv(time, event) ~ group, data = km_df)
logrank_p <- 1 - stats::pchisq(sd_$chisq, df = length(sd_$n) - 1)
cox_g <- survival::coxph(survival::Surv(time, event) ~ group, data = km_df)
hr_tab <- summary(cox_g)$conf.int

## ---- KM plot ---------------------------------------------------------------
labs <- sub(".*=", "", names(sf$strata))
km_pieces <- lapply(seq_along(sf$strata), function(i) {
  idx <- if (i == 1) seq_len(sf$strata[1]) else (cumsum(sf$strata)[i - 1] + 1):cumsum(sf$strata)[i]
  data.frame(time = sf$time[idx], surv = sf$surv[idx],
             lower = if (!is.null(sf$lower)) sf$lower[idx] else NA_real_,
             upper = if (!is.null(sf$upper)) sf$upper[idx] else NA_real_,
             grp = labs[i])
})
km_pieces <- rbind(do.call(rbind, lapply(labs, function(g)
  data.frame(time = 0, surv = 1, lower = 1, upper = 1, grp = g))),
  do.call(rbind, km_pieces))
km_pieces$grp <- factor(km_pieces$grp, levels = c("low","mid","high"))
p_km <- ggplot(km_pieces, aes(time, surv, colour = grp)) +
  geom_step(linewidth = 0.9) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = grp), alpha = 0.15, colour = NA) +
  coord_cartesian(ylim = c(0, 1)) + theme_bw() +
  labs(title = "A6: Kaplan-Meier by expression risk tertile",
       subtitle = sprintf("log-rank p = %.4g | HR high vs low = %.2f (%.2f-%.2f)",
                          logrank_p, hr_tab["grouphigh","exp(coef)"],
                          hr_tab["grouphigh","lower .95"], hr_tab["grouphigh","upper .95"]),
       x = sprintf("follow-up (%s)", unit$lab), y = "survival probability",
       colour = "risk group", fill = "risk group")
save_png(p_km, "km_curves.png", OUT, w = 8, h = 6)

p_risk <- ggplot(km_df, aes(risk, seq_along(risk), colour = group, shape = factor(event))) +
  geom_point(size = 2.2, alpha = 0.85) + theme_bw() +
  labs(title = "A6: risk score distribution (ensemble)",
       subtitle = "shape = event status; vertical structure reflects tertile boundaries",
       x = "ensemble risk score (rank-normalised)", y = "sample index",
       colour = "risk group", shape = "event") +
  geom_vline(xintercept = q[2], linetype = 2, colour = "grey40") +
  geom_vline(xintercept = q[3], linetype = 2, colour = "grey40")
save_png(p_risk, "risk_distribution.png", OUT, w = 8, h = 6)

p_nested <- ggplot(as.data.frame(fold_c) |> (\(d) {
  d$fold <- seq_len(nrow(d)); reshape(d, varying = MODELS, v.names = "C",
                                      times = MODELS, timevar = "model",
                                      direction = "long", idvar = "fold")
})() |> (\(d) d[is.finite(d$C), ])(),
aes(reorder(model, C), C, fill = model)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +
  geom_jitter(width = 0.12, size = 1.6) + coord_flip() + theme_bw() +
  geom_hline(yintercept = 0.5, linetype = 2, colour = "firebrick") +
  labs(title = "A6: nested-CV C-index per outer fold",
       subtitle = "dashed line = no-discrimination baseline; feature selection inside every fold",
       x = "", y = "C-index")
save_png(p_nested, "nested_cv_cindex.png", OUT, w = 9, h = 6)

## =====================================================================
## 7. Time-dependent ROC
## =====================================================================
cat("\n[7/9] Time-dependent discrimination...\n")
horizons <- c(1, 3, 5) * unit$per_year
horizons <- horizons[horizons < max(tt, na.rm = TRUE)]
auc_tab  <- NULL
if (length(horizons) >= 1 && HAS_TIMEROC) {
  tr_res <- tryCatch(timeROC::timeROC(T = tt, delta = ee, marker = risk, cause = 1,
                                      times = horizons, iid = TRUE),
                     error = function(e) tryCatch(
                       timeROC::timeROC(T = tt, delta = ee, marker = risk, cause = 1,
                                        times = horizons, iid = FALSE),
                       error = function(e2) NULL))
  if (!is.null(tr_res)) {
    auc_tab <- data.frame(horizon = tr_res$times, AUC = as.numeric(tr_res$AUC))
    cat("   time-dependent AUC (timeROC):\n"); print(auc_tab, row.names = FALSE)
  }
}
if (is.null(auc_tab) && HAS_SROC && length(horizons) >= 1) {
  auc_tab <- do.call(rbind, lapply(horizons, function(h) {
    r <- tryCatch(survivalROC::survivalROC(Stime = tt, status = ee, marker = risk,
                                           predict.time = h, method = "KM"),
                  error = function(e) NULL)
    if (is.null(r)) return(NULL)
    data.frame(horizon = h, AUC = as.numeric(r$AUC))
  }))
  if (!is.null(auc_tab)) cat("   time-dependent AUC (survivalROC fallback):\n")
}
if (!is.null(auc_tab)) {
  fwrite(auc_tab, file.path(OUT, "timeROC_auc.csv"), sep = "\t")
  p_roc <- ggplot(auc_tab, aes(horizon, AUC)) + geom_line() + geom_point(size = 2.6) +
    coord_cartesian(ylim = c(0.4, 1)) + theme_bw() +
    geom_hline(yintercept = 0.5, linetype = 2, colour = "firebrick") +
    labs(title = "A6: time-dependent AUC of the ensemble risk score",
         subtitle = "dashed line = chance; horizons converted from 1/3/5 years",
         x = sprintf("time (%s)", unit$lab), y = "AUC")
  save_png(p_roc, "timeROC.png", OUT, w = 8, h = 6)
} else {
  cat("   [NOTE] neither timeROC nor survivalROC available - timeROC.png not written\n")
  add_status("timeROC\tNOT PRODUCED (install timeROC or survivalROC)")
}

## =====================================================================
## 8. Permutation importance (linear model, nested folds)
## =====================================================================
cat("\n[8/9] Permutation importance...\n")
imp <- NULL
lin_folds <- which(vapply(fold_models, function(fm) !is.null(fm[["cox_lasso"]]), logical(1)))
if (length(lin_folds) >= 2) {
  set.seed(20240101L)
  genes <- unique(unlist(fold_sel[lin_folds]))
  imp <- do.call(rbind, lapply(genes, function(g) {
    drops <- numeric(0)
    for (f in lin_folds) {
      sel <- fold_sel[[f]]
      if (!(g %in% sel)) next
      te <- outer == f
      Xte <- X[te, sel, drop = FALSE]
      fit <- fold_models[[f]][["cox_lasso"]]
      base <- tryCatch(c_index(tt[te], ee[te], fit$predict(Xte)), error = function(e) NA_real_)
      if (!is.finite(base)) next
      Xp <- Xte; Xp[, g] <- sample(Xp[, g])
      perm <- tryCatch(c_index(tt[te], ee[te], fit$predict(Xp)), error = function(e) NA_real_)
      if (is.finite(perm)) drops <- c(drops, base - perm)
    }
    if (length(drops) == 0) return(NULL)
    data.frame(feature = g, mean_C_drop = mean(drops), n_folds = length(drops), row.names = NULL)
  }))
  if (!is.null(imp)) {
    imp <- imp[order(-imp$mean_C_drop), ]
    fwrite(imp, file.path(OUT, "permutation_importance.csv"), sep = "\t")
    top <- head(imp, 25)
    p_imp <- ggplot(top, aes(reorder(feature, mean_C_drop), mean_C_drop)) +
      geom_col(fill = "darkseagreen4") + coord_flip() + theme_bw() +
      labs(title = "A6: permutation importance (lasso Cox, averaged over outer folds)",
           subtitle = "mean drop in C-index when the feature is permuted in held-out folds",
           x = "", y = "C-index drop")
    save_png(p_imp, "permutation_importance.png", OUT, w = 9, h = 7)
    cat("   top features by mean C-index drop:\n"); print(head(imp, 10), row.names = FALSE)
  }
} else {
  cat("   [NOTE] fewer than two outer folds produced a lasso model - importance skipped\n")
}

## =====================================================================
## 9. Exports
## =====================================================================
cat("\n[9/9] Exporting...\n")
fwrite(km_df[, c("SampleName","risk","group","time","event")],
       file.path(OUT, "risk_scores.tsv"), sep = "\t")

saveRDS(list(final_models = final, final_features = final_sel, risk = risk,
             km = km_df, nested = nested_summary, nested_vs_naive = cmp_df,
             auc = auc_tab, importance = imp, unit = unit,
             time_column = colmap$time, event_column = colmap$event,
             n_events = n_events),
        file.path(OUT, "survival_model.rds"))

add_status("models_run\t", paste(names(final), collapse = ", "))
add_status("n_features_in_final\t", length(final_sel))
add_status("nested_C_ensemble\t", sprintf("%.3f (SD %.3f, %.3f-%.3f)",
                                          nested_summary$nested_C[nested_summary$model == "ensemble"],
                                          nested_summary$nested_SD[nested_summary$model == "ensemble"],
                                          nested_summary$nested_C_low[nested_summary$model == "ensemble"],
                                          nested_summary$nested_C_high[nested_summary$model == "ensemble"]))
add_status("logrank_p\t", sprintf("%.4g", logrank_p))
add_status("timeROC_available\t", if (is.null(auc_tab)) "no" else "yes")
write_status("RUN")

cat("\nA6 complete. Outputs in:", OUT, "\n")