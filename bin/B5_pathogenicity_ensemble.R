## =====================================================================
## B5_pathogenicity_ensemble.R  (revised)
## Purpose : (1) consensus deleteriousness score per UNIQUE variant from the dbNSFP/VEP predictors
##               (fixed-range 0-1 scaling, direction-aligned, weighted mean + threshold votes);
##           (2) optional calibration against ClinVar (CLNSIG column or reference/clinvar_labels.tsv);
##           (3) concordance: SnpEff vs VEP annotation, and caller vs caller (HaplotypeCaller annH vs Mutect2 annM).
## Input   : mergedLong_annH_sift_all.tsv, mergedLong_vep_annH_sift_all.tsv (and the annM equivalents if present)
##           Needs predictor columns (SnpSift dbNSFP annotate or VEP CADD/REVEL plugins).
##           Caller concordance NEEDS a second call set on the same samples (annM) - see status file.
## Usage   : Rscript B5_pathogenicity_ensemble.R <workDir> <rLib> <binPath>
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
OUT <- file.path(RES, "B5_pathogenicity"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

## ---- load every annotator x call-set combination that exists ---------------
tabs <- list()
for (s in c("germline", "somatic")) for (a in c("vep", "snpeff")) {
  x <- tryCatch(vp_read_one(s, a), error = function(e) { msg("skip ", s, "/", a, ": ", conditionMessage(e)); NULL })
  if (!is.null(x)) { tabs[[paste(s, a, sep = "|")]] <- x; msg("loaded ", s, "/", a, ": ", nrow(x), " rows") }
}
if (!length(tabs)) stop("No mergedLong/mergedWide *_sift_all.tsv found under ", ROOT)
fwrite(data.frame(table = names(tabs), column = vapply(tabs, function(x) paste(names(x), collapse = ";"), character(1))),
       file.path(OUT, "available_score_columns.csv"))

## ---- consensus scoring per call set -----------------------------------------
VOTE <- list(CADD = function(x) x >= 25, REVEL = function(x) x >= 0.5, MetaSVM = function(x) x > 0,
             PolyPhen2 = function(x) x >= 0.85, SIFT = function(x) x < 0.05,
             MutationAssessor = function(x) x >= 1.938, PROVEAN = function(x) x <= -2.5)
norm01 <- function(x, sp) { v <- (x - sp$lo) / (sp$hi - sp$lo); if (sp$dir < 0) v <- 1 - v; pmin(1, pmax(0, v)) }

score_set <- function(set) {
  nm <- grep(paste0("^", set, "\\|"), names(tabs), value = TRUE)
  if (!length(nm)) return(NULL)
  all_ann <- rbindlist(lapply(nm, function(n) {
    x <- tabs[[n]]; s <- vp_scores(x)
    b <- x[, .(vp_key, vp_sample, vp_chrom, vp_pos, vp_ref, vp_alt, vp_gene, vp_csq, vp_class, vp_impact, vp_clnsig)]
    if (length(s$columns)) b <- cbind(b, s$scores)
    b[, annot := sub("^.*\\|", "", n)]
    b }), fill = TRUE)
  all_ann <- all_ann[!is.na(vp_pos)]
  if (!nrow(all_ann)) return(NULL)
  desc <- all_ann[order(annot != "vep"), .SD[1], by = vp_key,
                  .SDcols = c("vp_chrom", "vp_pos", "vp_ref", "vp_alt", "vp_gene", "vp_csq", "vp_class", "vp_impact", "vp_clnsig")]
  carriers <- all_ann[, .(n_samples = uniqueN(vp_sample)), by = vp_key]
  sc_names <- intersect(VP_SCORE_SPEC$name, names(all_ann))
  if (!length(sc_names)) { msg("[", set, "] no predictor score columns -> no consensus (annotate with dbNSFP / VEP plugins)"); return(NULL) }
  scc <- all_ann[, lapply(.SD, function(z) { z <- z[!is.na(z)]; if (length(z)) z[1] else NA_real_ }), by = vp_key, .SDcols = sc_names]
  v <- Reduce(function(a, b) merge(a, b, by = "vp_key"), list(desc, carriers, scc))
  Nm <- do.call(cbind, lapply(sc_names, function(s) norm01(v[[s]], VP_SCORE_SPEC[name == s])))
  colnames(Nm) <- sc_names
  w   <- VP_SCORE_SPEC$weight[match(sc_names, VP_SCORE_SPEC$name)]
  num <- rowSums(sweep(Nm, 2, w, "*"), na.rm = TRUE); den <- rowSums(sweep(!is.na(Nm) * 1, 2, w, "*"))
  v[, consensus_score := ifelse(den > 0, num / den, NA_real_)]
  v[, n_predictors := rowSums(!is.na(Nm))]
  vs <- intersect(names(VOTE), sc_names)
  if (length(vs)) {
    Vm <- do.call(cbind, lapply(vs, function(s) as.integer(VOTE[[s]](v[[s]]))))
    v[, n_votes_called := rowSums(!is.na(Vm))]; v[, n_votes_deleterious := rowSums(Vm, na.rm = TRUE)]
    v[, vote_fraction := ifelse(n_votes_called > 0, n_votes_deleterious / n_votes_called, NA_real_)]
    v[, ensemble_class := ifelse(n_votes_called >= 3 & vote_fraction >= 0.6, "likely_deleterious",
                                 ifelse(n_votes_called >= 3 & vote_fraction <= 0.2, "likely_benign", "uncertain"))]
  }
  v[, call_set := set]
  attr(v, "scores") <- sc_names
  v
}

res_sets <- Filter(Negate(is.null), list(germline = score_set("germline"), somatic = score_set("somatic")))
if (!length(res_sets)) stop("No set had predictor score columns. See available_score_columns.csv")
d <- rbindlist(res_sets, fill = TRUE)
sc_all <- intersect(VP_SCORE_SPEC$name, names(d))

## ---- calibration / benchmarking vs ClinVar -------------------------------------
lab_from <- function(x) {
  x <- tolower(as.character(x))
  ifelse(is.na(x) | grepl("conflicting|uncertain|not_provided|drug|risk", x), NA_integer_,
         ifelse(grepl("pathogenic", x) & !grepl("benign", x), 1L, ifelse(grepl("benign", x) & !grepl("pathogenic", x), 0L, NA_integer_)))
}
d[, clinvar_label := lab_from(vp_clinsig)]
CV <- file.path(ROOT, "reference", "clinvar_labels.tsv")
if (file.exists(CV)) {                                           # key = CHROM:POS:REF:ALT (no 'chr'), label = P/LP/B/LB text or 1/0
  cv <- fread(CV); setnames(cv, 1:2, c("vp_key", "label"))
  cv[, lab2 := if (is.numeric(label)) as.integer(label) else lab_from(label)]
  d[, clinvar_label := ifelse(is.na(clinvar_label), cv$lab2[match(vp_key, cv$vp_key)], clinvar_label)]
}
n1 <- sum(d$clinvar_label == 1, na.rm = TRUE); n0 <- sum(d$clinvar_label == 0, na.rm = TRUE)
msg("ClinVar-labelled variants: pathogenic=", n1, " benign=", n0)
if (n1 >= 10 && n0 >= 10) {
  m <- d[!is.na(clinvar_label) & is.finite(consensus_score)]
  fit <- glm(clinvar_label ~ consensus_score, data = m, family = binomial())
  d[, calibrated_probability := predict(fit, newdata = data.frame(consensus_score = consensus_score), type = "response")]
  saveRDS(fit, file.path(OUT, "pathogenicity_calibrator.rds"))
  perf <- rbindlist(lapply(c("consensus_score", sc_all), function(s) {
    x <- if (s == "consensus_score") m$consensus_score else norm01(m[[s]], VP_SCORE_SPEC[name == s])
    data.table(predictor = s, n = sum(is.finite(x)), AUC = vp_auc(x, m$clinvar_label)) }))
  fwrite(perf, file.path(OUT, "predictor_performance_clinvar.csv"))
  roc <- rbindlist(lapply(c("consensus_score", sc_all), function(s) {
    x <- if (s == "consensus_score") m$consensus_score else norm01(m[[s]], VP_SCORE_SPEC[name == s])
    if (sum(is.finite(x)) < 20) return(NULL)
    r <- vp_roc(x, m$clinvar_label); r$predictor <- sprintf("%s (AUC %.2f)", s, vp_auc(x, m$clinvar_label)); r }))
  p <- ggplot(roc, aes(fpr, tpr, colour = predictor)) + geom_line(linewidth = 0.8) + geom_abline(linetype = 2, colour = "grey60") +
    coord_equal() + theme_bw() + labs(title = "Predictors vs ClinVar", x = "FPR", y = "TPR",
                                      subtitle = "Caution: many predictors were trained on ClinVar-like data (circularity)")
  vp_save(p, "clinvar_roc", OUT, w = 7.5, h = 6)
  mm <- m[, .(bin = cut(consensus_score, unique(quantile(consensus_score, 0:10 / 10, na.rm = TRUE)), include.lowest = TRUE, labels = FALSE),
              clinvar_label, consensus_score)][!is.na(bin), .(consensus = mean(consensus_score), observed = mean(clinvar_label), n = .N), by = bin]
  p <- ggplot(mm, aes(consensus, observed)) + geom_point(aes(size = n)) + geom_line() +
    stat_function(fun = function(x) predict(fit, newdata = data.frame(consensus_score = x), type = "response"), colour = "firebrick") +
    ylim(0, 1) + theme_bw() + labs(title = "Calibration (deciles)", x = "Consensus score", y = "Observed pathogenic fraction")
  vp_save(p, "calibration_curve", OUT, w = 6, h = 5)
} else msg("too few ClinVar labels for calibration (need >= 10 per class; supply CLNSIG via SnpSift annotate or reference/clinvar_labels.tsv)")

setorder(d, -consensus_score, na.last = TRUE)
fwrite(d, file.path(OUT, "pathogenicity_scores.tsv"), sep = "\t")
fwrite(head(d, 5000), file.path(OUT, "ranked_variant_table.csv"))

## ---- plots: ensemble ---------------------------------------------------------------
p1 <- ggplot(d[is.finite(consensus_score)], aes(consensus_score, fill = call_set)) +
  geom_histogram(bins = 50, position = "identity", alpha = 0.6) + theme_bw() +
  labs(title = "Consensus deleteriousness (unique variants)", x = "Consensus score (0-1)", y = "Variants", fill = NULL)
vp_save(p1, "pathogenicity_distribution", OUT, w = 8, h = 5)
dd <- d[is.finite(consensus_score) & vp_class != "non_coding_or_other"]
if (nrow(dd)) {
  p2 <- ggplot(dd, aes(reorder(vp_class, consensus_score, median), consensus_score, fill = vp_class)) + geom_boxplot(outlier.size = 0.5) +
    coord_flip() + guides(fill = "none") + theme_bw() + labs(title = "Consensus score by consequence class", x = NULL, y = "Consensus score")
  vp_save(p2, "pathogenicity_by_class", OUT, w = 7, h = 4.5)
}
cov <- d[, .N, by = n_predictors]
p3 <- ggplot(cov, aes(factor(n_predictors), N)) + geom_col(fill = "steelblue") + theme_bw() +
  labs(title = "Predictor coverage per variant", x = "Predictors with a score", y = "Variants")
vp_save(p3, "predictor_coverage", OUT, w = 6, h = 4)
if (length(sc_all) >= 2) {
  Nm <- sapply(sc_all, function(s) norm01(d[[s]], VP_SCORE_SPEC[name == s]))
  cm <- suppressWarnings(cor(Nm, use = "pairwise.complete.obs", method = "spearman"))
  vp_heatmap(cm, "predictor_correlation", OUT, w = 6.5, h = 6, main = "Spearman correlation between predictors", display_numbers = TRUE)
}
top <- head(d[is.finite(consensus_score)], 30)
if (nrow(top)) {
  top[, label := paste0(ifelse(is.na(vp_gene), "?", vp_gene), " ", vp_chrom, ":", vp_pos)]
  p4 <- ggplot(top, aes(reorder(label, consensus_score), consensus_score, fill = n_samples)) + geom_col() + coord_flip() +
    scale_fill_viridis_c(direction = -1) + theme_bw() + labs(title = "Top 30 variants by consensus score", x = NULL, y = "Consensus score", fill = "Carriers")
  vp_save(p4, "top_variants", OUT, w = 8, h = 8)
}

## ---- concordance 1: SnpEff vs VEP annotation -----------------------------------------
conc <- list(); cm_all <- list()
for (s in c("germline", "somatic")) {
  a <- tabs[[paste(s, "vep", sep = "|")]]; b <- tabs[[paste(s, "snpeff", sep = "|")]]
  if (is.null(a) || is.null(b)) next
  A <- unique(a[!is.na(vp_pos), .(vp_key, gene_vep = vp_gene, class_vep = vp_class)], by = "vp_key")
  B <- unique(b[!is.na(vp_pos), .(vp_key, gene_snpeff = vp_gene, class_snpeff = vp_class)], by = "vp_key")
  m <- merge(A, B, by = "vp_key")
  if (!nrow(m)) next
  conc[[s]] <- data.table(call_set = s, shared_variants = nrow(m), only_vep = nrow(A) - nrow(m), only_snpeff = nrow(B) - nrow(m),
                          gene_agreement = mean(m$gene_vep == m$gene_snpeff, na.rm = TRUE),
                          class_agreement = mean(m$class_vep == m$class_snpeff, na.rm = TRUE))
  cm_all[[s]] <- m[, .N, by = .(class_vep, class_snpeff)][, call_set := s]
}
if (length(conc)) {
  fwrite(rbindlist(conc), file.path(OUT, "annotator_concordance.csv"))
  cmx <- rbindlist(cm_all)
  p5 <- ggplot(cmx, aes(class_snpeff, class_vep, fill = log10(N))) + geom_tile() + geom_text(aes(label = N), size = 3, colour = "white") +
    facet_wrap(~call_set) + scale_fill_viridis_c() + theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(title = "Consequence-class agreement: VEP (y) vs SnpEff (x)", fill = "log10 n")
  vp_save(p5, "annotator_concordance", OUT, w = 10, h = 5)
} else msg("annotator concordance skipped: need both SnpEff and VEP merged tables for the same call set")

## ---- concordance 2: caller vs caller ---------------------------------------------------
kg <- NULL; ks <- NULL
for (a in c("vep", "snpeff")) {
  if (is.null(kg) && !is.null(tabs[[paste("germline", a, sep = "|")]])) kg <- tabs[[paste("germline", a, sep = "|")]]
  if (is.null(ks) && !is.null(tabs[[paste("somatic", a, sep = "|")]]))  ks <- tabs[[paste("somatic", a, sep = "|")]]
}
if (!is.null(kg) && !is.null(ks)) {
  smp <- intersect(unique(kg$vp_sample), unique(ks$vp_sample))
  if (length(smp)) {
    r <- rbindlist(lapply(smp, function(s) {
      g <- unique(kg[vp_sample == s, vp_key]); m <- unique(ks[vp_sample == s, vp_key])
      data.table(sample = s, shared = length(intersect(g, m)), HaplotypeCaller_only = length(setdiff(g, m)),
                 Mutect2_only = length(setdiff(m, g)), jaccard = length(intersect(g, m)) / max(1, length(union(g, m)))) }))
    fwrite(r, file.path(OUT, "caller_concordance.csv"))
    lg <- melt(r, id.vars = "sample", measure.vars = c("shared", "HaplotypeCaller_only", "Mutect2_only"))
    p6 <- ggplot(lg, aes(sample, value, fill = variable)) + geom_col() + theme_bw() + vp_xtheme(length(smp)) +
      scale_fill_manual(values = c(shared = "darkgreen", HaplotypeCaller_only = "steelblue", Mutect2_only = "darkorange")) +
      labs(title = "Caller concordance (HaplotypeCaller vs Mutect2)", x = NULL, y = "Variants", fill = NULL)
    vp_save(p6, "caller_concordance", OUT, w = 10, h = 5)
  } else msg("caller concordance skipped: germline and somatic tables share no sample names")
} else writeLines(c("Caller concordance NOT computed: only one call set found.",
                    "Needs a second caller on the same samples, e.g. Mutect2 (tumour-only or tumour/normal) -> *.annM.sift.vcf,",
                    "or DeepVariant / Strelka2 / bcftools. VCF-level check: bcftools isec -p isec_out A.vcf.gz B.vcf.gz"),
                  file.path(OUT, "B5_CALLER_CONCORDANCE_STATUS.txt"))
msg("B5 done -> ", OUT)





# ## B5_pathogenicity_ensemble.R
# ## Consumes: mergedLong_vep_annH_sift_all.tsv and mergedLong_annH_sift_all.tsv
# suppressPackageStartupMessages({library(data.table); library(ggplot2)})
# source("00_common.R")
# OUT <- file.path(RES, "B5_pathogenicity"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
# 
# files <- c(file.path(ROOT, "mergedLong_vep_annH_sift_all.tsv"),
#            file.path(ROOT, "mergedLong_annH_sift_all.tsv"))
# files <- files[file.exists(files)]
# stopifnot(length(files) > 0)
# d <- rbindlist(lapply(files, fread), fill = TRUE)
# fwrite(data.frame(column = names(d)), file.path(OUT, "available_score_columns.csv"))
# 
# ## sign convention: every score points the same way (higher = more deleterious)
# SCORES <- list(CADD_PHRED = +1, REVEL = +1, MetaSVM_score = +1, PolyPhen_Score = +1,
#                SIFT_score = -1, MutationAssessor_score = -1, PROVEAN_score = -1,
#                GERP_RS = +1, phyloP100way_vertebrate = +1)
# zmat <- list()
# for (s in intersect(names(SCORES), names(d))) {
#   x <- suppressWarnings(as.numeric(d[[s]]))
#   if (sum(is.finite(x)) < 10) next
#   zmat[[s]] <- SCORES[[s]] * ((x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE))
# }
# stopifnot(length(zmat) > 0)
# Z <- do.call(cbind, zmat)
# d$consensus_score <- rowMeans(Z, na.rm = TRUE)
# d$n_predictors    <- rowSums(!is.na(Z))
# 
# ## calibrate against ClinVar labels if available
# CLINVAR <- file.path(ROOT, "reference/clinvar_labels.tsv")
# if (file.exists(CLINVAR)) {
#   cv  <- fread(CLINVAR, data.table = FALSE)
#   key <- intersect(c("key","ID","variant_key"), names(d))[1]
#   m   <- merge(d, cv, by.x = key, by.y = names(cv)[1])
#   if (nrow(m) > 50 && length(unique(m$label)) == 2) {
#     fit <- glm(label ~ consensus_score, data = m, family = "binomial")
#     d$calibrated_probability <- predict(fit, newdata = d, type = "response")
#     saveRDS(fit, file.path(OUT, "pathogenicity_calibrator.rds"))
#   }
# }
# setorder(d, -consensus_score)
# fwrite(d, file.path(OUT, "pathogenicity_scores.tsv"), sep = "\t")
# fwrite(head(d, 5000), file.path(OUT, "ranked_variant_table.csv"))
# 
# p <- ggplot(as.data.frame(d), aes(consensus_score)) + geom_histogram(bins = 60, fill = "steelblue") +
#   labs(title = "Consensus pathogenicity score", x = "Consensus z-score", y = "Variants") + theme_bw()
# save_png(p, "pathogenicity_distribution.png", OUT, w = 8, h = 5)
# msg("B5 done -> ", OUT)