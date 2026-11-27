##Code 2
## =====================================================================
## B1_mutational_signatures.R  (revised)
## Purpose : decompose each sample's SNVs into 96-channel trinucleotide profiles, fit
##           COSMIC SBS signatures (strict refit) and extract de novo signatures (NMF).
## Input   : per-sample annotated VCFs  *.annM.sift.vcf (somatic, Mutect2)
##                                   and *.annH.sift.vcf (germline, HaplotypeCaller)
## Usage   : Rscript B1_mutational_signatures.R <workDir> <rLib> <binPath> [cosmicFile] [nDeNovo]
##   cosmicFile : optional COSMIC SBS table (first column = "A[C>A]A"-style context).
##                If absent, MutationalPatterns' bundled COSMIC v3.2 (GRCh38) is used.
## Env     : VP_BSGENOME (default BSgenome.Hsapiens.UCSC.hg38)
## Output  : ML_Results/B1_signatures_{somatic,germline}/
## =====================================================================
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript B1_mutational_signatures.R <workDir> <rLib> <binPath> [cosmicFile] [nDeNovo]")
workDir <- args[1]; rLib <- args[2]; binPath <- args[3]
cosmicPath <- if (length(args) >= 4 && nzchar(args[4])) args[4] else NA_character_
rank_arg   <- if (length(args) >= 5) as.integer(args[5]) else 6L

setwd(workDir)
if (!is.na(rLib) && nzchar(rLib)) .libPaths(c(rLib, .libPaths()))
if (file.exists(file.path(binPath, "00_common.R"))) 
  source(file.path(binPath, "00_common.R"))
source(file.path(binPath, "00_variant_utils.R"))
ROOT <- normalizePath(workDir); 
RES <- file.path(ROOT, "ML_Results")

cat("====================================================\n")
cat("B1_mutational_signatures: starting\n")
cat("workDir:", ROOT, "\nrLib:", rLib, "\nbinPath:", binPath, "\ncosmic:", cosmicPath, "\n")
cat("====================================================\n")
cat("-> Setting R library paths...\n")
# Ensure custom library path comes first
.libPaths(c(rLib, .libPaths()))

vp_require(c("data.table", "ggplot2", "MutationalPatterns", "VariantAnnotation", "GenomicRanges"), rLib)
ref_pkg <- Sys.getenv("VP_BSGENOME", "BSgenome.Hsapiens.UCSC.hg38")
vp_require(ref_pkg, rLib)
suppressPackageStartupMessages({
  library(MutationalPatterns); library(VariantAnnotation)
  library(ref_pkg, character.only = TRUE)
})

analysis_types <- list(
  Somatic  = list(pattern = "\\.annM\\.sift\\.vcf$", matrix_file = "mut_matrix_96_somatic.tsv",
                  out_sub = "B1_signatures_somatic", caveat = ""),
  Germline = list(pattern = "\\.annH\\.sift\\.vcf$", matrix_file = "mut_matrix_96_germline.tsv",
                  out_sub = "B1_signatures_germline", caveat = vp_caveat("germline")))

## keep header + records whose FILTER is PASS or "." (VariantFiltration only flags, it does not drop)
vcf_pass_only <- function(f) {
  con <- if (grepl("\\.gz$", f)) gzfile(f, "rt") else file(f, "rt")
  x <- readLines(con); close(con)
  keep <- grepl("^#", x) | grepl("^([^\t]*\t){6}(PASS|\\.)(\t|$)", x, perl = TRUE)
  if (sum(!grepl("^#", x[keep])) == 0) return(NULL)
  tmp <- tempfile(fileext = ".vcf"); writeLines(x[keep], tmp); tmp
}

build_grl <- function(vcf_files, sample_names) {
  grl <- list()
  for (i in seq_along(vcf_files)) {
    tmp <- vcf_pass_only(vcf_files[i])
    if (is.null(tmp)) { cat("   [skip] no PASS records:", sample_names[i], "\n"); next }
    r <- tryCatch(read_vcfs_as_granges(tmp, sample_names[i], ref_pkg, type = "snv", group = "auto+sex")[[1]],
                  error = function(e) { cat("   [WARNING] cannot parse", sample_names[i], ":", conditionMessage(e), "\n"); NULL })
    unlink(tmp)
    if (!is.null(r)) grl[[sample_names[i]]] <- r
  }
  GRangesList(grl)
}

load_cosmic <- function(path) {
  if (!is.na(path) && file.exists(path)) {
    cat("-> COSMIC reference file:", path, "\n")
    x <- fread(path, data.table = FALSE, check.names = FALSE)
    ref <- as.matrix(x[, -1, drop = FALSE]); rownames(ref) <- x[[1]]
    return(ref)
  }
  cat("-> no COSMIC file supplied; using MutationalPatterns bundled COSMIC v3.2 (GRCh38)\n")
  tryCatch(get_known_signatures(source = "COSMIC_v3.2", genome = "GRCh38"),
           error = function(e) { cat("[WARNING] bundled COSMIC unavailable:", conditionMessage(e), "\n"); NULL })
}
cosmic_ref <- load_cosmic(cosmicPath)

cos_cols <- function(A, B) vapply(seq_len(ncol(A)), function(i)
  sum(A[, i] * B[, i]) / (sqrt(sum(A[, i]^2)) * sqrt(sum(B[, i]^2)) + 1e-12), numeric(1))

found_any <- FALSE
for (type_name in names(analysis_types)) {
  cfg <- analysis_types[[type_name]]
  vcf_files <- list.files(ROOT, pattern = cfg$pattern, full.names = TRUE, recursive = TRUE)
  vcf_files <- vcf_files[!grepl("/ML_Results/", vcf_files)]
  if (!length(vcf_files)) { cat(sprintf("-> no %s VCFs (%s): skipping\n", type_name, cfg$pattern)); next }
  found_any <- TRUE
  sample_names <- make.unique(sub(cfg$pattern, "", basename(vcf_files)))
  cat(sprintf("\n--> %s: %d VCF files\n", type_name, length(vcf_files)))
  
  OUT <- file.path(RES, cfg$out_sub); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
  if (nzchar(cfg$caveat)) { writeLines(cfg$caveat, file.path(OUT, "B1_CAVEAT.txt")); cat(cfg$caveat, "\n") }
  tag <- if (nzchar(cfg$caveat)) sprintf("%s [germline spectrum - exploratory]", type_name) else type_name
  COUNTS96 <- file.path(ROOT, cfg$matrix_file)
  
  ## ---- 1. 96-channel matrix (rebuilt if VCFs changed) -----------------
  need_build <- TRUE
  if (file.exists(COUNTS96)) {
    hdr <- names(fread(COUNTS96, nrows = 0, check.names = FALSE))[-1]
    need_build <- !setequal(hdr, sample_names) || any(file.mtime(vcf_files) > file.mtime(COUNTS96))
  }
  if (need_build) {
    cat("-> building 96-channel matrix from VCFs\n")
    grl <- build_grl(vcf_files, sample_names)
    if (length(grl) == 0) { cat("[ERROR] no VCF parsed; skipping", type_name, "\n"); next }
    m <- mut_matrix(grl, ref_pkg)
    fwrite(data.frame(mut = rownames(m), m, check.names = FALSE), COUNTS96, sep = "\t")
  }
  dt <- fread(COUNTS96, data.table = FALSE, check.names = FALSE)
  m96 <- as.matrix(dt[, -1, drop = FALSE]); rownames(m96) <- dt[[1]]
  m96 <- m96[, colSums(m96) > 0, drop = FALSE]                 # drop empty samples, keep all 96 channels
  if (ncol(m96) < 1) { cat("[ERROR] matrix empty; skipping\n"); next }
  cat(sprintf("-> matrix: %d contexts x %d samples (median SNVs/sample = %g)\n",
              nrow(m96), ncol(m96), median(colSums(m96))))
  fwrite(data.frame(sample = colnames(m96), n_snv = colSums(m96)), file.path(OUT, "snv_counts_per_sample.csv"))
  
  ## ---- 2a. spectrum + cohort profile ----------------------------------
  types <- sub("^.\\[(.>.)\\].$", "\\1", rownames(m96))
  sp <- rowsum(m96, group = types)
  spd <- melt(as.data.table(sweep(sp, 2, colSums(sp), "/"), keep.rownames = "Type"),
              id.vars = "Type", variable.name = "Sample", value.name = "Fraction")
  p <- ggplot(spd, aes(Sample, Fraction, fill = Type)) + geom_col() + theme_bw() + vp_xtheme(ncol(m96)) +
    scale_fill_manual(values = c("C>A" = "#1EBFF0", "C>G" = "#050708", "C>T" = "#E62725",
                                 "T>A" = "#CBCACB", "T>C" = "#A1CF64", "T>G" = "#EDC8C5")) +
    labs(title = sprintf("Base-substitution spectrum (%s)", tag), x = NULL, y = "Fraction of SNVs")
  vp_save(p, "mutation_spectrum", OUT, w = 12, h = 5)
  tryCatch(vp_save(plot_96_profile(cbind(Cohort = rowSums(m96)), condensed = TRUE),
                   "cohort_96_profile", OUT, w = 10, h = 4),
           error = function(e) cat("   96-profile plot skipped:", conditionMessage(e), "\n"))
  
  ## ---- 2b. de novo NMF ------------------------------------------------
  nmf <- NULL; n_s <- ncol(m96)
  if (n_s >= 5 && requireNamespace("NMF", quietly = TRUE)) {
    rk <- max(2L, min(rank_arg, n_s - 1L))
    cat(sprintf("-> de novo NMF: rank=%d, 50 runs\n", rk))
    nmf <- tryCatch(extract_signatures(m96 + 1e-4, rank = rk, nrun = 50),
                    error = function(e) { cat("   [WARNING] NMF failed:", conditionMessage(e), "\n"); NULL })
  } else cat("-> de novo NMF skipped (needs >= 5 samples and the NMF package)\n")
  if (!is.null(nmf)) {
    colnames(nmf$signatures) <- paste0("DeNovo", seq_len(ncol(nmf$signatures)))
    rownames(nmf$contribution) <- colnames(nmf$signatures)
    fwrite(data.frame(mut = rownames(nmf$signatures), nmf$signatures, check.names = FALSE),
           file.path(OUT, "de_novo_signatures.tsv"), sep = "\t")
    fwrite(data.frame(signature = rownames(nmf$contribution), nmf$contribution, check.names = FALSE),
           file.path(OUT, "de_novo_contribution.tsv"), sep = "\t")
    tryCatch(vp_save(plot_96_profile(nmf$signatures, condensed = TRUE), "denovo_signature_profiles",
                     OUT, w = 10, h = 2 + 1.6 * ncol(nmf$signatures)),
             error = function(e) cat("   de novo profile plot skipped:", conditionMessage(e), "\n"))
  }
  
  ## ---- 2c. refit to COSMIC (strict) -----------------------------------
  W <- NULL
  if (!is.null(cosmic_ref)) {
    if (!all(rownames(m96) %in% rownames(cosmic_ref)))
      stop("Context naming mismatch between matrix and COSMIC reference (", type_name, ")")
    ref <- cosmic_ref[rownames(m96), , drop = FALSE]
    fit <- tryCatch(fit_to_signatures_strict(m96, ref, max_delta = 0.004)$fit_res,
                    error = function(e) fit_to_signatures(m96, ref))
    Wabs <- t(fit$contribution)                                # rows = samples, cols = signatures
    Wabs <- Wabs[, colSums(Wabs) > 0, drop = FALSE]
    rs <- rowSums(Wabs); rs[rs == 0] <- 1
    W <- sweep(Wabs, 1, rs, "/")
    fwrite(data.frame(sample = rownames(W), W, check.names = FALSE), file.path(OUT, "signature_exposures.tsv"), sep = "\t")
    fwrite(data.frame(sample = rownames(Wabs), Wabs, check.names = FALSE), file.path(OUT, "signature_exposures_absolute.tsv"), sep = "\t")
    cs <- cos_cols(m96, fit$reconstructed[rownames(m96), colnames(m96), drop = FALSE])
    fq <- data.frame(sample = colnames(m96), n_snv = colSums(m96), cosine_observed_vs_reconstructed = cs)
    fwrite(fq, file.path(OUT, "signature_fit_quality.csv"))
    p <- ggplot(fq, aes(n_snv, cosine_observed_vs_reconstructed)) + geom_point(size = 2, colour = "steelblue4") +
      geom_hline(yintercept = 0.90, linetype = 2, colour = "firebrick") + scale_x_log10() + theme_bw() +
      labs(title = sprintf("Signature fit quality (%s)", tag), x = "SNVs per sample (log10)",
           y = "Cosine similarity, observed vs reconstructed",
           subtitle = "Samples with few SNVs fit poorly; interpret exposures with care")
    vp_save(p, "fit_quality", OUT, w = 7, h = 5)
    if (!is.null(nmf))
      tryCatch({
        cm <- cos_sim_matrix(nmf$signatures, ref)
        vp_save(plot_cosine_heatmap(cm, cluster_rows = TRUE), "denovo_vs_cosmic_cosine", OUT, w = 14, h = 4 + 0.5 * nrow(cm))
      }, error = function(e) cat("   cosine heatmap skipped:", conditionMessage(e), "\n"))
  } else if (!is.null(nmf)) {
    W <- t(nmf$contribution); rs <- rowSums(W); rs[rs == 0] <- 1; W <- sweep(W, 1, rs, "/")
    fwrite(data.frame(sample = rownames(W), W, check.names = FALSE), file.path(OUT, "signature_exposures.tsv"), sep = "\t")
    cat("-> no COSMIC reference -> de novo exposures only\n")
  }
  if (is.null(W)) { cat("[WARNING] no exposures produced for", type_name, "\n"); next }
  
  ## ---- 3. exposure plots ----------------------------------------------
  keep <- colnames(W)[colMeans(W) >= 0.01]
  Wp <- W[, keep, drop = FALSE]; Wp <- cbind(Wp, Other = pmax(0, 1 - rowSums(Wp)))
  ord <- if (ncol(Wp) > 1) order(max.col(Wp[, -ncol(Wp), drop = FALSE], ties.method = "first"), -apply(Wp, 1, max)) else seq_len(nrow(Wp))
  df <- melt(as.data.table(Wp, keep.rownames = "Sample"), id.vars = "Sample",
             variable.name = "Signature", value.name = "Exposure")
  df[, Sample := factor(Sample, levels = rownames(Wp)[ord])]
  p <- ggplot(df, aes(Sample, Exposure, fill = Signature)) + geom_col(width = 0.9) + theme_bw() + vp_xtheme(nrow(Wp)) +
    labs(title = sprintf("Mutational signature exposures (%s)", tag), x = NULL, y = "Relative contribution",
         subtitle = "Signatures with mean exposure < 1% pooled into 'Other'")
  vp_save(p, "signature_barplot", OUT, w = 12, h = 6)
  if (file.exists(file.path(OUT, "signature_exposures_absolute.tsv"))) {
    Wa <- as.matrix(fread(file.path(OUT, "signature_exposures_absolute.tsv"), data.table = FALSE, check.names = FALSE)[, -1])
    rownames(Wa) <- rownames(W)
    da <- melt(as.data.table(Wa[, intersect(colnames(Wa), keep), drop = FALSE], keep.rownames = "Sample"),
               id.vars = "Sample", variable.name = "Signature", value.name = "Mutations")
    pa <- ggplot(da, aes(Sample, Mutations, fill = Signature)) + geom_col() + theme_bw() + vp_xtheme(nrow(Wa)) +
      labs(title = sprintf("Absolute signature contributions (%s)", tag), x = NULL, y = "Mutations")
    vp_save(pa, "signature_absolute", OUT, w = 12, h = 6)
  }
  if (nrow(W) >= 2 && ncol(W) >= 2)
    vp_heatmap(t(W[, colSums(W) > 0, drop = FALSE]), "signature_heatmap", OUT, w = 10, h = 8,
               main = sprintf("Signature exposures (%s)", tag), show_colnames = nrow(W) <= 60, fontsize_col = 6)
  
  meta <- if (exists("read_meta", mode = "function")) tryCatch(read_meta(), error = function(e) NULL) else NULL
  if (!is.null(meta) && "SampleName" %in% names(meta)) {
    lbl <- setdiff(names(meta), "SampleName")
    cs2 <- intersect(rownames(W), meta$SampleName)
    if (length(cs2) >= 2 && length(lbl) >= 1L) {
      grp <- meta[[lbl[1]]][match(cs2, meta$SampleName)]
      if (length(unique(grp)) >= 2) {
        agg <- t(apply(W[cs2, , drop = FALSE], 2, function(v) tapply(v, grp, mean)))
        vp_heatmap(agg, "signature_subtype_heatmap", OUT, w = 8, h = 7, cluster_rows = nrow(agg) > 1,
                   cluster_cols = ncol(agg) > 1, main = sprintf("Mean exposure by %s (%s)", lbl[1], tag))
      }
    }
  }
  cat(sprintf("-> B1 (%s) done -> %s\n", type_name, OUT))
}
if (!found_any) stop("No *.annM.sift.vcf or *.annH.sift.vcf found under ", ROOT)














##Code1
# ## B1_mutational_signatures.R
# ## Consumes: mergedWide_*_sift_all.tsv, or an annotated VCF for the 96-channel matrix.
# ## Args     : [1] workDir  [2] rLib  [3] binPath  [4] results subfolder
# ## =====================================================================
# 
# myargs <- commandArgs(trailingOnly = TRUE)
# 
# cat("====================================================\n")
# cat("B1_mutational_signatures: Starting Execution\n")
# cat("----------------------------------------------------\n")
# cat("myargs[1] (Working Directory)  : ", myargs[1], "\n", sep="")
# cat("myargs[2] (R Libraries Path)   : ", myargs[2], "\n", sep="")
# cat("myargs[3] (Bin Path)           : ", myargs[3], "\n", sep="")
# cat("myargs[4] (Cosmic File Path)           : ", myargs[3], "\n", sep="")
# 
# cat("====================================================\n")
# if (length(myargs) < 4) {
#   stop("Usage: Rscript B1_mutational_signatures.R <workDir> <rLib> <binPath> <cosmicPath>")
# }
# workDir    <- myargs[1]
# rLib       <- myargs[2]
# binPath    <- myargs[3]
# cosmicPath <- myargs[4]
# 
# setwd(file.path(workDir))
# cat("-> Working directory successfully set to:", getwd(), "\n")
# cat("-> Setting R library paths...\n")
# # Ensure custom library path comes first
# .libPaths(c(rLib, .libPaths()))
# 
# # Source common utility functions
# common_path <- file.path(binPath, "00_common.R")
# 
# cat("Sourcing common utilities from:", common_path, "\n")
# source(common_path)
# 
# cat("Loading Libraries...\n")
# required_libs <- c("data.table", "ggplot2", "reshape2", "MutationalPatterns","VariantAnnotation")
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
# # Define the analysis types to check for
# analysis_types <- list(
#   Somatic = list(
#     pattern     = "\\.annM\\.sift\\.vcf$", 
#     matrix_file = "mut_matrix_96_somatic.tsv", 
#     out_sub     = "ML_Results/B1_signatures_somatic"
#   ),
#   Germline = list(
#     pattern     = "\\.annH\\.sift\\.vcf$", 
#     matrix_file = "mut_matrix_96_germline.tsv", 
#     out_sub     = "ML_Results/B1_signatures_germline"
#   )
# )
# found_any <- FALSE
# 
# 
# # Loop through both types dynamically
# for (type_name in names(analysis_types)) {
#   cfg <- analysis_types[[type_name]]
#   
#   vcf_files <- list.files(workDir, pattern = cfg$pattern, full.names = TRUE, recursive = TRUE)
#   
#   if (length(vcf_files) == 0) {
#     cat(sprintf("-> No %s VCF files (%s) found. Skipping %s analysis.\n", type_name, cfg$pattern, type_name))
#     next
#   }
#   
#   found_any <- TRUE
#   cat(sprintf("\n====================================================\n"))
#   cat(sprintf("--> Processing %s: Found %d VCF files\n", type_name, length(vcf_files)))
#   cat(sprintf("====================================================\n"))
#   
#   OUT <- file.path(workDir, cfg$out_sub)
#   dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
#   
#   COUNTS96 <- file.path(workDir, cfg$matrix_file)
#   
#   # ---- 1. Build or Load 96-channel matrix for this type --------------
#   if (!file.exists(COUNTS96)) {
#     cat(sprintf("-> 96-channel matrix for %s not found. Building from VCFs...\n", type_name))
#     
#     suppressPackageStartupMessages({
#       library(MutationalPatterns, lib.loc = rLib)
#       library(VariantAnnotation, lib.loc = rLib)
#     })
#     
#     grl_list <- list()
#     for (f in vcf_files) {
#       sample_name <- sub(cfg$pattern, "", basename(f))
#       cat(sprintf("   - Parsing (%s): %s\n", type_name, sample_name))
#       
#       tryCatch({
#         vcf <- readVcf(f, genome = "hg38")
#         # Extract SNVs
#         snv_gr <- get_mut_type(rowRanges(vcf), type = "snv",predefined_dbs_mbs = TRUE)
#         # FIX: Keep only standard human chromosomes (chr1-22, X, Y or 1-22, X, Y)
#         standard_chroms <- c(paste0("chr", c(1:22, "X", "Y")), as.character(1:22), "X", "Y")
#         snv_gr <- GenomeInfoDb::keepSeqlevels(snv_gr, intersect(seqlevels(snv_gr), standard_chroms), pruning.mode = "coarse")
#         grl_list[[sample_name]] <- snv_gr
#         #grl_list[[sample_name]] <- get_mut_type(rowRanges(vcf), type = "snv")
#       }, error = function(e) {
#         cat(sprintf("   [WARNING] Failed to parse VCF for %s: %s\n", sample_name, conditionMessage(e)))
#       })
#     }
#     
#     if (length(grl_list) == 0) {
#       cat(sprintf("   [ERROR] No %s VCF files could be successfully parsed. Skipping.\n", type_name))
#       next
#     }
#     
#     
#     m96 <- mut_matrix(vcf_list = grl_list, ref_genome = "BSgenome.Hsapiens.UCSC.hg38")
#     fwrite(data.frame(mut = rownames(m96), m96, check.names = FALSE), COUNTS96, sep = "\t")
#   }
#   
#   m96_dt <- fread(COUNTS96, data.table = FALSE, check.names = FALSE)
#   m96 <- as.matrix(m96_dt[, -1, drop = FALSE])
#   rownames(m96) <- m96_dt[[1]]
# 
#   m96 <- m96[rowSums(m96) > 0, colSums(m96) > 0, drop = FALSE]
#   cat(sprintf("-> 96-channel matrix (%s): %d contexts x %d samples\n", type_name, nrow(m96), ncol(m96)))
#   
#   # ---- 2. Fit to reference signatures + de novo extraction ----------
#   COSMIC <- cosmicPath
#   if (!file.exists(COSMIC)) {
#     cat("[WARNING] COSMIC signatures file not found at:", COSMIC, "\n")
#     cat("[WARNING] Skipping reference signature fitting and performing de novo extraction only.\n")
#   } else {
#     cat("-> Using COSMIC signatures file:", COSMIC, "\n")
#   }
#   
#   if (!requireNamespace("MutationalPatterns", quietly = TRUE, lib.loc = rLib)) {
#     library(MutationalPatterns, lib.loc = rLib)
#   }
#   
#   nmf <- extract_signatures(m96, rank = 6, nrun = 200)
#   
#   # fwrite(data.frame(mut = rownames(nmf$signatures), nmf$signatures),
#   #        file.path(OUT, "de_novo_signatures.tsv"), sep = "\t")
#   dn_sigs <- as.data.frame(nmf$signatures, check.names = FALSE)
#   if (is.null(rownames(dn_sigs)) || length(rownames(dn_sigs)) == 0) {
#     rownames(dn_sigs) <- paste0("MutContext_", seq_len(nrow(dn_sigs)))
#   }
#   fwrite(data.frame(mut = rownames(dn_sigs), dn_sigs, check.names = FALSE),
#          file.path(OUT, "de_novo_signatures.tsv"), sep = "\t")
#   ###
#   dn_contrib <- as.data.frame(nmf$contribution, check.names = FALSE)
#   if (is.null(rownames(dn_contrib)) || length(rownames(dn_contrib)) == 0) {
#     rownames(dn_contrib) <- paste0("Sig", seq_len(nrow(dn_contrib)))
#   }
#   fwrite(data.frame(signature = rownames(dn_contrib), dn_contrib, check.names = FALSE),
#          file.path(OUT, "de_novo_contribution.tsv"), sep = "\t")
#   # fwrite(data.frame(signature = rownames(nmf$contribution), nmf$contribution, check.names = FALSE),
#   #        file.path(OUT, "de_novo_contribution.tsv"), sep = "\t")
#   
#   if (file.exists(COSMIC)) {
#     ref_dt <- fread(COSMIC, data.table = FALSE, check.names = FALSE)
#     ref <- as.matrix(ref_dt[, -1, drop = FALSE])
#     rownames(ref) <- ref_dt[[1]]
#     
#     if (!all(rownames(m96) %in% rownames(ref)))
#       stop("Context naming mismatch between matrix and COSMIC reference (", type_name, ")")
#     
#     ref <- ref[rownames(m96), , drop = FALSE]
#     
#     fit <- fit_to_signatures(m96, ref)
#     W   <- as.data.frame(t(fit$contribution), check.names = FALSE) #rows = signatures, columns = samples
#     row_sums <- rowSums(W)
#     row_sums[row_sums == 0] <- 1  # guard against zero division
#     W <- sweep(W, 1, row_sums, "/")
#     
#     fwrite(data.frame(sample = rownames(W), W, check.names = FALSE), file.path(OUT, "signature_exposures.tsv"), sep = "\t")
#     
#     rec_mat <- fit$reconstructed
#     fwrite(data.frame(sample = colnames(m96),
#                       cosine_observed_vs_reconstructed = diag(cos_sim_matrix(m96, rec_mat))),
#            file.path(OUT, "signature_fit_quality.csv"))
#   } else {
#     W <- as.data.frame(t(nmf$contribution), check.names = FALSE) #rows = samples, columns = signatures
#     rs <- rowSums(W); rs[rs == 0] <- 1
#     W <- sweep(W, 1, rs, "/")
#     fwrite(data.frame(sample = rownames(W), W, check.names = FALSE),
#            file.path(OUT, "signature_exposures.tsv"), sep = "\t")
#     cat("-> WARNING: no COSMIC reference file found -> de novo extraction only\n")
#   }
#   
#   # ---- 3. Plots --------------------------------------------------------
#   df <- as.data.frame(melt(as.matrix(W), varnames = c("Sample", "Signature"), value.name = "Exposure"))
#   p <- ggplot(df, aes(Sample, Exposure, fill = Signature)) + geom_col() +
#     labs(title = sprintf("Mutational signature exposures (%s)", type_name)) + theme_bw() +
#     theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 6))
#   save_png(p, "signature_barplot.png", OUT, w = 12, h = 6)
#   
#   sub <- tryCatch(read_meta(), error = function(e) NULL)
#   if (!is.null(sub) && "SampleName" %in% names(sub)) {
#     lbl <- setdiff(names(sub), "SampleName")
#     cs  <- intersect(rownames(W), sub$SampleName)
#     if (length(cs) >= 2 && length(lbl) == 1L && !is.na(lbl[1])) {
#       grp <- sub[[lbl]][match(cs, sub$SampleName)]
#       agg <- t(apply(W[cs, , drop = FALSE], 2, function(v) tapply(v, grp, mean)))
#       if (requireNamespace("pheatmap", quietly = TRUE)) {
#         library(pheatmap, lib.loc = rLib)
#         png(file.path(OUT, "signature_subtype_heatmap.png"), width = 2000, height = 1600, res = 300)
#         pheatmap(agg, cluster_rows = TRUE, cluster_cols = TRUE,
#                  main = sprintf("Signature exposure by group (%s)", type_name))
#         dev.off()
#       }
#     }
#   }
#   
#   cat(sprintf("-> B1 (%s) done -> %s\n", type_name, OUT))
# }
# 
# if (!found_any) {
#   stop("ERROR: No matching VCF files (*.annM.sift.vcf or *.annH.sift.vcf) were found in: ", workDir)
# }

#====================================================================================
# SUB_RES <- file.path(workDir, subResName)
# OUT <- file.path(workDir, "ML_Results/B1_signatures"); 
# dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
# cat("-> SUB_RES (Data Input Directory) :", SUB_RES, "\n")
# cat("-> OUT (Model Results Directory)  :", OUT, "\n")
# cat("----------------------------------------------------\n")
# 
# ## ---- 1. build the 96-channel matrix if the pipeline has not exported it
# COUNTS96 <- file.path(ROOT, "mut_matrix_96.tsv")
# if (!file.exists(COUNTS96)) {
#   cat("-> 96-channel matrix not found. Building from VCF using MutationalPatterns...\n")
#   extra_libs <- c("MutationalPatterns", "VariantAnnotation")
#   for (pkg in extra_libs) {
#     ok <- tryCatch({
#       suppressPackageStartupMessages(library(pkg, character.only = TRUE, lib.loc = rLib))
#       TRUE
#     }, error = function(e) {
#       tryCatch({
#         suppressPackageStartupMessages(library(pkg, character.only = TRUE))
#         TRUE
#       }, error = function(e2) {
#         cat("ERROR: Failed to load", pkg, "--", conditionMessage(e2), "\n")
#         FALSE
#       })
#     })
#     if (!ok) quit(status = 1)
#   }
#   
#   
#   vcf <- readVcf(file.path(ROOT, "cohort.annH.sift.vcf"))
#   if (!file.exists(vcf_file)) stop("Missing VCF file for mutational signature analysis: ", vcf_file)
#   
#   grl <- get_mut_type(rowRanges(vcf), type = "snv")   # SNP-only, 96 trinucleotide contexts
#   m96 <- mut_matrix(vcf_list = list(cohort = grl),
#                     ref_genome = "BSgenome.Hsapiens.UCSC.hg38")
#   fwrite(data.frame(mut = rownames(m96), m96), COUNTS96, sep = "\t")
# }
# m96 <- as.matrix(fread(COUNTS96, data.table = FALSE, row.names = 1))
# m96 <- m96[rowSums(m96) > 0, ]
# msg("96-channel matrix: ", nrow(m96), " contexts x ", ncol(m96), " samples")
# 
# ## ---- 2. fit to reference signatures + de novo extraction --------------
# COSMIC <- file.path(ROOT, "reference/COSMIC_v3.3_SBS_GRCh38.txt")
# nmf <- extract_signatures(m96, rank = 6, nrun = 200)
# fwrite(data.frame(mut = rownames(nmf$signatures), nmf$signatures),
#        file.path(OUT, "de_novo_signatures.tsv"), sep = "\t")
# 
# if (file.exists(COSMIC)) {
#   ref <- as.matrix(fread(COSMIC, data.table = FALSE, row.names = 1))
#   fit <- fit_to_signatures(m96, ref)
#   W   <- as.data.frame(fit$contribution)
#   W   <- sweep(W, 2, colSums(W), "/")                     # relative exposures
#   fwrite(data.frame(sample = rownames(W), W),
#          file.path(OUT, "signature_exposures.tsv"), sep = "\t")
#   rec <- fit_to_signatures(m96, ref, type = "regular")$reconstructed
#   fwrite(data.frame(sample = colnames(m96),
#                     cosine_observed_vs_reconstructed = diag(cos_sim_matrix(m96, rec))),
#          file.path(OUT, "signature_fit_quality.csv"))
# } else {
#   W <- as.data.frame(t(nmf$contribution))
#   fwrite(data.frame(sample = rownames(W), W),
#          file.path(OUT, "signature_exposures.tsv"), sep = "\t")
#   msg("no COSMIC reference file -> de novo extraction only")
# }
# 
# ## ---- 3. plots ----------------------------------------------------------
# df <- melt(as.data.frame(W), varnames = c("Sample", "Signature"), value.name = "Exposure")
# p <- ggplot(df, aes(Sample, Exposure, fill = Signature)) + geom_col() +
#   labs(title = "Mutational signature exposures") + theme_bw() +
#   theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 6))
# save_png(p, "signature_barplot.png", OUT, w = 12, h = 6)
# 
# sub <- read_meta(); lbl <- setdiff(names(sub), "SampleName")[1]
# cs  <- intersect(rownames(W), sub$SampleName)
# if (length(cs) > 4) {
#   grp <- sub[[lbl]][match(cs, sub$SampleName)]
#   agg <- t(apply(W[cs, , drop = FALSE], 2, function(v) tapply(v, grp, mean)))
#   png(file.path(OUT, "signature_subtype_heatmap.png"), width = 2000, height = 1600, res = 300)
#   pheatmap(agg, cluster_rows = TRUE, cluster_cols = TRUE,
#            main = "Signature exposure by group"); dev.off()
# }
# msg("B1 done -> ", OUT)