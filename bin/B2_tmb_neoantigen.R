## =====================================================================
## B2_tmb_neoantigen.R  (revised)
## Purpose : (1) tumour mutational burden per sample, split by variant class;
##           (2) candidate neo-epitope peptides from missense variants and, if a
##               peptide-MHC predictor + HLA types are supplied, binding predictions.
## Input   : mergedLong_{vep_}annM_sift_all.tsv (somatic)  [preferred]
##           mergedLong_{vep_}annH_sift_all.tsv (germline) [fallback, exploratory only]
##           NEW (neoantigens): reference/protein.fa (Ensembl pep.all.fa, env VP_PEP_FASTA),
##                              hla_types.tsv, PYTHON_PREDICTOR env var
## Usage   : Rscript B2_tmb_neoantigen.R <workDir> <rLib> <binPath>
## Env     : VP_CAPTURE_MB (default 34.4; use ~2800 for WGS), VP_PEP_FASTA, PYTHON_PREDICTOR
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
ROOT <- normalizePath(workDir); 
RES <- file.path(ROOT, "ML_Results")

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
OUT <- file.path(RES, "B2_tmb_neo"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

V <- vp_load_variants("auto", annot = "vep"); d <- V$data; SET <- V$set
cav <- vp_caveat(SET)
if (nzchar(cav)) { msg(cav); writeLines(cav, file.path(OUT, "B2_CAVEAT.txt")) }
if (all(is.na(d$vp_csq))) stop("No consequence column found. Columns: ", paste(head(names(d), 40), collapse = ", "))
if (any(!is.na(d$vp_pos))) d <- unique(d, by = c("vp_sample", "vp_key"))

if (SET == "germline") {                                   # remove common polymorphisms if AF is annotated
  if (any(!is.na(d$vp_af))) { d <- d[is.na(vp_af) | vp_af < 1e-3]; msg("germline mode: kept variants with population AF < 0.001") }
  else msg("WARNING: no population-AF column -> burden includes common germline variants")
}
all_samples <- sort(unique(d$vp_sample))
coding <- d[vp_class != "non_coding_or_other"]
msg(nrow(coding), " coding variants across ", uniqueN(coding$vp_sample), " of ", length(all_samples), " samples")

## ---- TMB ---------------------------------------------------------------
CAP_MB <- as.numeric(Sys.getenv("VP_CAPTURE_MB", "34.4"))
ALLC <- c("missense", "nonsense", "frameshift", "splice_site", "start_stop_lost", "inframe_indel", "synonymous")
cc <- dcast(coding[, .N, by = .(vp_sample, vp_class)], vp_sample ~ vp_class, value.var = "N", fill = 0)
cc <- merge(data.table(vp_sample = all_samples), cc, by = "vp_sample", all.x = TRUE)
for (j in setdiff(ALLC, names(cc))) cc[, (j) := 0L]
for (j in ALLC) set(cc, which(is.na(cc[[j]])), j, 0L)
cc[, n_mutations := rowSums(.SD), .SDcols = NONSYN]            # non-synonymous SNV + indel
cc[, tmb_per_mb := n_mutations / CAP_MB]
cc[, tmb_incl_synonymous_per_mb := (n_mutations + synonymous) / CAP_MB]
cc[, tmb_class := ifelse(tmb_per_mb >= 10, "TMB-high (>=10/Mb)", "TMB-low")]
setnames(cc, "vp_sample", "sample")
tmb <- cc[, c("sample", "n_mutations", "tmb_per_mb", "tmb_incl_synonymous_per_mb", "tmb_class", ALLC), with = FALSE]
fwrite(tmb, file.path(OUT, "tmb_per_sample.tsv"), sep = "\t")
fwrite(cc[, c("sample", ALLC, "n_mutations", "tmb_per_mb"), with = FALSE],
       file.path(OUT, "variant_class_counts_per_sample.tsv"), sep = "\t")          # block for C2

sub_t <- sprintf("%s calls; capture = %.1f Mb%s", SET, CAP_MB, if (SET == "germline") "  [burden of rare germline variants, not TMB]" else "")
ttl   <- if (SET == "germline") "Rare coding germline variant burden" else "Tumour mutational burden"
p1 <- ggplot(tmb, aes(reorder(sample, tmb_per_mb), tmb_per_mb, fill = tmb_class)) + geom_col() +
  geom_hline(yintercept = 10, linetype = 2, colour = "grey30") +
  scale_fill_manual(values = c("TMB-low" = "grey60", "TMB-high (>=10/Mb)" = "purple4")) +
  labs(title = ttl, subtitle = sub_t, x = NULL, y = "Non-synonymous mutations per Mb", fill = NULL) +
  theme_bw() + vp_xtheme(nrow(tmb))
vp_save(p1, "tmb_barplot", OUT, w = 10, h = 5)

lc <- melt(cc[, c("sample", ALLC), with = FALSE], id.vars = "sample", variable.name = "Class", value.name = "n")
lc[, sample := factor(sample, levels = tmb[order(tmb_per_mb), sample])]
p2 <- ggplot(lc, aes(sample, n, fill = Class)) + geom_col() + theme_bw() + vp_xtheme(nrow(tmb)) +
  labs(title = "Coding variants by class", x = NULL, y = "Variants")
vp_save(p2, "tmb_variant_classes", OUT, w = 11, h = 5)
if (nrow(tmb) >= 3) {
  p3 <- ggplot(tmb, aes(tmb_per_mb)) + geom_histogram(bins = 30, fill = "purple4", colour = "white") +
    geom_vline(xintercept = 10, linetype = 2) + theme_bw() +
    labs(title = "Cohort distribution of TMB", x = "Mutations per Mb", y = "Samples")
  vp_save(p3, "tmb_distribution", OUT, w = 6, h = 4)
}

## ---- neoantigen candidate peptides --------------------------------------
PEP  <- Sys.getenv("VP_PEP_FASTA", file.path(ROOT, "reference", "protein.fa"))
LENS <- 8:11
pep_file  <- file.path(OUT, "candidate_peptides.fa")
meta_file <- file.path(OUT, "candidate_peptides_meta.tsv")
miss <- coding[vp_class == "missense"]
have_pep <- FALSE
if (file.exists(PEP) && requireNamespace("Biostrings", quietly = TRUE) && nrow(miss)) {
  aa   <- Biostrings::readAAStringSet(PEP)
  hdr  <- names(aa)
  ensp <- sub("\\..*$", "", sub(" .*$", "", hdr))
  enst <- ifelse(grepl("transcript:", hdr), sub("\\..*$", "", sub("^.*transcript:([^ ]+).*$", "\\1", hdr)), NA_character_)
  seqs <- as.character(aa)
  pm <- vp_parse_hgvsp_missense(miss$vp_hgvsp)
  miss[, `:=`(wt = pm$wt, pos = pm$pos, mt = pm$mt)]
  miss[, tx_id := sub("\\..*$", "", vp_tx)]
  miss[, ensp_id := ifelse(!is.na(vp_ensp), sub("\\..*$", "", vp_ensp), sub("^(ENSP[0-9]+).*$", "\\1", vp_hgvsp))]
  miss <- miss[!is.na(pos) & !is.na(mt) & mt != "*"]
  idx <- match(miss$ensp_id, ensp); i2 <- match(miss$tx_id, enst); idx[is.na(idx)] <- i2[is.na(idx)]
  keep <- !is.na(idx); msg("missense variants mapped to protein sequences: ", sum(keep), " / ", length(keep))
  miss <- miss[keep]; idx <- idx[keep]
  rows <- vector("list", nrow(miss)); n_bad <- 0L
  for (i in seq_len(nrow(miss))) {
    s <- seqs[idx[i]]; p <- miss$pos[i]
    if (p > nchar(s) || substr(s, p, p) != miss$wt[i]) { n_bad <- n_bad + 1L; next }   # wild-type residue check
    mut <- paste0(substr(s, 1, p - 1), miss$mt[i], substr(s, p + 1, nchar(s)))
    r <- rbindlist(lapply(LENS, function(L) {
      st <- seq(max(1, p - L + 1), min(p, nchar(s) - L + 1))
      if (!length(st)) return(NULL)
      data.table(start = st, len = L, mut_pep = substring(mut, st, st + L - 1), wt_pep = substring(s, st, st + L - 1))
    }))
    if (nrow(r)) { r[, row := i]; rows[[i]] <- r }
  }
  if (n_bad) msg("variants skipped because the reference residue did not match the protein FASTA: ", n_bad,
                 "  (check that FASTA and annotation use the same Ensembl release)")
  pep <- rbindlist(rows)
  if (nrow(pep)) {
    pep <- cbind(miss[pep$row, .(sample = vp_sample, gene = vp_gene, hgvsp = vp_hgvsp)], pep[, .(start, len, mut_pep, wt_pep)])
    fwrite(pep, meta_file, sep = "\t")
    up <- unique(pep$mut_pep)
    writeLines(c(rbind(paste0(">pep", seq_along(up)), up)), pep_file)
    have_pep <- TRUE
    npep <- pep[, .(candidate_peptides = uniqueN(mut_pep), missense_variants = uniqueN(paste(gene, hgvsp))), by = sample]
    fwrite(npep, file.path(OUT, "candidate_peptides_per_sample.tsv"), sep = "\t")
    p4 <- ggplot(npep, aes(reorder(sample, candidate_peptides), candidate_peptides)) + geom_col(fill = "darkcyan") +
      labs(title = "Candidate mutant 8-11mer peptides per sample", x = NULL, y = "Unique peptides") + theme_bw() + vp_xtheme(nrow(npep))
    vp_save(p4, "candidate_peptides_barplot", OUT, w = 10, h = 5)
  }
}

## ---- HLA typing + peptide-MHC binding ------------------------------------
PY  <- Sys.getenv("PYTHON_PREDICTOR", unset = "")
HLA <- file.path(ROOT, "hla_types.tsv")
if (nzchar(PY) && file.exists(HLA) && have_pep) {
  hla <- fread(HLA, data.table = FALSE); sid <- hla[[1]]
  res <- list()
  for (i in seq_len(nrow(hla))) {
    s <- sid[i]; pp <- unique(pep[sample == s, mut_pep]); if (!length(pp)) next
    al <- unlist(hla[i, -1]); al <- al[!is.na(al) & nzchar(al)]
    pf <- file.path(OUT, paste0("peptides_", s, ".fa")); of <- file.path(OUT, paste0("pmhc_", s, ".tsv"))
    writeLines(c(rbind(paste0(">", seq_along(pp)), pp)), pf)
    st <- system(sprintf("%s --peptides %s --alleles %s --out %s", PY, shQuote(pf), shQuote(paste(al, collapse = ",")), shQuote(of)))
    if (st == 0 && file.exists(of)) { x <- fread(of); x[, sample := s]; res[[s]] <- x }
  }
  if (length(res)) {
    neo <- rbindlist(res, fill = TRUE)
    pc <- vp_find_col(names(neo), c("^peptide$", "^pep", "^mut_pep")); ic <- vp_find_col(names(neo), c("^ic50$", "affinity", "^nM$"))
    if (!is.na(pc) && !is.na(ic)) {
      setnames(neo, c(pc, ic), c("peptide", "ic50"))
      neo <- neo[!is.na(ic50)]
      neo[, binder := ifelse(ic50 < 50, "strong (<50 nM)", ifelse(ic50 < 500, "weak (<500 nM)", "non-binder"))]
      neo <- merge(neo, unique(pep[, .(sample, peptide = mut_pep, gene, hgvsp, wt_pep)]), by = c("sample", "peptide"), all.x = TRUE)
      fwrite(neo, file.path(OUT, "neoantigen_predictions_all.tsv"), sep = "\t")
      nb <- neo[ic50 < 500]; fwrite(nb, file.path(OUT, "neoantigen_table.csv"))
      msg("neoantigen candidates (IC50 < 500 nM): ", nrow(nb))
      cnt <- nb[, .(neoantigens = uniqueN(peptide)), by = .(sample, binder)]
      p5 <- ggplot(cnt, aes(reorder(sample, neoantigens, sum), neoantigens, fill = binder)) + geom_col() +
        scale_fill_manual(values = c("strong (<50 nM)" = "firebrick", "weak (<500 nM)" = "orange")) +
        labs(title = "Predicted neoantigen candidates", x = NULL, y = "Unique binding peptides", fill = NULL) + theme_bw() + vp_xtheme(uniqueN(cnt$sample))
      vp_save(p5, "neoantigen_barplot", OUT, w = 10, h = 5)
      p6 <- ggplot(neo, aes(ic50)) + geom_histogram(bins = 60, fill = "grey40") + scale_x_log10() +
        geom_vline(xintercept = c(50, 500), linetype = 2, colour = "firebrick") + theme_bw() +
        labs(title = "Predicted binding affinity", x = "IC50 (nM, log10)", y = "Peptide-allele pairs")
      vp_save(p6, "neoantigen_ic50_distribution", OUT, w = 7, h = 4.5)
      sc <- merge(tmb[, .(sample, tmb_per_mb)], cnt[, .(neoantigens = sum(neoantigens)), by = sample], by = "sample", all.x = TRUE)
      sc[is.na(neoantigens), neoantigens := 0L]
      if (nrow(sc) >= 3) {
        p7 <- ggplot(sc, aes(tmb_per_mb, neoantigens)) + geom_point(size = 2) + geom_smooth(method = "lm", se = FALSE, colour = "purple4") +
          theme_bw() + labs(title = "TMB vs predicted neoantigen load", x = "TMB (mut/Mb)", y = "Neoantigen candidates")
        vp_save(p7, "tmb_vs_neoantigens", OUT, w = 6, h = 5)
      }
    } else msg("predictor output lacks recognisable peptide / IC50 columns: ", paste(names(neo), collapse = ", "))
  }
} else {
  writeLines(c("Neoantigen step pending. Missing:",
               if (!have_pep) "  - reference/protein.fa (Ensembl pep.all.fa matching your annotation release) or no mappable missense variants" else NULL,
               if (!nzchar(PY)) "  - PYTHON_PREDICTOR env var (CLI taking --peptides --alleles --out; MHCflurry / MHCnuggets / netMHCpan wrapper)" else NULL,
               if (!file.exists(HLA)) "  - hla_types.tsv (first column = sample, then one HLA allele per column) from OptiType / HLA-HD / arcasHLA" else NULL,
               "Frameshift/inframe neo-peptides are not generated here (use pVACseq with VEP Frameshift/Wildtype plugins)."),
             file.path(OUT, "B2_NEOANTIGEN_STATUS.txt"))
}
msg("B2 done -> ", OUT)







# ## B2_tmb_neoantigen.R
# ## Consumes: mergedWide_vep_annH_sift_all.tsv, hla_types.tsv, and a peptide-MHC predictor CLI.
# suppressPackageStartupMessages({library(data.table); library(ggplot2)})
# source("00_common.R")
# OUT <- file.path(RES, "B2_tmb_neo"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
# 
# v <- fread(file.path(ROOT, "mergedWide_vep_annH_sift_all.tsv"), data.table = FALSE)
# samp_col <- intersect(c("Tumor_Sample_Barcode","Sample","sample","TUMOR_SAMPLE"), names(v))[1]
# if (is.na(samp_col)) samp_col <- names(v)[1]
# eff_col  <- grep("Consequence|Variant_Classification|Annotation|EFFECT", names(v), value = TRUE)[1]
# 
# is_coding <- if (!is.na(eff_col))
#   grepl("missense|nonsense|stop_gained|frameshift|splice", v[[eff_col]], ignore.case = TRUE) else TRUE
# vc <- v[is_coding, ]
# msg(nrow(vc), " coding variants across ", uniqueN(vc[[samp_col]]), " samples")
# 
# ## ---- TMB --------------------------------------------------------------
# EXOME_MB <- 34.4                                    # adjust to your capture BED
# tmb <- as.data.table(vc)[, .(n_mutations = .N), by = c(samp_col)]
# setnames(tmb, samp_col, "sample")
# tmb[, tmb_per_mb := n_mutations / EXOME_MB]
# fwrite(tmb, file.path(OUT, "tmb_per_sample.tsv"), sep = "\t")
# 
# p <- ggplot(tmb, aes(reorder(sample, tmb_per_mb), tmb_per_mb)) + geom_col(fill = "purple4") +
#   labs(title = "Tumour mutational burden", x = NULL, y = "Mutations per Mb") +
#   theme_bw() + theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 6))
# save_png(p, "tmb_barplot.png", OUT, w = 10, h = 5)
# 
# ## ---- neoantigen candidate peptides ------------------------------------
# pep_file <- file.path(OUT, "candidate_peptides.fa")
# miss <- vc[grepl("missense", vc[[eff_col]], ignore.case = TRUE), ]
# if (all(c("HGVSp", "Protein_Sequence") %in% names(miss))) {
#   con <- file(pep_file, "w"); on.exit(close(con))
#   for (i in seq_len(nrow(miss))) {
#     s   <- miss$Protein_Sequence[i]
#     pos <- suppressWarnings(as.integer(sub(".*?(\\d+).*", "\\1", miss$HGVSp[i])))
#     if (is.na(pos) || nchar(s) < 9) next
#     for (L in 9:11) for (st in max(1, pos - L + 1):min(pos, nchar(s) - L + 1)) {
#       if (st < 1) next
#       writeLines(paste0(">", miss[[samp_col]][i], "|", miss$gene[i], "|",
#                         miss$HGVSp[i], "|", st, "|", L, "\n", substr(s, st, st + L - 1)), con)
#     }
#   }
# }
# 
# ## ---- HLA typing + peptide-MHC binding / immunogenicity ----------------
# PY <- Sys.getenv("PYTHON_PREDICTOR", unset = "")
# HLA <- file.path(ROOT, "hla_types.tsv")
# if (nzchar(PY) && file.exists(HLA) && file.exists(pep_file)) {
#   hla <- fread(HLA, data.table = FALSE)
#   for (i in seq_len(nrow(hla))) {
#     cmd <- sprintf("%s --peptides %s --alleles %s --out %s", shQuote(PY), shQuote(pep_file),
#                    shQuote(paste(hla[i, -1], collapse = ",")),
#                    shQuote(file.path(OUT, paste0("pmhc_", hla$SampleName[i], ".tsv"))))
#     system(cmd)
#   }
#   neo <- rbindlist(lapply(list.files(OUT, "^pmhc_.*tsv$", full.names = TRUE), fread), fill = TRUE)
#   if ("ic50" %in% names(neo)) neo <- neo[neo$ic50 < 500]
#   fwrite(neo, file.path(OUT, "neoantigen_table.csv"))
#   msg("neoantigen candidates: ", nrow(neo))
# } else {
#   writeLines(c("Neoantigen step pending.",
#                "Set PYTHON_PREDICTOR to a peptide-MHC predictor CLI (MHCflurry, BigMHC, MHCnuggets, netMHCpan)",
#                "and supply hla_types.tsv with one row per sample."),
#              file.path(OUT, "B2_NEOANTIGEN_STATUS.txt"))
# }
# msg("B2 done -> ", OUT)