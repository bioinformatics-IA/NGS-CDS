## =====================================================================
## 00_variant_utils.R  -- shared helpers for B1-B5, C1, C2
## Non-destructive add-on: it does NOT replace your 00_common.R. Each script
## sources 00_common.R first (if present) and then this file.
## It defines: vp_save, vp_heatmap, vp_base, vp_require, vp_find_col, vp_num,
##   vp_class, vp_standardise, vp_read_one, vp_load_variants, vp_scores, ...
## Assumed (by analogy with your annH names) somatic files are called
##   mergedLong_annM_sift_all.tsv / mergedLong_vep_annM_sift_all.tsv
## =====================================================================


suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

if (!exists("msg", mode = "function"))
  msg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n", sep = "")

NONSYN <- c("missense", "nonsense", "frameshift", "splice_site", "start_stop_lost", "inframe_indel")
TRUNC  <- c("nonsense", "frameshift", "splice_site", "start_stop_lost")

## ---- output helpers ----------------------------------------------------
vp_save <- function(p, name, dir, w = 8, h = 5, dpi = 300) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(dir, paste0(name, ".png")), p, width = w, height = h, dpi = dpi, bg = "white")
 # ggsave(file.path(dir, paste0(name, ".pdf")), p, width = w, height = h)
  invisible(p)
}

vp_heatmap <- function(mat, name, dir, w = 8, h = 7, ...) {
  if (!requireNamespace("pheatmap", quietly = TRUE)) {
    msg("pheatmap not installed -> skipped heatmap '", name, "'"); return(invisible(FALSE))
  }
  for (ext in c("png", "pdf"))
    tryCatch(pheatmap::pheatmap(mat, filename = file.path(dir, paste0(name, ".", ext)),
                                width = w, height = h, ...),
             error = function(e) msg("heatmap '", name, "' skipped: ", conditionMessage(e)))
  invisible(TRUE)
}

vp_base <- function(name, dir, expr, w = 8, h = 6) {        # base-graphics plot -> png + pdf
  expr <- substitute(expr); env <- parent.frame()
  png(file.path(dir, paste0(name, ".png")), width = w, height = h, units = "in", res = 300)
  tryCatch(eval(expr, env), finally = dev.off())
  pdf(file.path(dir, paste0(name, ".pdf")), width = w, height = h)
  tryCatch(eval(expr, env), finally = dev.off())
  invisible(TRUE)
}

vp_xtheme <- function(n) {
  if (n > 60) theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  else theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6))
}

vp_require <- function(pkgs, rLib = NA, required = TRUE) {
  if (!is.na(rLib) && nzchar(rLib) && dir.exists(rLib)) .libPaths(c(rLib, .libPaths()))
  ok <- vapply(pkgs, function(p) suppressWarnings(suppressPackageStartupMessages(
    requireNamespace(p, quietly = TRUE))), logical(1))
  if (required && !all(ok)) stop("Missing R package(s): ", paste(pkgs[!ok], collapse = ", "))
  ok
}

## ---- parsing helpers ---------------------------------------------------
vp_find_col <- function(nms, patterns) {
  for (p in patterns) { i <- grep(p, nms, ignore.case = TRUE); if (length(i)) return(nms[i[1]]) }
  NA_character_
}

## numeric parser for dbNSFP/VEP strings: "0.1;0.9", "deleterious(0.01)", "." ...
vp_num <- function(x, agg = c("max", "min", "mean")) {
  agg <- match.arg(agg)
  if (is.numeric(x)) return(as.numeric(x))
  x <- as.character(x); x[x %in% c("", ".", "NA", "-")] <- NA
  has_p <- !is.na(x) & grepl("\\([-0-9.eE+]+\\)", x)
  x[has_p] <- sub("^.*\\(([-0-9.eE+]+)\\).*$", "\\1", x[has_p])
  out <- suppressWarnings(as.numeric(x))
  multi <- which(is.na(out) & !is.na(x) & grepl("[,;|&]", x))
  if (length(multi)) {
    f <- switch(agg, max = max, min = min, mean = mean)
    out[multi] <- vapply(strsplit(x[multi], "[,;|&]"), function(z) {
      z <- suppressWarnings(as.numeric(z)); z <- z[is.finite(z)]
      if (length(z)) f(z) else NA_real_ }, numeric(1))
  }
  out
}

## SnpEff / VEP consequence -> coarse class
vp_class <- function(csq) {
  csq <- tolower(as.character(csq))
  fifelse(is.na(csq), "non_coding_or_other",
  fifelse(grepl("stop_gained|nonsense", csq), "nonsense",
  fifelse(grepl("frameshift", csq), "frameshift",
  fifelse(grepl("splice_acceptor|splice_donor|splice_site", csq), "splice_site",
  fifelse(grepl("start_lost|stop_lost|initiator_codon", csq), "start_stop_lost",
  fifelse(grepl("inframe|in_frame|conservative_.*indel|disruptive_.*indel", csq), "inframe_indel",
  fifelse(grepl("missense|non_synonymous", csq), "missense",
  fifelse(grepl("synonymous|stop_retained", csq), "synonymous",
          "non_coding_or_other"))))))))
}

VP_AA3 <- c(Ala = "A", Arg = "R", Asn = "N", Asp = "D", Cys = "C", Gln = "Q", Glu = "E", Gly = "G",
            His = "H", Ile = "I", Leu = "L", Lys = "K", Met = "M", Phe = "F", Pro = "P", Ser = "S",
            Thr = "T", Trp = "W", Tyr = "Y", Val = "V")

## "p.Arg175His" | "ENSP0000..:p.Arg175His" | "p.R175H" -> wt / pos / mt (1-letter)
vp_parse_hgvsp_missense <- function(h) {
  h <- sub("^.*:", "", as.character(h))
  h <- vapply(h, function(z) if (is.na(z)) NA_character_ else utils::URLdecode(z), character(1), USE.NAMES = FALSE)
  m <- regmatches(h, regexec("^p\\.\\(?([A-Za-z]{1,3})([0-9]+)([A-Za-z]{1,3})\\)?$", h))
  cv <- function(a) if (nchar(a) == 3) unname(VP_AA3[a]) else toupper(a)
  data.frame(
    wt  = vapply(m, function(z) if (length(z) == 4) cv(z[2]) else NA_character_, character(1)),
    pos = vapply(m, function(z) if (length(z) == 4) as.integer(z[3]) else NA_integer_, integer(1)),
    mt  = vapply(m, function(z) if (length(z) == 4) cv(z[4]) else NA_character_, character(1)),
    stringsAsFactors = FALSE)
}

## ---- column mapping for merged tables ----------------------------------
VP_PATTERNS <- list(
  sample = c("^Tumor_Sample_Barcode$", "^SampleName$", "^Sample_?Name$", "^Sample$", "^Sample_?ID$", "^Indiv$"),
  chrom  = c("^CHROM$", "^#CHROM$", "^Chromosome$", "^CHR$", "^contig$"),
  pos    = c("^POS$", "^Start_Position$", "^position$"),
  ref    = c("^REF$", "^Reference_Allele$"),
  alt    = c("^ALT$", "^Tumor_Seq_Allele2$"),
  gene   = c("^SYMBOL$", "^ANN\\[0\\]\\.GENE$", "^EFF\\[0\\]\\.GENE$", "^Gene_?Name$", "^Hugo_Symbol$", "^GENE$", "^SYMBOL_SIMPLE$"),
  csq    = c("^Consequence$", "^ANN\\[0\\]\\.EFFECT$", "^EFF\\[0\\]\\.EFFECT$", "^Variant_Classification$", "^EFFECT$", "^Annotation$"),
  impact = c("^IMPACT$", "^ANN\\[0\\]\\.IMPACT$", "^EFF\\[0\\]\\.IMPACT$"),
  hgvsp  = c("^HGVSp$", "^ANN\\[0\\]\\.HGVS_P$", "^HGVS_P$", "^HGVSp_Short$"),
  tx     = c("^Feature$", "^ANN\\[0\\]\\.FEATUREID$", "^FEATUREID$", "^Transcript"),
  ensp   = c("^ENSP$"),
  filter = c("^FILTER$"),
  af     = c("gnomAD.*(_|\\.)AF$", "gnomAD.*AF_popmax", "^MAX_AF$", "ExAC.*AF$", "1000G.*AF$"),
  clnsig = c("^CLNSIG$", "CLNSIG$"))

vp_standardise <- function(d) {
  d <- as.data.table(d); nm <- names(d)
  cols <- vapply(names(VP_PATTERNS), function(k) vp_find_col(nm, VP_PATTERNS[[k]]), character(1))
  setv <- function(new, k, conv = as.character) {
    v <- if (!is.na(cols[[k]])) conv(d[[cols[[k]]]]) else rep(NA, nrow(d))
    set(d, j = new, value = v)
  }
  blank2na <- function(x) { x <- as.character(x); x[!nzchar(x)] <- NA; x }
  setv("vp_sample", "sample")
  setv("vp_chrom", "chrom", function(x) sub("^chr", "", as.character(x), ignore.case = TRUE))
  setv("vp_pos", "pos", function(x) suppressWarnings(as.integer(x)))
  setv("vp_ref", "ref"); setv("vp_alt", "alt")
  setv("vp_gene", "gene", blank2na); setv("vp_csq", "csq", blank2na)
  setv("vp_impact", "impact", blank2na); setv("vp_hgvsp", "hgvsp", blank2na)
  setv("vp_tx", "tx", blank2na); setv("vp_ensp", "ensp", blank2na)
  setv("vp_filter", "filter", blank2na); setv("vp_clnsig", "clnsig", blank2na)
  setv("vp_af", "af", function(x) vp_num(x, "max"))
  d[, vp_key := paste(vp_chrom, vp_pos, vp_ref, vp_alt, sep = ":")]
  d[, vp_class := vp_class(vp_csq)]
  attr(d, "vp_cols") <- cols
  d
}

## wide table (variants x per-sample genotype columns) -> long table of carriers
vp_wide_to_long <- function(d) {
  d <- as.data.table(d)
  gt_re <- "^[0-9.]+[/|][0-9.]+"
  is_gt <- vapply(d, function(x) {
    x <- as.character(x); x <- x[!is.na(x) & nzchar(x)]
    if (!length(x)) FALSE else mean(grepl(gt_re, head(x, 300))) >= 0.9 }, logical(1))
  gtc <- names(d)[is_gt]
  if (!length(gtc)) return(NULL)
  idc <- setdiff(names(d), gtc)
  out <- lapply(gtc, function(cn) {
    g <- as.character(d[[cn]])
    r <- which(grepl(gt_re, g) & !grepl("^(0[/|]0|\\.[/|]\\.)", g))
    if (!length(r)) return(NULL)
    x <- d[r, ..idc]; x[, SampleName := sub("(\\.|:)?GT$", "", cn)]; x[, GT := g[r]]; x
  })
  rbindlist(out, fill = TRUE)
}

vp_locate <- function(kind, set, annot, root = ROOT) {
  tag <- if (set == "germline") "annH" else "annM"
  pat <- sprintf("^merged%s_%s%s_sift_all\\.tsv$", kind, if (annot == "vep") "vep_" else "", tag)
  f <- list.files(root, pattern = pat, full.names = TRUE, recursive = TRUE)
  f <- f[!grepl("/ML_Results/", f)]
  f <- f[order(nchar(f))]
  if (length(f)) f[1] else NA_character_
}

## one annotator x one call set -> standardised long data.table (or NULL)
vp_read_one <- function(set, annot, root = ROOT, pass_only = TRUE) {
  f <- vp_locate("Long", set, annot, root); how <- "Long"
  if (is.na(f)) { f <- vp_locate("Wide", set, annot, root); how <- "Wide" }
  if (is.na(f)) return(NULL)
  d <- fread(f, data.table = TRUE, check.names = FALSE, showProgress = FALSE,
             na.strings = c("", "NA", "."))
  if (how == "Wide" || is.na(vp_find_col(names(d), VP_PATTERNS$sample))) {
    dl <- vp_wide_to_long(d)
    if (is.null(dl)) stop("No sample column and no genotype columns in ", f, ". Columns: ",
                          paste(head(names(d), 40), collapse = ", "))
    d <- dl
  }
  d <- vp_standardise(d)
  if (pass_only && any(!is.na(d$vp_filter))) d <- d[is.na(vp_filter) | vp_filter == "PASS"]
  attr(d, "vp_file") <- f; attr(d, "vp_how") <- how
  d
}

vp_load_variants <- function(set = c("auto", "somatic", "germline"), annot = c("vep", "snpeff"), root = ROOT) {
  set <- match.arg(set); annot <- match.arg(annot)
  sets <- if (set == "auto") c("somatic", "germline") else set
  annots <- c(annot, setdiff(c("vep", "snpeff"), annot))
  for (s in sets) for (a in annots) {
    d <- vp_read_one(s, a, root)
    if (!is.null(d)) {
      msg("variant table: ", basename(attr(d, "vp_file")), " [", s, ", ", a, ", ",
          attr(d, "vp_how"), "]  rows=", nrow(d), "  samples=", uniqueN(d$vp_sample))
      return(list(data = d, set = s, annot = a, file = attr(d, "vp_file")))
    }
  }
  stop("No mergedLong/mergedWide_*_sift_all.tsv found under ", root)
}

vp_caveat <- function(set) if (set == "germline")
  paste("CAVEAT: only GERMLINE (HaplotypeCaller / annH) calls were found. Germline variants describe",
        "inherited variation (ancestry, relatedness), not tumour mutagenesis. Results are exploratory",
        "and must not be read as somatic TMB / signatures / drivers / tissue of origin.") else ""

## ---- deleteriousness scores (direction handled in B4/B5) ----------------
VP_SCORE_SPEC <- data.table(
  name    = c("CADD", "REVEL", "MetaSVM", "PolyPhen2", "SIFT", "MutationAssessor", "PROVEAN", "GERP", "phyloP"),
  pattern = c("CADD_phred(_hg19)?$|CADD_PHRED$", "(^|_)REVEL(_score)?$", "MetaSVM_score$",
              "Polyphen2_HDIV_score$|(^|_)PolyPhen(_?score)?$", "(^|_)SIFT(_?score)?$",
              "MutationAssessor_score$", "PROVEAN_score$", "GERP.*RS$", "phyloP100way_vertebrate$"),
  dir     = c(1, 1, 1, 1, -1, 1, -1, 1, 1),        # +1: higher = more deleterious
  lo      = c(0, 0, -2, 0, 0, -5.545, -14, -12.3, -20),
  hi      = c(40, 1, 3, 1, 1, 5.975, 4, 6.17, 10),
  weight  = c(1, 1, 1, 1, 1, 1, 1, 0.5, 0.5))

vp_scores <- function(d) {
  nm <- names(d); out <- list(); used <- character()
  for (i in seq_len(nrow(VP_SCORE_SPEC))) {
    sp  <- VP_SCORE_SPEC[i]
    col <- vp_find_col(nm, sp$pattern)
    if (is.na(col)) next
    x <- vp_num(d[[col]], agg = if (sp$dir > 0) "max" else "min")
    if (sum(is.finite(x)) < 1) next
    out[[sp$name]] <- x; used[sp$name] <- col
  }
  list(scores = if (length(out)) as.data.table(out) else data.table(), columns = used)
}

vp_auc <- function(score, y) {                      # Mann-Whitney AUC; y in {0,1}
  ok <- is.finite(score) & !is.na(y); s <- score[ok]; y <- y[ok]
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 < 5 || n0 < 5) return(NA_real_)
  (sum(rank(s)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
vp_roc <- function(score, y) {
  ok <- is.finite(score) & !is.na(y); s <- score[ok]; y <- y[ok]
  o <- order(s, decreasing = TRUE); y <- y[o]
  data.frame(fpr = c(0, cumsum(y == 0) / sum(y == 0)), tpr = c(0, cumsum(y == 1) / sum(y == 1)))
}

## shared script bootstrap is repeated at the top of each script (needs binPath before this file loads)
