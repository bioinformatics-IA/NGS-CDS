#!/usr/bin/env Rscript
# Consumes : A10 shell outputs + vst_data.rds
# Produces : splicing_events_rmats.csv, differential_splicing_suppa2.csv,
#            splicing_overlap.csv, psi_matrix.tsv, fusions_merged.csv,
#            fusion_overlap.csv, expressed_fusions.csv, A10_summary.txt

suppressPackageStartupMessages({ library(data.table) })
source("R/utils_expr.R")

CFG <- list(root = "DownstreamAnalysis/A10_splicing", fdr = 0.05,
            dpsi = 0.10, min_ffpm = 0.1, out_dir = "DownstreamAnalysis/A10_splicing")
say <- function(...) cat(paste0(...), "\n")

## ---- rMATS -------------------------------------------------------------
rm_files <- list.files(file.path(CFG$root, "rmats"), pattern = "MATS\\.JCEC\\.txt$",
                       full.names = TRUE)
rm_all <- rbindlist(lapply(rm_files, function(f) {
  d <- fread(f); if (!nrow(d)) return(NULL)
  d[, event_type := sub("\\..*$", "", basename(f))]
  d[, .(event_type, event_id = ID, gene = GeneID, symbol = geneSymbol,
        dpsi = IncLevelDifference, p = PValue, fdr = FDR)]
}), fill = TRUE)
if (nrow(rm_all)) {
  fwrite(rm_all, file.path(CFG$out_dir, "splicing_events_rmats.csv"))
  rm_sig <- unique(rm_all[fdr < CFG$fdr & abs(dpsi) >= CFG$dpsi, gene])
  say("rMATS significant events: ", nrow(rm_all[fdr < CFG$fdr & abs(dpsi) >= CFG$dpsi]),
      " in ", length(rm_sig), " genes")
} else rm_sig <- character(0)

## ---- SUPPA2 (defensive column handling) --------------------------------
sp_files <- list.files(file.path(CFG$root, "suppa2"),
                       pattern = "dpsi(\\.temp\\.0)?\\.dpsi$|dpsi$",
                       recursive = TRUE, full.names = TRUE)
sp_all <- rbindlist(lapply(sp_files, function(f) {
  d <- fread(f); if (!nrow(d)) return(NULL)
  cn <- tolower(gsub("[^a-z0-9]", "", names(d)))
  gi <- which(cn %in% c("geneid", "gene"))
  ei <- which(cn %in% c("eventid", "event"))
  di <- which(cn == "dpsi")
  qi <- which(cn %in% c("qval", "qvalue", "padj", "fdr"))
  if (!length(gi) || !length(ei) || !length(di)) return(NULL)
  data.table(event_type = sub("^events_", "", sub("\\.ioe$", "", basename(f))),
             event_id = d[[ei[1]]], gene = d[[gi[1]]], dpsi = d[[di[1]]],
             fdr = if (length(qi)) d[[qi[1]]] else NA_real_)
}), fill = TRUE)
if (nrow(sp_all)) {
  fwrite(sp_all, file.path(CFG$out_dir, "differential_splicing_suppa2.csv"))
  sp_sig <- unique(sp_all[!is.na(fdr) & fdr < CFG$fdr & abs(dpsi) >= CFG$dpsi, gene])
  say("SUPPA2 significant genes: ", length(sp_sig))
} else sp_sig <- character(0)

## ---- PSI matrix --------------------------------------------------------
psi_files <- list.files(file.path(CFG$root, "suppa2"), pattern = "\\.psi$",
                        full.names = TRUE)
if (length(psi_files)) {
  pm <- Reduce(function(a, b) merge(a, b, by = "event_id", all = TRUE),
               lapply(psi_files, function(f) {
                 d <- fread(f, header = FALSE, col.names = c("event_id", "psi"))
                 d[, paste0(basename(f), "_", .I)] <- NULL; d }))
  fwrite(pm, file.path(CFG$out_dir, "psi_matrix.tsv"), sep = "\t")
}

## ---- splicing overlap --------------------------------------------------
ov <- data.frame(
  metric = c("rmats_genes", "suppa2_genes", "shared_genes", "jaccard",
             "rmats_only", "suppa2_only"),
  value  = c(length(rm_sig), length(sp_sig), length(intersect(rm_sig, sp_sig)),
             if (length(union(rm_sig, sp_sig))) length(intersect(rm_sig, sp_sig)) /
               length(union(rm_sig, sp_sig)) else NA,
             length(setdiff(rm_sig, sp_sig)), length(setdiff(sp_sig, rm_sig))))
fwrite(ov, file.path(CFG$out_dir, "splicing_overlap.csv"))
say("splicing gene overlap: ", length(intersect(rm_sig, sp_sig)))

## ---- fusions -----------------------------------------------------------
ar_files <- list.files(file.path(CFG$root, "fusion"), pattern = "\\.arriba\\.tsv$",
                       full.names = TRUE)
ar <- rbindlist(lapply(ar_files, function(f) {
  d <- fread(f); if (!nrow(d)) return(NULL)
  data.table(sample = sub("\\.arriba\\.tsv$", "", basename(f)),
             gene1 = d[["#gene1"]], gene2 = d$gene2, type = d$type,
             reads = d$split_reads1 + d$split_reads2 + d$discordant_mates,
             confidence = d$confidence, caller = "arriba")
}), fill = TRUE)

sf_file <- list.files(file.path(CFG$root, "fusion", "starfusion"),
                      pattern = "abridged\\.tsv$", full.names = TRUE)[1]
sf <- if (!is.na(sf_file)) {
  d <- fread(sf_file)
  data.table(sample = NA_character_, gene1 = sub("\\^.*$", "", d[["#FusionName"]]),
             gene2 = sub("^.*\\^", "", d[["#FusionName"]]),
             type = d$SpliceType, reads = d$JunctionReadCount + d$SpanningFragCount,
             confidence = d$LargeAnchorSupport, caller = "starfusion")
} else data.table()

fus <- rbindlist(list(ar, sf), fill = TRUE)
if (nrow(fus)) {
  fus[, pair := paste(pmin(gene1, gene2), pmax(gene1, gene2), sep = "--")]
  fwrite(fus, file.path(CFG$out_dir, "fusions_merged.csv"))
  
  ## cross-caller overlap by gene pair
  fo <- data.frame(
    metric = c("arriba_calls", "starfusion_calls", "shared_pairs",
               "arriba_only", "starfusion_only"),
    value  = c(sum(fus$caller == "arriba"), sum(fus$caller == "starfusion"),
               length(intersect(fus[caller == "arriba", pair],
                                fus[caller == "starfusion", pair])),
               length(setdiff(fus[caller == "arriba", pair],
                              fus[caller == "starfusion", pair])),
               length(setdiff(fus[caller == "starfusion", pair],
                              fus[caller == "arriba", pair]))))
  fwrite(fo, file.path(CFG$out_dir, "fusion_overlap.csv"))
  
  ## expression evidence: both partners must be expressed
  expr <- load_expr_symbols()
  med  <- apply(expr, 1, median, na.rm = TRUE)
  thr  <- quantile(med, 0.25, na.rm = TRUE)
  fus[, gene1_expr := med[gene1]]
  fus[, gene2_expr := med[gene2]]
  fus[, expressed := !is.na(gene1_expr) & !is.na(gene2_expr) &
        gene1_expr >= thr & gene2_expr >= thr]
  fwrite(fus[expressed == TRUE], file.path(CFG$out_dir, "expressed_fusions.csv"))
  say("fusions passing expression filter: ", sum(fus$expressed, na.rm = TRUE),
      " of ", nrow(fus))
}

sink(file.path(CFG$out_dir, "A10_summary.txt"))
cat("A10 splicing and fusion summary\n")
cat("rMATS significant genes : ", length(rm_sig), "\n")
cat("SUPPA2 significant genes: ", length(sp_sig), "\n")
cat("shared genes            : ", length(intersect(rm_sig, sp_sig)), "\n")
cat("fusion calls (arriba)   : ", if (nrow(fus)) sum(fus$caller == "arriba") else 0, "\n")
cat("fusion calls (starfus.) : ", if (nrow(fus)) sum(fus$caller == "starfusion") else 0, "\n")
sink()
writeLines(capture.output(sessionInfo()), file.path(CFG$out_dir, "sessionInfo.txt"))