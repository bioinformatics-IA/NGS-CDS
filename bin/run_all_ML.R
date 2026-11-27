## run_all_ML.R  --  call as: Rscript --vanilla run_all_ML.R /path/to/pipeline_output
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) setwd(args[1])
dir.create("ML_results", showWarnings = FALSE)

scripts <- c("A1_supervised_classifier.R", "A2_immune_deconvolution.R",
             "A3_pathway_activity.R", "A4_drug_response.R", "A5_embeddings.R",
             "A6_survival.R", "B1_mutational_signatures.R", "B2_tmb_neoantigen.R",
             "B3_tissue_of_origin.R", "B4_driver_prioritisation.R",
             "B5_pathogenicity_ensemble.R", "C1_rna_variants_ase.R",
             "C2_integrated_subtypes.R")

log <- file(file.path("ML_results", "run_log.txt"), "w")
for (s in scripts) {
  cat(sprintf("[%s] %s\n", format(Sys.time()), s), file = log)
  ok <- tryCatch({ source(s, chdir = TRUE); TRUE },
                 error = function(e) { cat("  FAILED: ", conditionMessage(e), "\n", file = log); FALSE })
  cat(if (ok) "  OK\n" else "  FAILED\n", file = log)
}
close(log)
cat("ML layer complete. See ML_results/run_log.txt\n")