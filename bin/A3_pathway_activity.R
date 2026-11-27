## A3_pathway_activity.R
## Consumes: vst_data.rds, CPM_Matrix.tsv, enrichKEGG_Results.csv, gseGO_Results.csv
myargs <- commandArgs(trailingOnly = TRUE)

cat("====================================================\n")
cat("A3_pathway_activity.R: Starting Execution\n")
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
rLib <- myargs[2]

cat("Loading Libraries...\n")
required_libs <- c("GSVA","dplyr", "tidyr", "data.table", "ggplot2", "singscore","msigdbr","org.Hs.eg.db", "AnnotationDbi")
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
SUB_RES <- file.path(myargs[1], myargs[4])
OUT <- file.path(myargs[1], "ML_Results/A3_pathways")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

cat("-> SUB_RES (Data Input Directory) :", SUB_RES, "\n")
cat("-> OUT (Model Results Directory)   :", OUT, "\n")
cat("----------------------------------------------------\n")
expr <- load_expr(SUB_RES)
## ---- DIAGNOSTIC 1: Raw Expression Matrix Row Count ----
cat("\n====================================================\n")
cat("DATA CARD DIAGNOSTIC: RAW EXPRESSION MATRIX\n")
cat("----------------------------------------------------\n")
cat("  Total raw rows (genes):", nrow(expr), "\n")
cat("  Total columns (samples):", ncol(expr), "\n")
cat("  First 5 raw Ensembl gene IDs:\n")
print(head(rownames(expr), 5))
cat("====================================================\n\n")

expr <- expr[rowVars(expr) > 0, ]

## ---- HARMONIZE EXPRESSION MATRIX IDS TO GENE SYMBOLS ----
cat("\n-> Converting expression matrix Ensembl IDs to Gene Symbols...\n")
# Strip version numbers (e.g. ENSG00000310526.1 -> ENSG00000310526)
rownames(expr) <- sub("\\..*", "", rownames(expr))

syms <- AnnotationDbi::mapIds(org.Hs.eg.db,
                              keys = rownames(expr),
                              column = "SYMBOL",
                              keytype = "ENSEMBL",
                              multiVals = "first")

# Filter out rows where mapping failed (NA) or symbols are duplicated/empty
valid_idx <- !is.na(syms) & nzchar(syms)
expr <- expr[valid_idx, ]
rownames(expr) <- syms[valid_idx]

# Aggregate duplicate gene symbols by taking the median expression
if (anyDuplicated(rownames(expr))) {
  expr <- as.matrix(aggregate(expr, by = list(Symbol = rownames(expr)), FUN = median))
  rownames(expr) <- expr[, 1]
  expr <- expr[, -1, drop = FALSE]
  storage.mode(expr) <- "numeric"
}

# Clean out non-finite values and filter variance
expr[is.na(expr)] <- 0
expr[!is.finite(expr)] <- 0
expr <- expr[rowVars(expr) > 0, ]

## ---- DIAGNOSTIC 2: Processed Expression Matrix Row Count ----
cat("\n====================================================\n")
cat("DATA CARD DIAGNOSTIC: PROCESSED EXPRESSION MATRIX\n")
cat("----------------------------------------------------\n")
cat("  Total rows (unique Gene Symbols):", nrow(expr), "\n")
cat("  Total columns (samples):", ncol(expr), "\n")
cat("  First 5 gene symbols:\n")
print(head(rownames(expr), 5))
cat("====================================================\n\n")



## ---- gene sets: reuse what the GSEA step already wrote -----------------
gs_from_csv <- function(f) {
  if (!file.exists(f)) return(NULL)
  d <- fread(f)
  idc <- intersect(c("ID", "Description"), names(d))[1]
  gc  <- intersect(c("geneID", "core_enrichment"), names(d))[1]
  if (is.na(idc) || is.na(gc)) return(NULL)
  s <- strsplit(as.character(d[[gc]]), "[/,]")
  names(s) <- make.unique(as.character(d[[idc]]))
  lapply(s, function(x) unique(x[nzchar(x)]))
}
# Define base path for enrichment results inside SUB_RES
enrich_base <- file.path(SUB_RES, "GeneEnrich_Results")
# Helper to look for files in both capitalized and lowercase folder variants safely
get_enrich_files <- function(subfolder_name, filename) {
  c(
    file.path(enrich_base, subfolder_name, filename),
    file.path(enrich_base, tolower(subfolder_name), filename),
    file.path(enrich_base, tools::toTitleCase(tolower(subfolder_name)), filename)
  )
}

kegg_files <- c(
  get_enrich_files("Upregulated", "enrichKEGG_Results.csv"),
  get_enrich_files("Downregulated", "enrichKEGG_Results.csv")
)

go_files <- c(
  get_enrich_files("Upregulated", "enrichGO_results_ALL.csv"),
  get_enrich_files("Downregulated", "enrichGO_results_ALL.csv"),
  get_enrich_files("Upregulated", "enrichGO_Results.csv"),
  get_enrich_files("Downregulated", "enrichGO_Results.csv")
)

## ---- DIAGNOSTIC 3: Enrichment Files Row Counts ----
cat("\n====================================================\n")
cat("DATA CARD DIAGNOSTIC: ENRICHMENT FILES\n")
cat("----------------------------------------------------\n")
all_enrich_files <- c(kegg_files, go_files)
for (f in all_enrich_files) {
  if (file.exists(f)) {
    d_temp <- fread(f)
    cat("  File:", basename(f), "| Rows (pathways found):", nrow(d_temp), "\n")
  }
}
cat("====================================================\n\n")

# Load and combine all valid gene sets
gs <- unlist(c(
  lapply(kegg_files, gs_from_csv),
  lapply(go_files, gs_from_csv)
), recursive = FALSE)

# If KEGG IDs are numeric Entrez IDs, map them to Gene Symbols
if (length(gs) > 0) {
  all_ids <- unique(unlist(gs))
  if (any(grepl("^[0-9]+$", all_ids))) {
    cat("-> Converting Entrez IDs in gene sets to Gene Symbols...\n")
    entrez_map <- AnnotationDbi::mapIds(org.Hs.eg.db,
                                        keys = all_ids,
                                        column = "SYMBOL",
                                        keytype = "ENTREZID",
                                        multiVals = "first")
    gs <- lapply(gs, function(g) {
      mapped <- entrez_map[g]
      unname(na.omit(mapped[nzchar(mapped)]))
    })
  }
}



if (requireNamespace("msigdbr", quietly = TRUE)) {
  h <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = "H"),
                error = function(e) tryCatch(msigdbr::msigdbr(species = "Homo sapiens", category = "H"),
                                             error = function(e2) NULL))
  if (!is.null(h)) gs <- c(gs, split(h$gene_symbol, h$gs_name))
}
gs <- gs[lengths(gs) >= 5]; stopifnot(length(gs) > 0)

## ---- DIAGNOSTIC 2: Gene Sets & Overlap Check ----
cat("\n--- DIAGNOSTIC: Gene Sets & Overlap ---\n")
cat("  Total valid gene sets loaded:", length(gs), "\n")
cat("  First 5 gene set names:\n")
print(head(names(gs), 5))
cat("  First 10 gene IDs from the first gene set:\n")
if (length(gs) > 0) {
  print(head(gs[[1]], 10))
}


all_gs_genes <- unique(unlist(gs))
overlap_count <- length(intersect(rownames(expr), all_gs_genes))
cat("  Number of unique gene IDs across all gene sets:", length(all_gs_genes), "\n")
cat("  Number of expression matrix genes overlapping with gene sets:", overlap_count, "\n")
cat("----------------------------------------------------\n\n")


## ---- DIAGNOSTIC: Total Pathways Check ----
cat("\n====================================================\n")
cat("DATA CARD DIAGNOSTIC: PATHWAY COLLECTIONS\n")
cat("----------------------------------------------------\n")
cat("  Total pathways loaded in gs list:", length(gs), "\n")
cat("  First 5 pathway names:\n")
print(head(names(gs), 5))
cat("====================================================\n")
# Ensure all pathway/gene set names are strictly unique
names(gs) <- make.unique(names(gs))
cat("  Total pathways loaded in gs list after removing duplicats:", length(gs), "\n")
cat("====================================================\n")
## ---- Ensure expr is a strict numeric matrix ----
expr <- as.matrix(expr)
storage.mode(expr) <- "numeric"

## ---- per-sample scores (GSVA >= 1.52 uses parameter objects) -----------
ver <- as.numeric_version(packageVersion("GSVA"))
run_gsva <- function(method) {
  cat("-> Attempting method:", method, "...\n")
  res <- tryCatch({
    if (ver >= "1.52.0") {
      p <- switch(method,
                  gsva   = gsvaParam(expr, gs, kcdf = "Gaussian"),
                  ssgsea = ssgseaParam(expr, gs),
                  zscore = zscoreParam(expr, gs),
                  plage  = plageParam(expr, gs))
      gsva(p)
    } else {
      gsva(expr, gs, method = method, kcdf = "Gaussian")
    }
  }, error = function(e) {
    cat("   [ERROR in method", method, "]:", conditionMessage(e), "\n")
    NULL
  })
  return(res)
}
methods <- c("gsva", "ssgsea", "zscore", "plage")
scores  <- lapply(methods, function(m) try(run_gsva(m), silent = TRUE))
names(scores) <- methods

scores <- scores[!vapply(scores, inherits, logical(1), "try-error")]

## ---- singscore: the small-n-safe single-sample method ------------------
if (requireNamespace("singscore", quietly = TRUE) && length(scores)) {
  ss_res <- tryCatch({
    rd <- singscore::rankGenes(expr)
    ss <- lapply(gs, function(g) {
      g_filtered <- intersect(g, rownames(expr))
      if (length(g_filtered) < 2) return(NULL)
      tryCatch(singscore::simpleScore(rd, upSet = g_filtered)$TotalScore, error = function(e) NULL)
    })
    ss <- ss[!vapply(ss, is.null, logical(1))]
    if (length(ss) > 0) { mm <- do.call(rbind, ss); colnames(mm) <- colnames(expr); mm } else NULL
  }, error = function(e) {
    cat("   [ERROR in singscore]:", conditionMessage(e), "\n")
    NULL
  })
  if (!is.null(ss_res)) scores$singscore <- ss_res
} else {
  cat("-> singscore not found or no gene sets available...\n")
}


## ---- consensus --------------------------------------------------------
z <- lapply(scores, function(m) {
  if (is.null(m) || nrow(m) == 0 || ncol(m) == 0) return(NULL)
  zz <- t(scale(t(m))); zz[!is.finite(zz)] <- 0; zz   # constant pathways -> 0 instead of dropping the method
})
z <- z[!vapply(z, is.null, logical(1))]

if (length(z) == 0) {
  stop("FATAL: All pathway scoring methods (GSVA, ssgsea, zscore, plage, singscore) failed or returned non-finite matrices. Check your input expression data and gene sets.")
}

consensus <- if (length(z) > 1) {
  common <- Reduce(intersect, lapply(z, rownames))
  if (length(common) == 0) stop("FATAL: No common pathway names found across successful scoring methods.")
  Reduce(`+`, lapply(z, function(m) m[common, , drop = FALSE])) / length(z)
} else {
  z[[1]]
}
fwrite(data.frame(pathway = rownames(consensus), consensus, check.names = FALSE),
       file.path(OUT, "pathway_activity_matrix.tsv"), sep = "\t")

top <- head(order(apply(consensus, 1, mad), decreasing = TRUE), 50)
png(file.path(OUT, "pathway_activity_heatmap.png"), width = 2400, height = 2600, res = 300)
pheatmap(consensus[top, ], scale = "row", show_colnames = FALSE, fontsize_row = 6,
         main = "Per-sample pathway activity (consensus z-score)"); dev.off()

## ---- NEW: RANKED BAR PLOT GENERATION ----
cat("-> Generating pathway activity bar plot...\n")
dt_bar <- data.table(pathway = rownames(consensus), consensus)
dt_bar$mean_activity <- rowMeans(as.matrix(dt_bar[, -1, with = FALSE]), na.rm = TRUE)
dt_bar$mad_activity  <- apply(as.matrix(dt_bar[, -1, with = FALSE]), 1, mad, na.rm = TRUE)

top_bar <- dt_bar %>% arrange(desc(mad_activity)) %>% head(20)

p_bar <- ggplot(top_bar, aes(x = reorder(pathway, mean_activity), y = mean_activity, fill = mean_activity)) +
  geom_bar(stat = "identity", width = 0.7, color = "black", linewidth = 0.2) +
  coord_flip() +
  scale_fill_gradient2(low = "#2b83ba", mid = "#ffffbf", high = "#d7191c", midpoint = 0) +
  labs(
    title = "Top 20 Most Variable Pathways Across Cohort",
    subtitle = "Top bars = Highest variability; Positive (Red) = Upregulated mean; Negative (Blue) = Downregulated mean",
    
    x = "Pathway Name",
    y = "Mean Consensus Z-Score",
    fill = "Activity"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 13),
    plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey40"),
    axis.text.y = element_text(size = 9, face = "bold", color = "black"),
    axis.text.x = element_text(size = 10, color = "black"),
    panel.grid.major.y = element_blank(),
    legend.position = "right"
  )

ggsave(file.path(OUT, "top_pathways_barplot.png"), plot = p_bar, width = 10, height = 7, dpi = 300)
cat("-> Bar plot saved successfully to:", file.path(OUT, "top_pathways_barplot.png"), "\n")

## ---- NEW: PATIENT PERCENTAGE DIVERGING BAR PLOT ----
cat("-> Generating patient percentage pathway plot...\n")

expr_mat <- as.matrix(dt_bar[, -1, with = FALSE])
rownames(expr_mat) <- dt_bar$pathway
top_pathway_names <- as.character(top_bar$pathway)
expr_sub <- expr_mat[top_pathway_names, , drop = FALSE]

up_pct <- rowMeans(expr_sub > 0, na.rm = TRUE) * 100
down_pct <- rowMeans(expr_sub < 0, na.rm = TRUE) * 100

pct_dt <- data.table(
  pathway = top_pathway_names,
  up_pct = up_pct,
  down_pct = down_pct
)

plot_data <- pct_dt %>%
  tidyr::pivot_longer(cols = c(up_pct, down_pct), names_to = "direction", values_to = "percentage")

plot_data$percentage_signed <- ifelse(plot_data$direction == "up_pct", plot_data$percentage, -plot_data$percentage)

# Set factor levels to match top_bar exactly (reversed for coord_flip horizontal bars)
plot_data$pathway <- factor(plot_data$pathway, levels = rev(top_pathway_names))

# FIXED: Use 'pathway' directly without reorder() so it preserves top_bar's exact order
p_diverge <- ggplot(plot_data, aes(x = pathway, y = percentage_signed, fill = direction)) +
  geom_bar(stat = "identity", width = 0.7, color = "black", linewidth = 0.2) +
  coord_flip() +
  scale_fill_manual(values = c("up_pct" = "#d7191c", "down_pct" = "#2b83ba"), 
                    labels = c("down_pct" = "Downregulated (Z < 0)", "up_pct" = "Upregulated (Z > 0)")) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.8) +
  scale_y_continuous(limits = c(-100, 100), breaks = c(-100, -50, 0, 50, 100), 
                     labels = c("100%", "50%", "0%", "50%", "100%")) +
  labs(
    title = "Patient Heterogeneity: Percentage of Cohort Upregulated vs. Downregulated",
    subtitle = "Shows exact fraction of patients above (Red) vs. below (Blue) cohort baseline per pathway",
    x = "Pathway Name",
    y = "Percentage of Patients (%)",
    fill = "Activity Status"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 13),
    plot.subtitle = element_text(hjust = 0.5, size = 8.5, color = "grey30"),
    axis.text.y = element_text(size = 9, face = "bold", color = "black"),
    axis.text.x = element_text(size = 10, color = "black"),
    panel.grid.major.y = element_blank(),
    legend.position = "bottom"
  )

ggsave(file.path(OUT, "patient_percentage_barplot.png"), plot = p_diverge, width = 11, height = 7, dpi = 300)
cat("-> Patient percentage plot saved to:", file.path(OUT, "patient_percentage_barplot.png"), "\n")
msg("A3: Pathway Activity done -> ", OUT)



# ## A3_pathway_activity.R
# ## Consumes: vst_data.rds, CPM_Matrix.tsv, enrichKEGG_Results.csv, gseGO_Results.csv
# myargs <- commandArgs(trailingOnly = TRUE)
# 
# cat("====================================================\n")
# cat("A3_pathway_activity.R: Starting Execution\n")
# cat("----------------------------------------------------\n")
# cat("myargs[1] (Working Directory)  : ", myargs[1], "\n", sep="")
# cat("myargs[2] (R Libraries Path)   : ", myargs[2], "\n", sep="")
# cat("myargs[3] (Bin Path)           : ", myargs[3], "\n", sep="")
# cat("myargs[4] (Results Subfolder)  : ", myargs[4], "\n", sep="")
# cat("====================================================\n")
# 
# Sys.getenv("R_LIBS_USER")
# setwd(file.path(myargs[1]))
# cat("-> Working directory successfully set to:", getwd(), "\n")
# 
# cat("-> Setting R library paths...\n")
# .libPaths(c(myargs[2], .libPaths()))
# print(.libPaths())
# 
# common_path <- file.path(myargs[3], "00_common.R")
# cat("-> Sourcing common utilities from:", common_path, "\n")
# source(common_path)
# 
# cat("Loading Libraries...\n")
# required_libs <- c("GSVA","dplyr", "tidyr", "data.table", "ggplot2", "singscore","msigdbr","org.Hs.eg.db", "AnnotationDbi")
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
# SUB_RES <- file.path(myargs[1], myargs[4])
# OUT <- file.path(myargs[1], "ML_Results/A3_pathways")
# dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
# 
# cat("-> SUB_RES (Data Input Directory) :", SUB_RES, "\n")
# cat("-> OUT (Model Results Directory)   :", OUT, "\n")
# cat("----------------------------------------------------\n")
# 
# vst_file <- file.path(SUB_RES, "vst_data.rds")
# if (!file.exists(vst_file)) vst_file <- file.path(SUB_RES, "rld_data.rds")
# cat("-> Checking expression data file:", vst_file, "\n")
# stopifnot(file.exists(vst_file))
# 
# expr <- as_expr_matrix(readRDS(vst_file))
# ## ---- DIAGNOSTIC 1: Raw Expression Matrix Row Count ----
# cat("\n====================================================\n")
# cat("DATA CARD DIAGNOSTIC: RAW EXPRESSION MATRIX\n")
# cat("----------------------------------------------------\n")
# cat("  Total raw rows (genes):", nrow(expr), "\n")
# cat("  Total columns (samples):", ncol(expr), "\n")
# cat("  First 5 raw Ensembl gene IDs:\n")
# print(head(rownames(expr), 5))
# cat("====================================================\n\n")
# 
# expr <- expr[rowVars(expr) > 0, ]
# 
# ## ---- HARMONIZE EXPRESSION MATRIX IDS TO GENE SYMBOLS ----
# cat("\n-> Converting expression matrix Ensembl IDs to Gene Symbols...\n")
# # Strip version numbers (e.g. ENSG00000310526.1 -> ENSG00000310526)
# rownames(expr) <- sub("\\..*", "", rownames(expr))
# 
# syms <- AnnotationDbi::mapIds(org.Hs.eg.db,
#                               keys = rownames(expr),
#                               column = "SYMBOL",
#                               keytype = "ENSEMBL",
#                               multiVals = "first")
# 
# # Filter out rows where mapping failed (NA) or symbols are duplicated/empty
# valid_idx <- !is.na(syms) & nzchar(syms)
# expr <- expr[valid_idx, ]
# rownames(expr) <- syms[valid_idx]
# 
# # Aggregate duplicate gene symbols by taking the median expression
# if (anyDuplicated(rownames(expr))) {
#   expr <- as.matrix(aggregate(expr, by = list(Symbol = rownames(expr)), FUN = median))
#   rownames(expr) <- expr[, 1]
#   expr <- expr[, -1, drop = FALSE]
#   storage.mode(expr) <- "numeric"
# }
# 
# # Clean out non-finite values and filter variance
# expr[is.na(expr)] <- 0
# expr[!is.finite(expr)] <- 0
# expr <- expr[rowVars(expr) > 0, ]
# 
# ## ---- DIAGNOSTIC 2: Processed Expression Matrix Row Count ----
# cat("\n====================================================\n")
# cat("DATA CARD DIAGNOSTIC: PROCESSED EXPRESSION MATRIX\n")
# cat("----------------------------------------------------\n")
# cat("  Total rows (unique Gene Symbols):", nrow(expr), "\n")
# cat("  Total columns (samples):", ncol(expr), "\n")
# cat("  First 5 gene symbols:\n")
# print(head(rownames(expr), 5))
# cat("====================================================\n\n")
# 
# 
# 
# ## ---- gene sets: reuse what the GSEA step already wrote -----------------
# gs_from_csv <- function(f) {
#   if (!file.exists(f)) return(NULL)
#   d <- fread(f)
#   idc <- intersect(c("ID", "Description"), names(d))[1]
#   gc  <- intersect(c("geneID", "core_enrichment"), names(d))[1]
#   if (is.na(idc) || is.na(gc)) return(NULL)
#   s <- strsplit(as.character(d[[gc]]), "[/,]")
#   names(s) <- make.unique(as.character(d[[idc]]))
#   lapply(s, function(x) unique(x[nzchar(x)]))
# }
# # Define base path for enrichment results inside SUB_RES
# enrich_base <- file.path(SUB_RES, "GeneEnrich_Results")
# # Helper to look for files in both capitalized and lowercase folder variants safely
# get_enrich_files <- function(subfolder_name, filename) {
#   c(
#     file.path(enrich_base, subfolder_name, filename),
#     file.path(enrich_base, tolower(subfolder_name), filename),
#     file.path(enrich_base, tools::toTitleCase(tolower(subfolder_name)), filename)
#   )
# }
# 
# kegg_files <- c(
#   get_enrich_files("Upregulated", "enrichKEGG_Results.csv"),
#   get_enrich_files("Downregulated", "enrichKEGG_Results.csv")
# )
# 
# go_files <- c(
#   get_enrich_files("Upregulated", "enrichGO_results_ALL.csv"),
#   get_enrich_files("Downregulated", "enrichGO_results_ALL.csv"),
#   get_enrich_files("Upregulated", "enrichGO_Results.csv"),
#   get_enrich_files("Downregulated", "enrichGO_Results.csv")
# )
# 
# ## ---- DIAGNOSTIC 3: Enrichment Files Row Counts ----
# cat("\n====================================================\n")
# cat("DATA CARD DIAGNOSTIC: ENRICHMENT FILES\n")
# cat("----------------------------------------------------\n")
# all_enrich_files <- c(kegg_files, go_files)
# for (f in all_enrich_files) {
#   if (file.exists(f)) {
#     d_temp <- fread(f)
#     cat("  File:", basename(f), "| Rows (pathways found):", nrow(d_temp), "\n")
#   }
# }
# cat("====================================================\n\n")
# 
# # Load and combine all valid gene sets
# gs <- unlist(c(
#   lapply(kegg_files, gs_from_csv),
#   lapply(go_files, gs_from_csv)
# ), recursive = FALSE)
# 
# # If KEGG IDs are numeric Entrez IDs, map them to Gene Symbols
# if (length(gs) > 0) {
#   all_ids <- unique(unlist(gs))
#   if (any(grepl("^[0-9]+$", all_ids))) {
#     cat("-> Converting Entrez IDs in gene sets to Gene Symbols...\n")
#     entrez_map <- AnnotationDbi::mapIds(org.Hs.eg.db,
#                                         keys = all_ids,
#                                         column = "SYMBOL",
#                                         keytype = "ENTREZID",
#                                         multiVals = "first")
#     gs <- lapply(gs, function(g) {
#       mapped <- entrez_map[g]
#       unname(na.omit(mapped[nzchar(mapped)]))
#     })
#   }
# }
# 
# 
# 
# if (requireNamespace("msigdbr", quietly = TRUE)) {
#   h <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H")
#   gs <- c(gs, split(h$gene_symbol, h$gs_name))
# }
# gs <- gs[lengths(gs) >= 5]; stopifnot(length(gs) > 0)
# 
# ## ---- DIAGNOSTIC 2: Gene Sets & Overlap Check ----
# cat("\n--- DIAGNOSTIC: Gene Sets & Overlap ---\n")
# cat("  Total valid gene sets loaded:", length(gs), "\n")
# cat("  First 5 gene set names:\n")
# print(head(names(gs), 5))
# cat("  First 10 gene IDs from the first gene set:\n")
# if (length(gs) > 0) {
#   print(head(gs[[1]], 10))
# }
# 
# 
# all_gs_genes <- unique(unlist(gs))
# overlap_count <- length(intersect(rownames(expr), all_gs_genes))
# cat("  Number of unique gene IDs across all gene sets:", length(all_gs_genes), "\n")
# cat("  Number of expression matrix genes overlapping with gene sets:", overlap_count, "\n")
# cat("----------------------------------------------------\n\n")
# 
# 
# ## ---- DIAGNOSTIC: Total Pathways Check ----
# cat("\n====================================================\n")
# cat("DATA CARD DIAGNOSTIC: PATHWAY COLLECTIONS\n")
# cat("----------------------------------------------------\n")
# cat("  Total pathways loaded in gs list:", length(gs), "\n")
# cat("  First 5 pathway names:\n")
# print(head(names(gs), 5))
# cat("====================================================\n")
# # Ensure all pathway/gene set names are strictly unique
# names(gs) <- make.unique(names(gs))
# cat("  Total pathways loaded in gs list after removing duplicats:", length(gs), "\n")
# cat("====================================================\n")
# ## ---- Ensure expr is a strict numeric matrix ----
# expr <- as.matrix(expr)
# storage.mode(expr) <- "numeric"
# 
# ## ---- per-sample scores (GSVA >= 1.52 uses parameter objects) -----------
# ver <- as.numeric_version(packageVersion("GSVA"))
# run_gsva <- function(method) {
#   cat("-> Attempting method:", method, "...\n")
#   res <- tryCatch({
#     if (ver >= "1.52.0") {
#       p <- switch(method,
#                   gsva   = gsvaParam(expr, gs, kcdf = "Gaussian"),
#                   ssgsea = ssgseaParam(expr, gs),
#                   zscore = zscoreParam(expr, gs),
#                   plage  = plageParam(expr, gs))
#       gsva(p)
#     } else {
#       gsva(expr, gs, method = method, kcdf = "Gaussian")
#     }
#   }, error = function(e) {
#     cat("   [ERROR in method", method, "]:", conditionMessage(e), "\n")
#     NULL
#   })
#   return(res)
# }
# methods <- c("gsva", "ssgsea", "zscore", "plage")
# scores  <- lapply(methods, function(m) try(run_gsva(m), silent = TRUE))
# names(scores) <- methods
# 
# scores <- scores[!vapply(scores, inherits, logical(1), "try-error")]
# 
# ## ---- singscore: the small-n-safe single-sample method ------------------
# if (requireNamespace("singscore", quietly = TRUE) && length(scores)) {
#   ss_res <- tryCatch({
#     rd <- singscore::rankGenes(expr)
#     ss <- lapply(gs, function(g) {
#       g_filtered <- intersect(g, rownames(expr))
#       if (length(g_filtered) < 2) return(NULL)
#       tryCatch(singscore::simpleScore(rd, upSet = g_filtered)$TotalScore, error = function(e) NULL)
#     })
#     ss <- ss[!vapply(ss, is.null, logical(1))]
#     if (length(ss) > 0) do.call(rbind, ss) else NULL
#   }, error = function(e) {
#     cat("   [ERROR in singscore]:", conditionMessage(e), "\n")
#     NULL
#   })
#   if (!is.null(ss_res)) scores$singscore <- ss_res
# } else {
#   cat("-> singscore not found or no gene sets available...\n")
# }
#   
# 
# ## ---- consensus --------------------------------------------------------
# z <- lapply(scores, function(m) {
#   if (is.null(m) || nrow(m) == 0 || ncol(m) == 0) return(NULL)
#   t(scale(t(m)))
# })
# z <- z[!vapply(z, is.null, logical(1))]
# z <- z[vapply(z, function(x) all(is.finite(x)), logical(1))]
# 
# if (length(z) == 0) {
#   stop("FATAL: All pathway scoring methods (GSVA, ssgsea, zscore, plage, singscore) failed or returned non-finite matrices. Check your input expression data and gene sets.")
# }
# 
# consensus <- if (length(z) > 1) {
#   common <- Reduce(intersect, lapply(z, rownames))
#   if (length(common) == 0) stop("FATAL: No common pathway names found across successful scoring methods.")
#   Reduce(`+`, lapply(z, function(m) m[common, , drop = FALSE])) / length(z)
# } else {
#   z[[1]]
# }
# fwrite(data.frame(pathway = rownames(consensus), consensus),
#        file.path(OUT, "pathway_activity_matrix.tsv"), sep = "\t")
# 
# top <- head(order(apply(consensus, 1, mad), decreasing = TRUE), 50)
# png(file.path(OUT, "pathway_activity_heatmap.png"), width = 2400, height = 2600, res = 300)
# pheatmap(consensus[top, ], scale = "row", show_colnames = FALSE, fontsize_row = 6,
#          main = "Per-sample pathway activity (consensus z-score)"); dev.off()
# 
# ## ---- NEW: RANKED BAR PLOT GENERATION ----
# cat("-> Generating pathway activity bar plot...\n")
# dt_bar <- data.table(pathway = rownames(consensus), consensus)
# dt_bar$mean_activity <- rowMeans(as.matrix(dt_bar[, -1, with = FALSE]), na.rm = TRUE)
# dt_bar$mad_activity  <- apply(as.matrix(dt_bar[, -1, with = FALSE]), 1, mad, na.rm = TRUE)
# 
# top_bar <- dt_bar %>% arrange(desc(mad_activity)) %>% head(20)
# 
# p_bar <- ggplot(top_bar, aes(x = reorder(pathway, mean_activity), y = mean_activity, fill = mean_activity)) +
#   geom_bar(stat = "identity", width = 0.7, color = "black", linewidth = 0.2) +
#   coord_flip() +
#   scale_fill_gradient2(low = "#2b83ba", mid = "#ffffbf", high = "#d7191c", midpoint = 0) +
#   labs(
#     title = "Top 20 Most Variable Pathways Across Cohort",
#     subtitle = "Top bars = Highest variability; Positive (Red) = Upregulated mean; Negative (Blue) = Downregulated mean",
#     
#     x = "Pathway Name",
#     y = "Mean Consensus Z-Score",
#     fill = "Activity"
#   ) +
#   theme_minimal(base_size = 12) +
#   theme(
#     plot.title = element_text(face = "bold", hjust = 0.5, size = 13),
#     plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey40"),
#     axis.text.y = element_text(size = 9, face = "bold", color = "black"),
#     axis.text.x = element_text(size = 10, color = "black"),
#     panel.grid.major.y = element_blank(),
#     legend.position = "right"
#   )
# 
# ggsave(file.path(OUT, "top_pathways_barplot.png"), plot = p_bar, width = 10, height = 7, dpi = 300)
# cat("-> Bar plot saved successfully to:", file.path(OUT, "top_pathways_barplot.png"), "\n")
# 
# ## ---- NEW: PATIENT PERCENTAGE DIVERGING BAR PLOT ----
# cat("-> Generating patient percentage pathway plot...\n")
# 
# expr_mat <- as.matrix(dt_bar[, -1, with = FALSE])
# rownames(expr_mat) <- dt_bar$pathway
# top_pathway_names <- as.character(top_bar$pathway)
# expr_sub <- expr_mat[top_pathway_names, , drop = FALSE]
# 
# up_pct <- rowMeans(expr_sub > 0, na.rm = TRUE) * 100
# down_pct <- rowMeans(expr_sub < 0, na.rm = TRUE) * 100
# 
# pct_dt <- data.table(
#   pathway = top_pathway_names,
#   up_pct = up_pct,
#   down_pct = down_pct
# )
# 
# plot_data <- pct_dt %>%
#   tidyr::pivot_longer(cols = c(up_pct, down_pct), names_to = "direction", values_to = "percentage")
# 
# plot_data$percentage_signed <- ifelse(plot_data$direction == "up_pct", plot_data$percentage, -plot_data$percentage)
# 
# # Set factor levels to match top_bar exactly (reversed for coord_flip horizontal bars)
# plot_data$pathway <- factor(plot_data$pathway, levels = rev(top_pathway_names))
# 
# # FIXED: Use 'pathway' directly without reorder() so it preserves top_bar's exact order
# p_diverge <- ggplot(plot_data, aes(x = pathway, y = percentage_signed, fill = direction)) +
#   geom_bar(stat = "identity", width = 0.7, color = "black", linewidth = 0.2) +
#   coord_flip() +
#   scale_fill_manual(values = c("up_pct" = "#d7191c", "down_pct" = "#2b83ba"), 
#                     labels = c("down_pct" = "Downregulated (Z < 0)", "up_pct" = "Upregulated (Z > 0)")) +
#   geom_hline(yintercept = 0, color = "black", linewidth = 0.8) +
#   scale_y_continuous(limits = c(-100, 100), breaks = c(-100, -50, 0, 50, 100), 
#                      labels = c("100%", "50%", "0%", "50%", "100%")) +
#   labs(
#     title = "Patient Heterogeneity: Percentage of Cohort Upregulated vs. Downregulated",
#     subtitle = "Shows exact fraction of patients above (Red) vs. below (Blue) cohort baseline per pathway",
#     x = "Pathway Name",
#     y = "Percentage of Patients (%)",
#     fill = "Activity Status"
#   ) +
#   theme_minimal(base_size = 12) +
#   theme(
#     plot.title = element_text(face = "bold", hjust = 0.5, size = 13),
#     plot.subtitle = element_text(hjust = 0.5, size = 8.5, color = "grey30"),
#     axis.text.y = element_text(size = 9, face = "bold", color = "black"),
#     axis.text.x = element_text(size = 10, color = "black"),
#     panel.grid.major.y = element_blank(),
#     legend.position = "bottom"
#   )
# 
# ggsave(file.path(OUT, "patient_percentage_barplot.png"), plot = p_diverge, width = 11, height = 7, dpi = 300)
# cat("-> Patient percentage plot saved to:", file.path(OUT, "patient_percentage_barplot.png"), "\n")
# msg("A3: Pathway Activity done -> ", OUT)