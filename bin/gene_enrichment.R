

# Default Directory
myargs = commandArgs(trailingOnly=TRUE)
################################################################################
# myargs[1]="/mnt/ntfs/Genes_Metadata/MODERATE_Impact_Genes/CHD4_Output"   # 1: Output Directory
# myargs[2]="/home/iffy/NetBeansProjects/NGSGradle/app/R_Libraries" # 2: Lib Path
# myargs[3]="ENSEMBL" # 3: Form Type
# myargs[4]="org.Hs.eg.db"#"org.Mm.eg.db" # 4: Organism DB
# 
# myargs[5]="MF"  # 5: GO Sub ontology
# myargs[6]=1     # 6: GO Level
# 
# myargs[7]="ALL" # 7: enrichGO sub
# myargs[8]="BH"  # 8: enrichGO p-adjust method
# myargs[9]=0.05  # 9: enrichGO p-value cutoff
# myargs[10]=0.2  # 10: enrichGO q-value cutoff
# 
# myargs[11]="ALL"  # 11: gseGO sub
# myargs[12]="BH" # 12: gseGO p-adjust method
# myargs[13]=0.05 # 13: gseGO p-value cutoff
# myargs[14] <- "fgsea" # 14: gseBy method
# myargs[15]<- as.numeric(1e-10)  # 15: GSEA epsilon value
# #KEGG
# myargs[16]="hsa"#"mmu"   # 16: KEGG Organism ID
# 
# myargs[17]="BH" # 17: FIXED: KEGG enrich p-adjust (Changed from 'none' to 'BH')
# myargs[18]=0.05 # 18: KEGG enrich p-value cutoff
# 
# myargs[19]="BH" # 19: FIXED: KEGG gse p-adjust (Changed from 'none' to 'BH')
# myargs[20]=0.05 # 20: KEGG gse p-value cutoff
# 
# myargs[21]=0.05  # 21: mkeggPcutoff
# myargs[22]=0.2  # 22: mkeggQcutoff
# myargs[23]=0.05  # 23: gmkeggPcutoff
# 
# myargs[24]="edgeR"#"deSeq2" #"edgeR" # # 24: Analysis type
# filepath="/home/iffy/ssh_folder/Output/EdgeRResults/exactTest.csv"


################################################################################
print("LOADING LIBRARIES FOR GSEA ANALYSIS....")
#Setting Library Path
old_libraries <- .libPaths()
.libPaths(c(myargs[2], old_libraries))
.libPaths()
required_libs <- c("BiocManager","biomaRt","ggplot2","ggridges", "cowplot",
                   "Cairo","ggupset", "gridExtra","clusterProfiler"
                   ,"KEGGREST","pathview","ReactomePA","DOSE","GO.db") 

for (pkg in required_libs) {
  tryCatch({
    suppressPackageStartupMessages(library(pkg, lib.loc = myargs[2], character.only = TRUE))
    cat("Loaded", pkg, "\n")
  }, error = function(e) {
    cat("ERROR: Failed to load", pkg, "--", conditionMessage(e), "\n")
    quit(status = 1)
  })
}

# [MOD] plotting helpers used below (via :: or directly). Attached when available; a missing one never aborts the run.
for (pkg in c("enrichplot", "patchwork", "ggplotify", "stringr")) {
  ok <- suppressWarnings(suppressPackageStartupMessages(require(pkg, character.only = TRUE, quietly = TRUE)))
  cat(if (ok) "Loaded" else "WARNING: could not load", pkg, "\n")
}
################################################################################
#STEP1: INSTALLING/LOADING ORGANISM 
organism<-myargs[4] #"org.Mm.eg.db"#
#Checking whether organism is already installed or not
installed_packages <- organism %in% rownames(installed.packages(lib = myargs[2]))

if(installed_packages == TRUE){
  cat(sprintf("[INFO] Organism annotation package '%s' already available in:\n%s\n",
              organism, myargs[2]))
}else{
  cat(sprintf("[INSTALL] Installing missing organism package '%s' into:\n%s\n",
              organism, myargs[2]))
  BiocManager::install(organism,lib=myargs[2])
}
suppressPackageStartupMessages(library(organism,lib.loc = myargs[2],character.only = TRUE))

################################################################################
#Arguments
# Global Variable Extractors
groupSub <- myargs[5]
groupLevel <- as.numeric(myargs[6])

enrichSub <- myargs[7]
enrichP <- myargs[8]
enrichPcutoff <- as.numeric(myargs[9])
enrichQcutoff <- as.numeric(myargs[10])

gseSub <- myargs[11]
gseP <- myargs[12]
gsePcutoff <- as.numeric(myargs[13])
gseBy <- myargs[14]
eps<- as.numeric(myargs[15])

# KEGG Variable Extractors
org = myargs[16]

enrichP1 <-myargs[17]
enrichPcutoff1 <- as.numeric(myargs[18])

gseP1 <- myargs[19]
gsePcutoff1 <- as.numeric(myargs[20])


mkeggPcutoff <-as.numeric(myargs[21])
mkeggQcutoff <- as.numeric(myargs[22])
gmkeggPcutoff <- as.numeric(myargs[23])


############################################################################
frmType <-myargs[3]
analysis <- myargs[24]
#filepath <- myargs[25]
# [MOD] ------------------------------------------------------------------------
# Optional extras (the 24 original arguments are unchanged):
#   * any extra argument ending in ".Rmd" -> report template (default: gsea_report.Rmd next to this script)
#   * extra argument "noreport"           -> do not create the PDF report
topPathview      <- 3      # number of top KEGG pathways drawn with pathview (ORA and GSEA each)
copyGSEAtoUpDown <- FALSE  # TRUE = also copy the GSEA results into Upregulated/ and Downregulated/
if (is.na(eps)) eps <- 1e-10
.scriptArg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
scriptDir  <- if (length(.scriptArg)) dirname(normalizePath(sub("^--file=", "", .scriptArg[1]), mustWork = FALSE)) else getwd()
extraArgs  <- if (length(myargs) > 24) myargs[25:length(myargs)] else character(0)
rmdArg     <- extraArgs[grepl("\\.Rmd$", extraArgs, ignore.case = TRUE)]
reportRmd  <- if (length(rmdArg)) rmdArg[1] else file.path(scriptDir, "gsea_report.Rmd")
makeReport <- !("noreport" %in% tolower(extraArgs))


sink.reset <- function(){
  for(i in seq_len(sink.number())){
    sink(NULL)
  }
}

################################################################################
# [MOD] HELPER FUNCTIONS (new). The analysis code below keeps the original variable names;
#       every change to it is marked with "[MOD]".
################################################################################
# Close every graphics device that is still open (a failed plot used to leave devices open)
closeDevices <- function(){
  for (d in rev(grDevices::dev.list())) try(grDevices::dev.off(d), silent = TRUE)
  invisible(NULL)
}

# Draw one ggplot-like object into a PNG. A failing plot is reported and skipped; it never aborts the run.
safePlot <- function(file, plotExpr, width = 11, height = 7){
  tryCatch({
    CairoPNG(file = file, width = width, height = height, units = "in", res = 300)
    print(plotExpr)
    invisible(dev.off())
    cat(sprintf("Generated %s\n", file))
  }, error = function(e){
    closeDevices()
    if (file.exists(file)) unlink(file)
    cat(sprintf("[PLOT SKIPPED] %s : %s\n", file, substr(conditionMessage(e), 1, 200)))
  })
  invisible(NULL)
}

# Step runner: each analysis module runs inside runStep(). One failing module (e.g. the KEGG server being
# offline) is logged and skipped instead of aborting everything after it. Status goes to Step_Status.csv.
.stepEnv <- new.env()
.stepEnv$log <- list()
resetSteps <- function() .stepEnv$log <- list()
runStep <- function(stepName, expr){
  t0 <- Sys.time(); status <- "OK"; detail <- ""
  cat(sprintf("\n>>> STEP: %s\n", stepName))
  tryCatch(expr, error = function(e){
    status <<- "FAILED"; detail <<- conditionMessage(e)
    cat(sprintf("[STEP FAILED] %s : %s\n", stepName, conditionMessage(e)))
    closeDevices()
  })
  .stepEnv$log[[length(.stepEnv$log) + 1]] <- data.frame(
    Step = stepName, Status = status,
    Seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1),
    Detail = substr(gsub("[\r\n]+", " ", detail), 1, 300), stringsAsFactors = FALSE)
  invisible(status == "OK")
}
writeSteps <- function(file){
  if (length(.stepEnv$log)) write.csv(do.call(rbind, .stepEnv$log), file, row.names = FALSE)
}

# Diverging NES bar plot for a GSEA result (top activated / top suppressed terms by adjusted p-value)
nesBarPlot <- function(res, title, topN = 10){
  d <- as.data.frame(res)
  d <- d[!is.na(d$NES), , drop = FALSE]
  bad <- is.na(d$Description) | d$Description == ""
  d$Description[bad] <- d$ID[bad]
  pos <- d[d$NES > 0, , drop = FALSE]; pos <- head(pos[order(pos$p.adjust), , drop = FALSE], topN)
  neg <- d[d$NES < 0, , drop = FALSE]; neg <- head(neg[order(neg$p.adjust), , drop = FALSE], topN)
  d <- rbind(pos, neg)
  if (nrow(d) == 0) stop("no terms with a non-zero NES")
  d$Direction <- ifelse(d$NES > 0, "Activated (NES > 0)", "Suppressed (NES < 0)")
  d <- d[order(d$NES), , drop = FALSE]
  d$Label <- make.unique(stringr::str_wrap(d$Description, 50))
  d$Label <- factor(d$Label, levels = d$Label)
  ggplot(d, aes(x = NES, y = Label, fill = Direction)) +
    geom_col() +
    scale_fill_manual(values = c("Activated (NES > 0)" = "#B2182B", "Suppressed (NES < 0)" = "#2166AC")) +
    labs(x = "Normalized Enrichment Score (NES)", y = NULL, title = title) +
    theme_bw() +
    theme(plot.title = element_text(face = "bold", size = 13, hjust = 0.5),
          axis.text.y = element_text(size = 9), legend.position = "bottom")
}





# Pick the top terms (by p.adjust) until the combined gene count would exceed max_genes.
pick_terms <- function(obj, max_terms = 15, max_genes = 60, min_terms = 3){
  d <- as.data.frame(obj)
  d <- d[order(d$p.adjust), , drop = FALSE]
  gcol  <- if ("core_enrichment" %in% names(d)) "core_enrichment" else "geneID"   # GSEA vs ORA
  genes <- strsplit(as.character(d[[gcol]]), "/")
  seen <- character(0); keep <- integer(0)
  for (i in seq_len(min(nrow(d), max_terms))) {
    new <- union(seen, genes[[i]])
    if (length(new) > max_genes && length(keep) >= min_terms) break
    seen <- new; keep <- c(keep, i)
  }
  list(desc = d$Description[keep], n_terms = length(keep), n_genes = length(seen))
}

# Figures the original script did not draw: gene-level heat plot, term tree plot and (GSEA only) NES bar plot.
extraPlots <- function(obj, prefix, kind = "ORA", fc = NULL, label = prefix){
  n <- nrow(as.data.frame(obj))
  if (n == 0) return(invisible(NULL))
  
  isReadable <- tryCatch(isTRUE(obj@readable), error = function(e) FALSE)
  objR <- if (isReadable) obj else tryCatch(DOSE::setReadable(obj, OrgDb = get(organism), keyType = "ENTREZID"),
                                            error = function(e) obj)
  cat(sprintf("\nGenerating extra figures for %s...\n", prefix))
  
  # ---------------- HEAT PLOT ----------------
  # GSEA core-enrichment lists are large, so allow fewer terms and a lower term floor
  sel <- if (kind == "GSEA") pick_terms(objR, max_terms = 8,  max_genes = 80, min_terms = 2)
  else                pick_terms(objR, max_terms = 15, max_genes = 60, min_terms = 3)
  
  heat_w   <- max(10, min(30, 0.25 * sel$n_genes + 5))   # width grows with number of genes
  heat_h   <- max(4, 0.35 * sel$n_terms + 2.5)          # height grows with number of terms
  gene_cex <- max(6, min(11, 14 - 0.1 * sel$n_genes))   # more genes -> slightly smaller, but never tiny
  
  heat_title <- paste(strwrap(
    sprintf("%s: Gene-Level Heat Plot of the Top %d Terms (%d genes)", label, sel$n_terms, sel$n_genes),
    width = floor(heat_w * 7)), collapse = "\n")
  
  safePlot(paste0(prefix, "_HeatPlot.png"),
           enrichplot::heatplot(objR, showCategory = sel$desc, foldChange = fc) +
             ggtitle(heat_title) +
             ggplot2::scale_y_discrete(labels = function(x) vapply(x, function(s) paste(strwrap(s, 45), collapse = "\n"), character(1))) +
             ggplot2::theme(
               plot.title.position = "plot",            
               plot.title = ggplot2::element_text(size = 12),
               axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = gene_cex),
               axis.text.y = ggplot2::element_text(size = 10)),
           width = heat_w, height = heat_h)
  
  # ---------------- TREE PLOT ----------------
  if (n >= 6) {
    n_tree <- min(n, 20)
    tree_h <- max(7, 0.4 * n_tree + 3)
    safePlot(paste0(prefix, "_TreePlot.png"),
             {
               obj_t <- obj
               # shorten long term names (keeping them unique) so the labels cannot run into each other
               d_short <- ifelse(nchar(obj_t@result$Description) > 55,
                                 paste0(substr(obj_t@result$Description, 1, 52), "..."), obj_t@result$Description)
               obj_t@result$Description <- make.unique(d_short)
               
               x_tree <- enrichplot::pairwise_termsim(obj_t)
               enrichplot::treeplot(x_tree, showCategory = n_tree,
                                    nCluster = min(5, max(2, floor(n_tree / 4))),   # fewer clusters = fewer cluster labels
                                    nWords = 3) +                                   # shorter cluster labels
                 ggtitle(sprintf("%s: Hierarchical Clustering of Enriched Terms", label))
             },
             width = 15, height = tree_h)
  }
  
  if (kind == "GSEA") {
    safePlot(paste0(prefix, "_NESBarPlot.png"),
             nesBarPlot(obj, sprintf("%s: Top Activated and Suppressed Terms", label)),
             width = 11, height = 8)
  }
  invisible(NULL)
}
# # Figures the original script did not draw: gene-level heat plot, term tree plot and (GSEA only) NES bar plot.
# extraPlots <- function(obj, prefix, kind = "ORA", fc = NULL, label = prefix){
#   n <- nrow(as.data.frame(obj))
#   if (n == 0) return(invisible(NULL))
#   
#   isReadable <- tryCatch(isTRUE(obj@readable), error = function(e) FALSE)
#   
#   objR <- if (isReadable) obj else tryCatch(DOSE::setReadable(obj, OrgDb = get(organism), keyType = "ENTREZID"),
#                                             error = function(e) obj)
#   cat(sprintf("\nGenerating extra figures for %s...\n", prefix))
#   
#   cat_limit <- if (kind == "GSEA") 5 else 15
# 
#     safePlot(paste0(prefix, "_HeatPlot.png"),
#            enrichplot::heatplot(objR, showCategory = min(n, cat_limit), foldChange = fc) +
#              ggtitle(sprintf("%s: Gene-Level Heat Plot of the Top Terms", label)),
#            width = 20, height = 7.5)
#   if (n >= 6) {
#     safePlot(paste0(prefix, "_TreePlot.png"),
#              {
#                x_tree <- enrichplot::pairwise_termsim(obj)
#                enrichplot::treeplot(x_tree, showCategory = min(n, 15)) +
#                  ggtitle(sprintf("%s: Hierarchical Clustering of Enriched Terms", label))+
#                  ggplot2::theme(
#                    text = ggplot2::element_text(size = 8),          # Shrink overall text size
#                    axis.text = ggplot2::element_text(size = 7)      # Shrink axis/node text
#                  )
#              },
#              width = 16, height = 11)
#   }
#   if (kind == "GSEA") {
#     safePlot(paste0(prefix, "_NESBarPlot.png"),
#              nesBarPlot(obj, sprintf("%s: Top Activated and Suppressed Terms", label)),
#              width = 11, height = 8)
#   }
#   invisible(NULL)
# }
################################################################################
#GENE SET ENRICHMENT FUNCTION

geneSetAnalysis<-function(deGenes,folderN,analysis_type,mode="ORA"){ 

  # [MOD] mode = "ORA"  : over-representation of the supplied DE genes (called once for Upregulated, once for Downregulated)
  #       mode = "GSEA" : ranking-based enrichment on the FULL ranked list. It does not depend on the Up/Down split,
  #                       so it is run once per analysis (folder GSEA) instead of twice with identical results.
  #       mode = "BOTH" : the original behaviour (ORA + GSEA in the same folder)
  doORA  <- mode %in% c("ORA", "BOTH")
  doGSEA <- mode %in% c("GSEA", "BOTH")
  resetSteps()
  runStats <- list()

  cat("\n====================================================================\n")
  cat(sprintf("[PROCESS STARTED] INITIALIZING GSEA WORKFLOW FOR: %s\n", analysis_type))
  cat("====================================================================\n")
  cat(sprintf("Input Gene Identifier Type: %s\n", frmType))
   
  # [MOD] species-aware BioMart settings (the original code was hard-coded to the human dataset, so
  #       mouse / rat identifiers were looked up in the wrong species)
  martDataset <- switch(org, hsa = "hsapiens_gene_ensembl", mmu = "mmusculus_gene_ensembl",
                        rno = "rnorvegicus_gene_ensembl", NA_character_)
  symAttr     <- if (org == "hsa") "hgnc_symbol" else "external_gene_name"
    frmType_map <- list(
    "ENSEMBL"  = list(biomart = "ensembl_gene_id", dbi = "ENSEMBL"),
    "SYMBOL"   = list(biomart = symAttr,          dbi = "SYMBOL"),  # [MOD] was "hgnc_symbol"
    "ENTREZID" = list(biomart = "entrezgene_id",    dbi = "ENTREZID"),
    "UNIPROT"  = list(biomart = "uniprotswissprot",  dbi = "UNIPROT")
  )
  
  if(!frmType %in% names(frmType_map)) {
    stop(sprintf("[ERROR] Selected format type '%s' is not supported by mapping tables.", frmType))
  }
 
  biomart_fromAttr <- frmType_map[[frmType]]$biomart
  dbi_keytype      <- frmType_map[[frmType]]$dbi
  frmType <- biomart_fromAttr
  cat(sprintf("Incoming feature identifier profile set to: %s\n", frmType))
  
  
  # ============================================================================
  # GLOBAL BACKGROUND GENE PROCESSING METRICS
  # ============================================================================
  
  # Track the initial number of raw input features:
  initial_bg_count <- length(unique(names(global_raw_list)))
  cat(sprintf("Total raw background genes loaded from dataset: %d\n", initial_bg_count))
  # [MOD] the DE genes get their Ensembl version suffix removed further below; do the same for the
  #       background list, otherwise versioned IDs (ENSG00000000003.14) cannot be found in the OrgDb
  if (dbi_keytype == "ENSEMBL") {
    names(global_raw_list) <- sub("\\..*", "", names(global_raw_list))
    global_raw_list <- global_raw_list[!duplicated(names(global_raw_list))]
  }
  cat(" Querying AnnotationDbi for local background database mapping....\n")
  global_mapping <- suppressMessages(AnnotationDbi::select(
    get(organism), 
    keys    = names(global_raw_list), 
    columns = "ENTREZID", 
    keytype = dbi_keytype
  ))
  # Count how many total rows were returned before filtering
  raw_mapped_rows <- nrow(global_mapping)
  
  cat(sprintf("Total Reference Rows returned by AnnotationDbi: %d\n", raw_mapped_rows))
  cat(sprintf("Duplicated rows generated due to 1-to-many mappings: %d\n", raw_mapped_rows - initial_bg_count))
  global_mapping <- global_mapping[!is.na(global_mapping$ENTREZID) & global_mapping$ENTREZID != "", ]
  
  # Track the final counts after cleaning
  final_mapped_count <- length(unique(global_mapping[[dbi_keytype]]))
  removed_count <- initial_bg_count - final_mapped_count
  
  cat("\n========= MAPPING EFFICIENCY SUMMARY =========\n")
  cat(sprintf("Total unique keys successfully mapped to active Entrez IDs: %d\n", final_mapped_count))
  cat(sprintf("Total unmapped records dropped (NA or Empty string values): %d\n", removed_count))
  cat("============================================================\n\n")
  
  # Create background dataframe, sort by absolute LogFC, and remove duplicate Entrez IDs
  prep_df <- data.frame(
    Key = names(global_raw_list),
    LogFC = as.numeric(global_raw_list),
    AbsLogFC = abs(as.numeric(global_raw_list))
  )
  prep_df <- merge(prep_df, global_mapping, by.x = "Key", by.y = dbi_keytype)
  # [MOD] merge() drops the key column when the input IDs already are Entrez IDs
  if (dbi_keytype == "ENTREZID") prep_df$ENTREZID <- prep_df$Key
  prep_df <- prep_df[order(prep_df$AbsLogFC, decreasing = TRUE), ]
  
  dedup_gsea_df <- prep_df[!duplicated(prep_df$ENTREZID), ]
  
  cat(sprintf("Combined data frame rows after merge processing           : %d\n", nrow(prep_df)))
  cat(sprintf("Redundant shared-destination Entrez rows removed          : %d\n", nrow(prep_df) - nrow(dedup_gsea_df)))
  cat(sprintf("Final un-duplicated background genes saved into rank list : %d\n", nrow(dedup_gsea_df)))
  runStats$background_input    <- initial_bg_count
  runStats$background_mapped   <- final_mapped_count
  runStats$background_unmapped <- removed_count
  runStats$background_ranked   <- nrow(dedup_gsea_df)
  cat("============================================================\n\n")
   # Create the final ordered vector clusterProfiler's GSEA functions demand
  geneList <- dedup_gsea_df$LogFC
  names(geneList) <- dedup_gsea_df$ENTREZID
  geneList <- sort(geneList, decreasing = TRUE)

    #-----------------------------------------------------------------------------
  #                     Global Gene List Completed
  #-----------------------------------------------------------------------------
  
  if (doORA) {   # [MOD] DE-gene identifier mapping is only needed for over-representation (ORA)
  cat("-----------------------------------------------------------------------------\n")
  cat("                        PREPARING DE GENES LIST FOR GSEA                     \n")
  cat("-----------------------------------------------------------------------------\n")
  
  
  # CALCULATING UNIPROT, ENTERZID, SYMBOL, ENSEMBL ACCORDING TO frmType  
  toTypeOptions <- setNames(list(                      # [MOD] symbol attribute depends on the species
    c("uniprotswissprot", symAttr, "entrezgene_id"),
    c("ensembl_gene_id", "uniprotswissprot", "entrezgene_id"),
    c("uniprotswissprot", symAttr, "ensembl_gene_id"),
    c("ensembl_gene_id", symAttr, "entrezgene_id")
  ), c("ensembl_gene_id", symAttr, "entrezgene_id", "uniprotswissprot"))

  # Remove version suffix from Ensembl IDs
  if (frmType == "ensembl_gene_id") {
    cat("\nTruncating Ensembl version decimals for bioMart compatibility...\n")
    deGenes$genes <- sub("\\..*", "", deGenes$genes)
    cat("Cleaned IDs:\n")
    print(head(deGenes$genes)) 
  }
 
  if (frmType %in% names(toTypeOptions)) {
    
    # Build attribute list for getBM()
    fromAttr <- frmType
    toAttrs <- toTypeOptions[[frmType]]
    
    bm_res <- NULL
    
    cat("[BIOMART] Connecting to Ensembl Live Database...\n")
    mirrors <- c("www", "useast", "asia")
    mart <- NULL
    
    for (m in if (is.na(martDataset)) character(0) else mirrors) {   # [MOD] no web query for unsupported species
      cat(sprintf("Attempting connection via mirror: '%s'...\n", m))
      tryCatch({
        if (m == "www") {
          mart <- useMart("ensembl", dataset = martDataset)   # [MOD] was hard-coded to human
        } else {
          mart <- useEnsembl(biomart = "genes", dataset = martDataset, mirror = m)   # [MOD] was hard-coded to human
        }
        if (!is.null(mart)) {
          cat(sprintf("Success! Connected using the '%s' server.\n", m))
          break
        }
      }, error = function(e) {
        cat(sprintf("Warning: Mirror '%s' failed or redirected. Trying next available...\n", m))
      })
    }
    
    # If web servers responded, run your original biomaRt query
    if (!is.null(mart)) {
      cat("[BIOMART] Querying conversion cross-references...\n")
      tryCatch({
        bm_res <- getBM(
          attributes = c(fromAttr, toAttrs),
          filters    = fromAttr,
          values     = deGenes$genes,
          mart       = mart
        )
      }, error = function(e) {
        cat("Warning: getBM query failed on live server. Tripping local fallback...\n")
        bm_res <- NULL
      })
    }
    #else 
    # FALLBACK TRIGGER: Run if mart failed OR getBM returned NULL / empty dataframe
    if (is.null(bm_res) || nrow(bm_res) == 0) {
      # LOCAL DATABASE FALLBACK VIA AN OR CONDITION EFFECT
      cat("\n[NOTICE] Ensembl web services failed! Swapping immediately to local database mapping via AnnotationDbi...\n")
      
      # Mirror the exact biomaRt system naming convention to match your code downstream
      dbi_map <- c("ENSEMBL", "SYMBOL", "ENTREZID", "UNIPROT")                      # [MOD] species-aware symbol attribute
      names(dbi_map) <- c("ensembl_gene_id", symAttr, "entrezgene_id", "uniprotswissprot")
      
      # Check valid keys in local database to avoid fatal .testForValidKeys error
      db_obj <- get(organism)
      valid_db_keys <- AnnotationDbi::keys(db_obj, keytype = dbi_map[[fromAttr]])
      valid_keys <- intersect(deGenes$genes, valid_db_keys)
      missing_keys <- setdiff(deGenes$genes, valid_db_keys)
      if (length(missing_keys) > 0) {
        cat(sprintf("[NOTICE] %d gene(s) not found in local AnnotationDbi database (%s).\n", 
                    length(missing_keys), organism))
        if (length(valid_keys) == 0) {
          stop("[WARNING] NONE of the input genes exist in the local AnnotationDbi database!\n")
        }
      }
      
      if (length(valid_keys) > 0) {
      # Select locally using your preset variables
      local_res <- suppressMessages(AnnotationDbi::select(
      get(organism),
       keys    = deGenes$genes,
       columns = dbi_map[toAttrs],
       keytype = dbi_map[[fromAttr]]
      ))
      } else {
        # Create an empty dataframe with correct structure if no valid keys exist locally
        col_names <- c(dbi_map[[fromAttr]], dbi_map[toAttrs])
        local_res <- setNames(data.frame(matrix(ncol = length(col_names), nrow = 0)), col_names)
      }
      
      # 2. Extract keytype and columns as plain, un-named character vectors
      # curr_keytype <- unname(dbi_map[fromAttr])
      # curr_columns <- unname(dbi_map[toAttrs])
      # 
      # # 3. Clean vector of keys (filter out NAs and empty strings; IDs already version-truncated)
      # query_keys <- as.character(deGenes$genes)
      # query_keys <- unique(query_keys[!is.na(query_keys) & query_keys != ""])
      # 
      # # 4. CRITICAL: AnnotationDbi requires the keytype itself to be inside 'columns'
      # query_columns <- unique(c(curr_keytype, curr_columns))
      # 
      # # 5. Execute select safely using the active OrgDb object
      # org_db <- get(organism) # e.g., org.Hs.eg.db
      # 
      # local_res <- suppressMessages(
      #   AnnotationDbi::select(
      #     x       = org_db,
      #     keys    = query_keys,
      #     columns = query_columns,
      #     keytype = curr_keytype
      #   )
      # )
      
      # Invert map to translate standard uppercase DBI columns back into your specific lowercase strings
      inv_map <- names(dbi_map); names(inv_map) <- dbi_map
      colnames(local_res) <- inv_map[colnames(local_res)]
   
      # Deduplicate columns if any match
      #local_res <- local_res[, !duplicated(colnames(local_res)), drop = FALSE]
      
      # Force columns into the exact layout sequence your code handles next
      bm_res <- local_res[, c(fromAttr, toAttrs), drop = FALSE]
    }# else
    
    # Handle empty or NA values safely
    bm_res[bm_res == "" | is.na(bm_res)] <- "N/A"
    
    print(head(bm_res)) 
    
    # ---- Mapping Status ----
    mapped_genes <- unique(bm_res[[fromAttr]])
   unmapped_genes <- setdiff(deGenes$genes, mapped_genes)
  
    cat("\n======= SIGNIFICANT DE GENES DATABASE ANNOTATION =======\n")
    cat(sprintf("-> Total input DE genes submitted for processing: %d\n", length(deGenes$genes)))
    cat(sprintf("-> Unique input DE genes verified in submission  : %d\n", length(unique(deGenes$genes))))
    cat(sprintf("-> Total database structural query rows returned : %d\n", nrow(bm_res)))
    cat(sprintf("-> DE genes successfully localized in database  : %d\n", length(mapped_genes)))
    cat(sprintf("-> DE genes totally absent from database record   : %d\n", length(unmapped_genes)))
    runStats$de_input    <- length(deGenes$genes)
    runStats$de_mapped   <- length(mapped_genes)
    runStats$de_unmapped <- length(unmapped_genes)
    cat("=======================================================\n")
    
    cat(sprintf("Mapped DE genes (%d):\n", length(mapped_genes)))
    for (i in seq_along(mapped_genes)) {
      # Print the gene and add a comma unless it's the last gene in the row
      cat(sprintf("%-10s", mapped_genes[i]))
      if (i %% 10 == 0 || i == length(mapped_genes)) {
        cat("\n")  # Move to the next line after every 6 genes or at the end
      } else {
        cat(", ")
      }
    }#for
    cat(sprintf("\nUnmapped DE genes (%d):\n", length(unmapped_genes)))
    for (i in seq_along(unmapped_genes)) {
      # Print the gene and add a comma unless it's the last gene in the row
      cat(sprintf("%-10s", unmapped_genes[i]))
      if (i %% 10 == 0 || i == length(unmapped_genes)) {
        cat("\n")  # Move to the next line after every 6 genes or at the end
      } else {
        cat(", ")
      }
    }#for
    
    # ---- Investigate One-to-Many Splits BEFORE deduplication ----
    # Count how many rows each input gene has in the result
    gene_counts <- table(bm_res[[fromAttr]])
    multi_mapped <- gene_counts[gene_counts > 1]
    
    if(length(multi_mapped) > 0) {
      cat("\n[ALERT] The following genes mapped to MULTIPLE target attributes (causing row inflation):\n")
      print(multi_mapped)
    } else {
      cat("\n[INFO] Every mapped gene has exactly one target attribute row.\n")
    }
    
    
  } else {
    stop("[ERROR] Invalid 'frmType' provided.")
  }
  
  cat("\nSaving DEGenes before Deduplication to 'DEGenes_Duplicate.csv'...\n")
  write.table(bm_res,"DEGenes_Duplicate.csv", row.names = FALSE,col.names = TRUE,sep = "\t")
  
  
  cat("Performing cross-reference unique structural deduplication ---\n")
  cat("Removing repeated Entrez Gene IDs; retaining first mapped entry per gene...\n")
  cat("Original rows:", nrow(bm_res), "\n")
  
  cat("\nGenes causing 1-to-many splits:\n")
  print(bm_res[bm_res[[fromAttr]] %in% names(which(table(bm_res[[fromAttr]]) > 1)), ])
  
  # Remove duplicates based on the ENTREZID column
    #duplicate_ids <- bm_res[!duplicated(bm_res$entrezgene_id), ]
  
  # 3. CORRECT DEDUPLICATION: Deduplicate by your input gene column
   deduplicated_res <- bm_res[!duplicated(bm_res[[fromAttr]]), ]
   
   cat("Rows after input gene deduplication(Top 10):", nrow(deduplicated_res), "\n")
  print(head(deduplicated_res,10))
  
  #Creating a new dataframe along with all the columns as per mapped genes
  # Subset deGenes based on matching  frmType IDs in duplicate_ids
  res_df2 = deGenes[deGenes$genes %in% deduplicated_res[[frmType]], ]
  
  print(sprintf("Total mapped Genes: %d",nrow(res_df2)))
  
  # Merge res_df2 with duplicate_ids based on the frmType column (e.g., ENSEMBL)
  res_df2 <- merge(res_df2, deduplicated_res, by.x = "genes", by.y = frmType, all.x = TRUE)
  # [MOD] merge() drops the key column when the input IDs already are Entrez IDs
  if (frmType == "entrezgene_id") res_df2$entrezgene_id <- res_df2$genes
 
   cat("Removing rows with missing (NA), blank, or 'N/A' Entrez Gene IDs...")
  res_df2 <- res_df2[!is.na(res_df2$entrezgene_id) & 
                       res_df2$entrezgene_id != "N/A" & 
                       res_df2$entrezgene_id != "", ]
  cat(sprintf("Total verified Entrez-mapped Genes retained for plotting: %d\n", nrow(res_df2)))
  
  cat("\nSaving DEGenes Details to 'DEGenes_Details.csv'...\n")
  write.table(res_df2,"DEGenes_Details.csv", row.names = FALSE,col.names = TRUE,sep = "\t")
  
  if(analysis_type == "deSeq2")
  {
    cat("\nExtracting log2FoldChange values (DESeq2 standard)...\n")
    de_vector <- res_df2$log2FoldChange
  }else if (analysis_type == "edgeR"){
    cat("\nExtracting logFC values (edgeR standard)...\n")
    de_vector <- res_df2$logFC
  }
  
  #NAMING GENELIST AS PER ENTERZID ALONG WITH LOG2FOLD VALUES
    names(de_vector) <- res_df2$entrezgene_id
  
  # omit any NA values 
  initial_len <- length(de_vector)
  
  # Filter out real NA values AND literal "N/A" strings
  de_vector <- de_vector[!is.na(names(de_vector)) & names(de_vector) != "N/A" & names(de_vector) != ""]
  
  na_dropped <- initial_len - length(de_vector)
  cat(sprintf("Dropped %d genes due to missing (N/A) Entrez IDs.\n", na_dropped))
  
  # ============================================================================
  # FINAL DE GENES GSEA SELECTION SUMMARY
  # ============================================================================
  cat("\n============================================================\n")
  cat("FINAL DE GENES GSEA SELECTION SUMMARY\n")
  cat(sprintf("-> Unique mapped genes containing expression logs: %d\n", initial_len))
  cat(sprintf("-> Invalid annotations dropped (missing or 'N/A' Entrez IDs): %d\n", na_dropped))
  cat(sprintf("-> Total processed DE genes passing to clusterProfiler GSEA : %d\n", length(de_vector)))
  runStats$de_with_entrez <- length(de_vector)
  cat("============================================================\n\n")
  
  
  # sort the list in decreasing order (required for clusterProfiler)
  #Gene Names along with log2foldchange (EntrezID)
  cat("Sorting gene list in decreasing order for clusterProfiler...\n")
  de_geneList = sort(de_vector, decreasing = TRUE)
  
  cat("Final DE geneList vector length:", length(de_geneList), "\n")
  cat("Structure of the DE geneList vector:\n")
  print(str(de_geneList))
  
  #Gene Names (Enterz ID)
  de_genes_only<- names(de_geneList) 
  
  if(length(de_genes_only) == 0) {
    stop("[CRITICAL FAILURE] Zero functional Entrez IDs remaining. Analysis cannot execute.")
  }
  
  cat(sprintf("Final functional Entrez ID array ready for pathway analysis: %d\n", length(de_genes_only)))
  cat(paste(de_genes_only, collapse = ", "), "\n")

  }   # [MOD] end if (doORA)
  # PIPELINE AUTODETECTION: HANDLING TIES DYNAMICALLY
  # ----------------------------------------------------------------------------
  # 1. Check if there are duplicate ranking statistics in the incoming dataset
  runStats$rank_ties_pct <- 0
  total_elements <- length(geneList)
  unique_elements <- length(unique(geneList))
  
  if (unique_elements < total_elements) {
    tie_percentage <- ((total_elements - unique_elements) / total_elements) * 100
    runStats$rank_ties_pct <- round(tie_percentage, 2)
    cat(sprintf("Duplicate values detected (%0.2f%% of list).\nApplying microscopic tie-breaker amount = 1e-7...\n", tie_percentage))
    
    # Apply deterministic jitter only because ties exist
    set.seed(42) # Safe reproducible seed for pipeline environments
    gene_names_backup <- names(geneList) # Backup names
    geneList <- jitter(geneList, amount = 1e-7)
    names(geneList) <- gene_names_backup # Reassign names
    cat("Re-sorting background gene list after tie-breaking adjustments...\n")
    geneList <- sort(geneList, decreasing = TRUE)
  } else {
    cat("[PIPELINE INFO] Perfect rank sequence verified. No ties found, skipping jitter.\n")
  }
  
  
  
  cat(sprintf("Final background geneList prepared successfully. Length: %d\n\n", length(geneList)))
  # [MOD] background (universe) for over-representation = all tested genes. The original code had this
  #       commented out (#universe = geneUniverse), i.e. the universe silently defaulted to every gene in the database.
  geneUniverse <- names(geneList)
  if (doORA) geneUniverse <- unique(c(geneUniverse, de_genes_only))
  runStats$universe_size   <- length(geneUniverse)
  runStats$ranked_genes    <- length(geneList)
  runStats$ranked_positive <- sum(geneList > 0)
  runStats$ranked_negative <- sum(geneList < 0)

  if (doGSEA) {   # [MOD] ranked list saved as a table (used by the report)
    gl_symbols <- tryCatch(suppressMessages(AnnotationDbi::mapIds(get(organism), keys = names(geneList),
                                                                  column = "SYMBOL", keytype = "ENTREZID",
                                                                  multiVals = "first")),
                           error = function(e) rep(NA_character_, length(geneList)))
    write.csv(data.frame(ENTREZID = names(geneList), SYMBOL = unname(gl_symbols), Rank = unname(geneList)),
              "GSEA_RankedGeneList.csv", row.names = FALSE)
  }
  
  #########################################################  
  # 1) GO classification: GO profile at a specific level
  ########################################################
  
  if (doORA) runStep("1: groupGO classification", {   # [MOD] module isolated + ORA only
  cat("\n1: Starting  groupGO Functional Classification Analysis\n")
  # Define a mapping between ontology types and levels
  ontology_levels <- list("BP" = 1, "MF" = 2, "CC" = 3)
  
  # Function for groupGO based on user's choice
  if (groupSub == "ALL") {
    # If user chooses "ALL", run groupGO for BP, MF, and CC
    ontologies <- c("BP", "MF", "CC")
    groupGO_results <- list()
    barplots_list <- list()
    
    # Loop over each ontology and run groupGO
    for (ont in ontologies) {
      groupGO_results[[ont]] <- groupGO(
        gene     = de_genes_only,     # Your vector of gene IDs
        OrgDb    = organism,     # OrgDb object (e.g., org.Mm.eg.db for mouse)
        keyType  = "ENTREZID",   # Key type of the input gene list
        ont      = ont,          # Ontology type (BP, MF, CC)
        level    = ontology_levels[[ont]]  # Level of GO hierarchy
      )
    }
    # Visualize or work with the results for all ontologies
    for (ont in ontologies) {
      print(paste("Results for:", ont))
      print(groupGO_results[[ont]])
      groupGO_results_df <- as.data.frame(groupGO_results[[ont]]@result)
      print(groupGO_results_df)
      cat("\nSaving groupGO results to ",paste0("groupGO_results_", ont, ".csv"),"...\n")
      write.csv(groupGO_results_df, paste0("groupGO_results_", ont, ".csv"), row.names = FALSE)
      sink.reset()
      
    
    
    
    p_temp <- barplot(groupGO_results[[ont]], drop = TRUE,  showCategory = min(nrow(groupGO_results_df), 20))
    p_temp$data <- p_temp$data[order(p_temp$data$Count, decreasing = FALSE), ]
    p_temp$data$Description <- factor(p_temp$data$Description, levels = p_temp$data$Description)
    
    barplots_list[[ont]] <- p_temp +
      # Main Title pointing to your current subontology loop variable (ont)
      ggtitle(sprintf("GO Classification: %s", ont)) +
      # Explicit X/Y axis titles matching your target logic
      labs(x = "Number of Genes (Count)", y = "Gene Ontology (GO) Terms") +
      # Fine-tuned theme parameters for structural neatness
      theme_bw() + # Highly recommended base layer for clean pipeline figures
      theme(
        legend.position = "none",
        plot.title = element_text(face = "bold", size = 12, hjust = 0.5, margin = margin(b = 15)),
        # X and Y Axis Titles formatting
        axis.title.x = element_text(face = "bold", size = 11, margin = margin(t = 12)),
        axis.title.y = element_text(face = "bold", size = 11, margin = margin(r = 12)),
        
        # Axis text marks (ensures long GO terms on Y stay perfectly visible)
        axis.text.y = element_text(size = 10),
        axis.text.x = element_text(size = 10)
      )      
    }#for
    
    # Arrange both plots in a 1x2 grid
    # [MOD] the device used to be opened inside the loop (3 devices, 1 closed -> blank/overwritten PNG)
    CairoPNG(file = "GroupGO_BarPlots.png", width = 15, height = 7, units = "in", res = 300)
    grid.arrange(barplots_list[["CC"]],barplots_list[["MF"]],barplots_list[["BP"]], ncol = 3)
    
    invisible(dev.off())
    
    
    
  } else {
    cat("Selected Ontology Subclass:", groupSub, "\n")
    cat("GO Hierarchy Level:", ontology_levels[[groupSub]], "\n")
    cat("Total Input Genes:", length(de_genes_only), "\n\n")
    # If user selects a single ontology, analyze it directly
    groupGO_results <- groupGO(
      gene     = de_genes_only,    # Your vector of gene IDs
      OrgDb    = organism,    # OrgDb object (e.g., org.Mm.eg.db for mouse)
      keyType  = "ENTREZID",  # Key type of the input gene list
      ont      = groupSub,    # Ontology type chosen by the user (BP, MF, CC)
      level    = ontology_levels[[groupSub]]  # Level of GO hierarchy
    )
    cat("Summary of groupGO Results\n")
    print(groupGO_results)
    
    groupGO_results_df <- as.data.frame(groupGO_results@result)
    cat("\nTotal GO Categories Identified:",
        nrow(groupGO_results_df), "\n\n")
    cat("Top GO Classification Results (Top 10):\n")
    print(head(groupGO_results_df, 10))
    
    write.csv(groupGO_results_df, paste0("groupGO_results_", groupSub, ".csv"), row.names = FALSE)
    sink.reset()
    cat("\nResults saved to:", paste0("groupGO_results_", groupSub, ".csv"), "\n")
    
      cat("Generating GroupGO_BarPlot.png\n")
      CairoPNG(file = paste("GroupGO_BarPlot.png"), width = 11, height = 7, units = "in", res = 300)
      # Set margins to ensure the title is displayed
      par(mar = c(10, 4, 4, 2) + 0.1)  # Bottom, Left, Top, Right
      p <- barplot(groupGO_results, drop = TRUE, showCategory = min(nrow(groupGO_results_df), 20))
      p$data <- p$data[order(p$data$Count, decreasing = FALSE), ]
      p$data$Description <- factor(p$data$Description, levels = p$data$Description)
      p <- p +
        # Set the main title and explicit X/Y labels
        ggtitle(sprintf("Gene Ontology Functional Classification Mapping - Subclass: %s", groupSub)) +
        labs(x = "Number of Genes (Count)", y = "Gene Ontology (GO) Terms") +

        # Fine-tune the text sizes to match your huge image dimensions
        theme(
          # Main Title formatting
          plot.title = element_text(face = "bold", size = 16, hjust = 0.5, margin = margin(b = 20)),

          # X and Y Axis titles (the labels themselves)
          axis.title.x = element_text(face = "bold", size = 12, margin = margin(t = 15)),
          axis.title.y = element_text(face = "bold", size = 12, margin = margin(r = 15)),

          # Axis tick labels (the actual GO terms and number marks)
          axis.text.y = element_text(size = 11),
          axis.text.x = element_text(size = 11)
        )

      print(p)
      invisible(dev.off())
      
      
  }
  
  
  })   # [MOD] end groupGO step
  ##############################################################################  
  # 2) enrichGO: For GO over-representation analysis
  ##############################################################################
  if (doORA) runStep("2: enrichGO", {   # [MOD]
  print("2: STARTING GO OVER-REPRESENTATION ANALYSIS (enrichGO)")
  
  ego <- enrichGO(gene= de_genes_only, #a vector of enterz gene id
                  universe      = geneUniverse,   # [MOD] was commented out
                  OrgDb         = organism,
                  ont           = enrichSub,#enrichSubenrichSub
                  pAdjustMethod = enrichP,#enrichP
                  pvalueCutoff  = enrichPcutoff,#enrichPcutoff
                  qvalueCutoff  = enrichQcutoff,#enrichQcutoff
                  readable      = TRUE)
  if (nrow(as.data.frame(ego)) != 0){
     cat("enrichGO Analysis complete! Significant terms identified: ",nrow(as.data.frame(ego))," \n")
    print("enrichGO over-representation analysis summary:")
    print(head(ego,n=dim(ego)))
    # Convert enrichGO results to a data frame
    ego_df <- as.data.frame(ego)
    
    cat("\nSaving enrichGO results to ",paste0("enrichGO_results_", enrichSub, ".csv"),"...\n")
    write.csv(ego_df, paste0("enrichGO_results_", enrichSub, ".csv"), row.names = FALSE)
    sink.reset()
    
    ###################################################################################
    #enrichGO: Plots
    cat("\nGenerating enrichGO_BarPlot.png (Combined View)...\n")
    CairoPNG(file ="enrichGO_BarPlot.png",width = 12, height = 7, units = "in", res = 300) 
    # First plot: Top 10 GO Enrichment Terms (using enrichplot::barplot)
    p1 <- barplot(ego, drop = TRUE, showCategory = min(nrow(ego_df), 20)) +
      ggtitle("Enriched GO Categories\n(Ranked by Target Gene Count)") +
      labs(x = "Gene Count", y = "Gene Ontology (GO) Terms") +
      theme(
        plot.title   = element_text(face = "bold", size = 12, hjust = 0.5, margin = margin(b = 15)),
        axis.title.x = element_text(face = "bold", size = 10),
        axis.title.y = element_text(face = "bold", size = 10),
        axis.text.y  = element_text(size = 9),
        axis.text.x  = element_text(size = 10),
        plot.margin  = unit(c(1, 1, 1, 1), "cm")
      )
    
    # Second plot: Bar plot of qscore (-log10(p.adjust)) using ggplot2
    p2 <- mutate(ego, qscore = -log(p.adjust, base=10)) %>% 
      barplot(x = "qscore", showCategory = min(nrow(ego_df), 20)) +
      ggtitle("Pathway Distribution Statistical Significance\nCalculated via -log10(p.adjust)") +
      labs(x = "-log10(p.adjust Value)", y = "Gene Ontology (GO) Terms") +
      theme(
        plot.title   = element_text(face = "bold", size = 12, hjust = 0.5, margin = margin(b = 15)),
        axis.title.x = element_text(face = "bold", size = 10),
        axis.title.y  = element_text(face = "bold", size = 10),
        axis.text.y  = element_text(size = 9),
        axis.text.x  = element_text(size = 10),
        plot.margin  = unit(c(1, 1, 1, 1), "cm")
      )
    
    # Arrange both plots in a 1x2 grid
    grid.arrange(p1, p2, ncol = 2, 
                 top = grid::textGrob(sprintf("GO Over-Representation Profiling Matrix (Ontology System: %s)", enrichSub), 
                                      gp = grid::gpar(fontsize = 14, fontface = "bold")))
    invisible(dev.off())
    
    cat("\nGenerating enrichGO_DotPlot.png...\n")
    CairoPNG(file ="enrichGO_DotPlot.png",width = 11, height = 7, units = "in", res = 300)
    print(dotplot(ego,showCategory = min(nrow(ego_df), 20))+ 
            ggtitle("GO Over-Representation Analysis: Significantly Enriched Biological Terms") +
            labs(x = "Gene Ratio (Enriched/Total Mapping Array)", y = "Gene Ontology (GO) Terms") +
            theme(
              plot.title   = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 15)),
              axis.title.x = element_text(face = "bold", size = 12),
              axis.title.y = element_text(face = "bold", size = 12),
              axis.text.y  = element_text(size = 11),
              axis.text.x  = element_text(size = 12),
              plot.margin  = unit(c(1, 1, 1, 1), "cm")
            ))
    invisible(dev.off())
    
    cat("Generating enrichGO_UpsetPlot.png...\n")
    CairoPNG(file ="enrichGO_UpsetPlot.png",width = 11, height = 7, units = "in", res = 300)
    # Generate the upset plot
    print(enrichplot::upsetplot(ego, n = min(nrow(ego_df), 10))+ 
            ggtitle("GO Over-Representation UpSet Intersection Matrix:\n Gene Membership Overlaps")+
            labs(y = "Intersection Size (Gene Count)", x = "GO Term Composition Intersections") +
            theme(
              plot.title  = element_text(face = "bold", size = 12, hjust = 0.5, margin = margin(b = 20)),
              # INCREASE GO TERM NAMES: Scale up the text size for the row names
              axis.text.y  = element_text(size = 9),
              # Increase numeric text sizes on axes
              axis.text.x  = element_text(size = 9),
              axis.title.x = element_text(size = 10, face = "bold"),
              axis.title.y = element_text(size = 10, face = "bold"),
              plot.margin = unit(c(1, 1, 1, 1), "cm")
            ))
    
 
    invisible(dev.off())
    
    x2 <- enrichplot::pairwise_termsim(ego) 
    
    cat("Generating enrichGO_EMAPlot.png...\n")
    CairoPNG(file ="enrichGO_EMAPlot.png",width = 11, height = 7, units = "in", res = 300)
    # INCREASE TEXT: Using the 'cex.params' argument to scale up node labels directly inside the function
    print(enrichplot::emapplot(x2, showCategory = min(nrow(ego_df), 20),
                               node_label_size = 3.0,
                               label_format    = 25
                               
                               )+ 
            ggtitle("GO Semantic Functional Similarity Network of Enriched Biological Pathways")+
      theme(
        plot.title  = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 20)),
        plot.margin = unit(c(1, 1, 1, 1), "cm"),
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 12, face = "bold")
      ))
    
    invisible(dev.off())
    
    cat("Generating enrichGO_CnetPlot.png...\n")
    CairoPNG(file ="enrichGO_CnetPlot.png",width = 11, height = 7, units = "in", res = 300)
    print(cnetplot(ego,
                    categorySizeBy= ~pvalue, 
                   foldChange = de_vector  ,
                   showCategory = min(nrow(ego), 10) 
                   
                   )+  #de_genes_only
      ggtitle("GO Linkage Category Network (Cnetplot): Gene Targets to Enriched Annotation Nodes")+
      theme(plot.title  = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 20)),
            plot.margin = unit(c(1, 2, 1, 1), "cm"),  # Adjust the top, right, bottom, and left margins
            legend.text = element_text(size = 10),
            legend.title = element_text(size = 12, face = "bold")
             ))
    
    invisible(dev.off())
    
    # [MOD] additional figures
    extraPlots(ego, "enrichGO", "ORA", geneList, "GO Over-Representation")
    if (enrichSub != "ALL") safePlot("enrichGO_GoPlot.png", enrichplot::goplot(ego), 12, 9)
  } else {
    cat("[NOTICE] No enriched pathways found above the specified cutoffs in enrichGO analysis.\n")
  }
  })   # [MOD] end enrichGO step
  ###############################################################################
  # 3) gseGO: GO Gene Set Enrichment Analysis
  ###############################################################################

  cat("============================================================\n\n")

  if (doGSEA) runStep("3: gseGO", {   # [MOD]
   print("3: STARTING GO GENE SET ENRICHMENT ANALYSIS (gseGO)")
  # gse <- gseGO(geneList=geneList,
  #              ont =gseSub, # BP,MF,CC,ALL
  #              pvalueCutoff = gsePcutoff,
  #              verbose = TRUE, 
  #              OrgDb = organism,
  #              pAdjustMethod = gseP,
  #              by=gseBy)
  
  go_mappings <- AnnotationDbi::select(get(organism), 
                                       keys = names(geneList), 
                                       columns = c("GO", "ONTOLOGY"), 
                                       keytype = "ENTREZID")
  go_mappings <- go_mappings[!is.na(go_mappings$GO) & !is.na(go_mappings$ONTOLOGY), ]
  if (trimws(gseSub) != "ALL") {
    go_mappings$ONTOLOGY <- trimws(go_mappings$ONTOLOGY)
    go_mappings <- go_mappings[go_mappings$ONTOLOGY == trimws(gseSub), ]
  } else {
    cat("[INFO] 'ALL' subcategory selected. Retaining BP, MF, and CC categories together.\n")
  }
  if (nrow(go_mappings) == 0) {
    stop(sprintf("ERROR: No mappings found for ontology subcategory '%s'.", gseSub))
  }
  go_term2gene <- data.frame(
    term = go_mappings$GO,
    gene = go_mappings$ENTREZID
  )
  go_term2gene <- unique(go_term2gene)
  
  cat(sprintf("Successfully mapped %d unique GO-to-Gene interactions for GSEA.\n", nrow(go_term2gene)))
  
  gse <- GSEA(
    geneList      = geneList,
    TERM2GENE     = go_term2gene,
    pvalueCutoff  = gsePcutoff,
    pAdjustMethod = gseP,
    verbose       = TRUE,
    by            = gseBy,
    eps           = eps   # [MOD] the eps argument was parsed but never used
  )
  
  gse_df <- as.data.frame(gse)
  if (nrow(gse_df) > 0) {
    cat("\nTranslating GO IDs to human-readable term descriptions...\n")
    go_descriptions <- AnnotationDbi::select(GO.db, 
                                             keys = gse@result$ID, 
                                             columns = "TERM", 
                                             keytype = "GOID")
    
    matched_terms <- go_descriptions$TERM[match(gse@result$ID, go_descriptions$GOID)]
    gse@result$Description <- matched_terms
    gse_df$Description <- matched_terms
  }
  cat("Converting internal gene IDs to readable symbols for CnetPlot...\n")
  if (nrow(gse_df) > 0) gse <- DOSE::setReadable(gse,   # [MOD] skip when the result is empty
                                            OrgDb = get(organism), 
                                            keyType = "ENTREZID")
  
  
  if (nrow(as.data.frame(gse)) != 0){

    cat("Number of gseGO results: ",nrow(as.data.frame(gse)),"\n")
    print("gseGO Gene Set Enrichment Analysis summary:")
    print(head(gse,n=dim(gse)))
    gse_df <- as.data.frame(gse)

    cat("\nSaving gseGO results to ",paste0("gseGO_Results(", gseSub, ").csv"),"...\n")
    write.csv(gse_df, paste0("gseGO_Results(", gseSub, ").csv"), row.names = FALSE)
    sink.reset()



    ##############################################################################################################
    # gseGO: PLOTS
    cat("\nGenerating gseGO_DotPlot.png...")

    cat(sprintf("\n[PLOT INFO] Total pathways found: %d. Displaying top: %d terms in DotPlot.\n",
                nrow(as.data.frame(gse)), min(nrow(as.data.frame(gse)), 20)))
    CairoPNG(file ="gseGO_DotPlot.png", width = 11, height = 7, units = "in", res = 300)
    print( dotplot(gse, showCategory = min(nrow(as.data.frame(gse)), 20),
                   title = "Gene Set Enrichment Analysis: GO Categories",
                   split=".sign")+ facet_grid(.~.sign) +
      scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 60),
                       expand = expansion(add = c(1, 1))) +
        scale_size_continuous(range = c(2, 5)) +
      theme(plot.title   = element_text(face = "bold", size = 13, hjust = 0.5, margin = margin(b = 20)),
            axis.text.y  = element_text(size = 8.5, lineheight = 0.75, vjust = 0.5),
            # X-Axis and Legend layout text scaling
            axis.text.x  = element_text(size = 9),
            axis.title.x = element_text(size = 10),
            strip.text   = element_text(size = 11, face = "bold"), # Facet label headers (Activated/Suppressed)
            plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm")))
    invisible(dev.off())

    #Enrichment map: organizes enriched terms into a network with edges connecting overlapping gene sets.
    cat("\nGenerating gseGO_EMAPlot.png...")
    x2 <- enrichplot::pairwise_termsim(gse)
    CairoPNG(file ="gseGO_EMAPlot.png",width = 11, height = 7, units = "in", res = 300)
    print(enrichplot::emapplot(x2, min(nrow(as.data.frame(gse)), 20),
                               node_label_size = 3.0,
                               label_format    = 25

                               )+
      ggtitle("GO Term Enrichment Network: Gene Set Enrichment Analysis")+
      theme(plot.title   = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 20)),
            plot.margin = unit(c(1, 2, 1, 1), "cm")))
    invisible(dev.off())
    #CATEGORY NET PLOT :depicts the linkages of genes and biological concepts

    # categorySize can be either 'pvalue' or 'geneNum'

    cat("\nGenerating gseGO_CnetPlot.png...")
    CairoPNG(file ="gseGO_CnetPlot.png",width = 11, height = 7, units = "in", res = 300)
    print(enrichplot::cnetplot(clusterProfiler::setReadable(gse,    OrgDb = organism,    keyType = "ENTREZID"),
                               categorySizeBy= ~pvalue,
                               foldChange = geneList,
                               showCategory = min(nrow(gse), 10) ,
                   node_label = "all"
                   )+
      ggtitle("Gene-Concept Network: GO Term Enrichment Analysis")+
      theme(plot.title   = element_text(face = "bold", size = 12, hjust = 0.5, margin = margin(b = 15)),

            # Clean legend integration panel settings
            legend.title = element_text(size = 8, face = "bold"),
            legend.text = element_text(size = 7),
            legend.key.size = unit(0.3, "cm"),
            legend.position = "right",

            plot.margin = unit(c(1, 1, 1, 1), "cm")  # Adjust the top, right, bottom, and left margins
      ))

    invisible(dev.off())

    cat("\nGenerating gseGO_RidgePlot.png...")
    CairoPNG(file ="gseGO_RidgePlot.png",width = 11, height = 7, units = "in", res = 300)
    #Ridge PLOT: Grouped by gene set, density plots are generated
    print(ridgeplot(gse, min(nrow(as.data.frame(gse)), 20)) + labs(x = "Enrichment Distribution")+
      scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 50),
                       expand = expansion(add = c(1, 1))) +
      ggtitle("GO Term Enrichment Distribution Across Gene Sets")+
      theme(plot.title   = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 20)),
            axis.text.y  = element_text(size = 10, lineheight = 0.75, vjust = 0.5),
            plot.margin = unit(c(1, 1, 1, 1), "cm")
      ))

    invisible(dev.off())

    cat("\nPreparing individual GSEA pathway charts...\n")

        plotList <- list()
        num_plots <- min(6, nrow(as.data.frame(gse)))

        for(i in 1:num_plots){

          # 1. Enclose gseaplot in print() so it executes and draws properly
          p_base <- print(gseaplot(x = gse, by = "all", geneSetID = i))

          # 2. Build your clean title string
          title_str <- stringr::str_wrap(paste("GSEA: GO Term - ", gse$Description[i]), width = 55)

          # 3. Wrap p_base inside wrap_elements()
          # This turns the uncooperative gseaplot into a standard, fully-behaved layout block
          plotList[[i]] <- patchwork::wrap_elements(panel = p_base) +
            labs(title = title_str) +
            theme(
              # Style and push the title down from the top edge
              plot.title = element_text(
                face = "bold",
                size = 11,
                hjust = 0.5,
                margin = margin(t = 5, b = -3, unit = "pt")
              ),
              # Add clean page margins on the left, right, and bottom edges
              plot.margin = margin(t = 0, r = 5, b = 2, l = 5, unit = "pt")
            )

        } #endfor

        cat("\nGenerating gseGO_GseaPlot.png...\n")

        if (length(plotList) > 0) {
          dynamic_cols <- if (length(plotList) == 1) 1 else 2
          dynamic_rows <- ceiling(length(plotList) / dynamic_cols)

          # 4. Use patchwork's wrap_plots instead of grid.arrange
          # This safely preserves the titles and layout configurations
          final_grid <- patchwork::wrap_plots(plotList, ncol = dynamic_cols, nrow = dynamic_rows)+
            patchwork::plot_layout(guides = "collect") &
            theme(plot.margin = margin(2, 2, 2, 2, unit = "pt")) # Forces tight nesting

          inch_width <- if (dynamic_cols == 1) 6.5 else 13
          inch_height <- dynamic_rows * 4.2  # ~5.3 inches per row of plots

          # Set the canvas device
          CairoPNG(file = "gseGO_GseaPlot.png", width = inch_width, height = inch_height, units = "in", res = 300)

          # Print the final patchwork object directly
          print(final_grid)

          invisible(dev.off())
        }
        # [MOD] additional figures
        extraPlots(gse, "gseGO", "GSEA", geneList, "GO GSEA")
  #############################TESTTING ABOVE
  }#endif
  else {
    cat("[NOTICE] No enriched groups found above the specified cutoffs in gseGO analysis.\n")
  }

  
  
  })   # [MOD] end gseGO step
   # ###############################################################################
  # 4) enrichKEGG: KEGG pathway over-representation analysis
  if (doORA) runStep("4: enrichKEGG", {   # [MOD]
  print("4: STARTING KEGG OVER-REPRESENTATION ANALYSIS (enrichKEGG)")
  ekegg <- NULL
  tryCatch({
  ekegg <- enrichKEGG(gene = de_genes_only,
                      organism = org,
                      pvalueCutoff=enrichPcutoff1,
                      pAdjustMethod=enrichP1,
                      universe=geneUniverse) #,use_internal_data = TRUE  removed as it triggers kegg.db   # [MOD] universe added
  }, error = function(e) {
   
    cat("[NETWORK EXCEPTION] KEGG Server dropped the connection or is offline!\n")
    cat("Error details:", conditionMessage(e), "\n")
    cat("Bypassing server crash. Tripping safety logic paths...\n")
    
    ekegg <<- NULL # Secure container safely as empty across parent environments
  })
  
  if (!is.null(ekegg) && nrow(as.data.frame(ekegg)) != 0){
    
    cat(sprintf("Success! Identified %d significant KEGG pathways.\n", nrow(as.data.frame(ekegg))))
    
     print("KEGG pathway over-representation analysis summary:")
    print(head(ekegg))
    
    ekegg_df<-as.data.frame(ekegg)
    cat("\nSaving KEGG enrichment results to 'enrichKEGG_Results.csv'...\n")
    write.csv(ekegg_df, "enrichKEGG_Results.csv", row.names = FALSE)
    sink.reset()
    
    cat("\nGenerating enrichKEGG_DotPlot.png\n")
    # PLOTS:
    CairoPNG(file ="enrichKEGG_DotPlot.png",width = 11, height = 7, units = "in", res = 300)
    print( dotplot(ekegg, showCategory = min(nrow(ekegg_df), 20), 
                   title = "KEGG Pathway Over-Representation Analysis: Significantly Enriched Functions") + 
      scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 45)) +
      theme(plot.title   = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 10)),
            plot.margin = unit(c(1, 2, 1, 1), "cm"),
            legend.text = element_text(size = 12),
            legend.title = element_text(size = 14, face = "bold")
            
            ))
    invisible(dev.off())
    
    cat("\nGenerating enrichKEGG_BarPlot.png\n")
    CairoPNG(file ="enrichKEGG_BarPlot.png",width = 11, height = 7, units = "in", res = 300)
    
    print(barplot(ekegg, drop = TRUE, showCategory = min(nrow(ekegg_df), 20)) +
            ggtitle("Top Over-Represented KEGG Pathways (Ranked by Transferred Gene Count)")+
            theme(plot.title   = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 10)),
                  plot.margin = unit(c(1, 1, 1, 1), "cm")))
    invisible(dev.off())
    
    cat("\nCalculating pairwise similarity between enriched terms...\n")
    x2 <- enrichplot::pairwise_termsim(ekegg) 
    print(x2)
    cat("\nDimensions of termsim matrix: ", paste(dim(x2@termsim), collapse = " x "), "\n")
    
    off_diag_sim <- x2@termsim[upper.tri(x2@termsim)]
    unique_vals <- unique(off_diag_sim)
    cat("Unique off-diagonal values in termsim:", unique_vals, "\n")
   
     # Safer: check it's a real matrix and has off-diagonal similarities
    if (!is.null(x2@termsim) &&
        is.matrix(x2@termsim) &&
        nrow(x2@termsim) > 1 &&
        sum(x2@termsim[upper.tri(x2@termsim)]) > 0 &&
        length(unique(x2@termsim[upper.tri(x2@termsim)])) > 1) {
      
    cat("\nGenerating enrichKEGG_EMAPlot.png\n")
    CairoPNG(file ="enrichKEGG_EMAPlot.png",width = 11, height = 7, units = "in", res = 300)
    
    print(enrichplot::emapplot(x2, showCategory = min(nrow(ekegg_df), 20),
                               node_label_size = 3.0,
                               label_format    = 25
                               )+ 
            ggtitle("KEGG Pathway Over-Representation Similarity Map: Functional Topology Networks")+
            theme(plot.title   = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 10)),
                  plot.margin = unit(c(0.5, 1, 0.5, 1), "cm")))
    invisible(dev.off()) 
    } else {
      cat("Not enough pathway similarity for emapplot. Skipping plot.\n")
    }
    
    
    cat("\nGenerating enrichKEGG_UpsetPlot.png\n")
    # Clean, wide canvas layout to handle the text naturally
    CairoPNG(file = "enrichKEGG_UpsetPlot.png", width = 13, height = 7, units = "in", res = 300)
    
    # Generate the base upset plot from your standard KEGG object (max 10 terms)
    p_upset <- enrichplot::upsetplot(ekegg, n = min(nrow(ekegg_df), 10))
    
    # Safely shrink the inner label sizes with the downstream operator
    p_upset_tuned <- p_upset & 
      theme(
        axis.text.y = element_text(size = 9.5),
        axis.text.x = element_text(size = 9.5)
      )
    
    # Add the main title on the outer structural canvas
    final_upset <- ggplotify::as.ggplot(p_upset_tuned) + 
      labs(title = "KEGG Pathways: Set Intersections of Enriched Genes") +
      theme(
        plot.title = element_text(
          face = "bold", 
          size = 14, 
          hjust = 0.5, 
          margin = margin(t = 10, b = 5)
        ),
        plot.margin = margin(t = 5, r = 10, b = 5, l = 10, unit = "pt")
      )
    
    print(final_upset)
    invisible(dev.off())
    cat("\nGenerating enrichKEGG_CNETPlot.png\n")
    # Networks require extra breathing space, so we expand to 13x9 inches
    CairoPNG(file = "enrichKEGG_CNETPlot.png", width = 13, height = 9, units = "in", res = 300)
    
    print(
      enrichplot::cnetplot(clusterProfiler::setReadable(ekegg,    OrgDb = organism,    keyType = "ENTREZID"), 
                           showCategory = min(nrow(ekegg_df), 10), 
                           foldChange = geneList
                           ) +           
        ggtitle("KEGG Pathway Frameworks: Category-Gene Networks") +
        theme(
          plot.title  = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 10)),
          plot.margin = unit(c(1, 1, 1, 1), "cm")
        )
    )
    
    invisible(dev.off())
    
    # [MOD] additional figures
    extraPlots(ekegg, "enrichKEGG", "ORA", geneList, "KEGG Pathway Over-Representation")
    #  pathwayID<-ekegg@result$ID[1]
    
    #Pathway Diagram
    # browseKEGG(ekegg,pathwayID )
  }#endif
  else {
   
    cat("[WARNING] enrichKEGG returned no significant pathways.\n")
    cat("Possible causes include:\n")
    cat(" - Strict statistical thresholds\n")
    cat(" - Insufficient Entrez ID mapping\n")
    cat(" - KEGG server/network instability\n")  
  }#else
  
  })   # [MOD] end enrichKEGG step
  ###############################################################################
  # 5) gseKEGG: KEGG pathway gene set enrichment analysis
  if (doGSEA) runStep("5: gseKEGG", {   # [MOD]
  print("5: STARTING KEGG PATHWAY GENE SET ENRICHMENT ANALYSIS (gseKEGG)")
    
  tryCatch({
    
    gsekegg <- gseKEGG(geneList     = geneList,
                       organism     = org,#keggOrg,
                       pvalueCutoff = gsePcutoff1,
                       pAdjustMethod = gseP1,
                       keyType = "ncbi-geneid",
                       eps = eps   # [MOD]
    )
    
    if (!is.null(gsekegg) && nrow(as.data.frame(gsekegg)) != 0){
      cat(sprintf("Success! gseKEGG calculated %d enriched tracks.\n", nrow(as.data.frame(gsekegg))))
      # View the top results and p-values
      head(gsekegg@result[, c("ID", "Description", "pvalue", "p.adjust")])
      
      print("KEGG pathway gene set enrichment analysis")
      head(gsekegg)
      
      gsekegg_df<-as.data.frame(gsekegg)
      print(gsekegg_df)
      write.csv(gsekegg_df, "gseKEGG_Results.csv", row.names = FALSE)
      sink.reset()
      
      # gseKEGG: PLOTS
      cat("\nGenerating gseKEGG_DotPlot.png\n")
      CairoPNG(file ="gseKEGG_DotPlot.png",width = 11, height = 7, units = "in", res = 300)
      print(dotplot(gsekegg, showCategory = min(nrow(gsekegg_df), 20), 
                    title = "KEGG Pathway Gene Set Enrichment Analysis (GSEA): Regulation Profiles" , split=".sign") + 
              facet_grid(.~.sign) + 
              scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 50),
                               expand = expansion(add = c(1, 1))) +
              theme(plot.title   = element_text(face = "bold", size = 16, hjust = 0.5, margin = margin(b = 20)),
                    axis.text.y  = element_text(size = 10, lineheight = 0.75, vjust = 0.5),
                    axis.text.x  = element_text(size = 11),
                    axis.title.x = element_text(size = 13, face = "bold"),
                    strip.text   = element_text(size = 13, face = "bold"), # Facet label headers (Activated/Suppressed)
                    plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm"))
            )
      invisible(dev.off())
      # #Enrichment map organizes enriched terms into a network with edges connecting overlapping gene sets. 
      
      x2 <- enrichplot::pairwise_termsim(gsekegg) 
      cat("\nGenerating gseKEGG_EMAPPlot.png\n")
      CairoPNG(file ="gseKEGG_EMAPPlot.png",width = 11, height = 7, units = "in", res = 300)
      print(enrichplot::emapplot(x2, showCategory = min(nrow(gsekegg_df), 20))+ 
              ggtitle("KEGG GSEA Semantic Similarity Map: Enriched Pathway Functional Connections")+
        theme(plot.title   = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 10)),
              plot.margin = unit(c(1, 1, 1, 1), "cm")))
      invisible(dev.off())
      
      # #CATEGORY NET PLOT :depicts the linkages of genes and biological concepts
      # # categorySize can be either 'pvalue' or 'geneNum'
      cat("\nGenerating gseKEGG_CnetPlot.png\n")
      CairoPNG(file ="gseKEGG_CnetPlot.png",width = 11, height = 7, units = "in", res = 300)
      print(cnetplot(clusterProfiler::setReadable(gsekegg,    OrgDb = organism,    keyType = "ENTREZID"), 
                     categorySizeBy= ~pvalue,  foldChange = geneList,
                     showCategory = min(nrow(gsekegg), 10) 
                     )+ 
        ggtitle("KEGG Linkage Network Graph (Cnetplot): Core Expression Links to Enriched Pathways")+
        theme(plot.title   = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 10)),
              plot.margin = unit(c(1, 1, 1, 1), "cm")  # Adjust the top, right, bottom, and left margins
        ))
      
      invisible(dev.off())
      cat("\nGenerating gseKEGG_RidgePlot.png\n")
      CairoPNG(file ="gseKEGG_RidgePlot.png",width = 11, height = 7, units = "in", res = 300)
      #Ridge PLOT: Grouped by gene set, density plots are generated
      print(ridgeplot(gsekegg, showCategory = min(nrow(gsekegg_df), 20)) + 
              labs(x = "Core Enrichment Score Density Profile Distributions") +
              ggtitle("Expression Shift Density Scales Across Significantly Enriched KEGG Pathways") +
              theme(plot.title   = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 10)),
              plot.margin = unit(c(1, 1, 1, 1), "cm") ,
              axis.text.y = element_text(size = 8)
        ))
      
      invisible(dev.off())
      
      
      cat("\nGenerating gseKEGG_GseaPlot.png\n")
      CairoPNG(file ="gseKEGG_GseaPlot.png",width = 12, height = 8, units = "in", res = 300)
      
      plotList<-list()
      for(i in 1:min(10, length(gsekegg$Description))){
        plotList[[i]] <- print(gseaplot(gsekegg, by = "all", title = gsekegg$Description[i], geneSetID = i))+
          ggtitle(paste("GSEA: KEGG Pathway - " , gsekegg$Description[i]))+
          theme(plot.title = element_text(size = 9, face = "bold",hjust = 0.5),
                axis.title.x = element_text(size = 8),
                axis.text.y = element_text(size = 7),
                axis.text.x  = element_text(size = 7),
                axis.title.y = element_text(size = 8),
                plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm")  
          )
      }
      
      # Dynamically arrange the plots (handles less than 10 elements)
      if (length(plotList) > 0) {
        dynamic_cols <- if (length(plotList) == 1) 1 else 2
        dynamic_rows <- ceiling(length(plotList) / dynamic_cols)
        do.call(grid.arrange, c(plotList, nrow = dynamic_rows, ncol = dynamic_cols))
      }
      invisible(dev.off())
      
      
      # [MOD] additional figures
      extraPlots(gsekegg, "gseKEGG", "GSEA", geneList, "KEGG Pathway GSEA")
    }#endif
    else {
      cat("[WARNING] No significant gseKEGG pathways detected under current filtering thresholds.\n")
    }
  }, error = function(e) {
    cat("[RUNTIME ERROR] KEGG GSEA structural calculation dropped out:", conditionMessage(e), "\n")
    closeDevices()   # [MOD]
  
  })
  
  
  })   # [MOD] end gseKEGG step
  ###############################################################################
  
  ###############################################################################
  #6) enrichMKEGG: KEGG module over-representation analysis
  if (doORA) runStep("6: enrichMKEGG", {   # [MOD]
  print("6: STARTING KEGG MODULE OVER-REPRESENTATION ANALYSIS (enrichMKEGG)")
  mkk <- NULL
  tryCatch({
  mkk <- enrichMKEGG(gene = de_genes_only,
                     organism = org,
                     pvalueCutoff = mkeggPcutoff,
                     qvalueCutoff = mkeggQcutoff,   # [MOD] was mkeggPcutoff (mkeggQcutoff, arg 22, was never used)
                     pAdjustMethod = enrichP1,
                     universe = geneUniverse   # [MOD]
  )
  }, error = function(e) {
    cat("[NETWORK EXCEPTION] KEGG Module Server connection dropped during ORA!\n")
    mkk <<- NULL   # [MOD] was "emkegg", a variable that is never used
  })
  
  if (!is.null(mkk) && nrow(as.data.frame(mkk)) != 0){
    cat("Success! Number of enrichMKEGG results: ",nrow(as.data.frame(mkk)),"\n")
    
    print("KEGG module over-representation analysis summary:")
    head(mkk)
    
    mkk_df<-as.data.frame(mkk)
    
    write.csv(mkk_df, "enrichMKEGG_Results.csv", row.names = FALSE)
    sink.reset()
    
    #####################
    #PLOTS
    cat("\nGenerating enrichMKEGG_DotPlot.png\n")
    CairoPNG(file ="enrichMKEGG_DotPlot.png",width = 11, height = 7, units = "in", res = 300)
    print(dotplot(mkk, showCategory = min(nrow(mkk_df), 20), 
                  title = "KEGG Functional Modules Over-Representation Analysis: Enriched Structs") + 
            scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 70),
                             expand = expansion(add = c(1, 1))) +
            theme(plot.title   = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 10)),
                  axis.text.y  = element_text(size = 8, lineheight = 0.75, vjust = 0.5),
                  plot.margin = unit(c(1, 2, 1, 1), "cm")))
    invisible(dev.off())
    
    x2 <- enrichplot::pairwise_termsim(mkk) 
    cat("\nGenerating enrichMKEGG_EMAPPlot.png\n")
    CairoPNG(file ="enrichMKEGG_EMAPPlot.png",width = 11, height = 7, units = "in", res = 300)
    print(enrichplot::emapplot(x2, showCategory = min(nrow(mkk_df), 20),
                               node_label_size = 2.5,label_format    = 25
                               )+
           
      ggtitle("Enriched KEGG Structural Modules: Network Association Topology Maps")+
      theme(plot.title   = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 10)),
            plot.margin = unit(c(1, 2, 1, 1), "cm")))
    invisible(dev.off())
    
    cat("\nGenerating enrichMKEGG_BarPlot.png\n")
    CairoPNG(file = "enrichMKEGG_BarPlot.png", width = 11, height = 7, units = "in", res = 300)
    
    print(
      barplot(mkk, showCategory = min(nrow(mkk_df), 20),
              title = "KEGG Functional Modules: Pathway Enrichment Significance") + 
        scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 70),
                         expand = expansion(add = c(1, 1))) +
        theme(plot.title   = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 10)),
              axis.text.y  = element_text(size = 8, lineheight = 0.75, vjust = 0.5),
              plot.margin  = unit(c(1, 2, 1, 1), "cm"))
    )
    
    invisible(dev.off())
    
    cat("\nGenerating enrichMKEGG_CNETPlot.png\n")
    # Networks require a bit more breathing room, so we use 13x9 inches
    CairoPNG(file = "enrichMKEGG_CNETPlot.png", width = 13, height = 9, units = "in", res = 300)
    
    print(
      enrichplot::cnetplot(clusterProfiler::setReadable(mkk,    OrgDb = organism,    keyType = "ENTREZID"), 
                           showCategory = min(nrow(mkk_df), 10), 
                          foldChange = geneList) +  # <-- Pass your named numeric vector here!
        ggtitle("KEGG Functional Modules: Category-Gene Networks") +
        theme(plot.title   = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 10)),
              plot.margin  = unit(c(1, 1, 1, 1), "cm"))
    )
    
    invisible(dev.off())
    
    cat("\nGenerating enrichMKEGG_UpsetPlot.png\n")
    # Clean, wide canvas layout to handle the text naturally
    CairoPNG(file = "enrichMKEGG_UpsetPlot.png", width = 13, height = 7, units = "in", res = 300)
    
    # 1. Generate the base upset plot from your original object
    p_upset <- enrichplot::upsetplot(mkk, n = min(nrow(mkk_df), 10))
    
    # 2. Directly shrink the inner label sizes with zero extra layout hacks
    p_upset_tuned <- p_upset & 
      theme(
        axis.text.y = element_text(size = 9.5),
        axis.text.x = element_text(size = 9.5)
      )
    
    # 3. Apply the centered title to the main canvas
    final_upset <- ggplotify::as.ggplot(p_upset_tuned) + 
      labs(title = "KEGG Functional Modules: Set Intersections of Enriched Pathways") +
      theme(
        plot.title = element_text(
          face = "bold", 
          size = 14, 
          hjust = 0.5, 
          margin = margin(t = 10, b = 5)
        ),
        plot.margin = margin(t = 5, r = 10, b = 5, l = 10, unit = "pt")
      )
    
    # Print the final object to the file device
    print(final_upset)
    
    invisible(dev.off())
    # [MOD] additional figures
    extraPlots(mkk, "enrichMKEGG", "ORA", geneList, "KEGG Module Over-Representation")
    #  browseKEGG(mkk_result, pathwayID = "M00123")  # M00123 is an example module
  } else{
    cat("None of the input genes are annotated in KEGG modules. Skipping enrichMKEGG.\n")
  }
  })   # [MOD] end enrichMKEGG step
  ##############################################################################
  # 7) gseMKEGG
  if (doGSEA) runStep("7: gseMKEGG", {   # [MOD]
  print("7: STARTING KEGG MODULE GENE SET ENRICHMENT ANALYSIS (gseMKEGG)")
  
  
  # Fetch all valid KEGG module genes for your organism via KEGGREST API
  kegg_ids <- tryCatch({
    KEGGREST::keggLink(org, "module")
  }, error = function(e) {
    message("[NETWORK ERROR] Failed to reach rest.kegg.jp: ", e$message)
    return(NULL)
  })
  
  if (!is.null(kegg_ids)) {
  # Crucial Change: Use bg_geneList (the 20,000 background genes) for GSEA validation!
  formatted_query_ids <- paste0(org, ":", names(geneList))
  all_kegg_genes      <- unname(kegg_ids)
  # Validate your bg_geneList entries against the official database
  valid_ids <- formatted_query_ids %in% all_kegg_genes
  cat("Number of background geneList entries mapping to KEGG Modules: ", sum(valid_ids), "out of", length(geneList), "\n")
  } else {
    valid_ids <- FALSE
    cat("[WARNING] Could not fetch KEGG module mappings due to network error. Skipping validation.\n")
  }
  
  
  # kegg_ids <- KEGGREST::keggLink(org, "module")  # or pathway if you're doing enrichKEGG
  # formatted_query_ids <- paste0("hsa:", names(geneList))
  # all_kegg_genes      <- unname(kegg_ids)
  # 
  # # Validate your geneList
  # valid_ids <- formatted_query_ids %in% all_kegg_genes #paste0("hsa:", names(geneList)) %in% names(kegg_ids)
  # cat("Number of geneList entries mapping to KEGG Modules: ", sum(valid_ids), "out of", length(geneList), "\n")
  # 
  mkk2 <- NULL
  if (sum(valid_ids) > 0) {
    cat("Running gseMKEGG with valid gene IDs...\n")
    mkk2 <- tryCatch({
      gseMKEGG(
        geneList = geneList,
        organism = org,
        keyType = "ncbi-geneid",
        pvalueCutoff = gmkeggPcutoff,
        pAdjustMethod = gseP1,
        eps           = eps
      )
    }, error = function(e) {
      message("gseMKEGG failed: ", e$message)
      mkk2 <- NULL
    })
  } else {
    cat("No valid gseMKEGG mappable gene IDs found in geneList. Skipping gseMKEGG.\n")
    mkk2 <- NULL
  }
  
  
  if (!is.null(mkk2) && nrow(as.data.frame(mkk2)) != 0){
    
    cat("Success! Number of gseMKEGG results: ",nrow(as.data.frame(mkk2)),"\n")
    
    print("gseMKEGG module gene set enrichment analysis summary:")
    head(mkk2)
    
    mkk2_df<-as.data.frame(mkk2)
    
    write.csv(mkk2_df, "gseMKEGG_Results.csv", row.names = FALSE)
    sink.reset()
    
    #PLOTS
    cat("\nGenerating gseMKEGG_DotPlot.png\n")
    CairoPNG(file ="gseMKEGG_DotPlot.png",width = 11, height = 7, units = "in", res = 300)
    print(dotplot(mkk2, showCategory = min(nrow(mkk2_df), 20), 
                  title = "KEGG Module Gene Set Enrichment Analysis (GSEA): Dotplot Mapping Profiles") + 
            scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 50),
                             expand = expansion(add = c(1, 1))) +
            theme(plot.title   = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 10)),
                  axis.text.y  = element_text(size = 8.5),
                  plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm")))
    invisible(dev.off())
    tryCatch({
    x2 <- enrichplot::pairwise_termsim(mkk2) 
    if (!is.null(x2) && nrow(as.data.frame(x2)) > 1) {
      cat("\nGenerating gseMKEGG_EMAPPlot.png\n")
    CairoPNG(file = "gseMKEGG_EMAPPlot.png", width = 14, height = 9, units = "in", res = 300)
    
    # Generate your exact original plot cleanly—no hidden layer modifications
    p_emap <- enrichplot::emapplot(x2, showCategory = min(nrow(mkk2_df), 20))
    
    print(
      p_emap +  
        ggtitle("KEGG Module GSEA Network Topology: Similarity Array Interactions Maps") +
        theme(
          # The title size can stay at 14 because the canvas is wider now
          plot.title   = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 15)),
          plot.margin  = unit(c(0.75, 1, 0.75, 1), "cm")
        )
    )
    
    invisible(dev.off())
    } else {
      cat("EMAPPlot skipped: Insufficient terms (<2) to build a similarity network graph.\n")
    }
    }, error = function(e) {
      cat("[WARNING] EMAPPlot failed due to node layout issue: ", e$message, "\n")
      if (dev.cur() > 1) dev.off()
    })
    
      
    cat("\nGenerating gseMKEGG_GseaPlot.png\n")
    
    CairoPNG(file ="gseMKEGG_GseaPlot.png",width = 12, height = 8, units = "in", res = 300)
    
    plotList<-list()
    for(i in 1:min(10, length(mkk2$Description))){
      plotList[[i]] <- print(gseaplot(mkk2, by = "all", title = mkk2$Description[i], geneSetID = i))+
        ggtitle(stringr::str_wrap(paste("GSEA: KEGG Module - " , mkk2$Description[i]), 
                                  width = 45))+
        theme(plot.title   = element_text(face = "bold", size = 9, 
                                          hjust = 0.5, margin = margin(b = 10)),
              plot.margin = unit(c(0.4, 0.4, 0.4, 0.4), "cm"),
              axis.title.x = element_text(size = 8),
              axis.text.y = element_text(size = 7),
              axis.text.x  = element_text(size = 7),
              axis.title.y = element_text(size = 8)
        )
    }
    # Dynamically arrange the plots (handles less than 10 elements)
    if (length(plotList) > 0) {
      dynamic_cols <- if (length(plotList) == 1) 1 else 2
      dynamic_rows <- ceiling(length(plotList) / dynamic_cols)
      do.call(grid.arrange, c(plotList, nrow = dynamic_rows, ncol = dynamic_cols))
    }
    invisible(dev.off())
  
    cat("\nGenerating gseMKEGG_RidgePlot.png\n")
    # Ridge plots need horizontal space for density waves and clear vertical row separation
    CairoPNG(file = "gseMKEGG_RidgePlot.png", width = 12, height = 8, units = "in", res = 300)
    
    print(
      enrichplot::ridgeplot(mkk2, showCategory = min(nrow(mkk2_df), 20)) + 
        scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 50)) +
        ggtitle("KEGG Module GSEA: Core Enrichment Expression Distributions") +
        theme(
          plot.title  = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 10)),
          axis.text.y = element_text(size = 8.5),
          plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm")
        )
    )
    
    invisible(dev.off())
    
    cat("\nGenerating gseMKEGG_CNETPlot.png\n")
    # Networks require an open grid canvas to spread out complex module connections
    CairoPNG(file = "gseMKEGG_CNETPlot.png", width = 13, height = 9, units = "in", res = 300)
    
    print(
      enrichplot::cnetplot(clusterProfiler::setReadable(mkk2,    OrgDb = organism,    keyType = "ENTREZID"), 
                           showCategory = min(nrow(mkk2_df), 10), 
                           foldChange = geneList) +              # Colors gene nodes dynamically by expression values
        ggtitle("KEGG Module Frameworks: Functional Category-Gene Networks") +
        theme(
          plot.title  = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 10)),
          plot.margin = unit(c(1, 1, 1, 1), "cm")
        )
    )
    
    invisible(dev.off())
    
    
    
    # [MOD] additional figures
    extraPlots(mkk2, "gseMKEGG", "GSEA", geneList, "KEGG Module GSEA")
    }else {
    cat("No significant KEGG module enrichment or mapping failed.\n")
  }#endif
  
  
  })   # [MOD] end gseMKEGG step
  
  #-------------------------------------------------------------------------------
  #                         PATHWAY ANALYSIS
  #-------------------------------------------------------------------------------
  # [MOD] The original rendered the same top pathway up to three times, and an unreachable KEGG server aborted
  #       everything after this point. Now the top 'topPathview' ORA and GSEA pathways are rendered once each and
  #       every call is protected.
  renderPathview <- function(df, label){
    if (is.null(df) || nrow(df) == 0) {
      cat(sprintf("[INFO] No %s KEGG data found for Pathview.\n", label))
      return(invisible(NULL))
    }
    df <- df[order(df$p.adjust), ]
    for (pid in head(df$ID, topPathview)) {
      # Clean the ID (e.g., "hsa04110" -> "04110")
      clean_id <- gsub("[a-zA-Z]", "", pid)
      cat(sprintf("[PATHVIEW - %s] Rendering map for %s%s\n", label, org, clean_id))
      tryCatch({
        pathview(
          gene.data  = geneList,           # full background ranked list with Entrez IDs
          pathway.id = clean_id,
          species    = org,                # three-letter KEGG code (e.g., "hsa")
          limit      = list(gene = max(abs(geneList)), cpd = 1),
          bins       = list(gene = 20, cpd = 20)
        )
        cat(sprintf("[PATHVIEW] Success! Saved '%s%s.pathview.png'.\n", org, clean_id))
      }, error = function(e) cat(sprintf("[PATHVIEW SKIPPED] %s%s : %s\n", org, clean_id, conditionMessage(e))))
    }
    invisible(NULL)
  }
  closeDevices()
  ekegg_df_arg   <- if (exists("ekegg_df",   inherits = FALSE)) ekegg_df   else NULL
  gsekegg_df_arg <- if (exists("gsekegg_df", inherits = FALSE)) gsekegg_df else NULL
  if (doORA)  runStep("Pathview (ORA)",  renderPathview(ekegg_df_arg,   "ORA"))
  if (doGSEA) runStep("Pathview (GSEA)", renderPathview(gsekegg_df_arg, "GSEA"))

  #-------------------------------------------------------------------------------
  #                         REACTOME PATHWAY INTEGRATION
  #-------------------------------------------------------------------------------
  # Map your 3-letter 'org' variable to Reactome's full-name requirements
  # [MOD] unsupported organisms are skipped (the original crashed with "object 'reactome_organism' not found")
  reactome_organism <- switch(org, hsa = "human", mmu = "mouse", rno = "rat", dre = "zebrafish",
                              dme = "fly", cel = "celegans", sce = "yeast", NA_character_)

  if (is.na(reactome_organism)) {
    cat(sprintf("\n[REACTOME] Skipped: KEGG organism '%s' is not supported by ReactomePA.\n", org))
  } else {
    cat(sprintf("\n[REACTOME] Executing Profiling Step on '%s' Space...\n", reactome_organism))

    # ---- 1. Over-Representation Analysis (ORA) ----
    if (doORA) runStep("Reactome ORA", {
      reactome_enrich <- enrichPathway(
        gene         = de_genes_only,      # Character vector of significant Entrez IDs
        organism     = reactome_organism,
        pvalueCutoff = 0.05,
        universe     = geneUniverse,       # [MOD] all tested genes as background
        readable     = TRUE                # Flips Entrez IDs back to reader-friendly Gene Symbols
      )
      reactome_enrich_df <- as.data.frame(reactome_enrich)

      if (nrow(reactome_enrich_df) > 0) {
        write.csv(reactome_enrich_df, "Reactome_ORA_Results.csv", row.names = FALSE)   # [MOD] table was not saved before
        sink.reset()
        cat("Generating Reactome_DotPlot.png\n")
        safePlot("Reactome_DotPlot.png",
          dotplot(reactome_enrich, showCategory = min(nrow(reactome_enrich_df), 20),
                  title = "Reactome Frameworks: Pathway Over-Representation Mapping Profiles") +
            scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 50),
                             expand = expansion(add = c(1, 1))) +
            theme(
              plot.title  = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 10)),
              axis.text.y = element_text(size = 8.5),
              plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm")
            ),
          width = 11, height = 7)

        # [MOD] additional figures
        safePlot("Reactome_BarPlot.png",
          barplot(reactome_enrich, showCategory = min(nrow(reactome_enrich_df), 20)) +
            ggtitle("Reactome Pathways: Top Terms by Gene Count"), width = 11, height = 7)
        if (nrow(reactome_enrich_df) >= 2) {
          safePlot("Reactome_EMAPlot.png",
            enrichplot::emapplot(enrichplot::pairwise_termsim(reactome_enrich),
                                 showCategory = min(nrow(reactome_enrich_df), 20)) +
              ggtitle("Reactome Pathways: Term Similarity Network"), width = 12, height = 9)
        }
        safePlot("Reactome_CnetPlot.png",
          cnetplot(reactome_enrich, showCategory = min(nrow(reactome_enrich_df), 10), foldChange = geneList) +
            ggtitle("Reactome Pathways: Gene-Concept Network"), width = 13, height = 9)
        extraPlots(reactome_enrich, "Reactome", "ORA", geneList, "Reactome Over-Representation")
      } else {
        cat("[NOTICE] No enriched Reactome pathways found above the specified cutoffs.\n")
      }
    })

    # ---- 2. Gene Set Enrichment Analysis (GSEA) ----
    if (doGSEA) runStep("Reactome GSEA", {
      reactome_gsea <- gsePathway(
        geneList     = geneList,           # Your globally ranked numeric vector
        organism     = reactome_organism,
        pvalueCutoff = 0.05,
        eps          = eps,
        verbose      = FALSE
      )
      reactome_gsea_df <- as.data.frame(reactome_gsea)

      if (nrow(reactome_gsea_df) > 0) {
        reactome_gsea <- tryCatch(DOSE::setReadable(reactome_gsea, OrgDb = get(organism), keyType = "ENTREZID"),
                                  error = function(e) reactome_gsea)   # [MOD] gene symbols in the saved table
        reactome_gsea_df <- as.data.frame(reactome_gsea)
        write.csv(reactome_gsea_df, "Reactome_GSEA_Results.csv", row.names = FALSE)   # [MOD] table was not saved before
        sink.reset()
        cat("Generating Reactome_GSEA_DotPlot.png\n")
        safePlot("Reactome_GSEA_DotPlot.png",
          dotplot(reactome_gsea, showCategory = min(nrow(reactome_gsea_df), 20), split = ".sign",
                  title = "Reactome Frameworks: Pathway GSEA Mapping Profiles") +
            scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 70)) +
            theme(plot.title  = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 10)),
                  axis.text.y = element_text(size = 8.5, lineheight = 0.8),
                  panel.spacing = unit(1.5, "lines"),
                  plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm")),
          width = 13, height = 9)

        # [MOD] additional figures
        safePlot("Reactome_GSEA_RidgePlot.png",
          ridgeplot(reactome_gsea, showCategory = min(nrow(reactome_gsea_df), 15)) +
            scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 45)) +
            ggtitle("Reactome GSEA: Distribution of Core Gene Fold Changes")+ theme(
              plot.title = element_text(face = "bold", size = 13, hjust = 0.5, margin = margin(b = 15)),
              axis.text.y = element_text(size = 8.5, lineheight = 0.75),
              plot.margin = unit(c(1, 1, 1, 1), "cm") # Adds breathing room around edges
            ), width = 14, height = 9)
        if (nrow(reactome_gsea_df) >= 2) {
          safePlot("Reactome_GSEA_EMAPlot.png",
            enrichplot::emapplot(enrichplot::pairwise_termsim(reactome_gsea),
                                 showCategory = min(nrow(reactome_gsea_df), 20)) +
              ggtitle("Reactome GSEA: Term Similarity Network"), width = 14, height = 10)
        }
        safePlot("Reactome_GSEA_CnetPlot.png",
          cnetplot(reactome_gsea, showCategory = min(nrow(reactome_gsea_df), 10), foldChange = geneList) +
            ggtitle("Reactome GSEA: Gene-Concept Network"), width = 13, height = 9)
        safePlot("Reactome_GSEA_GseaPlot.png",
          enrichplot::gseaplot2(reactome_gsea, geneSetID = seq_len(min(5, nrow(reactome_gsea_df))), pvalue_table = TRUE),
          width = 14, height = 11)
        extraPlots(reactome_gsea, "Reactome_GSEA", "GSEA", geneList, "Reactome GSEA")
      } else {
        cat("[NOTICE] No Reactome gene sets enriched above the specified cutoffs in GSEA.\n")
      }
    })
  }

  #-------------------------------------------------------------------------------
  #                         DISEASE ONTOLOGY INTEGRATION
  #-------------------------------------------------------------------------------
  if (org == "hsa") {
    cat("\n[DISEASE ONTOLOGY] Initializing Human Clinical Phenotype Cross-References...\n")

    # ---- 1. Over-Representation Analysis (ORA) ----
    if (doORA) runStep("Disease Ontology ORA", {
      # FIX: Changed ont = "DO" to ont = "HDO"
      do_enrich <- enrichDO(
        gene         = de_genes_only,    # Significant Entrez IDs
        ont          = "HDO",
        pvalueCutoff = 0.05,
        universe     = geneUniverse,     # [MOD] all tested genes as background
        readable     = TRUE
      )
      do_enrich_df <- as.data.frame(do_enrich)

      if (nrow(do_enrich_df) > 0) {
        write.csv(do_enrich_df, "DiseaseOntology_ORA_Results.csv", row.names = FALSE)   # [MOD] table was not saved before
        sink.reset()
        cat("Generating DiseaseOntology_ORA_CNETPlot.png\n")
        safePlot("DiseaseOntology_ORA_CNETPlot.png",
          enrichplot::cnetplot(
            do_enrich,
            showCategory = min(nrow(do_enrich_df), 10),
            foldChange   = geneList
          ) +
            ggtitle("Disease Ontology Networks (ORA): Genetic Intersections of Clinical Pathologies") +
            theme(
              plot.title  = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 10)),
              plot.margin = unit(c(1, 1, 1, 1), "cm")
            ),
          width = 13, height = 9)
        # [MOD] additional figures
        safePlot("DiseaseOntology_ORA_DotPlot.png",
          dotplot(do_enrich, showCategory = min(nrow(do_enrich_df), 20)) +
            ggtitle("Disease Ontology (ORA): Significantly Enriched Disease Terms"), width = 11, height = 7)
        extraPlots(do_enrich, "DiseaseOntology_ORA", "ORA", geneList, "Disease Ontology Over-Representation")
      } else {
        cat("[NOTICE] No enriched Disease Ontology terms found above the specified cutoffs.\n")
      }
    })

    # ---- 2. Gene Set Enrichment Analysis (GSEA) ----
    if (doGSEA) runStep("Disease Ontology GSEA", {
      # FIX: Added ont = "HDO" explicitly to keep it synced
      do_gsea <- gseDO(
        geneList     = geneList,         # Ranked expression genome vector
        ont          = "HDO",
        pvalueCutoff = 0.05,
        verbose      = FALSE
      )

      # Ensure readable symbols are available for GSEA plotting if supported
      if (nrow(as.data.frame(do_gsea)) > 0) {
        do_gsea <- clusterProfiler::setReadable(do_gsea, OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
      }
      do_gsea_df <- as.data.frame(do_gsea)

      if (nrow(do_gsea_df) > 0) {
        write.csv(do_gsea_df, "DiseaseOntology_GSEA_Results.csv", row.names = FALSE)   # [MOD] table was not saved before
        sink.reset()
        cat("Generating DiseaseOntology_GSEA_CNETPlot.png\n")
        safePlot("DiseaseOntology_GSEA_CNETPlot.png",
          enrichplot::cnetplot(
            do_gsea,
            showCategory = min(nrow(do_gsea_df), 10),
            foldChange   = geneList
          ) +
            ggtitle("Disease Ontology Networks (GSEA): Functional Disease Framework Profiles") +
            theme(
              plot.title  = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 10)),
              plot.margin = unit(c(1, 1, 1, 1), "cm")
            ),
          width = 11, height = 7)
        # [MOD] additional figures
        safePlot("DiseaseOntology_GSEA_DotPlot.png",
          dotplot(do_gsea, showCategory = min(nrow(do_gsea_df), 20), split = ".sign") + facet_grid(. ~ .sign) +
            ggtitle("Disease Ontology (GSEA): Activated and Suppressed Disease Terms"), width = 13, height = 8)
        extraPlots(do_gsea, "DiseaseOntology_GSEA", "GSEA", geneList, "Disease Ontology GSEA")
      } else {
        cat("[NOTICE] No Disease Ontology gene sets enriched above the specified cutoffs in GSEA.\n")
      }
    })

  } else {
    cat("\n[DISEASE ONTOLOGY] Skipped: Disease Ontology profiling is exclusively reserved for human datasets ('hsa').\n")
  }

  # [MOD] run statistics + module status (both files are read by gsea_report.Rmd)
  runStats$mode <- mode
  write.csv(data.frame(Metric = names(runStats),
                       Value  = unname(vapply(runStats, function(x) paste(x, collapse = ";"), character(1))),
                       stringsAsFactors = FALSE),
            "Run_Statistics.csv", row.names = FALSE)
  writeSteps("Step_Status.csv")
  closeDevices()   # [MOD] replaces a bare dev.off() that failed when no device was open
  cat("\n====================================================================\n")
  cat("[PROCESS COMPLETE] GSEA ANALYSIS FINISHED SUCCESSFULLY\n")
  cat("All enrichment tables, pathway statistics, and publication-quality plots were generated.\n")
  cat("====================================================================\n")
  
  
  
  
  
    
}# End GSEA Function
  


#===============================================================================
#                           MAIN FUNCTION
#===============================================================================

# [MOD] Parameter table used by the report (GeneEnrich_Parameters.csv)
writeRunParameters <- function(base_dir, analysis_type){
  p <- c(analysis = analysis_type, organism_db = organism, input_id_type = frmType, kegg_organism = org,
         groupGO_ontology = groupSub, groupGO_level_arg = groupLevel,
         enrichGO_ontology = enrichSub, enrichGO_padjust = enrichP, enrichGO_pvalue = enrichPcutoff, enrichGO_qvalue = enrichQcutoff,
         gseGO_ontology = gseSub, gseGO_padjust = gseP, gseGO_pvalue = gsePcutoff, gsea_method = gseBy, gsea_eps = eps,
         enrichKEGG_padjust = enrichP1, enrichKEGG_pvalue = enrichPcutoff1,
         gseKEGG_padjust = gseP1, gseKEGG_pvalue = gsePcutoff1,
         enrichMKEGG_pvalue = mkeggPcutoff, enrichMKEGG_qvalue = mkeggQcutoff, gseMKEGG_pvalue = gmkeggPcutoff,
         top_pathview = topPathview, run_date = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), R_version = R.version.string)
  pkgs <- c("clusterProfiler", "enrichplot", "DOSE", "ReactomePA", "pathview", "AnnotationDbi", organism)
  ver  <- vapply(pkgs, function(x) tryCatch(as.character(utils::packageVersion(x)), error = function(e) NA_character_),
                 character(1))
  df <- rbind(data.frame(Parameter = names(p), Value = as.character(p), stringsAsFactors = FALSE),
              data.frame(Parameter = paste0("pkg_", pkgs), Value = unname(ver), stringsAsFactors = FALSE))
  dir.create(base_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(df, file.path(base_dir, "GeneEnrich_Parameters.csv"), row.names = FALSE)
}

# [MOD] Renders gsea_report.Rmd into one PDF per analysis (GSEA_Report_DESeq2.pdf / GSEA_Report_edgeR.pdf).
#       A report problem never affects the enrichment results that were already written.
renderGseaReport <- function(analysis_type){
  if (!makeReport) {
    cat("\n[REPORT] Skipped ('noreport' argument given).\n")
    return(invisible(NULL))
  }
  tryCatch({
    if (!requireNamespace("rmarkdown", quietly = TRUE)) stop("package 'rmarkdown' is not installed")
    if (!file.exists(reportRmd)) stop(sprintf("report template not found: %s", reportRmd))
    if (!rmarkdown::pandoc_available()) stop("pandoc is not available")
    folderR  <- if (analysis_type == "deSeq2") "DeSeqResults" else "EdgeRResults"
    res_root <- file.path(myargs[1], folderR, "GeneEnrich_Results")
    out_pdf  <- sprintf("GSEA_Report_%s.pdf", if (analysis_type == "deSeq2") "DESeq2" else "edgeR")
    tmpdir   <- file.path(tempdir(), paste0("gsea_report_", analysis_type))
    dir.create(tmpdir, showWarnings = FALSE, recursive = TRUE)
    cat(sprintf("\n[REPORT] Rendering %s ...\n", file.path(res_root, out_pdf)))
    rmarkdown::render(input = normalizePath(reportRmd), output_file = out_pdf, output_dir = res_root,
                      intermediates_dir = tmpdir, knit_root_dir = res_root,
                      params = list(out_dir = normalizePath(myargs[1]), analysis = analysis_type,
                                    lib_path = if (is.na(myargs[2])) "" else myargs[2]),
                      envir = new.env(parent = globalenv()), quiet = TRUE)
    cat(sprintf("[REPORT] Done: %s\n", file.path(res_root, out_pdf)))
  }, error = function(e){
    closeDevices()
    cat(sprintf("[REPORT ERROR] The PDF report could not be created: %s\n", conditionMessage(e)))
    cat("It can be re-created later with:\n  rmarkdown::render('gsea_report.Rmd', params = list(out_dir = '<output dir>', analysis = '<deSeq2|edgeR>'))\n")
  })
  invisible(NULL)
}

# [MOD] One analysis = ORA of the Upregulated genes + ORA of the Downregulated genes + GSEA on the full ranked list.
#       (The original repeated this block three times, once per branch below.)
runDirections <- function(deGenes, deGenes_UP, deGenes_DOWN, folderN, base_dir, analysis_type){
  dir.create(base_dir, recursive = TRUE, showWarnings = FALSE)
  writeRunParameters(base_dir, analysis_type)

  # Run UP-regulated inside GeneEnrich_Results/Upregulated
  cat("\nExecuting enrichment analysis for Upregulated genes...\n")
  dir.create(file.path(base_dir, "Upregulated"), recursive = TRUE, showWarnings = FALSE)
  setwd(file.path(base_dir, "Upregulated"))
  tryCatch(geneSetAnalysis(deGenes_UP, folderN, analysis_type, mode = "ORA"),
           error = function(e){ closeDevices(); cat("[ERROR] Upregulated enrichment aborted:", conditionMessage(e), "\n") })
  cat("Completed Upregulated gene enrichment.\n")

  # Run DOWN-regulated inside GeneEnrich_Results/Downregulated
  cat("\nExecuting enrichment analysis for Downregulated genes...\n")
  dir.create(file.path(base_dir, "Downregulated"), recursive = TRUE, showWarnings = FALSE)
  setwd(file.path(base_dir, "Downregulated"))
  tryCatch(geneSetAnalysis(deGenes_DOWN, folderN, analysis_type, mode = "ORA"),
           error = function(e){ closeDevices(); cat("[ERROR] Downregulated enrichment aborted:", conditionMessage(e), "\n") })
  cat("Completed Downregulated gene enrichment.\n")

  # Run GSEA once on the full ranked list inside GeneEnrich_Results/GSEA
  cat("\nExecuting GSEA on the full ranked gene list...\n")
  dir.create(file.path(base_dir, "GSEA"), recursive = TRUE, showWarnings = FALSE)
  setwd(file.path(base_dir, "GSEA"))
  tryCatch(geneSetAnalysis(deGenes, folderN, analysis_type, mode = "GSEA"),
           error = function(e){ closeDevices(); cat("[ERROR] GSEA aborted:", conditionMessage(e), "\n") })
  cat("Completed GSEA.\n")

  if (copyGSEAtoUpDown) {   # only for tools that still look for the GSEA files in the Up/Down folders
    gsea_files <- list.files(file.path(base_dir, "GSEA"), full.names = TRUE)
    for (d in c("Upregulated", "Downregulated")) file.copy(gsea_files, file.path(base_dir, d), overwrite = TRUE)
  }

  setwd(file.path(myargs[1]))
  renderGseaReport(analysis_type)
}

# CHECKING THE TYPE OF ANALYSIS deseq2 OR edgeR
# LOAD 'DEGENES' OBJECT ACCORDINGLY
if(analysis == "deSeq2")
{
  setwd(file.path(myargs[1])) 
  deGenes <-  readRDS("degenes.RDS") 
  cat("\n[GSEA INITIALIZATION] Loading global background landscape profile...\n")
  global_raw_list <- readRDS("gsea_geneList.RDS") 
  
  folderN<-"DeSeqResults"
  base_dir <- file.path(myargs[1], folderN, "GeneEnrich_Results")
  
  # --- SPLIT INTO UP & DOWN ---
  deGenes_UP   <- deGenes[deGenes$log2FoldChange > 0, ]
  deGenes_DOWN <- deGenes[deGenes$log2FoldChange < 0, ]
  
  cat(sprintf("\n=======================================================\n"))
  cat(sprintf("[DESeq2] Found %d total DE genes\n", nrow(deGenes)))
  cat(sprintf("  --> Upregulated targets  : %d genes (log2FC > 0)\n", nrow(deGenes_UP)))
  cat(sprintf("  --> Downregulated targets: %d genes (log2FC < 0)\n", nrow(deGenes_DOWN)))
  cat(sprintf("=======================================================\n"))
  
  runDirections(deGenes, deGenes_UP, deGenes_DOWN, folderN, base_dir, "deSeq2")
}else if (analysis == "edgeR"){
  #deGenes <-read.csv(filepath,sep = "\t", header = TRUE)
  setwd(file.path(myargs[1])) 
  folderN<-"EdgeRResults"
  deGenes <-  readRDS("degenesE.RDS")
  gsea_matches <- list.files(path = file.path(myargs[1]), pattern = "^gsea_geneList_.*\\.RDS$", full.names = TRUE)
  if (length(gsea_matches) == 0) {
    stop("CRITICAL ERROR: No edgeR GSEA gene list file matching pattern 'gsea_geneList_*.RDS' found in EdgeRResults directory.")
  }
  
  cat(sprintf("\n[GSEA INITIALIZATION] Loading edgeR global background landscape profile from: %s\n", basename(gsea_matches[1])))
  global_raw_list <- readRDS(gsea_matches[1])
  
  base_dir <- file.path(myargs[1], folderN, "GeneEnrich_Results")
  
  # --- SPLIT INTO UP & DOWN ---
  deGenes_UP   <- deGenes[deGenes$logFC > 0, ]
  deGenes_DOWN <- deGenes[deGenes$logFC < 0, ]
  
  cat(sprintf("\n=======================================================\n"))
  cat(sprintf("[edgeR] Found %d total DE genes\n", nrow(deGenes)))
  cat(sprintf("  --> Upregulated targets  : %d genes (logFC > 0)\n", nrow(deGenes_UP)))
  cat(sprintf("  --> Downregulated targets: %d genes (logFC < 0)\n", nrow(deGenes_DOWN)))
  cat(sprintf("=======================================================\n"))
  
  runDirections(deGenes, deGenes_UP, deGenes_DOWN, folderN, base_dir, "edgeR")
}else if (analysis == "both"){
  
  for(i in 1:2){
    setwd(file.path(myargs[1])) 
    if(i==1){
      deGenes <-  readRDS("degenes.RDS")
      folderN<-"DeSeqResults"
      cat("\n[GSEA INITIALIZATION] Loading global background landscape profile...\n")
      global_raw_list <- readRDS("gsea_geneList.RDS") 
      
      base_dir <- file.path(myargs[1], folderN, "GeneEnrich_Results")
      
      # --- SPLIT INTO UP & DOWN ---
      deGenes_UP   <- deGenes[deGenes$log2FoldChange > 0, ]
      deGenes_DOWN <- deGenes[deGenes$log2FoldChange < 0, ]
      
      cat(sprintf("\n=======================================================\n"))
      cat(sprintf("[DESeq2] Found %d total DE genes\n", nrow(deGenes)))
      cat(sprintf("  --> Upregulated targets  : %d genes (log2FC > 0)\n", nrow(deGenes_UP)))
      cat(sprintf("  --> Downregulated targets: %d genes (log2FC < 0)\n", nrow(deGenes_DOWN)))
      cat(sprintf("=======================================================\n"))
      
      runDirections(deGenes, deGenes_UP, deGenes_DOWN, folderN, base_dir, "deSeq2")
    }else if (i==2){
      deGenes <-  readRDS("degenesE.RDS")
      folderN<-"EdgeRResults"
      gsea_matches <- list.files(path = file.path(myargs[1]), pattern = "^gsea_geneList_.*\\.RDS$", full.names = TRUE)
      if (length(gsea_matches) == 0) {
        stop("CRITICAL ERROR: No edgeR GSEA gene list file matching pattern 'gsea_geneList_*.RDS' found in EdgeRResults directory.")
      }
      
      cat(sprintf("\n[GSEA INITIALIZATION] Loading edgeR global background landscape profile from: %s\n", basename(gsea_matches[1])))
      global_raw_list <- readRDS(gsea_matches[1])
      base_dir <- file.path(myargs[1], folderN, "GeneEnrich_Results")
      
      # --- SPLIT INTO UP & DOWN ---
      deGenes_UP   <- deGenes[deGenes$logFC > 0, ]
      deGenes_DOWN <- deGenes[deGenes$logFC < 0, ]
      
      cat(sprintf("\n=======================================================\n"))
      cat(sprintf("[edgeR] Found %d total DE genes\n", nrow(deGenes)))
      cat(sprintf("  --> Upregulated targets  : %d genes (logFC > 0)\n", nrow(deGenes_UP)))
      cat(sprintf("  --> Downregulated targets: %d genes (logFC < 0)\n", nrow(deGenes_DOWN)))
      cat(sprintf("=======================================================\n"))
      
      runDirections(deGenes, deGenes_UP, deGenes_DOWN, folderN, base_dir, "edgeR")
    }
    
  }
  
}else{
  stop(sprintf("[ERROR] Unknown analysis type '%s' (use deSeq2, edgeR or both).", analysis))   # [MOD]
}