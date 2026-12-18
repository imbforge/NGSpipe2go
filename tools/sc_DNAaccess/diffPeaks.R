#####################################
##
## What: diffPeaks.R
## Who : Frank Rühle
## When: 06.06.2023
##
## Script to identify differentially accessible peaks per contrast for each cluster and celltype.
##
## Args:
## -----
## projectdir      # project directory
##
##
######################################

##
## get arguments from the command line
##
parseArgs <- function(args,string,default=NULL,convert="as.character") {
  
  if(length(i <- grep(string,args,fixed=T)) == 1)
    return(do.call(convert,list(gsub(string,"",args[i]))))
  
  if(!is.null(default)) default else do.call(convert,list(NA))
}

args <- commandArgs(T)
projectdir    <- parseArgs(args,"project=") 
resultsdir    <- parseArgs(args,"res=")   
contrasts     <- parseArgs(args,"contrasts=")   
assay2use     <- parseArgs(args,"assay=")   
out           <- parseArgs(args,"outdir=") # output folder
minCells      <- parseArgs(args,"minCells=", convert="as.numeric")
clusterVar    <- parseArgs(args,"clusterVar=")
CTannoSelected <- parseArgs(args,"CTannoSelected=")
#test2use      <- parseArgs(args,"test=") # outdated for FindMarkers
#latentVars    <- parseArgs(args,"latentVars=") # outdated for FindMarkers
#if(!test2use %in% c("LR", "negbinom", "poisson", "MAST")) {latentVars <- NULL}

runstr <- "Rscript diffPeaks.R [projectdir=projectdir]"

# load R environment
renv::use(lockfile=file.path(projectdir, "NGSpipe2go/tools/sc_DNAaccess/renv.lock"))
print(.libPaths())

library(tidyverse)
library(AnnotationDbi)
library(Biobase)
library(data.table)
library(ggplot2)
library(ggrepel)
library(Matrix)
library(reshape2)
library(scater)
library(scran)
library(scuttle)
library(Seurat)
library(Signac)
library(uwot)
library(openxlsx)
library(DESeq2)

# set options
options(stringsAsFactors=FALSE)
addTaskCallback(function(...) {set.seed(100);TRUE})

# check parameter
print(paste("projectdir:", projectdir))
print(paste("resultsdir:", resultsdir))
print(paste("contrasts:", contrasts))
print(paste("assay2use:", assay2use))
print(paste("out:", out))
print(paste("minCells:", minCells))
print(paste("clusterVar:", clusterVar))
print(paste("CTannoSelected:", CTannoSelected))


# load sobj from previous module
sobj <- readRDS(file = file.path(resultsdir, "sobj.RDS"))
DefaultAssay(sobj) <- assay2use
conts <- read.table(contrasts, sep="\t", header=T)



# select the cell type annotation to be used in downstream analysis
if(!is.null(CTannoSelected) && !is.na(CTannoSelected)) {
  switch(CTannoSelected,
         Seurat={ celltype <- "predicted.id" },
         Marker={ celltype <- "CTAnnotationSCType" },
         celltype <- NULL
  )
  if(!is.null(celltype)) {cat(paste0("We used the cell type annotation option '", CTannoSelected, "' for downstream analysis (i.e. annotation column '", celltype, "').\n"))}  
} else {
  cat("no cell type annotation selected")
  celltype <- NULL
}


cat("### Differential accessibility analysis with cells aggregated per sample and per cluster/cell-type (min 20 cells per cluster and sample)\n")
for(cVar in c(clusterVar, celltype)) {
  
  ## DAA per cell
  # aggregate cells per sample and cluster
  # No normalization for cell count during aggregation, 
  # because DESeq2 normalizes raw counts with size factor.
  pb <- AggregateExpression( 
    sobj,
    assays = assay2use,
    slot = "counts",
    group.by = c("sample", cVar),
    return.seurat = FALSE
  )[[assay2use]]
  
  
  sobj$group_cluster <- paste(sobj$group, sobj[[cVar]][,1], sep = "_")
  sobj$sample_cluster <- paste(sobj$sample, sobj[[cVar]][,1], sep = "_")
  sobj$group_replicate <- paste(sobj$group, sobj$replicate, sep = "_")
  sample_counts <- table(sobj$sample_cluster)
  sample_group <- data.frame(sample=sobj$sample, group=sobj$group)
  sample_group <- sample_group[!duplicated(sample_group),]
  
  for (i in 1:nrow(conts)) {
    cn <- conts$contrast.name[i]
    co <- conts$contrast[i]
    co <- gsub("[//(//)]", "", co)
    
    da_results <- list()
    for (cv in sort(unique(sobj[[cVar]][,1]))) {
      
      grp1 <- gsub("-.*$", "", co)
      grp2 <- gsub("^.*-", "", co)
      reps <- unique(sobj$group_replicate[sobj$group_cluster %in% paste(c(grp1,grp2), cv, sep="_")])
      g_cv <- unique(sobj$group_cluster[sobj$group_cluster %in% paste(c(grp1,grp2), cv, sep="_")])
      s_cv <- unique(sobj$sample_cluster[sobj$group_cluster %in% paste(c(grp1,grp2), cv, sep="_")])
      
      # check respective cluster for group==2, reps in both groups combined >=3 and min cell count per sample
      if(length(g_cv)==2 && length(reps)>=3 && all(s_cv %in% names(sample_counts)) && all(sample_counts[s_cv] >= minCells)) {
        cat(paste0("Processing cluster ", cv, " for contrast ", cn, "\n"))
        
        # select columns for current cluster cv; with colnames as s_cv)
        cluster_pseudobulk_counts <- pb[, colnames(pb) %in% s_cv, drop = FALSE]
        
        # create metadata for DESeq2
        sample_metadata <- data.frame(pb_id = factor(colnames(cluster_pseudobulk_counts)),
                                      sample = factor(gsub(paste0("_", cv, "$"), "", colnames(cluster_pseudobulk_counts))))
        sample_metadata$group <- factor(sample_group$group[match(sample_metadata$sample, sample_group$sample)])
        sample_metadata$group_cv <- factor(paste(sample_metadata$group, cv, sep="_"))
        
        
        # ATAC-Seq may show hundreds of thousands of peaks. Filter low-count peaks to reduce multiple testing burden: 
        # min 10 counts in at least as many samples as the smallest group size
        min_samples <- min(table(sample_metadata$group))
        keep <- rowSums(cluster_pseudobulk_counts >= 10) >= min_samples
        cluster_pseudobulk_counts <- cluster_pseudobulk_counts[keep, ]
        print(paste("Kept", sum(keep), "of", length(keep), "peaks."))
        
        # run DESeq2
        dds <- DESeq2::DESeqDataSetFromMatrix(
          countData = cluster_pseudobulk_counts,
          colData = sample_metadata,
          design = ~ group # includes current cv only
        )
        
        dds <- DESeq2::DESeq(dds)
        da_res <- DESeq2::results(dds, independentFiltering=T, 
                                  lfcThreshold = 0,
                                  alpha = 0.05,
                                  contrast = c("group", grp1, grp2),
                                  format = "DataFrame")
        
        da_res <- as.data.frame(da_res) %>%
          tibble::rownames_to_column(var = "name") %>%
          dplyr::rename(log2FC = log2FoldChange) %>%
          dplyr::arrange(padj)
        
        cat(paste0(nrow(da_res[!is.na(da_res$padj) & da_res$padj < 0.05, ]), " differentially accessible peaks with adj p-val < 0.05\n\n"))
        da_results[[cv]] <- da_res
        
      }
    }
    # Save results per contrast
    if(length(da_results)>0) {
      names(da_results) <- substr(names(da_results), 1, apply(data.frame(nchar(names(da_results)),31), 1, min))
      openxlsx::write.xlsx(da_results, file = file.path(resultsdir, paste0("diffPeaks_DESeq2_", cVar, "_", cn, ".xlsx")), rowNames=F)
    }
  }
}


#############################
# save the sessionInformation and R image
writeLines(capture.output(sessionInfo()),paste0(out, "/diffPeaks_info.txt"))
save(da_results, file=paste0(out,"/diffPeaks.RData"))

