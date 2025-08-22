### Script to analyse single nucleus RNA-seq, based on Margarida Cardoso Moreira lab's scripts
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(version = "3.21")

BiocManager::install("glmGamPoi", force = TRUE)
install.packages('remotes')
install.packages('sctransform')
library(remotes)
#remotes::install_github('chris-mcginnis-ucsf/DoubletFinder', force = TRUE)
install.packages("harmony")
install.packages('devtools')
devtools::install_github('immunogenomics/presto', force = TRUE)
remotes::install_github("GfellerLab/SuperCell", force = TRUE, upgrade = TRUE)
install.packages('SoupX')

library(Matrix)
library(mclust)
library(SoupX)
library(Seurat)
options(Seurat.object.assay.version = 'v5')
library(patchwork)
library(dplyr)
library(DoubletFinder)
library(viridisLite)
library(viridis)
library(fields)
library(KernSmooth)
library(ROCR)
library(parallel)
library(tidyverse)
library(glmGamPoi)
library(sctransform)
library(harmony)
library(SuperCell)
devtools::install_github("haotian-zhuang/findPC")
library(findPC)

########################################
#### Activate Margarida's functions ####
## Function 1: Read a matrix from STARsolo
readMtx <- function(Mtx_path, min_umi, genes_to_exclude = NULL, doublets = NULL) {
  
  mtx_dir <- dirname(Mtx_path)
  barcode.path <- paste0(mtx_dir, "/barcodes.tsv")
  features.path <- paste0(mtx_dir, "/features.tsv")
  
  print(paste("Loading input matrix from:", Mtx_path))
  
  mat <- readMM(file = Mtx_path)
  feature.names <- read.delim(features.path,
                              header = FALSE,
                              stringsAsFactors = FALSE)
  barcode.names <- read.delim(barcode.path,
                              header = FALSE,
                              stringsAsFactors = FALSE)
  
  colnames(mat) <- barcode.names$V1
  rownames(mat) <- paste0(feature.names$V1, "_" ,feature.names$V2)
  
  print("Reading matrix completed.")
  print(paste("Initial matrix dimensions:", dim(mat)[1], "features,", dim(mat)[2], "barcodes."))
  
  ### filter out the absolute empty droplet 
  mat <- mat[,colSums(mat) >= min_umi]
  
  ### filter out any unwanted genes
  if (!is.null(genes_to_exclude) == TRUE) {
    genes_to_exclude <- genes_to_exclude
    print(paste("Removing", length(genes_to_exclude), "out of", dim(mat)[1], "available features."))
    mat <- mat[!(rownames(mat) %in% genes_to_exclude),]
  }  
  
  ### filter out doublets
  if (!is.null(doublets) == TRUE) { 
    doublets <- readRDS(doublets)
    mat <- mat[,!(colnames(mat) %in% doublets)]
  }
  
  ### Final output
  print(paste("Final matrix dimensions:", dim(mat)[1], "features,", dim(mat)[2], "barcodes."))
  return(mat)
  
}

## Function 2: Filter barcodes/droplets based on fraction of intronic reads
filter_droplet <- function(title, fullMtx, exonMtx, min_umi=100, w=8, h=6, n = 8000, filt = c("mclust", "threshold"), cutoff = NULL, genes_to_exclude = NULL, doublets = NULL) {
  
 
    
  ## Loading the full and exon matrices
  full.mat <- readMtx(Mtx_path = fullMtx, min_umi = min_umi, genes_to_exclude = genes_to_exclude, doublets = doublets)
  exon.mat <- readMtx(Mtx_path = exonMtx, min_umi = min_umi, genes_to_exclude = genes_to_exclude, doublets = doublets)
  
  ### Sanity Check 1
  if (identical(rownames(full.mat), rownames(exon.mat))) {
    print("Sanity check passed. The order of genes is identical across both matrices.")
  }
  
  else {
    print("Error: different order of genes across Gene and GeneFull matrices.")
  }
  
  ## Filtering out genes with no UMI counts
  full.nonzero <- rownames(full.mat[rowSums(full.mat) > 0, ])
  exon.nonzero <- rownames(exon.mat[rowSums(exon.mat) > 0, ])
  union.full_exon <- union(full.nonzero, exon.nonzero)
  
  ## Filtering rows to retain only the "union" genes
  full.mat <- full.mat[union.full_exon,]
  exon.mat <- exon.mat[union.full_exon,]
  
  ### Sanity Check 2
  if (identical(rownames(full.mat), rownames(exon.mat))) {
    print("Sanity check passed. The order of genes is identical across both matrices.")
  }
  
  if (!(identical(rownames(full.mat), rownames(exon.mat)))) {
    print("Error: different order of genes across Gene and GeneFull matrices.")
    stop()
  }
  
  ## Filtering cell barcodes to retain only the intersection
  use_bcs <- intersect(colnames(full.mat), colnames(exon.mat))
  full.mat <- full.mat[,use_bcs]
  exon.mat <- exon.mat[,use_bcs]
  
  ### Sanity Check 3
  if (identical(dim(full.mat), y = dim(exon.mat))) {
    print("Sanity check passed. Gene and GeneFull matrices have equal dimensions.")
  }
  if (!(identical(dim(full.mat), y = dim(exon.mat)))) {
    print("Error: Gene and GeneFull matrices do not have equal dimensions. Exiting.")
    stop()
  }
  
  ## Ordering based on number of UMIs
  full.umi <- colSums(full.mat)
  full.mat <- full.mat[,order(full.umi, decreasing = T)]
  print("Ordering based on the number of UMI finished.")
  
  ## Retaining top n barcodes
  full.mat <- full.mat[,1:n] ### usually less than 20K cells captured
  exon.mat <- exon.mat[, colnames(full.mat)]
  
  ### Sanity Check 4:
  if (!(identical(rownames(full.mat),rownames(exon.mat)))) {
    print("Error. Different order of features across matrices. Exiting")
    stop()
  }
  if (identical(rownames(full.mat),rownames(exon.mat))) {
    if(!(identical(colnames(full.mat),colnames(exon.mat)))) {
      print("Error. Different order of barcodes across matrices. Exiting")
      stop()
    }
    if(identical(colnames(full.mat),colnames(exon.mat))) {
      print("Sanity check passed. Order of features and barcodes identical across the matrices.")
    }
  }
  
  ## Data summary and plotting
  exon.umi <- colSums(exon.mat)
  full.umi <- colSums(full.mat)
  
  intron.umi <- full.umi - exon.umi
  prop <- intron.umi / full.umi
  
  plot(prop, pch = ".",main = paste(title, ": Intronic Proportion per Nucleus"), xlab = "Nucleus Index", ylab = "Poportion")
  abline(h=cutoff, col="red", lwd = 2)
  
  ## Mclust 
  
  mc <- Mclust(prop, G=2)
  
  plot(prop, pch = ".", col = mc$classification,
       main = paste(title, ": Intronic Proportion per Nucleus"), xlab = "Nucleus Index", ylab = "Poportion")
  
  plot(density(prop), main = title, col = "blue", xlab = "Intronic UMI Proportion (per nucleus)", ylab = "Density")
  abline(v=cutoff, col="red", lwd = 2)
  
  plot.name <- paste0(title, "_", n, ".umi_", min_umi, ".pdf")
  
  pdf(plot.name, w, h)
  print(plot(prop, pch = ".",main = title), abline(h=cutoff, col="red", lwd = 2))
  print(plot(prop, pch = ".", col = mc$classification,
             main = title))
  print(plot(density(prop), main = title, col = "blue", xlab = "Intronic UMI Proportion (per nucleus)", ylab = "Density"), abline(v=cutoff, col="red", lwd = 2))
  dev.off()
  
  ## Most represented genes among the raw counts
  
  topGenes_preProp_full <- sort(rowSums(full.mat), decreasing = T)[1:10]
  
  ## Filtering matrices
  
  if (filt == "mclust") {
    exon.mat <- exon.mat[,names(mc$classification)[which(mc$classification == 2)]]
    full.mat <- full.mat[,names(mc$classification)[which(mc$classification == 2)]]
    print(paste("Filtered Matrix Dimensions:", dim(full.mat)[1], "features,", dim(full.mat)[2], "barcodes."))
  }
  
  if(filt == "threshold") {
    exon.mat <- exon.mat[,names(prop[prop > cutoff])]
    full.mat <- full.mat[,names(prop[prop > cutoff])]
    print(paste("Filtered Matrix Dimensions:", dim(full.mat)[1], "features,", dim(full.mat)[2], "barcodes."))
  }
  
  if(!(filt == "mclust" | filt == "threshold")) {
    print("ERROR: Supported arguments of filt = mclust | threshold")
  }
  
  #### prep UMI, genes, intronic prop matrix
  metrics <- data.frame("full.umi"=full.umi,
                        "exon.umi"=exon.umi,
                        "intron.prop"=prop)
  metrics <- metrics[colnames(full.mat),]
  
  full.genes <- apply(full.mat, 2, nnzero)
  exon.genes <- apply(exon.mat, 2, nnzero)
  print("Data summarized. Outputting the final object.")
  
  
  metrics$full.genes <- full.genes
  metrics$exon.genes <- exon.genes
  
  ##Most represented genes amongst the raw counts
  topGenes_postProp_full <- sort(rowSums(full.mat), decreasing = T)[1:10]
  
  ## Final object 
  return(
    list(
      "exon" = exon.mat,
      "full" = full.mat,
      "metrics" = metrics,
      "topGenes_prefilt_full" = topGenes_preProp_full,
      "topGenes_postfilt_full" = topGenes_postProp_full
    )
  )
  
}

## Function 3: Summarised matrix after filtering
makeSummary <- function(ls) {
  
  
  summary_v <- c("total_genes_exon"=dim(ls$exon)[1],
                 "total_genes_full"=dim(ls$full)[1],
                 "median_genes_exon"=median(ls$metrics$exon.genes),
                 "median_genes_full"=median(ls$metrics$full.genes),
                 "median_umi_exon"=median(ls$metrics$exon.umi),
                 "median_umi_full"=median(ls$metrics$full.umi),
                 "cells_detected"=dim(ls$full)[2])
  
  return(summary_v)
}

## Function 4: Run SoupX to remove ambient RNA
run_soupx <- function(toc, tod, forceAccept = FALSE) {
  ## Print dimensions of input matrices
  print(paste("Table of counts dimensions:", dim(toc)[1], "genes,", dim(toc)[2], "nuclei."))
  print(paste("Table of droplets dimensions:", dim(tod)[1], "genes,", dim(tod)[2], "barcodes."))
  
  ### Ensuring both matrices have the same genes in there
  tod <- tod[rownames(toc),]
  
  ### Sanity check
  if (identical(dim(toc)[1], dim(tod)[1])) {
    print("Sanity check passed. Both matrices contain the same genes.")
  }
  if (!(identical(dim(toc)[1], dim(tod)[1]))) {
    print("Error. The matrices contain a different number of genes. Exiting")
    stop()
  }
  
  # based on: https://cellgeni.github.io/notebooks/html/new-10kPBMC-SoupX.html
  #Estimate soup profile
  soup.channel <- SoupChannel(tod, toc)
  soup.channel
  
  #Creating seurat object
  srat <- CreateSeuratObject(counts = toc)
  srat
  #adding mitochondrial genes % to meta data 
  srat[["percent.mt"]] <- PercentageFeatureSet(srat, pattern = "^MTgene")
  head(srat@meta.data)
  
  #Standard workflow 
  srat <- SCTransform(srat, vars.to.regress = "percent.mt", vst.flavor="v2", verbose = T)
  srat  <- RunPCA(srat, verbose = T)
  srat  <- RunUMAP(srat, reduction = "pca", dims = 1:30, verbose = T)
  srat  <- FindNeighbors(srat, verbose = T)
  srat  <- FindClusters(srat, verbose = T, algorithm = 4, random.seed = 1)
  ### Adding additional information to the metadata
  meta  <- srat@meta.data
  umap  <- srat@reductions$umap@cell.embeddings
  plot(umap)
  soup.channel <- setClusters(soup.channel, setNames(meta$seurat_clusters, rownames(meta)))
  #Manually specify the dimension reduction
  soup.channel <- setDR(soup.channel, umap)
  head(meta)
  print("Additional information added to metadata.")
  
  ### Sanity check: Soup content
  print("20 most represented genes in the soup:") 
  print(rownames(head(soup.channel$soupProfile[order(soup.channel$soupProfile$est, decreasing = TRUE), ], n = 20)))
  
  ### Auto-estimating the rho parameter
  soup.channel <- autoEstCont(soup.channel, verbose = T)
  print(paste("Global contamination fraction estimate:", soup.channel$fit$rhoEst))
  
  ### Adjusting the counts matrix
  print("Outputting the adjusted counts.")
  adj.matrix <- adjustCounts(soup.channel, roundToInt = T)
  
  ### Checking the genes that were adjusted the most (top20)
  cntSoggy = rowSums(soup.channel$toc > 0)
  cntStrained = rowSums(adj.matrix > 0)
  mostZeroed = tail(sort((cntSoggy - cntStrained)/cntSoggy), n = 20) # (counts per gene in original toc - # counts per gene in adjusted toc) / orig toc # counts; if = 1, that means that these genes were downgraded to 0 in the adjusted matrix
  
  ### Checking the genes with the highest quantitative difference
  highest_quant_diff <- tail(sort(rowSums(soup.channel$toc > adj.matrix)/rowSums(soup.channel$toc > 0)), n = 20) #genes that were not zeroed, but have highest difference in terms of counts
  
  ### Returning the adjusted counts matrix and information about the most adjusted genes in a single list
  return(list("adj.matrix" = adj.matrix, "most_zeroed" = mostZeroed, "high_quant_diff" = highest_quant_diff))
}

## Function 5: For running DoubletFinder
run_doubletfinder <- function(object = object, perc_doublets = perc_doublets, df_dim = df_dim, pN = 0.25) {
  
  ### Estimating the neighborhood size (pK Identifcation: no ground-truth)
  sweep.res.list <- paramSweep(object, PCs = 1:df_dim, sct = TRUE)
  sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
  bcmvn <- find.pK(sweep.stats)
  
  ### Retrieving and defining pK value, Optimal pK is the max of the bimodality coefficient (BCmvn) distribution
  bcmvn.max <- bcmvn[which.max(bcmvn$BCmetric),]
  optimal.pK <- bcmvn.max$pK
  optimal.pK <- as.numeric(levels(optimal.pK))[optimal.pK]
  print(paste("pK value to be used:", optimal.pK))

  
  ### Estimating homotypic doublet proportion, using clusters as cell type
  annotations <- object@meta.data$seurat_clusters
  homotypic.prop <- modelHomotypic(annotations)
  ### Calculating expected number of doublets
  nExp_poi <- round(perc_doublets*nrow(object@meta.data))
  nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))
  object <- doubletFinder(object, PCs = 1:df_dim, pN = pN, pK = optimal.pK, nExp = nExp_poi.adj, sct = TRUE)
  print(paste("Completed detection of doublets assuming doublet rate of:", perc_doublets, "doublets."))

  return(list("object" = object, "bcmvn" = bcmvn))
}


##################################
#### Filter by intronic reads ####

## Set working directory and load raw matrix for stage 4
setwd("/data/SBCS-MartinDuranLab/13-Salma/Ctel_1_Solo.out/")
ribo_genes <- read.csv("Ctel_ribo_genes.csv", header = TRUE, stringsAsFactors = FALSE)$transcript_id
rRNA_exclusion <- gsub("-", "_", unlist(ribo_genes))
Stg4.raw <- readMtx("./GeneFull/raw/UniqueAndMult-EM.mtx", min_umi = 0,  genes_to_exclude = rRNA_exclusion)
#Final matrix dimensions: 49965 features, 3686400 barcodes

Stg4.filt <- filter_droplet("snRNA_Ctel_Stg4", "./GeneFull/raw/UniqueAndMult-EM.mtx", "./Gene/raw/UniqueAndMult-EM.mtx", min_umi=100, n = 25000, filt = "mclust", genes_to_exclude = rRNA_exclusion)
## "Removing 184 out of 50125 available features."
## GeneFull: Final matrix dimensions: 49965 features, 174434 barcodes.
## Gene: Final matrix dimensions: 49965 features, 174395 barcodes.
### Filtered Matrix Dimensions: 47481 features, 19448 barcodes

makeSummary(Stg4.filt)
## total_genes_exon  total_genes_full median_genes_exon median_genes_full   median_umi_exon   median_umi_full    cells_detected 
## 47481              47481              701              1129              1296.583              1919             19448 

#####################################

## Set working directory and load raw matrix for stage 5
setwd("/data/SBCS-MartinDuranLab/13-Salma/Ctel_2_Solo.out/")
Stg5.raw <- readMtx("./GeneFull/raw/UniqueAndMult-EM.mtx", min_umi = 0,  genes_to_exclude = rRNA_exclusion)
## "Final matrix dimensions: 49965 features, 3686400 barcodes.

Stg5.filt <- filter_droplet("snRNA_Ctel_Stg5", "./GeneFull/raw/UniqueAndMult-EM.mtx", "./Gene/raw/UniqueAndMult-EM.mtx", min_umi=100, n = 25000, filt = "mclust", genes_to_exclude = rRNA_exclusion)
## Removing 184 out of 50125 available features."
## GeneFull:"Final matrix dimensions: 49965 features, 170039 barcodes."
## Gene:"Final matrix dimensions: 49965 features, 169785 barcodes.
## "Filtered Matrix Dimensions: 47389 features, 19781 barcodes"

makeSummary(Stg5.filt)
## total_genes_exon  total_genes_full median_genes_exon median_genes_full   median_umi_exon   median_umi_full 
##47389             47389               750              1184              1299              1935 
##cells_detected 
##19781 
#####################################

## Set working directory and load raw matrix for stage 7
setwd("/data/SBCS-MartinDuranLab/13-Salma/Ctel_3_Solo.out/")
Stg7.raw <- readMtx("./GeneFull/raw/UniqueAndMult-EM.mtx", min_umi = 0,  genes_to_exclude = rRNA_exclusion)
## Final matrix dimensions: 49965 features, 3686400 barcodes.

Stg7.filt <- filter_droplet("snRNA_Ctel_Stg7", "./GeneFull/raw/UniqueAndMult-EM.mtx", "./Gene/raw/UniqueAndMult-EM.mtx", min_umi=100, n = 25000, filt = "mclust", genes_to_exclude = rRNA_exclusion)
## Removing 184 out of 50125 available features 
## GeneFull:Final matrix dimensions: 49965 features, 171373 barcodes
## Gene:Final matrix dimensions: 49965 features, 171266 barcodes
## Filtered Matrix Dimensions: 47802 features, 21091 barcodes

makeSummary(Stg7.filt)
##total_genes_exon  total_genes_full median_genes_exon median_genes_full   median_umi_exon   median_umi_full 
##47802             47802               588              877              963              1355
##cells_detected 
##21091


#####################################

## Set working directory and load raw matrix for stage 9
setwd("/data/SBCS-MartinDuranLab/13-Salma/Ctel_4_Solo.out/")
Stg9.raw <- readMtx("./GeneFull/raw/UniqueAndMult-EM.mtx", min_umi = 0,  genes_to_exclude = rRNA_exclusion)
##"Final matrix dimensions: 49965 features, 3686400 barcodes.

Stg9.filt <- filter_droplet("snRNA_Ctel_Stg9", "./GeneFull/raw/UniqueAndMult-EM.mtx", "./Gene/raw/UniqueAndMult-EM.mtx", min_umi=100, n = 25000, filt = "mclust", genes_to_exclude = rRNA_exclusion)
##"Removing 184 out of 50125 available features
## GeneFull:Final matrix dimensions: 49965 features, 165868 barcodes
## Gene:Final matrix dimensions: 49965 features, 165863 barcodes.
##"Filtered Matrix Dimensions: 47337 features, 17842 barcodes."

makeSummary(Stg9.filt)
##total_genes_exon  total_genes_full median_genes_exon median_genes_full   median_umi_exon   median_umi_full 
##47337             47337              362               543              1076              1309 
##cells_detected 
##17842

###################################
############################
#### Remove ambient RNA ####
## Create a standard count matrix from the filtered nuclei using GeneFull counts
Stg4_filt.matrix <- Stg4.filt$full
Stg5_filt.matrix <- Stg5.filt$full
Stg7_filt.matrix <- Stg7.filt$full
Stg9_filt.matrix <- Stg9.filt$full

## Ensuring both matrices have the same genes in there
Stg4_raw.matrix <- Stg4.raw[rownames(Stg4_filt.matrix),]
Stg5_raw.matrix <- Stg5.raw[rownames(Stg5_filt.matrix),]
Stg7_raw.matrix <- Stg7.raw[rownames(Stg7_filt.matrix),]
Stg9_raw.matrix <- Stg9.raw[rownames(Stg9_filt.matrix),]

##### Run SoupX #####
Stg4_soupx <- run_soupx(Stg4_filt.matrix, Stg4_raw.matrix) ## Table of counts dimensions: 47481 genes, 19449 nuclei.Table of droplets dimensions: 47481 genes, 3686400 barcodes.", 1271 genes passed tf-idf cut-off and 696 soup quantile filter.  Taking the top 100. Using 366 independent estimates of rho. Estimated global rho of 0.23
Stg5_soupx <- run_soupx(Stg5_filt.matrix, Stg5_raw.matrix) ## "Table of counts dimensions: 47385 genes, 19771 nuclei.""Table of droplets dimensions: 47385 genes, 3686400 barcodes.1470 genes passed tf-idf cut-off and 648 soup quantile filter.  Taking the top 100. Using 278 independent estimates of rho.Estimated global rho of 0.21
Stg7_soupx <- run_soupx(Stg7_filt.matrix, Stg7_raw.matrix) ## "Table of counts dimensions: 47802 genes, 21091 nuclei." "Table of droplets dimensions: 47802 genes, 3686400 barcodes.1596 genes passed tf-idf cut-off and 655 soup quantile filter.  Taking the top 100. Using 262 independent estimates of rho.Estimated global rho of 0.18
Stg9_soupx <- run_soupx(Stg9_filt.matrix, Stg9_raw.matrix) ## "Table of counts dimensions: 47337 genes, 17842 nuclei." "Table of droplets dimensions: 47337 genes, 3686400 barcodes." 825 genes passed tf-idf cut-off and 604 soup quantile filter.  Taking the top 100. Using 371 independent estimates of rho. Estimated global rho of 0.25

### Retrieve adjusted Matrices ###
Stg4_adj.matrix <- Stg4_soupx$adj.matrix
Stg5_adj.matrix <- Stg5_soupx$adj.matrix
Stg7_adj.matrix <- Stg7_soupx$adj.matrix
Stg9_adj.matrix <- Stg9_soupx$adj.matrix

#### SoupX results check ###
# QC the highest quant diff genes should be the most zeroed
Stg4_high_quant_diff <- Stg4_soupx$high_quant_diff
Stg4_most_zeroed <- Stg4_soupx$most_zeroed

Stg5_high_quant_diff <- Stg5_soupx$high_quant_diff
Stg5_most_zeroed <- Stg5_soupx$most_zeroed

Stg7_high_quant_diff <- Stg7_soupx$high_quant_diff
Stg7_most_zeroed <- Stg7_soupx$most_zeroed

Stg9_high_quant_diff <- Stg9_soupx$high_quant_diff
Stg9_most_zeroed <- Stg9_soupx$most_zeroed

###### Free memory #####
rm(Stg4_raw.matrix)
rm(Stg5_raw.matrix)
rm(Stg7_raw.matrix)
rm(Stg9_raw.matrix)
rm(Stg4.raw)
rm(Stg5.raw)
rm(Stg7.raw)
rm(Stg9.raw)
#####################
## Remove doublets ##
#####################

## Create and pre-process the Stage 4 Seurat object.
snStg4 <- CreateSeuratObject(counts = Stg4_adj.matrix, project = "Ctel_sn_Stg4")
snStg4[["percent.mt"]] <- PercentageFeatureSet(snStg4, pattern = "^MTgene")
snStg4[["percent.ribo"]] <- PercentageFeatureSet(snStg4, features = ribo_genes) #Checking rRNA removed
head(snStg4@meta.data)
mean(snStg4@meta.data$percent.ribo)
snStg4 <- SCTransform(snStg4, vars.to.regress = "percent.mt", vst.flavor = "v2", verbose = T)
snStg4 <- RunPCA(snStg4)
snStg4 <- RunUMAP(snStg4, dims = 1:30)

## Create and pre-process the Stage 5 Seurat object.
snStg5 <- CreateSeuratObject(counts = Stg5_adj.matrix, project = "Ctel_sn_Stg5")
snStg5[["percent.mt"]] <- PercentageFeatureSet(snStg5, pattern = "^MTgene")
snStg5[["percent.ribo"]] <- PercentageFeatureSet(snStg5, features = ribo_genes)
head(snStg5@meta.data)
mean(snStg5@meta.data$percent.ribo)
snStg5 <- SCTransform(snStg5, vars.to.regress = "percent.mt", vst.flavor="v2", verbose = T)
snStg5 <- RunPCA(snStg5)
snStg5 <- RunUMAP(snStg5, dims = 1:30)

## Create and pre-process the Stage 7 Seurat object.
snStg7 <- CreateSeuratObject(counts = Stg7_adj.matrix, project = "Ctel_sn_Stg7")
snStg7[["percent.mt"]] <- PercentageFeatureSet(snStg7, pattern = "^MTgene")
snStg7[["percent.ribo"]] <- PercentageFeatureSet(snStg7, features = ribo_genes)
head(snStg7@meta.data)
mean(snStg7@meta.data$percent.ribo)
snStg7 <- SCTransform(snStg7, vars.to.regress = "percent.mt", vst.flavor="v2", verbose = T)
snStg7 <- RunPCA(snStg7)
snStg7 <- RunUMAP(snStg7, dims = 1:30)

## Create and pre-process the Stage 9 Seurat object.
snStg9 <- CreateSeuratObject(counts = Stg9_adj.matrix, project = "Ctel_sn_Stg9")
snStg9[["percent.mt"]] <- PercentageFeatureSet(snStg9, pattern = "^MTgene")
snStg9[["percent.ribo"]] <- PercentageFeatureSet(snStg9, features = ribo_genes)
head(snStg9@meta.data)
mean(snStg9@meta.data$percent.ribo)
snStg9 <- SCTransform(snStg9, vars.to.regress = "percent.mt", vst.flavor="v2", verbose = T)
snStg9 <- RunPCA(snStg9)
snStg9 <- RunUMAP(snStg9, dims = 1:30)

saveRDS(snStg4, file = "stg4_pre_DF")
saveRDS(snStg5, file = "stg5_pre_DF")
saveRDS(snStg7, file = "stg7_pre_DF")
saveRDS(snStg9, file = "stg9_pre_DF")

#### Prep for Doublet finder #####
## Depending on the No. loaded cells. For GEM-X see: https://www.10xgenomics.com/blog/the-next-generation-of-single-cell-rna-seq-an-introduction-to-gem-x-technology
nrow(snStg4@meta.data) #19449
nrow(snStg5@meta.data) #19771
nrow(snStg7@meta.data) #21091
nrow(snStg9@meta.data) #17842

####Calculating Multiplet rate####
no_cells <- c(2000, 4000, 6000, 8000, 10000, 12000, 14000, 16000, 18000, 20000)
multiplet_rate <- c( 0.008, 0.016, 0.024, 0.032, 0.04, 0.048, 0.056, 0.064, 0.072, 0.08)
plot(no_cells, multiplet_rate, main = "GEM-X: scRNA-seq Multiplet rate")
approx(no_cells, multiplet_rate, xout = 17842)
spline(no_cells, multiplet_rate, xout = 21091)$y


#### Running doublet finder function ####
#stg4, pK=0.11, stg5, pK=0.26 , stg7, pK =0.22, stg9, pK=0.001
stg4_df_results <- run_doubletfinder(object = snStg4, perc_doublets = 0.078, df_dim = 30, pN = 0.25)
stg5_df_results <- run_doubletfinder(object = snStg5, perc_doublets = 0.079, df_dim = 30, pN = 0.25)
stg7_df_results <- run_doubletfinder(object = snStg7, perc_doublets = 0.084, df_dim = 30, pN = 0.25)
stg9_df_results <- run_doubletfinder(object = snStg9, perc_doublets = 0.071, df_dim = 30, pN = 0.25)

### Pulling Doublet Finder results ###
snStg4 <- stg4_df_results$object
stg4_bcmvn <- stg4_df_results$bcmvn

snStg5 <- stg5_df_results$object
stg5_bcmvn <- stg5_df_results$bcmvn

snStg7 <- stg7_df_results$object
stg7_bcmvn <- stg7_df_results$bcmvn

snStg9 <- stg9_df_results$object
stg9_bcmvn <- stg9_df_results$bcmvn

##### Saving filtered objects ####
saveRDS(snStg4, file = "Snstg4_filtered_soup+DF")
saveRDS(snStg5, file = "Snstg5_filtered_soup+DF")
saveRDS(snStg7, file = "Snstg7_filtered_soup+DF")
saveRDS(snStg9, file = "Snstg9_filtered_soup+DF")

##### DF name for Dimplot #####
snStg4_DF.name = colnames(snStg4@meta.data)[grepl("DF.classifications", colnames(snStg4@meta.data))]
snStg5_DF.name = colnames(snStg5@meta.data)[grepl("DF.classifications", colnames(snStg5@meta.data))]
snStg7_DF.name = colnames(snStg7@meta.data)[grepl("DF.classifications", colnames(snStg7@meta.data))]
snStg9_DF.name = colnames(snStg9@meta.data)[grepl("DF.classifications", colnames(snStg9@meta.data))]

snStg4_DF.name
snStg5_DF.name
snStg7_DF.name
snStg9_DF.name

#### Plot doublets ###
options(repr.plot.width=10, repr.plot.height=10)
DimPlot(snStg4, group.by = snStg4_DF.name, pt.size = 0.1, order = T) +ggtitle("Stage 4 C. teleta: DoubletFinder\nDF.classifications_0.25_0.07_1525")

options(repr.plot.width=10, repr.plot.height=10)
DimPlot(snStg5, group.by = snStg5_DF.name, pt.size = 0.1, order = T) +ggtitle("Stage 5 C. teleta: DoubletFinder\nDF.classifications_0.25_0.3_1568")

options(repr.plot.width=10, repr.plot.height=10)
DimPlot(snStg7, group.by = snStg7_DF.name, pt.size = 0.1, order = T) +ggtitle("Stage 7 C. teleta: DoubletFinder\nDF.classifications_0.25_0.25_1812")

options(repr.plot.width=10, repr.plot.height=10)
DimPlot(snStg9, group.by = snStg9_DF.name, pt.size = 0.1, order = T) +ggtitle("Stage 9 C. teleta: DoubletFinder\nDF.classifications_0.25_0.29_1290")

## Filter out doublets. Update the "DF.classifications_0.25_0.2_199" value according to the title of the UMAP plot

snStg4_df = snStg4 %>% subset(DF.classifications_0.25_0.11_1517 == "Singlet")
snStg4_df
##An object of class Seurat 
##84704 features across 17932 samples within 2 assays
##Active assay: SCT (37223 features, 3000 variable features)
##3 layers present: counts, data, scale.data
##1 other assay present: RNA
##2 dimensional reductions calculated: pca, umap

snStg5_df = snStg5 %>% subset(DF.classifications_0.25_0.26_1562 == "Singlet")
snStg5_df
##An object of class Seurat 
## 85226 features across 18209 samples within 2 assays
## Active assay: SCT (37841 features, 3000 variable features)
## 3 layers present: counts, data, scale.data
## 1 other assay present: RNA
## 2 dimensional reductions calculated: pca, umap

snStg7_df = snStg7 %>% subset(DF.classifications_0.25_0.22_1772 == "Singlet")
snStg7_df
##An object of class Seurat 
##87074 features across 19319 samples within 2 assays 
##Active assay: SCT (39272 features, 3000 variable features)
##3 layers present: counts, data, scale.data
##1 other assay present: RNA
##2 dimensional reductions calculated: pca, umap

snStg9_df = snStg9 %>% subset(DF.classifications_0.25_0.001_1267 == "Singlet")
snStg9_df
##84729 features across 16575 samples within 2 assays 
##Active assay: SCT (37392 features, 3000 variable features)
##3 layers present: counts, data, scale.data
##1 other assay present: RNA
##2 dimensional reductions calculated: pca, umap


##############################
## Filter low quality cells ##
##############################
########## Stage 4 ###########
## Estimate mitochondrial levels 
head(snStg4_df@meta.data)
mean(snStg4_df@meta.data$nCount_RNA) ## Mean UMIs/nuclei, before filtering
##1698.607
mean(snStg4_df@meta.data$nFeature_RNA) ## Mean genes/nuclei, before filtering
##931.7929
mean(snStg4_df@meta.data$percent.mt) ## Mean mitochondrial/nuclei, before filtering
##0.05863345
pdf("stg4_pre-filt_QC_Violinplot_no_ribo2.pdf", w=8, h=6)
VlnPlot(snStg4_df, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3) #Stage 4: Pre-filtering Quality Control Metrics
dev.off()

## These three plots can be used to refine the dataset and remove nuclei with e.g., too few detected genes
snStg4_filt <- subset(snStg4_df, subset = nFeature_RNA > 200 & nCount_RNA > 200 & percent.mt < 0.5)
snStg4_filt
##An object of class Seurat 
##84704 features across 17900 samples within 2 assays 
##Active assay: SCT (37223 features, 3000 variable features)
##3 layers present: counts, data, scale.data
##1 other assay present: RNA
##2 dimensional reductions calculated: pca, umap

ggplot(data = snStg4_filt@meta.data) + geom_point(mapping = aes(log(nFeature_RNA), log(nCount_RNA))) +ggtitle("      Stage 4 C. teleta: QC Scatter plot\n      ln(no. of Genes) vs ln(Total UMI Counts)") 
FeatureScatter(snStg4_filt, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") +ggtitle("Stage 4 C. teleta: QC Scatter plot\nno. of Genes vs Total UMI Counts") 
VlnPlot(snStg4_filt, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
saveRDS(snStg4_filt, file = "snStg4_POST_QC_filt.RDS")


########## Stage 5 ###########
## Estimate mitochondrial levels
head(snStg5_df@meta.data)
mean(snStg5_df@meta.data$nCount_RNA) ## Mean UMIs/nuclei, before filtering
##1815.05
mean(snStg5_df@meta.data$nFeature_RNA) ## Mean genes/nuclei, before filtering
##1031.941
mean(snStg5_df@meta.data$percent.mt) ## Mean mitochondrial/nuclei, before filtering
##0.03463232
pdf("stg5_pre-filt_QC_Violinplot.pdf", w=8, h=6)
VlnPlot(snStg5_df, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
dev.off()

## These three plots can be used to refine the dataset and remove nuclei with e.g., too few detected genes
snStg5_filt <- subset(snStg5_df, subset = nFeature_RNA > 200 & nCount_RNA > 200 & percent.mt < 0.5)
snStg5_filt
##An object of class Seurat 
##85226 features across 18204 samples within 2 assay
##Active assay: SCT (37841 features, 3000 variable features)
##3 layers present: counts, data, scale.data
##1 other assay present: RNA
##2 dimensional reductions calculated: pca, umap

ggplot(data = snStg5_filt@meta.data) + geom_point(mapping = aes(log(nFeature_RNA), log(nCount_RNA)))+ggtitle("      Stage 5 C. teleta: QC Scatter plot\n      ln(no. of Genes) vs ln(Total UMI Counts)") 
FeatureScatter(snStg5_filt, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")+ggtitle("Stage 5 C. teleta: QC Scatter plot\nno. of Genes vs Total UMI Counts") 
VlnPlot(snStg5_filt, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
saveRDS(snStg5_filt, file = "snStg5_POST_QC_filt.RDS")

########## Stage 7 ###########
## Estimate mitochondrial 
head(snStg7_df@meta.data)
mean(snStg7_df@meta.data$nCount_RNA) ## Mean UMIs/nuclei, before filtering
##1517.972
mean(snStg7_df@meta.data$nFeature_RNA) ## Mean genes/nuclei, before filtering
##901.5181
mean(snStg7_df@meta.data$percent.mt) ## Mean mitochondrial/nuclei, before filtering
##0.04657061
pdf("stg7_pre-filt_QC_Violinplot_no_ribo.pdf", w=8, h=6)
VlnPlot(snStg7_df, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
dev.off()

## These three plots can be used to refine the dataset and remove nuclei with e.g., too few detected genes
snStg7_filt <- subset(snStg7_df, subset = nFeature_RNA > 200 & nCount_RNA > 200 & percent.mt < 0.5)
snStg7_filt
##An object of class Seurat 
##87074 features across 19303 samples within 2 assays
##Active assay: SCT (39272 features, 3000 variable features)
##3 layers present: counts, data, scale.data
##1 other assay present: RNA
##2 dimensional reductions calculated: pca, umap

ggplot(data = snStg7_filt@meta.data) + geom_point(mapping = aes(log(nFeature_RNA), log(nCount_RNA))) +ggtitle("      Stage 7 C. teleta: QC Scatter plot\n      ln(no. of Genes) vs ln(Total UMI Counts)") 
FeatureScatter(snStg7_filt, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") +ggtitle("Stage 7 C. teleta: QC Scatter plot\nno. of Genes vs Total UMI Counts") 
VlnPlot(snStg7_filt, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
saveRDS(snStg7_filt, file = "snStg7_POST_QC_filt.RDS")

########## Stage 9 ###########
## Estimate mitochondrial + ribosomal levels
head(snStg9_df@meta.data)
mean(snStg9_df@meta.data$nCount_RNA) ## Mean UMIs/nuclei, before filtering
##1243.809
mean(snStg9_df@meta.data$nFeature_RNA) ## Mean genes/nuclei, before filtering
##551.8822
mean(snStg9_df@meta.data$percent.mt) ## Mean mitochondrial/nuclei, before filtering
##0.07358629
pdf("stg9_pre-filt_QC_Violinplot_no_ribo.pdf", w=8, h=6)
VlnPlot(snStg9_df, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
dev.off()

## These three plots can be used to refine the dataset and remove nuclei with e.g., too few detected genes
snStg9_filt <- subset(snStg9_df, subset = nFeature_RNA > 200 & nCount_RNA > 200 & percent.mt < 0.5)
snStg9_filt
##An object of class Seurat 
##84729 features across 15679 samples within 2 assays 
##Active assay: SCT (37392 features, 3000 variable features)
##3 layers present: counts, data, scale.data
##1 other assay present: RNA
##2 dimensional reductions calculated: pca, umap

ggplot(data = snStg9_filt@meta.data) + geom_point(mapping = aes(log(nFeature_RNA), log(nCount_RNA)))  +ggtitle("      Stage 9 C. teleta: QC Scatter plot\n      ln(no. of Genes) vs ln(Total UMI Counts)") 
FeatureScatter(snStg9_filt, feature1 = "nCount_RNA", feature2 = "nFeature_RNA") +ggtitle("Stage 9 C. teleta: QC Scatter plot\nno. of Genes vs Total UMI Counts") 
VlnPlot(snStg9_filt, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
saveRDS(snStg9_filt, file = "snStg9_filt_POST_QC_filt.RDS")

###########################
## Final analysis Seurat ##
###########################

snStg4_final <- CreateSeuratObject(counts = snStg4_UMIcounts, project = "Ctel_sn_Stg4")
snStg5_final <- CreateSeuratObject(counts = snStg5_UMIcounts, project = "Ctel_sn_Stg5")
snStg7_final <- CreateSeuratObject(counts = snStg7_UMIcounts, project = "Ctel_sn_Stg7")
snStg9_final <- CreateSeuratObject(counts = snStg9_UMIcounts, project = "Ctel_sn_Stg9")

###################################
#### Stage 4 Standard workflow ####
snStg4_final[["percent.mt"]] <- PercentageFeatureSet(snStg4_final, pattern = "^MTgene")
snStg4_final <- SCTransform(snStg4_final, vars.to.regress = "percent.mt", vst.flavor="v2", verbose = T)

snStg4_final <- RunPCA(snStg4_final, verbose = T)
DimPlot(snStg4_final, reduction = "pca")

ElbowPlot(snStg4_final, ndims = 50)
#
snStg4_stdev <- snStg4_final[["pca"]]@stdev
snstg4_dim <- findPC(snStg4_stdev,number = 50, method = 'second derivative',aggregate = NULL,figure = FALSE)
snstg4_dim #15 

## Cluster the nuclei by chosen dimensions
snStg4_final <- FindNeighbors(snStg4_final, dims = 1:15)
snStg4_final <- FindClusters(snStg4_final, resolution = 1, algorithm = 4, random.seed = 1)
## Cluster IDs of the first 5 cells
head(Idents(snStg4_final), 5)
## Non-linear reduction
snStg4_final <- RunUMAP(snStg4_final, dims = 1:15)
pdf("Stg4_Final_Dimplot_no_ribo.pdf", w=8, h=6)
DimPlot(snStg4_final, reduction = "umap", pt.size = 0.15, alpha = 0.2, label = T)
dev.off()

## Find markers for every cluster compared to all remaining cells, report only the positive ones
snStg4.markers <- FindAllMarkers(snStg4_final, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.table(snStg4.markers, file = "Stg4_all_markers_no_ribo.tsv", sep = "\t")


###################################
#### Stage 5 Standard workflow ####
snStg5_final[["percent.mt"]] <- PercentageFeatureSet(snStg5_final, pattern = "^MTgene")
snStg5_final <- SCTransform(snStg5_final, vars.to.regress = "percent.mt", vst.flavor="v2", verbose = T)

snStg5_final <- RunPCA(snStg5_final, verbose = T)
DimPlot(snStg5_final, reduction = "pca")

ElbowPlot(snStg5_final, ndims = 50)
snStg5_stdev <- snStg5_final[["pca"]]@stdev
snstg5_dim <- findPC(snStg5_stdev,number = 50, method = 'second derivative',aggregate = NULL,figure = FALSE)
snstg5_dim#10

## Cluster the nuclei by chosen dimesnions 
snStg5_final <- FindNeighbors(snStg5_final, dims = 1:10)
snStg5_final <- FindClusters(snStg5_final, resolution = 1, algorithm = 4, random.seed = 1)
## Cluster IDs of the first 5 cells
head(Idents(snStg5_final), 5)
## Non-linear reduction
snStg5_final <- RunUMAP(snStg5_final, dims = 1:10)
pdf("Stg5_Final_Dimplot_no_ribo.pdf", w=8, h=6)
DimPlot(snStg5_final, reduction = "umap", pt.size = 0.15, alpha = 0.2, label = T)
dev.off()

## Find markers for every cluster compared to all remaining cells, report only the positive ones
snStg5.markers <- FindAllMarkers(snStg5_final, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.table(snStg5.markers, file = "Stg5_all_markers_no_ribo.tsv", sep = "\t")



###################################
#### Stage 7 Standard workflow ####
snStg7_final[["percent.mt"]] <- PercentageFeatureSet(snStg7_final, pattern = "^MTgene")
head(snStg7_final@meta.data)
snStg7_final <- SCTransform(snStg7_final, vars.to.regress = "percent.mt", vst.flavor="v2", verbose = T)

snStg7_final <- RunPCA(snStg7_final, verbose = T)
DimPlot(snStg7_final, reduction = "pca")

ElbowPlot(snStg7_final, ndims = 50)
snStg7_stdev <- snStg7_final[["pca"]]@stdev
snstg7_dim <- findPC(snStg7_stdev,number = 50, method = 'second derivative',aggregate = NULL,figure = FALSE)
snstg7_dim#13

## Cluster the nuclei by chosen dimensions 
snStg7_final <- FindNeighbors(snStg7_final, dims = 1:13)
snStg7_final <- FindClusters(snStg7_final, resolution = 1, algorithm = 4, random.seed = 1)
## Cluster IDs of the first 5 cells
head(Idents(snStg7_final), 5)
## Non-linear reduction
snStg7_final <- RunUMAP(snStg7_final, dims = 1:13)
pdf("Stg7_Final_Dimplot_no_ribo.pdf", w=8, h=6)
DimPlot(snStg7_final, reduction = "umap", pt.size = 0.15, alpha = 0.2, label = T)
dev.off()

## Find markers for every cluster compared to all remaining cells, report only the positive ones
snStg7.markers <- FindAllMarkers(snStg7_final, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.table(snStg7.markers, file = "Stg7_all_markers_no_ribo.tsv", sep = "\t")


###################################
#### Stage 9 Standard workflow ####
snStg9_final[["percent.mt"]] <- PercentageFeatureSet(snStg9_final, pattern = "^MTgene")
head(snStg9_final@meta.data)
snStg9_final <- SCTransform(snStg9_final, vars.to.regress = "percent.mt", vst.flavor="v2", verbose = T)

snStg9_final <- RunPCA(snStg9_final, verbose = T)
DimPlot(snStg9_final, reduction = "pca")

ElbowPlot(snStg9_final, ndims = 50)
snStg9_stdev <- snStg9_final[["pca"]]@stdev
snstg9_dim <- findPC(snStg9_stdev,number = 50, method = 'second derivative',aggregate = NULL,figure = FALSE)
snstg9_dim#10

## Cluster the nuclei by chosen dimensions
snStg9_final <- FindNeighbors(snStg9_final, dims = 1:12)
snStg9_final <- FindClusters(snStg9_final, resolution = 1, algorithm = 4, random.seed = 1)
## Cluster IDs of the first 5 cells
head(Idents(snStg9_final), 5)
## Non-linear reduction
snStg9_final <- RunUMAP(snStg9_final, dims = 1:12)
pdf("Stg9_Final_Dimplot_no_ribo.pdf", w=8, h=6)
DimPlot(snStg9_final, reduction = "umap", pt.size = 0.15, alpha = 0.2, label = T)
dev.off()

## Find markers for every cluster compared to all remaining cells, report only the positive ones
snStg9.markers <- FindAllMarkers(snStg9_final, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.table(snStg9.markers, file = "Stg9_all_markers_no_ribo.tsv", sep = "\t")

###################################
### Saving Final Seurat Objects ###
###################################

saveRDS(snStg4_final, file = "stg4_final")
saveRDS(snStg5_final, file = "stg5_final")
saveRDS(snStg7_final, file = "stg7_final")
saveRDS(snStg9_final, file = "stg9_final")


DimPlot(snStg4_final, reduction = "umap", pt.size = 0.15, alpha = 0.2, label = T, label.size = 2)
DimPlot(snStg5_final, reduction = "umap", pt.size = 0.15, alpha = 0.2, label = T, label.size = 2)
DimPlot(snStg7_final, reduction = "umap", pt.size = 0.15, alpha = 0.2, label = T, label.size = 2)
DimPlot(snStg9_final, reduction = "umap", pt.size = 0.15, alpha = 0.2, label = T, label.size = 2)
############# Adding Cell Type annotations #########
levels(Idents(snStg4_final))
snStg4_final <- RenameIdents(snStg4_final, 
                            `1` = "Neuron 1", `2` = "Proliferating cells", `3` = "Cilia 1", `4` = "Epidermal 1",
                            `5` = "Epidermal 2", `6` = "Gut", `7` = "Muscle 1", `8` = "Undifferentiated 1", 
                            `9` = "Undifferentiated 2", `10` = "Glia", `11` = "Neuron 2", `12` = "Neuron 3",
                            `13` = "Ectoderm", `14` = "Muscle 2", `15` = "Undefined", `16` = "Muscle 3", 
                            `17` = "Blood", `18` = "Mesoderm", `19` = "Neuron 4", `20` = "Cilia 2", 
                            `21` = "Cilia 3", `22` = "Eye",  `23` = "Cilia 4", `24` = "Ciiliary band and Neural cells")
levels(Idents(snStg5_final))
snStg5_final <- RenameIdents(snStg5_final, 
                             `1` = "Proliferating cells 1", `2` = "Proliferating cells 2", `3` = "Mesenchyme 1", `4` = "Mesenchyme 2",
                             `5` = "Neuron 1", `6` = "Neuron 2", `7` = "Neuron 3", `8` = "Gut 1", 
                             `9` = "Blood", `10` = "Neuron 4", `11` = "Protonephridia", `12` = "Ectoderm",
                             `13` = "Neuron 5", `14` = "Neuron 6", `15` = "Cilia 1", `16` = "Mesenchyme 3",
                             `17` = "Muscle 1", `18` = "Muscle 2", `19` = "Cilia 2",
                             `20` = "Mechanosensory", `21` = "Cilia 3", `22` = "Gut 2")

snStg7_final <- RenameIdents(snStg7_final, 
                             `1` = "Neuron 1", `2` = "Proliferating cells 1", `3` = "Neuron 2", `4` = "Neuron 3",
                             `5` = "Eye 1", `6` = "Proliferating cells 2", `7` = "Epidermal 1", `8` = "Immune Mesenchyme", 
                             `9` = "Neuron 4", `10` = "Ciliary band and Neural cells", `11` = "Muscle 1", `12` = "Eye 2",
                             `13` = "Epidermal 2",  `14` = "Neuron 5", `15` = "Epidermal 3",
                             `16` = "Muscle 2", `17` = "Protonephridia", `18` = "Gut 1",
                             `19` = "Mechanosensory", `20` = "Cilia", `21` = "Neuron 6",
                             `22` = "Gut 2", `23` = "Gut 3", `24` = "Proliferating cells 3"
                               )

snStg9_final <- RenameIdents(snStg9_final, 
                             `1` = "Neuron 1", `2` = "Neuron 2", `3` = "Neuron 3", `4` = "Undefined",
                             `5` = "Muscle 1", `6` = "Neuron 4", `7` = "Cilia 1", `8` = "Neuron 5", 
                             `9` = "Gut", `10` = "Muscle 2", `11` = "Epidermal", `12` = "Neuron 6",
                             `13` = "Cilia 2",  `14` = "Chaetal Sac", `15` = "Muscle 2",
                             `16` = "Secretory 1", `17` = "Muscle 3", `18` = "Secretory 2", 
                             `19` = "Cilia 3", `20` = "Neuron 7",`21` = "Cilia 4",
                             `22` ="Blood", `23` = "Undefined 2"
                             ) 

#Save Stage 4 UMAP as PNG
DimPlot(snStg4_final, reduction = "umap", pt.size = 0.15, alpha = 0.2, label = T, label.size = 2.2)
#Save Stage 4 UMAP as PDF
pdf("Stg4_Final_umap_annotated.pdf", w=8, h=6)
DimPlot(snStg4_final, reduction = "umap", pt.size = 0.15, alpha = 0.2, label = T, label.size = 2.2)
dev.off()

#Save Stage 5 UMAP as PNG
DimPlot(snStg5_final, reduction = "umap", pt.size = 0.15, alpha = 0.2, label = T, label.size = 2.2)
#Save Stage 5 UMAP as PDF
pdf("Stg5_Final_umap_annotated.pdf", w=8, h=6)
DimPlot(snStg5_final, reduction = "umap", pt.size = 0.15, alpha = 0.2, label = T, label.size = 2.2)
dev.off()

#Save Stage 7 UMAP as PNG
DimPlot(snStg7_final, reduction = "umap", pt.size = 0.15, alpha = 0.2, label = T, label.size = 2.2)
#Save Stage 7 UMAP as PDF
pdf("Stg7_Final_umap_annotated.pdf", w=8, h=6)
DimPlot(snStg7_final, reduction = "umap", pt.size = 0.15, alpha = 0.2, label = T, label.size = 2.2)
dev.off()

#Save Stage 9 UMAP as PNG
DimPlot(snStg9_final, reduction = "umap", pt.size = 0.15, alpha = 0.2, label = T, label.size = 2.2)
#Save Stage 9 UMAP as PDF
pdf("Stg9_Final_umap_annotated.pdf", w=8, h=6)
DimPlot(snStg9_final, reduction = "umap", pt.size = 0.15, alpha = 0.2, label = T, label.size = 2.2)
dev.off()


######## Adjusting Cell types for Integration ########
rm(snStg4_final)
rm(snStg5_final)
rm(snStg7_final)
rm(snStg9_final)

snStg4_final <- readRDS(file = "stg4_final")
snStg5_final <- readRDS(file = "stg5_final")
snStg7_final <- readRDS(file = "stg7_final")
snStg9_final <- readRDS(file = "stg9_final")

snStg4_final <- RenameIdents(snStg4_final, 
                             `1` = "Neuron", `2` = "Proliferating cells", `3` = "Cilia", `4` = "Epidermal",
                             `5` = "Epidermal", `6` = "Gut", `7` = "Muscle", `8` = "Undifferentiated", 
                             `9` = "Undifferentiated", `10` = "Glia", `11` = "Neuron", `12` = "Neuron",
                             `13` = "Ectoderm", `14` = "Muscle", `15` = "Undefined", `16` = "Muscle", 
                             `17` = "Blood", `18` = "Mesoderm", `19` = "Neuron", `20` = "Cilia", 
                             `21` = "Cilia", `22` = "Eye",  `23` = "Cilia", `24` = "Ciliary band and Neural cells"
                             )

snStg5_final <- RenameIdents(snStg5_final, 
                             `1` = "Proliferating cells ", `2` = "Proliferating cells", `3` = "Mesenchyme", `4` = "Mesenchyme",
                             `5` = "Neuron", `6` = "Neuron", `7` = "Neuron", `8` = "Gut", 
                             `9` = "Blood", `10` = "Neuron", `11` = "Protonephridia", `12` = "Ectoderm",
                             `13` = "Neuron", `14` = "Neuron", `15` = "Cilia", `16` = "Mesenchyme",
                             `17` = "Muscle", `18` = "Muscle", `19` = "Cilia",
                             `20` = "Mechanosensory", `21` = "Cilia", `22` = "Gut"
                             )

snStg7_final <- RenameIdents(snStg7_final, 
                             `1` = "Neuron", `2` = "Proliferating cells", `3` = "Neuron", `4` = "Neuron",
                             `5` = "Eye", `6` = "Proliferating cells", `7` = "Epidermal", `8` = "Immune Mesenchyme", 
                             `9` = "Neuron", `10` = "Ciliary band and Neural cells", `11` = "Muscle", `12` = "Eye",
                             `13` = "Epidermal",  `14` = "Neuron", `15` = "Epidermal",
                             `16` = "Muscle", `17` = "Protonephridia", `18` = "Gut",
                             `19` = "Mechanosensory", `20` = "Cilia", `21` = "Neuron",
                             `22` = "Gut", `23` = "Gut", `24` = "Proliferating cells"
                             )

snStg9_final <- RenameIdents(snStg9_final, 
                             `1` = "Neuron", `2` = "Neuron", `3` = "Neuron", `4` = "Undefined",
                             `5` = "Muscle", `6` = "Neuron", `7` = "Cilia", `8` = "Neuron", 
                             `9` = "Gut", `10` = "Muscle", `11` = "Epidermal", `12` = "Neuron",
                             `13` = "Cilia",  `14` = "Chaetal Sac", `15` = "Muscle",
                             `16` = "Secretory", `17` = "Muscle", `18` = "Secretory", 
                             `19` = "Cilia", `20` = "Neuron",`21` = "Cilia",
                             `22` ="Blood", `23` = "Undefined"
                             ) 


########## Pre-processing before Merge ##########

#Adding Cell type annotations to meta data  for Stage 4 
snStg4_final$cell_type <- Idents(snStg4_final)
head(snStg4_final@meta.data)
# Extracting cell type metadata for Stage 4
stg4_cell_type <- snStg4_final@meta.data[ , "cell_type", drop = FALSE]
#Extracting RNA count 
stg4_final_counts <- snStg4_final[["RNA"]]$counts

#Adding Cell type annotations to meta data  for Stage 5
snStg5_final$cell_type <- Idents(snStg5_final)
head(snStg5_final@meta.data)
# Extracting cell type metadata for Stage 5
stg5_cell_type <- snStg5_final@meta.data[ , "cell_type", drop = FALSE]
#Extracting RNA count 
stg5_final_counts <- snStg5_final[["RNA"]]$counts

#Adding Cell type annotations to meta data  for Stage 7
snStg7_final$cell_type <- Idents(snStg7_final)
head(snStg7_final@meta.data)
# Extracting cell type metadata for Stage 7
stg7_cell_type <- snStg7_final@meta.data[ , "cell_type", drop = FALSE]
#Extracting RNA count 
stg7_final_counts <- snStg7_final[["RNA"]]$counts

#Adding Cell type annotations to meta data  for Stage 9
snStg9_final$cell_type <- Idents(snStg9_final)
head(snStg9_final@meta.data)
# Extracting cell type metadata for Stage 9
stg9_cell_type <- snStg9_final@meta.data[ , "cell_type", drop = FALSE]
#Extracting RNA count 
stg9_final_counts <- snStg9_final[["RNA"]]$counts

## Free memory
rm(snStg4_final)
rm(snStg5_final)
rm(snStg7_final)
rm(snStg9_final)

####### Create New Seurat Objects for Integration #####
# New objects will have less meta data, preventing memort issues and crashes during imtegration and normalisation
stg4_int <- CreateSeuratObject(counts = stg4_final_counts, project = "stg4_integration")
stg5_int <- CreateSeuratObject(counts = stg5_final_counts, project = "stg5_integration")
stg7_int <- CreateSeuratObject(counts = stg7_final_counts, project = "stg7_integration")
stg9_int <- CreateSeuratObject(counts = stg9_final_counts, project = "stg9_integration")

#Add back Cell type annotations to meta data 
stg4_int$cell_type <- stg4_cell_type
head(stg4_int)

stg5_int$cell_type <- stg5_cell_type
head(stg5_int)

stg7_int$cell_type <- stg7_cell_type
head(stg7_int)

stg9_int$cell_type <- stg9_cell_type
head(stg9_int)

Ctel.stgs.all <- merge(stg4_int, y = c(stg5_int, stg7_int, stg9_int), add.cell.ids = c("stg4", "stg5", "stg7", "stg9"), project = "Ctel_larvae")
Ctel.stgs.all <- JoinLayers(Ctel.stgs.all, assay = "RNA")
Ctel.stgs.all
#An object of class Seurat 
#49446 features across 71086 samples within 1 assay 
#Active assay: RNA (49446 features, 0 variable features)
#1 layer present: counts

#### Free memory ####
saveRDS(Ctel.stgs.all, file = "pre_Ctel_all_no_ribo_annotated.RDS")

rm(stg4_final_counts)
rm(stg5_final_counts)
rm(stg7_final_counts)
rm(stg9_final_counts)
rm(stg4_int)
rm(stg5_int)
rm(stg7_int)
rm(stg9_int)

# Renaming Stage identities 
head(Ctel.stgs.all@meta.data)
Ctel.stgs.all$orig.ident[Ctel.stgs.all$orig.ident == "stg4_integration"] <- "Stage_4"
Ctel.stgs.all$orig.ident[Ctel.stgs.all$orig.ident == "stg5_integration"] <- "Stage_5"
Ctel.stgs.all$orig.ident[Ctel.stgs.all$orig.ident == "stg7_integration"] <- "Stage_7"
Ctel.stgs.all$orig.ident[Ctel.stgs.all$orig.ident == "stg9_integration"] <- "Stage_9"


###### Split into layers #####

#Using Seurat V5 split() to separate nuclei by developmental stage, for independent, layer-specific normalisation
Ctel.stgs.all[["RNA"]] <- split(Ctel.stgs.all[["RNA"]], f = Ctel.stgs.all$orig.ident)

#Checking the number of nuclei per stage 
table(Ctel.stgs.all$orig.ident)
##Ctel_sn_Stg4 Ctel_sn_Stg5 Ctel_sn_Stg7 Ctel_sn_Stg9 
## 17900        18204        19303        15679

# Seurat Standard workflow in preparation for integration
Ctel.stgs.all[["percent.mt"]] <- PercentageFeatureSet(Ctel.stgs.all, pattern = "^MTgene")
head(Ctel.stgs.all@meta.data)
mean(Ctel.stgs.all@meta.data$percent.mt) #0.05075176
# Increase the limit on global object size during parallelisation (e.g in SCTransfrom),to prevent crashes 
options(future.globals.maxSize = 1000 * 1024^2)
Ctel.stgs.all <- SCTransform(Ctel.stgs.all, vars.to.regress = "percent.mt", vst.flavor="v2", verbose = T)
Ctel.stgs.all <- RunPCA(Ctel.stgs.all, verbose = T)
## In PrepDR(object = object, features = features, verbose = verbose) :
#The following 11 features requested have not been scaled (running reduction without them): CTELG20808-CTELG20808, 
#CTELG11329-CTELG11329, CTELG17821-CTELG17821, CTELG03603-CTELG03603, CTELG20807-CTELG20807, CTELG17814-CTELG17814,
#CTELG00192-CTELG00192, CTELG12197-CTELG12197, CTELG10058-CTELG10058, CTELG13457-CTELG13457, CTELG24107-CTELG24107
## SCT only happens on 3k variable genes, and PCA only uses variable so ignoring for downstream analysis

#Check SCT meta data has been added to merged object
head(Ctel.stgs.all@meta.data)
#saveRDS(Ctel.stgs.all, file = "SCT+PCA_Ctel_all_no_ribo_annotated.RDS")
#Ctel.stgs.all <- readRDS("SCT+PCA_Ctel_all_no_ribo_annotated.RDS")

######## Elbow plot and Dimension selection #######.
ElbowPlot(Ctel.stgs.all, ndims = 50)
Ctel_all_stdev <- Ctel.stgs.all[["pca"]]@stdev
Ctel_all_dim <- findPC(Ctel_all_stdev,number = 50, method = 'second derivative',aggregate = NULL,figure = FALSE)
Ctel_all_dim #13

#PCA plot
DimPlot(Ctel.stgs.all, group.by ="orig.ident")

Ctel.stgs.all <- FindNeighbors(Ctel.stgs.all, dims = 1:13)
Ctel.stgs.all <- RunUMAP(Ctel.stgs.all, dims = 1:13)

#Unintegrated UMAP 
DimPlot(Ctel.stgs.all, group.by = "orig.ident")
DimPlot(Ctel.stgs.all, group.by = "cell_type")


#############################
#### R Based Integration ####
#############################


### RPCA and Harmony ###
Ctel.stgs.all <- IntegrateLayers(object = Ctel.stgs.all, method = RPCAIntegration, 
                               orig.reduction = "pca", new.reduction = "integrated.rpca",
                               normalization.method = "SCT", verbose = TRUE)

Ctel.stgs.all <- IntegrateLayers(object = Ctel.stgs.all, method = CCAIntegration, 
                                 orig.reduction = "pca", new.reduction = "integrated.cca",
                                 normalization.method = "SCT", verbose = TRUE)

Ctel.stgs.all <- IntegrateLayers(object = Ctel.stgs.all, method = HarmonyIntegration, 
                               orig.reduction = "pca", new.reduction ="harmony", 
                               assay = "SCT", verbose = TRUE)
#Harmony converged after 6 iterations


#######################################
# Install SeuratIntegrate Dependencies#
#######################################
#(installed later to prevent function masking)

#Seurat Integrate
remotes::install_github("cbib/Seurat-Integrate", repos = BiocManager::repositories())
# fast distance computation
install.packages('distances')
# required to test for k-nearest neighbour batch effects
remotes::install_github('theislab/kBET')
# faster Local Inverse Simpson’s Index computation
remotes::install_github('immunogenomics/lisi')
library(SeuratIntegrate)

#bbknnIntegration`: failed, because “ValueError: Cannot convert <class 'list'> to var DataFrame

#Check that all three integration methods completed 
head(Ctel.stgs.all@meta.data)
Reductions(Ctel.stgs.all)
# "pca"  "integrated.rpca" "integrated.cca"  "harmony"   
head(Ctel.stgs.all@meta.data)
cat("Reduction dimensions:", paste(Reductions(Ctel.stgs.all), collapse = ", "), "\n")
#Reduction dimensions: pca, integrated.cca, integrated.rpca, harmony

#Save Integrated Object 
saveRDS(object = Ctel.stgs.all, file = "R_integrated_Ctel.RDS")
#Ctel.stgs.all <- readRDS(file = "R_integrated_Ctel.RDS")

# Save cell type and stage identity, meta data column names for evaluation 
cell.var <- "cell_type"
batch.var <- "orig.ident"

# Generate KNN graphs for each Integration method 
DefaultAssay(Ctel.stgs.all) <- "SCT"

# Unimntegrated 
Ctel.stgs.all <- FindNeighbors(Ctel.stgs.all, reduction = "pca", dims = 1:13, k.param = 20L,
                               return.neighbor = TRUE, graph.name = "knn.unintegrated")
Ctel.stgs.all <- SymmetrizeKnn(Ctel.stgs.all, graph.name = "knn.unintegrated")
Ctel.stgs.all <- FindOptimalClusters(Ctel.stgs.all, graph.name = "knn.unintegrated_symmetric",
                                     cluster.name = "unintegrated_{cell.var}_{metric}",
                                     cell.var = cell.var)

# Harmony 
Ctel.stgs.all <- FindNeighbors(Ctel.stgs.all, reduction = "harmony", dims = 1:13,
                     return.neighbor = TRUE, graph.name = "knn.harmony")
Ctel.stgs.all <- SymmetrizeKnn(Ctel.stgs.all, graph.name = "knn.harmony")
Ctel.stgs.all <- FindOptimalClusters(Ctel.stgs.all, graph.name = "knn.harmony_symmetric", cell.var = cell.var,
                           cluster.name = "harmony_{cell.var}_{metric}")

# CCA
Ctel.stgs.all <- FindNeighbors(Ctel.stgs.all, reduction = "integrated.cca", dims = 1:13,
                     return.neighbor = TRUE, graph.name = "knn.cca")
Ctel.stgs.all <- SymmetrizeKnn(Ctel.stgs.all, graph.name = "knn.cca")
Ctel.stgs.all <- FindOptimalClusters(Ctel.stgs.all, graph.name = "knn.cca_symmetric", cell.var = cell.var,
                           cluster.name = "cca_{cell.var}_{metric}")

#RPCA 
Ctel.stgs.all <- FindNeighbors(Ctel.stgs.all, reduction = "integrated.rpca", dims = 1:13,
                     return.neighbor = TRUE, graph.name = "knn.rpca")
Ctel.stgs.all <- SymmetrizeKnn(Ctel.stgs.all, graph.name = "knn.rpca")
Ctel.stgs.all <- FindOptimalClusters(Ctel.stgs.all, graph.name = "knn.rpca_symmetric", cell.var = cell.var,
                           cluster.name = "rpca_{cell.var}_{metric}")


setwd("/data/home/bt241037/research_project/")
saveRDS(object = Ctel.stgs.all, file = "integration_evaluation.RDS")
Ctel.stgs.all <- readRDS(file = "integration_evaluation.RDS")


# Downsample the object as vector size limit is exceeded
Ctel.subset <- subset (Ctel.stgs.all, downsample = 11000)

table(Ctel.stgs.all$orig.ident)
#Stage_4 Stage_5 Stage_7 Stage_9 
#17900   18204   19303   15679

#Check downsampled object contain all stages and ARI/NMI data
head(Ctel.subset@meta.data)
tail(Ctel.subset@meta.data)

table(Ctel.subset$orig.ident)
#Stage_4 Stage_5 Stage_7 Stage_9 
#11000    11000    11000    11000

#Check downsampled object retained dimesionality reductions 
Reductions(Ctel.subset)
#"pca"             "integrated.rpca" "integrated.cca"  "harmony" 

# Create a list of Reduction methods used 
reductions <- list(
  unintegrated = "pca",
  harmony = "harmony",
  cca = "integrated.cca",
  rpca = "integrated.rpca"
)


# Create a list of reduction based KNN graph produced 
graphs <- list(
  unintegrated = "knn.unintegrated_symmetric",
  harmony = "knn.harmony_symmetric",
  cca = "knn.cca_symmetric",
  rpca = "knn.rpca_symmetric"
)


integrations <- names(reductions)
ncores <- parallel::detectCores() - 1


# Loop through Integration outputs
for (integ in integrations) {
  reduc <- reductions[[integ]]
  graph <- graphs[[integ]]
  clust.var.ari <- paste(integ, cell.var, "ari", sep = "_") # produced by `FindOptimalClusters()`
  clust.var.nmi <- paste(integ, cell.var, "nmi", sep = "_") # produced by `FindOptimalClusters()`
  if (! is.null(reduc)) {
    Ctel.subset <- AddScoreASW(Ctel.subset, integration = integ, cell.var = cell.var,
                                 what = reduc, dist.package = "distances")
    Ctel.subset <- AddScoreASWBatch(Ctel.subset, integration = integ, batch.var = batch.var,
                                      cell.var = cell.var, what = reduc,
                                      dist.package = "distances")
    Ctel.subset <- AddScoreDensityPC(Ctel.subset, integration = integ, batch.var = batch.var,
                             reduction = reduc)
    Ctel.subset <- AddScoreRegressPC(Ctel.subset, integration = integ, batch.var = batch.var,
                             reduction = reduc)
  }
  Ctel.subset <- AddScoreARI(Ctel.subset, integration = integ, cell.var = cell.var,
                     clust.var = clust.var.ari)
  Ctel.subset <- AddScoreNMI(Ctel.subset, integration = integ, cell.var = cell.var,
                     clust.var = clust.var.nmi)
  Ctel.subset <- AddScoreConnectivity(Ctel.subset, integration = integ, graph.name = graph,
                              cell.var = cell.var)
  Ctel.subset <- AddScoreKBET(Ctel.subset, integration = integ, batch.var = batch.var,
                      cell.var = cell.var, what = reduc %||% sub("_symmetric$", "", graph),
                      graph.type = "distances", verbose = FALSE)
  Ctel.subset <- AddScoreLISI(Ctel.subset, integration = integ, batch.var = batch.var,
                      cell.var = cell.var, reduction = reduc,
                      graph.name = if (is.null(reduc)) sub("_symmetric$", "", graph) else NULL,
                      graph.type = "distances", ncores = ncores)
  
}

#(Chaetal Sac, Ectoderm, Glia, Immune Mesenchyme, 
#Mesenchyme, Mesoderm, Proliferating cells , Secretory, Undifferentiated) because they contain less than 10 cells or a single batch.
saveRDS(Ctel.subset, file = "scored_subset")
Ctel.subset <- readRDS(file = "scored_subset")

# Check Integration score table 
head(IntegrationScores(Ctel.subset))
#Save integration Score table as an object 
score_table <- IntegrationScores(Ctel.subset)
print(score_table)

# Scale Integration evaluation scores 
Ctel.subset <- ScaleScores(Ctel.subset)
scaled <- IntegrationScores(Ctel.subset, scaled = TRUE)

# Subset table to only inlclude metrics that ran 

score_subset <- score_table[, c("Integration", "PCA.regression", "PCA.density", "ASW_cell_type", 
                           "ASW.batch_cell_type", "ARI_cell_type", "NMI_cell_type", 
                           "Graph.connectivity_cell_type", "kBET_cell_type", "iLISI_orig.ident", 
                           "cLISI_cell_type")]

scale_subset <- scaled[, c("Integration", "PCA.regression", "PCA.density", "ASW_cell_type", 
                                "ASW.batch_cell_type", "ARI_cell_type", "NMI_cell_type", 
                                "Graph.connectivity_cell_type", "kBET_cell_type", "iLISI_orig.ident", 
                                "cLISI_cell_type")]
# Print full Scaled Score Table 
print(scale_subset, n = Inf, w = Inf)
# Print unscaled table to confirm scaling worked 
print(score_subset)

# Generate Dot plot of Integration evaluation (automatically scaled)
PlotScores(Ctel.subset)

# Generate Lollipop plot of Integration evaluation, not including unitegrated scores (Scaled)
PlotScores(Ctel.subset, plot.type = "lollipop",
           exclude.integration = "unintegrated", rescale = TRUE)


setwd("/data/SBCS-MartinDuranLab/13-Salma/Ctel_4_Solo.out/previous_no_ribo_2/")
Ctel.stgs.all <- readRDS(file = "final_Ctel.stgs.all")
# With the highest scoring integration method (Harmony), produce final UMAPs

##############################
##### Clustering HARMONY #####
Ctel.stgs.all <- FindNeighbors(Ctel.stgs.all, reduction = "harmony", dims = 1:13)
Ctel.stgs.all <- FindClusters(Ctel.stgs.all, resolution = 1, cluster.name = "harmony_clusters", algorithm = 4, random.seed = 1)
Ctel.stgs.all <- RunUMAP(Ctel.stgs.all, reduction = "harmony", dims = 1:13, reduction.name = "umap.harmony")
head(Idents(Ctel.stgs.all))
DimPlot(Ctel.stgs.all, reduction = "umap.harmony", pt.size = 0.15, alpha = 0.2)
DimPlot(Ctel.stgs.all, reduction = "umap.harmony", group.by = c("orig.ident", "harmony_clusters"),combine = FALSE, label =T, label.size = 2)
DimPlot(Ctel.stgs.all, reduction = "umap.harmony", group.by = "harmony_clusters", split.by = "orig.ident", label = TRUE, label.size = 2)
DimPlot(Ctel.stgs.all, reduction = "umap.harmony", group.by = "orig.ident", label = TRUE, label.size = 2)
Ctel.stgs.all <- PrepSCTFindMarkers(Ctel.stgs.all)
int_markers <- FindAllMarkers(Ctel.stgs.all, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.table(int_markers, file = "integrated_markers_no_ribo.tsv", sep = "\t")
saveRDS(Ctel.stgs.all, file = "Ctel.stgs.all")
Ctel.stgs.all <- readRDS(file = "Ctel.stgs.all" )

# Delete old cell type annoations 
Ctel.stgs.all$cell_type <- NULL
#### Add cell type annotations to Integrated object 
Idents(Ctel.stgs.all)

Ctel.stgs.all <- RenameIdents(Ctel.stgs.all, 
                             `1` = "Proliferating Cells 1", `2` = "Neuron 1", `3` = "Proliferating Cells 2", `4` = "Neuron 2",
                             `5` = "Technical 1", `6` = "Neuron 3", `7` = "Epidermis 1", `8` = "Neuron 4", 
                             `9` = "Epidermis 2", `10` = "Proliferating Cells 3", `11` = "Epidermis 3", `12` = "Epidermis 4",
                             `13` = "Epidermis 5", `14` = "Ciliated Epidermis 1", `15` = "Endoderm", `16` = "Muscle 1", 
                             `17` = "Cilia 1", `18` = "Cilia 2", `19` = "Glia 1", `20` = "Muscle", 
                             `21` = "Glia 2", `22` = "Cilia 3",  `23` = "Muscle 3", `24` = "Mechanosensor", 
                             `25` = "Muscle 4", `26` = "Blood", `27` = "Eye" , `28` = "Glia 3")


DimPlot(Ctel.stgs.all, reduction = "umap.harmony", group.by = "orig.ident", label = TRUE, label.size = 2)
DimPlot(Ctel.stgs.all, reduction = "umap.harmony", pt.size = 0.15, alpha = 0.2, label = T, label.size = 2.2)
DimPlot(Ctel.stgs.all, reduction = "umap.harmony", pt.size = 0.15, alpha = 0.2, split.by = "orig.ident", label = T, label.size = 2.2)
DimPlot(Ctel.stgs.all, reduction = "umap.harmony", group.by = "orig.ident", label = TRUE, label.size = 2)

Ctel.stgs.all$cell_type <- Idents(Ctel.stgs.all)
Ctel.stgs.all@meta.data
Ctel.blood <- subset(Ctel.stgs.all, subset = cell_type ==  "Blood")
table(Ctel.blood$orig.ident)
#Stage_4 Stage_5 Stage_7 Stage_9 
#6       9      12     485


##Dot plot showing immune and circulatory genes of interest 

DotPlot(object = Ctel.stgs.all, 
        features = c("CTELG02641-CTELG02641", "CTELG01088-CTELG01088", "CTELG11725-CTELG11725", "CTELG12769-CTELG12769",
                     "CTELG12081-CTELG12081", "CTELG01062-CTELG01062", "CTELG00337-CTELG00337",
                     "CTELG06227-CTELG06227", "CTELG12496-CTELG12496", "CTELG15519-CTELG15519", "CTELG25073-CTELG25073", 
                     "CTELG11241-CTELG11241","CTELG11347-CTELG11347", "CTELG08183-CTELG08183", "CTELG00254-CTELG00254" ,
                     "CTELG19879-CTELG19879", "CTELG24214-CTELG24214" , "CTELG25062-CTELG25062", "CTELG23511-CTELG23511")) +
  RotatedAxis()




Epidermal_subset <- subset(Ctel.stgs.all, idents = c("Epidermis 1","Epidermis 2","Epidermis 3", "Epidermis 4", "Epidermis 5") )
Neuron_subset <- subset(Ctel.stgs.all, idents = c("Neuron 1", "Neuron 2", "Neuron 3", "Neuron 4"))
Glia_subset <- subset(Ctel.stgs.all, idents = c("Glia 1", "Glia 2", "Glia 3"))
Endoderm_subset <- subset(Ctel.stgs.all, idents = "Endoderm")


DotPlot(object = Epidermal_subset, 
        features = c("CTELG02641-CTELG02641", "CTELG01088-CTELG01088", "CTELG10078-CTELG10078", "CTELG11725-CTELG11725", 
                     "CTELG12769-CTELG12769", "CTELG12081-CTELG12081", "CTELG01062-CTELG01062", "CTELG00337-CTELG00337",
                     "CTELG06227-CTELG06227", "CTELG12496-CTELG12496", "CTELG15519-CTELG15519", "CTELG25073-CTELG25073", 
                     "CTELG11241-CTELG11241","CTELG11347-CTELG11347", "CTELG08183-CTELG08183", "CTELG00254-CTELG00254" ,
                     "CTELG19879-CTELG19879", "CTELG24214-CTELG24214" , "CTELG25062-CTELG25062", "CTELG23511-CTELG23511"), cols = c("blue","green", "red", "purple"), dot.scale = 8, split.by = "orig.ident") +
  RotatedAxis()


DotPlot(object = Neuron_subset, 
        features = c("CTELG02641-CTELG02641", "CTELG01088-CTELG01088", "CTELG10078-CTELG10078", "CTELG11725-CTELG11725", 
                     "CTELG12769-CTELG12769", "CTELG12081-CTELG12081", "CTELG01062-CTELG01062", "CTELG00337-CTELG00337",
                     "CTELG06227-CTELG06227", "CTELG12496-CTELG12496", "CTELG15519-CTELG15519", "CTELG25073-CTELG25073", 
                     "CTELG11241-CTELG11241","CTELG11347-CTELG11347", "CTELG08183-CTELG08183", "CTELG00254-CTELG00254" ,
                     "CTELG19879-CTELG19879", "CTELG24214-CTELG24214" , "CTELG25062-CTELG25062", "CTELG23511-CTELG23511"), cols = c("blue","green", "red", "purple"), dot.scale = 8, split.by = "orig.ident") +
  RotatedAxis()

DotPlot(object = Glia_subset, 
        features = c("CTELG02641-CTELG02641", "CTELG01088-CTELG01088", "CTELG10078-CTELG10078", "CTELG11725-CTELG11725", 
                     "CTELG12769-CTELG12769", "CTELG12081-CTELG12081", "CTELG01062-CTELG01062", "CTELG00337-CTELG00337",
                     "CTELG06227-CTELG06227", "CTELG12496-CTELG12496", "CTELG15519-CTELG15519", "CTELG25073-CTELG25073", 
                     "CTELG11241-CTELG11241","CTELG11347-CTELG11347", "CTELG08183-CTELG08183", "CTELG00254-CTELG00254" ,
                     "CTELG19879-CTELG19879", "CTELG24214-CTELG24214" , "CTELG25062-CTELG25062", "CTELG23511-CTELG23511"), cols = c("blue","green", "red", "purple"), dot.scale = 8, split.by = "orig.ident") +
  RotatedAxis()



DotPlot(object = Endoderm_subset, 
        features = c("CTELG02641-CTELG02641", "CTELG01088-CTELG01088", "CTELG10078-CTELG10078", "CTELG11725-CTELG11725", 
                     "CTELG12769-CTELG12769", "CTELG12081-CTELG12081", "CTELG01062-CTELG01062", "CTELG00337-CTELG00337",
                     "CTELG06227-CTELG06227", "CTELG12496-CTELG12496", "CTELG15519-CTELG15519", "CTELG25073-CTELG25073", 
                     "CTELG11241-CTELG11241","CTELG11347-CTELG11347", "CTELG08183-CTELG08183", "CTELG00254-CTELG00254" ,
                     "CTELG19879-CTELG19879", "CTELG24214-CTELG24214" , "CTELG25062-CTELG25062", "CTELG23511-CTELG23511"), cols = c("blue","green", "red", "purple"), dot.scale = 8, split.by = "orig.ident") +
  RotatedAxis()




head(Ctel.stgs.all)
###########################################
############# SuperCell ##################

#Attaching package: ‘SuperCell’ The following object is masked from ‘package:harmony’:
#cell_lines
#SuperCell::cell_lines
set.seed(12345)

## the requested graining level.
gamma = 100
# the number of neighbors considered to build the knn network.
k_knn = 15 
# number of the top variable genes to use for dimensionality reduction 
nb_var_genes = 3000
# the number of principal components to use. 
nb_pc = 13


### Integrated Stages ### 

all_MC <- SuperCell::SCimplify(Seurat::GetAssayData(Ctel.stgs.all, assay = "SCT", slot = "data"),  # single-cell log-normalized gene expression data
                               k.knn = k_knn,
                               gamma = gamma,
                               n.var.genes = nb_var_genes,  
                               n.pc = nb_pc,
                               genes.use = Seurat::VariableFeatures(Ctel.stgs.all)
)

head(all_MC)


head(Ctel.stgs.all@meta.data)
stgs_meta <- Ctel.stgs.all@meta.data$orig.ident
celltype_meta <- Ctel.stgs.all@meta.data$cell_type

# Assign metacell to a cell line
stg_cellline  <- supercell_assign(
  clusters = stgs_meta, # single-cell assignment to orig.ident
  supercell_membership = all_MC$membership) # single-cell assignment to supercells
#using default method >  jaccard - assigned super-cell to cluster with the maximum jaccard coefficient


cellline  <- supercell_assign(
  clusters = celltype_meta, # single-cell assignment to Cell type
  supercell_membership = all_MC$membership) # single-cell assignment to supercells

supercell_plot(
  all_MC$graph.supercells,
  group = cellline,
  seed = 1, 
  alpha = -pi/2,
  lay.method = 'nicely',
  main  = "Integrated Metacells (cell type)"
)

# check purity
cell_type_purity <- supercell_purity(clusters = celltype_meta, 
                           supercell_membership = all_MC$membership, method = 'max_proportion')
hist(cell_type_purity, main = "Purity of metacells \nin terms of cell line composition")

stg_purity <- supercell_purity(clusters = stgs_meta, 
                                     supercell_membership = all_MC$membership, method = 'max_proportion')
hist(stg_purity, main = "Purity of metacells \nin terms of Stage Identity composition")


