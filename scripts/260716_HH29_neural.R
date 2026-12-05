# Script for exploring, plotting, and exporting HH7-HH18 neural dataset
# Date: 22/05/2026
# Written in scvi_integration_v3.4.sif container

setwd("/data/HH29_forebrain_clonal_analysis")
.libPaths("/R/libs/R_scvi_integration_v3.4/")

library(Seurat)
library(tidyverse)
library(grid)
library(gridExtra)
library(clustree)
library(sctransform)
library(patchwork)
library(RColorBrewer)
library(ggrepel)
library(viridis) 
library(scCustomize)
library(rtracklayer)
library(SeuratExtend)
library(SeuratDisk)
library(class)
library(loupeR)


# Load custom functions
source("/data/Neural_Annotation/src/Functions/David/fp_stage_sc.R")
source("/data/Neural_Annotation/src/Functions/Clustering_and_Harmony_functions.R")
source("/data/Neural_Annotation/src/Functions/Make_heatmap.R")
source("/data/Neural_Annotation/src/Functions/Plotting_functions.R")
source("/data/Neural_Annotation/src/Functions/reduction_correction.R")
source("/data/Neural_Annotation/src/Functions/Export_clone_freqs.R")
source("/data/Neural_Annotation/src/Functions/Export_Seurat_to_AnnData.R")


getwd()
#dir.create("plots")
plot_path = "./Plots/HH29_neural/"
rds_path = "./Seurat_objects/"


# Load Seurat object
HH29_neural <- readRDS(paste0(rds_path, "preprocessing_larry_chicken_forebrain_injHH13_collHH29_clean_forCESFW.rds"))


#############################################################
#----- ADDING META.DATA COLS FOR CONFOUNDING VARIABLES -----#

# Calculate percent.Ribosomal
HH29_neural$percent.Ribosomal <- PercentageFeatureSet(HH29_neural, pattern = "^RP[LS]")

# Calculate percent.mt
HH29_neural$percent.mt <- PercentageFeatureSet(HH29_neural, pattern = "^MT-")

# Calculate S.Score and G2M.Score
HH29_neural <- NormalizeData(HH29_neural)  # Normalize data before calculating
HH29_neural <- CellCycleScoring(HH29_neural, 
                               s.features = cc.genes.updated.2019$s.genes,      # These are the default Seurat S and G2M phase genes
                               g2m.features = cc.genes.updated.2019$g2m.genes,  # You can pass your own vectors of S and G2M phase genes if you prefer
                               set.ident = TRUE)


# OPTIONAL: DEFINE SEX. * REQUIRES SEX CHROMOSOME GENES TO BE LABELLED WITH W- PREFIX *
assign.sex <- function(seurat.obj) {
  # Extract W genes based on the "W-" pattern
  W_genes <- as.matrix(seurat.obj[["RNA"]]$counts[grepl("W-", rownames(seurat.obj[["RNA"]]$counts)), ])
  
  # If there are no W genes, return the object unchanged
  if (nrow(W_genes) == 0) {
    message("No W genes found for this object.")
    return(seurat.obj)
  }
  
  # Perform k-means clustering with 2 clusters on the transpose of W gene counts
  k_clusters <- kmeans(t(W_genes), centers = 2)
  k_clusters <- data.frame(cluster = k_clusters$cluster)
  seurat.obj@meta.data$k_clusters <- k_clusters[match(colnames(seurat.obj@assays$RNA), rownames(k_clusters)), ]
  
  # Identify rows for each k-means cluster
  k_clus_1 <- rownames(seurat.obj@meta.data[seurat.obj@meta.data$k_clusters == 1, ])
  k_clus_2 <- rownames(seurat.obj@meta.data[seurat.obj@meta.data$k_clusters == 2, ])
  
  # Determine which cluster corresponds to male or female based on W gene sum
  sumclus1 <- sum(W_genes[, k_clus_1, drop = FALSE])
  sumclus2 <- sum(W_genes[, k_clus_2, drop = FALSE])
  
  if (sumclus1 < sumclus2) {
    k_male <- k_clus_1
    k_female <- k_clus_2
  } else {
    k_female <- k_clus_1
    k_male <- k_clus_2
  }
  
  # Add sex data to meta.data
  seurat.obj@meta.data$sex <- ifelse(rownames(seurat.obj@meta.data) %in% k_male, "male", "female")
  
  # Return the modified Seurat object
  return(seurat.obj)
}

# Assign sex
HH29_neural <- assign.sex(HH29_neural)


##########################################
#----- GENERAL PLOTTING AND DATA EXPLORING

# Plot Clusters
Clustree <- clustree(HH29_neural, prefix = "cluster_")
ggsave(paste0(plot_path, 'HH29_neural.clustree.png'), 
       Clustree, 
       height = 23, width = 25, units = 'cm', dpi = 200)

HH29_neural_Dimplot_clst <- DimPlot(
  HH29_neural,
  reduction = "umap",
  group.by = "cluster_10",
  label = TRUE,
  label.size = 5
) + 
  theme(aspect.ratio = 1) +
  labs(title = "HH29_neural cluster_10")
ggsave(paste0(plot_path, 'HH29_neural.dimplot.clst_10.png'), 
       HH29_neural_Dimplot_clst, 
       height = 20, width = 30, units = 'cm', dpi = 400)

HH29_neural_Dimplot_orig_ident <- DimPlot(
  HH29_neural,
  reduction = "umap.HH29_neural",
  group.by = "orig.ident",
  label = TRUE,
  label.size = 2
) + 
  theme(aspect.ratio = 1) +
  labs(title = "HH16 neural sample")
ggsave(paste0(plot_path, 'HH29_neural.dimplot.orig.ident.png'), 
       HH29_neural_Dimplot_orig_ident, 
       height = 12, width = 14, units = 'cm', dpi = 400)


#############################################################
#----------------- SCTRANSFORM & CLUSTERING ----------------#

# Check meta.data cols for sequencing data
colnames(HH29_neural@meta.data)

# Check for existing layers in Seurat object. Are these associated with sequencing batches
lapply(HH29_neural@assays$RNA@layers,function(x){dim(x)})
table(HH29_neural$orig.ident) # Shows you the number of cells per sequencing batch. Change "orig.ident" to sequencing batch colname

# If there are multiple sequencing batches and no corresponding layers, split the RNA assay
HH29_neural[["RNA"]] <- split(HH29_neural[["RNA"]], f = HH29_neural$orig.ident)

# Running SCTransform
HH29_neural <- SCTransform(HH29_neural,
                          vars.to.regress = c("percent.mt", "percent.Ribosomal", "S.Score", "G2M.Score", "Sex"), # Choose vars to regress. Remove "Sex" if not accounted for
                          ncells = ncol(HH29_neural),
                          verbose = TRUE)


# Run PCA
seurat <- RunPCA(HH29_neural, verbose = TRUE)

# Find nearest neighbours using top 30 PCs
HH29_neural <- FindNeighbors(HH29_neural, dims = 1:30, verbose = TRUE, reduction = "pca")

# Find Clusters
res.range <- seq(0.4, 2, 0.2)  # Set resolution range
for(res in res.range){
  HH29_neural <- FindClusters(HH29_neural, resolution = res, verbose = TRUE)
}

# Run UMAP
HH29_neural <- RunUMAP(HH29_neural, dims = 1:30, verbose = TRUE, reduction = "pca", reduction.name = "umap") # Set reduction.name as you like


#############################################################
#----------------- GENERAL PLOTTING ------------------------#

# Plot Clusters
Clustree <- clustree(HH29_neural, prefix = "SCT_snn_res.")
ggsave(paste0(plot_path, 'HH12_neural.clustree.png'),      # Specify file name 
       Clustree, 
       height = 23, width = 25, units = 'cm', dpi = 200)

# Plot cluster resolution of interest
Dimplot_clst <- DimPlot(
  HH29_neural,
  reduction = "umap",
  group.by = "SCT_snn_res.1.4",  # Specify resolution here
  label = TRUE,
  label.size = 2
) + 
  theme(aspect.ratio = 1) +
  labs(title = "HH12 neural cluster 1.4")  # Set plot title
ggsave(paste0(plot_path, 'HH12.dimplot.clst_1.4.png'),     # Specify file name
       Dimplot_clst, 
       height = 12, width = 14, units = 'cm', dpi = 400)

Dimplot_orig_ident <- DimPlot(
  HH29_neural,
  reduction = "umap.HH12_neural",
  group.by = "orig.ident",
  label = TRUE,
  label.size = 2
) + 
  theme(aspect.ratio = 1) +
  labs(title = "HH12 neural sample")   # Set plot title
ggsave(paste0(plot_path, 'HH12_neural.dimplot.orig.ident.png'),    # Specify file name
       Dimplot_orig_ident, 
       height = 12, width = 14, units = 'cm', dpi = 400)

# Feature plots
sc_custom_feature_plot("FOXG1",
                       HH29_neural,
                       "HH29_neural",
                       "umap",
                       format = "png")

# QC check across clusters. Sometimes poor quality cells (Low counts/features; high percent.mt) will cluster together.
# Visually check these with violin plots. Look for any anomalous clusters and compare with their distribution in the umap. 
# If difficult to assign identity, and only clustered based on poor quality, it is potentially worth removing them and repeating the SCTransform and Clustering steps
VlnPlot(HH29_neural, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.Ribosomal"), 
        group.by = "SCT_snn_res.1.2", pt.size = 0.1)


###############################################
#------- EXPORT TO ANNDATA

Export_Seurat_to_AnnData(HH29_neural,
                         umap="umap",
                         pca=NA,
                         out_file="HH29_neural",
                         anndata_path = "/data/HH29_forebrain_clonal_analysis/Anndata_objects/",
                         export_sct = FALSE)



#####################################################################
#--------- EXPORTING DATA TO LOUPE FORMAT

# umap is 3 dimensional. Reduce to 2 dimensions
umap_3d <- Embeddings(HH29_neural, reduction = "umap")

# Keep only the first two columns (UMAP_1 and UMAP_2)
umap_2d <- umap_3d[, 1:2]

# Add it back to the Seurat object as a strictly 2D reduction
HH29_neural[["umap2d"]] <- CreateDimReducObject(
  embeddings = umap_2d, 
  key = "UMAP2D_", 
  assay = DefaultAssay(HH29_neural))

# Remove unnecessary data
HH29_neural_diet <- DietSeurat(HH29_neural,
                              assays = c("RNA"),      # Keep SCT and RNA assays
                              dimreducs = c('umap2d') # Keep only pca and umap embeddings
)  

meta_clean <- c("nCount_RNA","nFeature_RNA","old.ident","to_remove")
HH29_neural_diet@meta.data[meta_clean] <- NULL

# Make meta.data cols as factors to ensure they are exported properly
discrete_cols <- c("cluster_2", "cluster_4", "cluster_6", 
                   "cluster_8", "cluster_10")

# Convert them all to factors
for (col in discrete_cols) {
  HH29_neural_diet[[col]] <- as.factor(HH29_neural_diet@meta.data[[col]])
}



create_loupe_from_seurat(
  HH29_neural_diet,
  output_dir = "./Loupe_objects", # Set file path
  output_name = "HH29_neural",     # Set file name
  feature_ids = NULL,
  executable_path = NULL,
  force = FALSE
)



##################################################
#------- SUBSET HYPOTHALAMUS

Idents(HH29_neural) <- HH29_neural$cluster_10

table(HH29_neural$cluster_10)

# Subsetting cells based on cluster IDs.
# For cluster 6, most cells are Telenecephalon (FOXG1 +ve). 
# Subsetting only those cluster 6 cells that do not express cluster 6

# Judging by Feature plot of FOXG1, the subcluster that we want has zero FOXG1 expression
DefaultAssay(HH29_neural) <- "RNA"
c6_foxg1_neg_cells <- WhichCells(HH29_neural, idents = "6", expression = FOXG1 == 0)

# Check FOXG1 -ve cluster 6 cells in a DimPlot
highlight_plot <- DimPlot(HH29_neural, 
                          reduction = "umap", # Change to "tsne" if applicable to your pipeline
                          cells.highlight = c6_foxg1_neg_cells, 
                          cols.highlight = "red", 
                          cols = "grey85") +
  ggtitle("Highlighted: Cluster 6 & FOXG1-ve (46 cells)")
ggsave(paste0(plot_path, 'HH29_neural.highlight.clst_6_foxg1_negative.png'),    # Specify file name
       highlight_plot, 
       height = 12, width = 14, units = 'cm', dpi = 400)

# Extract the cells belonging to original list of clusters
other_cluster_cells <- WhichCells(HH29_neural, idents = c("14", "18", "21", "23", "24", "25", "27"))

# Combine the lists and subset the Seurat object
HH29_Hypo <- subset(HH29_neural, cells = c(other_cluster_cells, c6_foxg1_neg_cells))

# Check meta.data cols for sequencing data
colnames(HH29_Hypo@meta.data)

# Check for existing layers in Seurat object. Are these associated with sequencing batches
lapply(HH29_Hypo@assays$RNA@layers,function(x){dim(x)})
table(HH29_Hypo$sample_id) # Shows you the number of cells per sequencing batch. Change "orig.ident" to sequencing batch colname

# There are too few cells per sample for effective SCTransform modeling

# Running SCTransform
HH29_Hypo <- SCTransform(HH29_Hypo,
                           vars.to.regress = c("percent.mt", "percent.Ribosomal", "S.Score", "G2M.Score"), # Choose vars to regress. Remove "Sex" if not accounted for
                           ncells = ncol(HH29_Hypo),
                           verbose = TRUE)


# Run PCA
HH29_Hypo <- RunPCA(HH29_Hypo, verbose = TRUE)

# Find nearest neighbours using top 30 PCs
HH29_Hypo <- FindNeighbors(HH29_Hypo, dims = 1:30, verbose = TRUE, reduction = "pca")

# Find Clusters
res.range <- seq(0.4, 2, 0.2)  # Set resolution range
for(res in res.range){
  HH29_Hypo <- FindClusters(HH29_Hypo, resolution = res, verbose = TRUE)
}

# Run UMAP
HH29_Hypo <- RunUMAP(HH29_Hypo, dims = 1:30, verbose = TRUE, reduction = "pca", reduction.name = "umap")


# Check batch integration. Looks good. No need to perform further integration
HH29_Hypo_original_clusters <- DimPlot(
  HH29_Hypo,
  reduction = "umap",
  group.by = "cluster_10",  # Specify resolution here
  label = TRUE,
  label.size = 2
) + 
  theme(aspect.ratio = 1) +
  labs(title = "HH29_Hypo - original neural clusters")
ggsave('./Plots/HH29_Hypo/2608_Unfiltered/HH29_Hypo.dimplot.original_clusters.png',      # Specify file name 
       HH29_Hypo_original_clusters, 
       height = 12, width = 14, units = 'cm', dpi = 300)

Clustree <- clustree(HH29_Hypo, prefix = "SCT_snn_res.")
ggsave('./Plots/HH29_Hypo/2608_Unfiltered/HH29_Hypo.clustree.png',      # Specify file name 
       Clustree, 
       height = 23, width = 25, units = 'cm', dpi = 200)

# Feature plots
sc_custom_feature_plot("FOXG1",
                       HH29_Hypo,
                       "HH29_Hypo",
                       "umap",
                       format = "png")

# Clean up meta.data
colnames(HH29_Hypo@meta.data)
HH29_Hypo$HH29_neural_cluster_10 <- HH29_Hypo$cluster_10
clean_meta <- c("leiden","scvi_leiden_2","to_remove","cluster_2","cluster_4","cluster_6","cluster_8","cluster_10","seurat_clusters")
HH29_Hypo@meta.data[clean_meta] <- NULL

# Save RDS
saveRDS(HH29_Hypo, paste0(rds_path, "HH29_Hypo_260818.RDS"))


###############################################
#------- EXPORT TO ANNDATA

Export_Seurat_to_AnnData(HH29_Hypo,
 umap="umap",
 pca="pca",
 out_file="HH29_Hypo",
 anndata_path = "/data/HH29_forebrain_clonal_analysis/Anndata_objects/",
 export_sct = FALSE)

