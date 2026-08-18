# Example script for SCTransform and clustering
# Date: 07/07/2026

# Set work directory and package library paths
setwd("/data/HH29_forebrain_clonal_analysis")
.libPaths("/R/libs/R_scvi_integration_v3.4/")

library(Seurat)
library(clustree)
library(sctransform)
library(loupeR)

# Set paths
plot_path = "./plots/HH8_neural/2604_integrated/"
rds_path = "./Seurat_objects/"

# Load Seurat object
seuratobj <- readRDS(paste0(rds_path, "HH8_neural_20260402.RDS"))


#############################################################
#----- ADDING META.DATA COLS FOR CONFOUNDING VARIABLES -----#

# Calculate percent.Ribosomal
seurat_obj$percent.Ribosomal <- PercentageFeatureSet(seurat_obj, pattern = "^RP[LS]")

# Calculate percent.mt
seurat_obj$percent.mt <- PercentageFeatureSet(seurat_obj, pattern = "^MT-")

# Calculate S.Score and G2M.Score
seurat_obj <- NormalizeData(seurat_obj)  # Normalize data before calculating
seurat_obj <- CellCycleScoring(seurat_obj, 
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
seurat_obj <- assign.sex(seurat_obj)


#############################################################
#----------------- SCTRANSFORM & CLUSTERING ----------------#

# Check meta.data cols for sequencing data
colnames(seurat_obj@meta.data)

# Check for existing layers in Seurat object. Are these associated with sequencing batches
lapply(seurat_obj@assays$RNA@layers,function(x){dim(x)})
table(seurat_obj$orig.ident) # Shows you the number of cells per sequencing batch. Change "orig.ident" to sequencing batch colname

# If there are multiple sequencing batches and no corresponding layers, split the RNA assay
seurat_obj[["RNA"]] <- split(seurat_obj[["RNA"]], f = seurat_obj$orig.ident)

# Running SCTransform
seurat_obj <- SCTransform(Seurat_obj,
                          vars.to.regress = c("percent.mt", "percent.Ribosomal", "S.Score", "G2M.Score", "Sex"), # Choose vars to regress. Remove "Sex" if not accounted for
                          ncells = ncol(Seurat_obj),
                          verbose = TRUE)


# Run PCA
seurat <- RunPCA(seurat_obj, verbose = TRUE)

# Find nearest neighbours using top 30 PCs
seurat_obj <- FindNeighbors(seurat_obj, dims = 1:30, verbose = TRUE, reduction = "pca")

# Find Clusters
res.range <- seq(0.4, 2, 0.2)  # Set resolution range
for(res in res.range){
  seurat_obj <- FindClusters(seurat_obj, resolution = res, verbose = TRUE)
}

# Run UMAP
seurat_obj <- RunUMAP(seurat_obj, dims = 1:30, verbose = TRUE, reduction = "pca", reduction.name = "umap") # Set reduction.name as you like


#############################################################
#----------------- GENERAL PLOTTING ------------------------#

# Plot Clusters
Clustree <- clustree(seurat_obj, prefix = "SCT_snn_res.")
ggsave(paste0(plot_path, 'HH12_neural.clustree.png'),      # Specify file name 
       Clustree, 
       height = 23, width = 25, units = 'cm', dpi = 200)

# Plot cluster resolution of interest
Dimplot_clst <- DimPlot(
  seurat_obj,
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
  seurat_obj,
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


# QC check across clusters. Sometimes poor quality cells (Low counts/features; high percent.mt) will cluster together.
# Visually check these with violin plots. Look for any anomalous clusters and compare with their distribution in the umap. 
# If difficult to assign identity, and only clustered based on poor quality, it is potentially worth removing them and repeating the SCTransform and Clustering steps
VlnPlot(seurat_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.Ribosomal"), 
        group.by = "SCT_snn_res.1.2", pt.size = 0.1)



#####################################################################
#--------- EXPORTING DATA TO LOUPE FORMAT

# Remove unnecessary data
seurat_obj_diet <- DietSeurat(seurat_obj,
                             assays = c("RNA","SCT"),      # Keep SCT and RNA assays
                             dimreducs = c('pca', 'umap') # Keep only pca and umap embeddings
)  

create_loupe_from_seurat(
  seurat_obj_diet,
  output_dir = "./Loupe_objects", # Set file path
  output_name = "HH12_FB_MB",     # Set file name
  feature_ids = NULL,
  executable_path = NULL,
  force = FALSE
)
