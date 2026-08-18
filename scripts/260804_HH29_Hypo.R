# Script for exploring, plotting, and exporting HH29 Hypo dataset
# Date: 04/08/2026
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
plot_path = "./Plots/HH29_Hypo/"
rds_path = "./Seurat_objects/"
loupe_path = "./Loupe_objects/"


# Load Seurat object
HH29_Hypo <- readRDS(paste0(rds_path, "HH29_Hypo_260805.RDS"))
saveRDS(HH29_Hypo, paste0(rds_path, "HH29_Hypo_260805.RDS"))


##########################################
#----- GENERAL PLOTTING AND DATA EXPLORING

colnames(HH29_Hypo@meta.data)
HH29_Hypo_Dimplot_clst <- DimPlot(
  HH29_Hypo,
  reduction = "umap",
  group.by = "SCT_snn_res.2",
  label = TRUE,
  label.size = 5
) + 
  theme(aspect.ratio = 1) +
  labs(title = "HH29_hypo clst 2")
ggsave(paste0(plot_path, 'HH29_Hypo.dimplot.clst_2.png'), 
       HH29_Hypo_Dimplot_clst, 
       height = 12, width = 18, units = 'cm', dpi = 400)

HH29_Hypo_Dimplot_clst <- DimPlot(
  HH29_Hypo,
  reduction = "umap",
  group.by = "SCT_snn_res.1.8",
  label = TRUE,
  label.size = 5
) + 
  theme(aspect.ratio = 1) +
  labs(title = "HH29_hypo clst 1.8")
ggsave(paste0(plot_path, 'HH29_Hypo.dimplot.clst_1.8.png'), 
       HH29_Hypo_Dimplot_clst, 
       height = 12, width = 18, units = 'cm', dpi = 400)

HH29_Hypo_Dimplot_sample <- DimPlot(
  HH29_Hypo,
  reduction = "umap",
  group.by = "sample",
  label = F,
) + 
  theme(aspect.ratio = 1) +
  labs(title = "HH29_Hypo sample")
ggsave(paste0(plot_path, 'HH29_neural.dimplot.sample.png'), 
       HH29_Hypo_Dimplot_sample, 
       height = 12, width = 14, units = 'cm', dpi = 400)


# Feature plot
sc_custom_feature_plot("EN2",
                       HH29_Hypo,
                       "HH29_Hypo",
                       "umap",
                       format = "png")

# Joint featurwe plot
Joint_feature_plot(HH29_Hypo, color="ryb", Gene_1="EN2", Gene_2="FOXG1", reduction="umap", pt.size=1, Plot_dir="HH29_Hypo", format="png")



# Find cluster specific markers
DefaultAssay(HH29_Hypo) <- "RNA"
Idents(HH29_Hypo) <- HH29_Hypo$SCT_snn_res.1.4
cluster_markers <- FindMarkers(HH29_Hypo, ident.1 = c("14"), assay = "SCT")
head(cluster_markers[abs(cluster_markers$avg_log2FC) > 2,], n=30)


# Broad annotations (SCT_snn_res.1.4)
# 5,13,17,24 = Mes (EN1,EN2)
# 20,21 = RMN (LMX1B,NR4A2,PITX2)
# 6 = MMN/DienTeg (PITX2,)
# 18 = Tel/Hy_OTP_+ve (OTP,SIM1)
# 14 = PThE (EOMES,)




##############################################
#------ FILTERING OUT TELENCEPHALON (FOXG1 +ve) & Mesencephalon

# Telencephalic clusters (SCT_snn_res.1.4)
# 16,22,25 - Defininitve Tel
# 2,3,4,8,9,11,18 - Mixed populations

# Mesencephalic clusters (SCT_snn_res.1.4)
# 5,13,17,24 - Definitive mesencephalon (EN1 + EN2)


# Define mixed populations:
# 2: FHOD3,SHISA2,LGR5,LHX2,NEK6 (FOXG1 +ve cells = Cortical Hem)
# 4,9: NKX2-1,HMX3 (FOXG1 +ve cells = PreOptic area neurogenesis)
# 8: DLX5,ISL1,SP8 (LGE)


###########################
# CHOOSING A FOXG1 CUTOFF

# Extract FOXG1 expression and cluster identity
DefaultAssay(HH29_Hypo) <- "RNA"
foxg1_data <- FetchData(HH29_Hypo, vars = c("FOXG1", "SCT_snn_res.1.4"))

# Histogram of FOXG1 expression across all cells
# This helps identify the valley between negative and positive populations
foxg1_data_nonzero <- foxg1_data[foxg1_data$FOXG1 > 0, ]
p_hist <- ggplot(foxg1_data_nonzero, aes(x = FOXG1)) +
  geom_histogram(binwidth = 0.1, fill = "steelblue", color = "black", alpha = 0.7) +
  geom_vline(xintercept = 0.6, linetype = "dashed", color = "red") +
  theme_classic() +
  labs(title = "FOXG1 Expression Distribution", 
       x = "FOXG1 Expression Level", 
       y = "Number of Cells")

ggsave(filename = paste0(plot_path, "FOXG1_expr_distribution.png"), 
       plot = p_hist, 
       width = 8, 
       height = 6, 
       dpi = 300, 
       bg = "white")

# 1B. Violin Plot grouped by cluster to compare FOXG1 distributions between definitive and mixed populations

# Define cluster groupings
mixed_clusters <- c("2", "3", "4", "8", "9", "11", "18")
tel_clusters   <- c("16", "22", "25")
mes_clusters   <- c("5", "13", "17", "24")

# Add a "Region_Type" column to the dataframe for plotting
foxg1_data$Region_Type <- "Di/Hypo" # Default for remaining clusters
foxg1_data$Region_Type[foxg1_data$SCT_snn_res.1.4 %in% mixed_clusters] <- "Mixed (Tel + Di/Hypo)"
foxg1_data$Region_Type[foxg1_data$SCT_snn_res.1.4 %in% tel_clusters]   <- "Definitive Tel"
foxg1_data$Region_Type[foxg1_data$SCT_snn_res.1.4 %in% mes_clusters]   <- "Definitive Mes"

# Convert to a factor so the legend appears in a logical, structured order
foxg1_data$Region_Type <- factor(foxg1_data$Region_Type, 
                                 levels = c("Definitive Tel", "Mixed (Tel + Di/Hypo)", "Definitive Mes", "Di/Hypo"))

# Create ggplot Violin Plot
p_vln <- ggplot(foxg1_data, aes(x = SCT_snn_res.1.4, y = FOXG1, fill = Region_Type)) +
  geom_violin(scale = "width", adjust = 1, trim = TRUE, color = "black") + 
  geom_jitter(width = 0.1, size = 0.1, color = "black", alpha = 0.4) + # Adds the Seurat-style points
  geom_hline(yintercept = 0.6, linetype = "dashed", color = "red", size = 1) + # Threshold line
  scale_fill_manual(values = c("Definitive Tel" = "#F8766D",             # Red-ish
                               "Mixed (Tel + Di/Hypo)" = "#C77CFF",      # Purple
                               "Definitive Mes" = "#7CAE00",             # Green
                               "Di/Hypo" = "#00BFC4")) +                 # Blue
  theme_classic() +
  labs(title = "FOXG1 Expression by Cluster",
       x = "Cluster (SCT_snn_res.1.4)",
       y = "Log-Normalized FOXG1 Expression",
       fill = "Cluster Identity") + # This sets the legend title
  theme(axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
        axis.text.y = element_text(color = "black"),
        legend.position = "right")

# Print to viewer
print(p_vln)

ggsave(filename = paste0(plot_path, "FOXG1_violin_plot_clst_1.4.png"), 
       plot = p_vln, 
       width = 12, 
       height = 6, 
       dpi = 300, 
       bg = "white")



#####################################################################
# ASSIGNING CELL IDENTITIES BASED ON CLUSTERS AND FOXG1 EXPR CUTOFF #

# Define your threshold based on the plots (Update this value!)
foxg1_threshold <- 0.6 

# Define your cluster lists
mixed_clusters <- c("2", "3", "4", "8", "9", "11", "18")
tel_clusters   <- c("16", "22", "25")
mes_clusters   <- c("5", "13", "17", "24")

# Extract the current cluster identities and FOXG1 expression levels
cell_meta <- FetchData(HH29_Hypo, vars = c("SCT_snn_res.1.4", "FOXG1"))

# Initialize the new "Region" column with the default "Di/Hypo" for all cells
cell_meta$Region <- "Di/Hypo"

# 1. Assign definitive Mes and Tel clusters
cell_meta$Region[cell_meta$SCT_snn_res.1.4 %in% mes_clusters] <- "Mes"
cell_meta$Region[cell_meta$SCT_snn_res.1.4 %in% tel_clusters] <- "Tel"

# 2. Resolve mixed clusters based on FOXG1 threshold
# Identify which cells are in mixed clusters AND have FOXG1 expression above threshold
is_mixed <- cell_meta$SCT_snn_res.1.4 %in% mixed_clusters
is_foxg1_pos <- cell_meta$FOXG1 > foxg1_threshold

# Label the FOXG1 positive cells in the mixed clusters as "Tel"
# (The FOXG1 negative cells in these clusters will remain the default "Di/Hypo")
cell_meta$Region[is_mixed & is_foxg1_pos] <- "Tel"

# 3. Add the new region labels back to the Seurat object's metadata
HH29_Hypo$Region <- cell_meta$Region

# 4. (Optional) Verify the distribution of new labels across the original clusters
table(HH29_Hypo$SCT_snn_res.1.4, HH29_Hypo$Region)


# Plot updated labels
HH29_Hypo_Dimplot_labels <- DimPlot(
  HH29_Hypo,
  reduction = "umap",
  group.by = "Region",
  label = F,
  label.size = 5
) + 
  theme(aspect.ratio = 1) +
  labs(title = "HH29_hypo broad labels")
ggsave(paste0(plot_path, 'HH29_Hypo.dimplot.broad_labels.png'), 
       HH29_Hypo_Dimplot_labels, 
       height = 12, width = 18, units = 'cm', dpi = 400)

# Export updated labels
HH29_Hypo_labels <- data.frame(
  cell_id = rownames(HH29_Hypo@meta.data),
  specific_CellTypes = HH29_Hypo@meta.data$Region,
  row.names = NULL
)
write.csv(HH29_Hypo_labels, "./Cell_labels/260805_HH29_Hypo_labelss.csv")


#####################################################################
#--------- EXPORTING UNFILTERED HH29_Hypo TO LOUPE

# Remove unnecessary data

HH29_Hypo_diet <- DietSeurat(HH29_Hypo,
                             assays = c("RNA"),      # Keep SCT and RNA assays
                             dimreducs = c('pca', 'umap') # Keep only pca and umap embeddings
)  


colnames(HH29_Hypo_diet@meta.data)
clean_meta <- c("to_remove","cluster_2","cluster_4","cluster_6","cluster_8",
                "old.ident","seurat_clusters"
)
HH29_Hypo_diet@meta.data[clean_meta] <-NULL

# Rename some cols
HH29_Hypo_diet$cluster_10_from_full_HH29_neural <- HH29_Hypo_diet$cluster_10
HH29_Hypo_diet$Broad_CellType <- HH29_Hypo_diet$Region

HH29_Hypo_diet$cluster_10 <- NULL
HH29_Hypo_diet$Region <- NULL

create_loupe_from_seurat(
  HH29_Hypo_diet,
  output_dir = loupe_path,
  output_name = "HH29_Hypo_unfiltered",
  feature_ids = NULL,
  executable_path = NULL,
  force = FALSE
)



#########################################################################################
#---------- SUBSETTING HH29_HYPO FROM TEL AND MES CELLS

Idents(HH29_Hypo) <- HH29_Hypo$Region

HH29_Hypo_filtered <- subset(HH29_Hypo, idents = "Di/Hypo")


# Running SCTransform
HH29_Hypo_filtered <- SCTransform(HH29_Hypo_filtered,
                         vars.to.regress = c("percent.mt", "percent.Ribosomal", "S.Score", "G2M.Score"), # Choose vars to regress. Remove "Sex" if not accounted for
                         ncells = ncol(HH29_Hypo_filtered),
                         verbose = TRUE)


# Run PCA
HH29_Hypo_filtered <- RunPCA(HH29_Hypo_filtered, verbose = TRUE)

# Find nearest neighbours using top 30 PCs
HH29_Hypo_filtered <- FindNeighbors(HH29_Hypo_filtered, dims = 1:30, verbose = TRUE, reduction = "pca")

# Find Clusters
res.range <- seq(0.4, 2, 0.2)  # Set resolution range
for(res in res.range){
  HH29_Hypo_filtered <- FindClusters(HH29_Hypo_filtered, resolution = res, verbose = TRUE)
}

# Run UMAP
HH29_Hypo_filtered <- RunUMAP(HH29_Hypo_filtered, dims = 1:30, verbose = TRUE, reduction = "pca", reduction.name = "umap")


# Check batch integration. Looks good. No need to perform further integration
DimPlot(
  HH29_Hypo_filtered,
  reduction = "umap",
  group.by = "sample_id",  # Specify resolution here
  label = TRUE,
  label.size = 2
) + 
  theme(aspect.ratio = 1) +
  labs(title = "HH29_Hypo sample ID")


# General Plotting

Clustree <- clustree(HH29_Hypo_filtered, prefix = "SCT_snn_res.")
ggsave(paste0(plot_path,'filtered/HH29_Hypo.clustree.png'),      # Specify file name 
       Clustree, 
       height = 23, width = 25, units = 'cm', dpi = 200)

HH29_Hypo_Dimplot_clst <- DimPlot(
  HH29_Hypo_filtered,
  reduction = "umap",
  group.by = "SCT_snn_res.2",
  label = TRUE,
  label.size = 5
) + 
  theme(aspect.ratio = 1) +
  labs(title = "HH29_hypo clst 2")
ggsave(paste0(plot_path, 'filtered/HH29_Hypo.dimplot.clst_2.png'), 
       HH29_Hypo_Dimplot_clst, 
       height = 12, width = 18, units = 'cm', dpi = 400)

HH29_Hypo_Dimplot_sample <- DimPlot(
  HH29_Hypo_filtered,
  reduction = "umap",
  group.by = "sample",
  label = F,
) + 
  theme(aspect.ratio = 1) +
  labs(title = "HH29_Hypo sample")
ggsave(paste0(plot_path, 'filtered/HH29_neural.dimplot.sample.png'), 
       HH29_Hypo_Dimplot_sample, 
       height = 12, width = 14, units = 'cm', dpi = 400)


# Find cluster specific markers
DefaultAssay(HH29_Hypo_filtered) <- "RNA"
Idents(HH29_Hypo_filtered) <- HH29_Hypo_filtered$SCT_snn_res.2
cluster_markers <- FindMarkers(HH29_Hypo_filtered, ident.1 = c("22"), assay = "RNA")
head(cluster_markers[abs(cluster_markers$avg_log2FC) > 2,], n=30)


#####################################################################
#--------- EXPORTING FILTERED HH29_Hypo TO LOUPE

# Remove unnecessary data

HH29_Hypo_filtered_diet <- DietSeurat(HH29_Hypo_filtered,
                             assays = c("RNA"),      # Keep SCT and RNA assays
                             dimreducs = c('pca', 'umap') # Keep only pca and umap embeddings
)  


colnames(HH29_Hypo_filtered_diet@meta.data)
clean_meta <- c("to_remove","cluster_2","cluster_4","cluster_6","cluster_8",
                "old.ident","seurat_clusters"
)
HH29_Hypo_filtered_diet@meta.data[clean_meta] <-NULL

# Rename some cols
HH29_Hypo_filtered_diet$cluster_10_from_full_HH29_neural <- HH29_Hypo_filtered_diet$cluster_10
HH29_Hypo_filtered_diet$Broad_CellType <- HH29_Hypo_filtered_diet$Region

HH29_Hypo_filtered_diet$cluster_10 <- NULL
HH29_Hypo_filtered_diet$Region <- NULL

create_loupe_from_seurat(
  HH29_Hypo_filtered_diet,
  output_dir = loupe_path,
  output_name = "HH29_Hypo_filtered",
  feature_ids = NULL,
  executable_path = NULL,
  force = FALSE
)
