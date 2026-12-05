# Script for collating and exporting March run cell type labels
# Date: 03/12/2026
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
library(scDblFinder)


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
plot_path = "./Plots/HH29_Hypo/2608_Unfiltered/"
rds_path = "./Seurat_objects/"
loupe_path = "./Loupe_objects/"


# Load Seurat objects
HH29_neural <- readRDS(paste0(rds_path, "preprocessing_larry_chicken_forebrain_injHH13_collHH29_clean_forCESFW.rds"))
HH29_Hypo <- readRDS(paste0(rds_path, "HH29_Hypo_260818.RDS"))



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


######## Labelling according to Liz's slides

HH29_Hypo@meta.data <- HH29_Hypo@meta.data %>% mutate(
  CellLabels_261203 = case_when(
    SCT_snn_res.2 == "0" ~ "PTh_prog",
    SCT_snn_res.2 == "1"  ~ "Dors-Di/cort-hem",
    SCT_snn_res.2 == "2"  ~ "OR",
    SCT_snn_res.2 == "3"  ~ "Tub_prog",
    SCT_snn_res.2 == "4"  ~ "Tub_neurogenic",
    SCT_snn_res.2 == "5"  ~ "DMB",
    SCT_snn_res.2 == "6"  ~ "PTh_GABA",
    SCT_snn_res.2 == "7"  ~ "PTh_immature",
    SCT_snn_res.2 == "8"  ~ "POA",
    SCT_snn_res.2 == "9"  ~ "Pal/PThE",
    SCT_snn_res.2 == "10" ~ "MB",
    SCT_snn_res.2 == "11" ~ "MMN",
    SCT_snn_res.2 == "12" ~ "Ant-OR",
    SCT_snn_res.2 == "13" ~ "SCH/PO",
    SCT_snn_res.2 == "14" ~ "MB_dop",
    SCT_snn_res.2 == "15" ~ "Spal/OM",
    SCT_snn_res.2 == "16" ~ "Di_Teg",
    SCT_snn_res.2 == "17" ~ "Dors_PVH/SON",
    SCT_snn_res.2 == "18" ~ "Dors_PTh",
    SCT_snn_res.2 == "19" ~ "VMH/PVH/LH",
    SCT_snn_res.2 == "20" ~ "Di_Teg_Dop_RG",
    SCT_snn_res.2 == "21" ~ "RM_Neurogenic",
    SCT_snn_res.2 == "22" ~ "RM_RG-like",
    SCT_snn_res.2 == "23" ~ "RM",
    SCT_snn_res.2 == "24" ~ "PTh_diff",
    SCT_snn_res.2 == "25" ~ "dors-Pal",
    SCT_snn_res.2 == "26" ~ "PTh_GABA",
    SCT_snn_res.2 == "27" ~ "POA/OM",
    SCT_snn_res.2 == "28" ~ "OS",
    SCT_snn_res.2 == "29" ~ "ARC_PVN",
    SCT_snn_res.2 == "30" ~ "ID/TT" 
  )
)

HH29_Hypo_Dimplot_labels <- DimPlot(
  HH29_Hypo,
  reduction = "umap",
  group.by = "CellLabels_261203",
  label = TRUE,
  label.size = 5
) + 
  theme(aspect.ratio = 1) +
  labs(title = "HH29_hypo labels")
ggsave(paste0(plot_path, 'HH29_Hypo.dimplot.labels_261203.png'), 
       HH29_Hypo_Dimplot_labels, 
       height = 12, width = 18, units = 'cm', dpi = 400)


# Add labels to full HH29_neural
# Default all cells in HH29_neural to "cluster_x" using the cluster_10 column
HH29_neural$CellLabels_261203 <- paste0("cluster_", HH29_neural$cluster_10)

# Overwrite labels for HH29_Hypo cells matched by cell barcode
hypo_cells <- colnames(HH29_Hypo)
HH29_neural@meta.data[hypo_cells, "CellLabels_261203"] <- as.character(
  HH29_Hypo@meta.data[hypo_cells, "CellLabels_261203"]
)


# Visualise before exporting
DimPlot(
  HH29_neural,
  reduction = "umap",
  group.by = "CellLabels_261203",  # Specify resolution here
  label = TRUE,
  label.size = 2
) + 
  theme(aspect.ratio = 1)


# Export cell barcodes and CellLabels_261203 from HH29_neural
export_df <- data.frame(
  barcode = rownames(HH29_neural@meta.data),
  CellLabels_261203 = HH29_neural$CellLabels_261203,
  row.names = NULL
)

write.csv(
  export_df,
  file = "Cell_labels/261203_HH29_neural_Labels.csv",
  row.names = FALSE
)
