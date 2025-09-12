#Rscript to Visualize Tcells UMAP - figure4n

#Load libraries 
library(Seurat)
library(Rtsne)
library(dplyr)
library(cowplot)
library(DESeq2)
library(MAST)
library(readr)
library(patchwork)
library(data.table)
library(ggplot2)
library(RColorBrewer)
library(ggplot2)
library(tibble)
library(clustree)
library(viridis)
library(Nebulosa)
library(tidyverse)
library(scCustomize)
library(qs)



#Reading the data
tcells <- readRDS(file = "Tcells_LC_week0new.rds")
# Define clusters to refine
clusters_to_refine <- c("cluster0","cluster1", "cluster3","cluster4", "cluster5","cluster8")  # Modify as needed

#Subset 
sub_seurat <- subset(tcells, idents = clusters_to_refine)

#Run PCA 
sub_seurat <- RunPCA(sub_seurat,features = VariableFeatures(object=tcells))

#UMAP
sub_seurat <- RunUMAP(sub_seurat, dims = 1:11)
sub_seurat$seurat_clusters <- Idents(sub_seurat)

# Plot UMAP with original cluster labels
p<-DimPlot(sub_seurat,reduction = "umap",cols = c("#8dd3c7","#ffecb3","#bebada","#fb8072","#80b1d3","#fdb462","#b3de69","#fccde5","#d9d9d9","#bc80bd","#ccebc5"))
ggsave(file="Week0_liver_cirhossisUMAP_tcells_updated.svg", plot=p, width=5.5, height=4.5)
saveRDS(sub_seurat, file = "Week0_Tcells_updated.rds")
#Finding markers
markers <- FindAllMarkers(sub_seurat, 
                          logfc.threshold = 0.25)

# Order markers by avg_log2FC (descending) for each cluster
markers <- markers %>% arrange(cluster, desc(avg_log2FC))

# Split markers by cluster into a list of data frames
marker_list <- split(markers, markers$cluster)
library(openxlsx)
# Create a new workbook
wb <- createWorkbook()

# Add each cluster's markers to a separate sheet
for (cluster in names(marker_list)) {
  addWorksheet(wb, paste0("Cluster_", cluster))
  writeData(wb, sheet = paste0("Cluster_", cluster), marker_list[[cluster]])
}

#Save the workbook
saveWorkbook(wb, file = "Clusters_HBV_week0Baseline.xlsx", overwrite = TRUE)


