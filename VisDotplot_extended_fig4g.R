#Rcode to visualize the dotplot - extended fig4g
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
tcells <- readRDS(file = "Week0_Tcells.rds")

#Markers
f<-c("CXCR6","GZMK","PDCD1","LAG3","HAVCR2","TOX","TCF7","SLAMF6","XCL1","CCR7","SELL","IL7R","CX3CR1",
    "GZMA","GZMB","KLRD1","MKI67","TOP2A","BIRC5","OAS2","ISG15","KLRG1","PCNA","STAT1")

#Checkduplidates for markers
sum(duplicated(f))
f[f %in% f[(duplicated(f))]]
#Create unique list of markers
f1<-unique(f)

#plotting
Clustered_DotPlot(seurat_object = tcells, features = f1, k = 4,colors_use_exp = rev(viridis_plasma_dark_high))




