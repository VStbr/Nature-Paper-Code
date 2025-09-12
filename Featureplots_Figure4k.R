#R script to plot feature plots of markers figure 4k
#Load Libraries
library(monocle3)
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
library(tibble)
library(clustree)
library(Nebulosa)
library(SeuratWrappers)
library(scCustomize)
library(viridis)
library(pheatmap)
library(scater)
library(ggbeeswarm)
library(openxlsx)

#Load data
Intps <- readRDS(file = "chronicHBVpolyIC.rds")
Idents(Intps) <- "cell_type_coarse"

# Subset only cells whose 'cell_type_coarse' contains 'C2'
Intps_C2 <- subset(Intps, idents = grep("^C2", levels(Idents(Intps)), value = TRUE))

# Define marker and condition
marker_gene <- "Markername"
condition_column <- "condition"
highlight_condition <- "chronicHBVpolyIC"

# Get expression data
expr_C2 <- FetchData(Intps_C2, vars = c("UMAP_1", "UMAP_2", marker_gene, condition_column))
colnames(expr_C2) <- c("UMAP_1", "UMAP_2", "Expression", "Condition")

# Filter only chronicHBVpolyIC
expr_C2 <- expr_C2 %>% filter(Condition == highlight_condition)

# Plot marker expression
p <- ggplot(expr_C2, aes(x = UMAP_1, y = UMAP_2)) +
  geom_point(aes(color = Expression), size = 0.9) + scale_color_viridis_c(option = "H") +
  scale_color_viridis(option = "magma") +
  theme_bw() +
  theme(
    panel.border = element_blank(),
    panel.grid = element_blank(),
    panel.background = element_blank(),
    text = element_text(size = 14, family = "Arial"),
    axis.text = element_text(size = 14, family = "Arial"),
    axis.title = element_text(size = 14, family = "Arial"),
    axis.line = element_line(color = "black", size = 0.8)
  ) +
  labs(title = paste0(marker_gene, " expression in C2 (", highlight_condition, ")"))
ggsave("Markername.pdf", plot = p, width = 4.5, height = 3.5, device = cairo_pdf)


