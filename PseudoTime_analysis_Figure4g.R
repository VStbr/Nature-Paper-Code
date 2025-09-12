
#Rscript to plot pseudotime figure 4G

#Load packages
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
library(ggplot2)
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

#ReadRDs file for pseudotime analysis
Intps <- readRDS(file = "chronicHBVpolyIC.rds")
Idents(Intps) <- "cell_type_fine_grained_redefined"


# Add Tcf7 expression to metadata if not already present
if (!"Tcf7_expr" %in% colnames(Intps@meta.data)) {
  DefaultAssay(Intps) <- "RNA"
  Intps$Tcf7_expr <- FetchData(Intps, vars = "Tcf7")$Tcf7
}

# Extract cluster assignments (which include subclusters like C2a, C2b, C2c)
cluster_ids <- Idents(Intps)

# Create dataframe for plotting TCF7 by cluster
df <- Intps@meta.data %>%
  mutate(cluster = as.character(cluster_ids)) %>%
  select(cluster, Tcf7_expr)

# Plot TCF7 expression by cluster (including subclusters)
ggplot(df, aes(x = cluster, y = Tcf7_expr)) +
  geom_violin(trim = FALSE, fill = "lightblue") +
  geom_jitter(width = 0.2, alpha = 0.1, size = 0.5) +
  theme_classic() +
  labs(title = "TCF7 expression by cluster/subcluster", x = "Cluster", y = "TCF7 expression")

# Convert Seurat object to Monocle CDS
cds <- as.cell_data_set(Intps)

# Add cluster info (with subclusters) to cds metadata
cds@colData$cluster <- as.character(cluster_ids[colnames(cds)])

# Assign single partition (all ones)
partitions <- factor(rep(1, ncol(cds)))
names(partitions) <- colnames(cds)
cds@clusters@listData[["UMAP"]][["partitions"]] <- partitions

# Assign clusters to CDS
cds@clusters@listData[["UMAP"]][["clusters"]] <- cds@colData$cluster

# Add Tcf7 expression to cds metadata
cds$Tcf7_expr <- Intps$Tcf7_expr[colnames(cds)]

# Learn trajectory graph on all cells
cds <- learn_graph(cds, use_partition = FALSE)

# Function to find root node from TCF7+ cells in specified subclusters
get_earliest_principal_node_TCF7pos_subclusters <- function(cds, clusters_of_interest = c("C2a", "C2b", "C2c"), threshold = 1.5) {
  cell_ids <- which((cds$Tcf7_expr > threshold) & (cds@colData$cluster %in% clusters_of_interest))
  
  if(length(cell_ids) == 0) {
    stop("No TCF7+ cells found in the specified subclusters with the given threshold")
  }
  
  closest_vertex <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
  
  root_pr_nodes <- igraph::V(principal_graph(cds)[["UMAP"]])$name[
    as.numeric(names(which.max(table(closest_vertex[cell_ids, ]))))
  ]
  
  return(root_pr_nodes)
}

# Get the root node restricted to TCF7+ cells in C2a, C2b, or C2c
root_node <- get_earliest_principal_node_TCF7pos_subclusters(
  cds,
  clusters_of_interest = c("C2a", "C2b", "C2c"),
  threshold = 1.5
)

# Identify cells assigned to root node
closest_vertex <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
root_cells <- rownames(closest_vertex)[closest_vertex[,1] == root_node]

# Count root cells by cluster/subcluster
root_cells_clusters <- cds@colData[root_cells, "cluster"]
print(table(root_cells_clusters))

# Plot root cells on UMAP
umap_df <- as.data.frame(Intps@reductions$umap@cell.embeddings)
umap_df$cluster <- as.character(cluster_ids)
umap_df$root_cell <- ifelse(rownames(umap_df) %in% root_cells, "Root cell", "Other cell")

# Order cells in pseudotime starting from the restricted root node
cds <- learn_graph(cds, use_partition = FALSE, close_loop = TRUE)  # learn graph first

cds <- order_cells(cds, root_pr_nodes = root_node, reduction_method = "UMAP")  # order cells on UMAP

#Plotting
pseudotime_plot1 <- plot_cells(
  cds,
  color_cells_by = "pseudotime",
  label_groups_by_cluster = TRUE,
  label_branch_points = TRUE,
  label_roots = FALSE,
  label_leaves = FALSE,
  cell_size = 0.9
) + 
  scale_color_viridis_c(option = "A") +
  #theme_void() +
  theme(legend.position = "right") +
  ggplot2::guides(color = guide_colorbar(title = "Pseudotime"))

# Remove borders by replacing the point layer
# Extract layers, modify the geom_point with stroke = 0
pseudotime_plot1$layers[[1]]$aes_params$stroke <- 0

#Save pseudotime plot
ggsave(file = "Pseudotime.svg", plot = pseudotime_plot1 , width = 5.5, height = 4.5)