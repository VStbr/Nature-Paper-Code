## Here we present the identification and profiling of cell types in the
## scRNA-Seq data from HBV-specific CD8 T cells

## dependencies
library(Seurat)
library(ggplot2)
library(tidyverse)
library(reshape2)
library(ComplexHeatmap)
library(viridis)
library(ggrepel)


path2seurat <- '/media/ag-cherrmann/cramirez/hbv_cd8tcells_restoration/data/seurat/hbv_cd8TcellsPoliIC_processed_seurat.rds'

source('/media/ag-cherrmann/cramirez/hbv_cd8tcells_restoration/scripts/settings.R')

## Loading seurat object

## We load the seurat object pre-processed using the pipeline described in the file:
##        
##        /media/ag-cherrmann/cramirez/hbv_cd8tcells_restoration/pipeline.Rmd.
## Cells with a number of reads less than 300 or bigger than 30000, more than 30000 features 
## or higher percentage of mitochondrial reads than 5 % were filtered out.

## The following UMAP show the cells coloured by cell types and conditions. The cell types 
## were assigned by performing an unbiased clustering using the Louvain method as implemented 
## using the FindNeighbors and FindClusters Seurat functions. We used a resolution level of 0.5. 
## Then cells were manually labeled by using inspection of CD8 T cell markers.


#seurat <- readRDS(path2results)

#DefaultAssay(seurat) <- 'RNA'
#seurat <- FindNeighbors(seurat, verbose=FALSE)
#seurat <- FindClusters(seurat, resolution = 0.15, verbose = FALSE)

#seurat$'cell_type_coarse' <- plyr::mapvalues(seurat$'seurat_clusters',
#                                             from = c(0, 1, 2, 3, 4),
#                                             to = c('C1', 
#                                                    'C4',
#                                                    'C2',
#                                                    'C3',
#                                                    'C2'))

#seurat_dir <- paste0(path2project, 'data/seurat')
#dir.create(seurat_dir)
#saveRDS(seurat, file = path2seurat, compress = TRUE)



seurat <- readRDS(path2seurat)
#seurat$cell_type_coarse <- as.character(seurat$cell_type_coarse)


##--------------------------
## Clusters
cell_types.coarse.colors.alt <- cell_types.coarse.colors
cell_types.coarse.colors.alt[3] <- 'dodgerblue2' 
pdf(file = '/media/ag-cherrmann/cramirez/hbv_cd8tcells_restoration/figures//umap_4_subpopulations_alt.pdf',
    width=7,
    height = 5)
DimPlot(seurat, 
        group.by = 'cell_type_coarse',
        cols = cell_types.coarse.colors.alt,
        label = TRUE, 
        label.size = 9,
        pt.size = 1.25) +
        theme_void() +
        NoLegend() +
        ggtitle('')
dev.off()
cell_type.umap <- DimPlot(seurat, 
                          group.by = 'cell_type_coarse',
                          cols = cell_types.coarse.colors.a,
                          label = TRUE, 
                          label.size = 9,
                          pt.size = 1.25) +
        theme_void() +
        NoLegend() +
        ggtitle('')
condition.umap <- DimPlot(seurat, 
                          group.by = 'condition',
                          cols = conditions.colors,
                          label = TRUE, 
                          label.size = 9, 
                          pt.size = 1.25) +
        theme_void() + 
        NoLegend() +
        ggtitle('')


pdf(file = '/media/ag-cherrmann/cramirez/hbv_cd8tcells_restoration/figures//umap_4_subpopulations.pdf',
    width=15)
p <- cell_type.umap + condition.umap
print(p)
dev.off()


##-----------------------
## Frequency plot

#seurat@meta.data$cell_type %>% table()
seurat$condition <- factor(seurat$condition, 
                           rev(sort(unique(as.character(seurat$condition)))))
freq.plot <- FetchData(seurat, vars = c('cell_type_coarse', 
                                        'condition')) %>%
        table() %>%
        melt() %>%
        ggplot(aes(x=condition, y=value, fill=cell_type_coarse)) +
        geom_bar(position="stack", stat="identity") +
        theme_bw() +
        theme(legend.position = 'none') +
        labs(x='', y='Frequency', fill='') +
        coord_flip() +
        scale_fill_manual(values = cell_types.coarse.colors) 

prop.plot <- FetchData(seurat, vars = c('cell_type_coarse', 
                                        'condition')) %>%
        table() %>%
        melt() %>%
        ggplot(aes(x=condition, y=value, fill=cell_type_coarse)) +
        geom_bar(position="fill", stat="identity") +
        theme_bw() +
        theme(legend.position = 'none') +
        labs(x='', y='Proportion', fill='') +
        scale_fill_manual(values = cell_types.coarse.colors) +
        coord_flip() 


pdf('/media/ag-cherrmann/cramirez/hbv_cd8tcells_restoration/figures/frequency_cell_types_all_conditions.pdf', 
    width=8, height=6)
gridExtra::grid.arrange(
        grobs = list(freq.plot, prop.plot),
        ncol = 1
)
dev.off()



##----------------------
umap.byCondition <- DimPlot(seurat, 
                            group.by = 'cell_type_coarse', 
                            split.by = 'condition', 
                            cols = cell_types.coarse.colors) +
                        theme_void() +
                        theme(legend.position = 'none') + 
        ggtitle('') 

pdf('/media/ag-cherrmann/cramirez/hbv_cd8tcells_restoration/figures/cell_types_split_by_condition_umap.pdf',
    width=10, height = 4.5)
umap.byCondition
dev.off()


##---------------------------------
## Markers gene expression

additional.markers <- c('Cd7', 'Id3', 'Slamf6', 'Il2', 'Cxcr5', 'Cccr7',
                        'Lef1', 'Nfkb1', 'Bach2', 'Xcl1',
                        'Tox', 'Id2', 'Nfat', 'Ctla4', 'Lag3', 'Nr4a',
                        'Prdm1', 'Cd244', 'Cd38', 'Entpd1',
                        'Grzb', 'Ifng', 'Tnf', 'Tbet', 'Zeb2', 
                        'Runx1', 'Fasl', 'Prf1', 'Mki67', 'Top2a', 'Tubb5',
                        'Sell', 'Cmyb')

markers <- c('Tcf7','Mki67', 'Gzmb', 'Prdm1', 
             'Id3', 'Top2a', 'Havcr2', 'Tox')
all_markers <- unique(c(markers, additional.markers))
all_markers <- all_markers[all_markers %in% rownames(seurat)]
names(all_markers) <- all_markers
prog.markers <- FeaturePlot(seurat, 
                            features = all_markers,
                            combine = FALSE, 
                            pt.size = 0.5, 
                            order = TRUE)
names(prog.markers) <- all_markers
prog.markers <- lapply(names(prog.markers), 
                       function(name) {
                               prog.markers[name][[1]] + 
                                       scale_color_gradient2(low = 'gray90',
                                                             mid = 'gray80',
                                                             high = 'red3',
                                                             midpoint = 1.5) +
                                       theme(plot.margin = unit(rep(0.3, 4), 
                                                                "cm")) +
                                       theme_void() +
                                       ggtitle(name)
                       })
#markers.umaps <- gridExtra::grid.arrange(
#  grobs = prog.markers,
#  ncol=4
#)

pdf(file = '/media/ag-cherrmann/cramirez/hbv_cd8tcells_restoration/figures/markers_expression_umap.pdf',
    width=10, height=15)
gridExtra::grid.arrange(
        grobs = prog.markers,
        ncol=4
)
dev.off()


FeaturePlot(seurat, 
            features = 'Gm156',
            pt.size = 0.5, 
            order = TRUE) + 
        scale_color_gradient2(low = 'gray90',
                              mid = 'gray80',
                              high = 'red3',
                              midpoint = 1.5) +
        theme(plot.margin = unit(rep(0.3, 4), 
                                 "cm")) +
        theme_void() 

'Gm156' %in% rownames(seurat)


##----------------------------------
## DEA Coarse grained subpopulations
## Next, we find the markers associated to each cell type subpopulation by performing a 
## differential expression analysis.

## The following heatmap shows the top 100 degs comparing a cluster vs the rest of cells 
## for each cluster. The average by cell type is shown.


#path2dea <- paste0(path2project, '/analysis/dea/dea_coarse_grained')
#dir.create(path2dea)

#seurat.chronic <- subset(seurat, condition == "chronicHBV")
Idents(seurat) <- seurat$cell_type_coarse
degs.clusters <- FindAllMarkers(
        seurat, 
        logfc.threshold = 0, 
        min.pct = 0.01
)

#write_tsv(degs.clusters, 
#          file=paste0(path2dea, '/markers_coarse_grained_clusters.tsv.gz'))



degs.clusters <- read_tsv(
        file = '/media/ag-cherrmann/cramirez/hbv_cd8tcells_restoration/analysis/dea/dea_coarse_grained/markers_coarse_grained_clusters.tsv.gz'
)

## Get top markers
top.degs <- degs.clusters %>%
        filter(p_val<0.05) %>%
        group_by(cluster) %>%
        slice_max(n = 100, order_by = avg_log2FC)
top.markers <- top.degs %>%
        pull(gene)
top.markers


# Create a matrix with average values
mtx.df <- FetchData(seurat, 
                    vars = c(unique(c(top.markers)),
                             'cell_type_coarse')) %>%
        arrange(cell_type_coarse)
mean.df <- mtx.df %>% group_by(cell_type_coarse) %>%
        summarise_all(mean)
mean.mtx <- dplyr::select(mean.df, -cell_type_coarse) %>% 
        as.matrix() %>% 
        scale(center = TRUE) %>% 
        t()
colnames(mean.mtx) <- as.character(mean.df$cell_type_coarse)
mean.mtx <- mean.mtx[, colnames(mean.mtx)[c(1,3,4,2)]]

selected.degs <- c("Ifi27l2a", "Gzmb", "Vim", 
                   "Cdk6", "Hist1h2ap", "Hist1h2ae",
                   "Hist1h1b", "Mki67", "Hist1h3c",
                   "Cdk1", "Cdc20", "Ezh2", "Cdkn3",
                   "Nfkbia", "Xcl1", "Tcf7", "Il18r1",
                   "Ccr7", "Il18r1", "Jun", "Ccr7", 
                   "Slamf6", "Fos", "Tnfrsf4", 
                   "Nfkb1", "Batf", "Ccl5", "Ccl4", 
                   "Gzma", "Ccl3", "Cxcr6", "Bcl2",
                   "Id2", "Il2rb", "Cebpb", "Runx3",
                   "Gzma", 'Ccl5', "Cx3cr1", "Thy1",
                   "Lgals1", "Ctla2d", "Gzmk", "Havcr2")
## Highlight TFAs
tfa.indxs <- which(rownames(mean.mtx) %in% selected.degs)
row.anns <- rowAnnotation(genes = anno_mark(at = tfa.indxs, 
                                            labels = rownames(mean.mtx)[tfa.indxs]))

pdf(file = '/media/ag-cherrmann/cramirez/hbv_cd8tcells_restoration/figures/heatmap_markers_coarse_grained_all_conditions.pdf', 
    width = 4.5, 
    height = 10)
heatmap.degs <- Heatmap(
        mean.mtx, 
        cluster_rows = FALSE, 
        cluster_columns = FALSE, 
        right_annotation = row.anns,
        show_row_names = FALSE, 
        col = viridis(n=100, option = 'magma')
)
heatmap.degs
dev.off()


##----------------------------
## C2 population is cycling and contains TCF7+ cells

## We evaluated the presence of proliferation signatures in clusters. 
## We used the signature inferred in Miller B 2019 to score the cells. 
## The AddModuleScore function was used with default parameters. See the implementation in the pipeline.Rmd mentioned above.

## The following violin plots show the distribution of the cycling scores for the different clusters.
prolif.sign.plot <- seurat[[]] %>%
        ggplot(aes(x=factor(cell_type_coarse, 
                            levels = sort(unique(as.character(seurat$cell_type_coarse)))),
                   y=signature.proliferating6,
                   fill=cell_type_coarse)) +
        geom_violin() +
        geom_boxplot(width=0.1,
                     fill='gray',
                     colour='black',
                     outlier.shape = NA) +
        theme_bw() +
        theme(legend.position = 'none') +
        labs(x='', y='Cycling Signature Score',
             fill='') + 
        scale_fill_manual(values = cell_types.coarse.colors)

pdf(file = '/media/ag-cherrmann/cramirez/hbv_cd8tcells_restoration/figures/cycling_scores_clusters_vln_plot.pdf',
    width = 2.5, height = 3.25)
prolif.sign.plot
dev.off()


##---------------------------
## Cycling score 

s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes

## mapping gene symbols in human upper case to mouse
## An already made mapping can be extracted from the MGI 
human_mouse.mapping.url <- 'http://www.informatics.jax.org/downloads/reports/HMD_HumanPhenotype.rpt'
mapping <- read.table(human_mouse.mapping.url,
                      sep = '\t')
s.genes <- filter(mapping, V1 %in% s.genes) %>% pull(V3)
g2m.genes <- filter(mapping, V1 %in% g2m.genes) %>% pull(V3)

seurat <- CellCycleScoring(seurat, 
                           s.features = s.genes, 
                           g2m.features = g2m.genes,
                           set.ident = FALSE)


cyclingStatus.umap <- DimPlot(seurat, 
                              label = TRUE, 
                              group.by = "Phase",
                              label.size = 7, 
                              pt.size = 1.1) +
        theme_void() +
        NoLegend() +
        scale_color_manual(values = cycling.status.colors)

phase.df <- FetchData(seurat, vars = c('UMAP_1', 'UMAP_2', 'Phase', 'cell_type_coarse'))
cyclingStatus.umap <- phase.df %>%
        subset(Phase == 'G1') %>%
        ggplot(aes(x=UMAP_1, y=UMAP_2)) +
        geom_point(colour=cycling.status.colors['G1'],
                   size=0.85) +
        geom_point(data = subset(phase.df, cell_type_coarse == 'C2' &
                                         Phase != 'G1'), 
                   aes(x=UMAP_1, y=UMAP_2,
                       colour=Phase),
                   size=0.85) +
        scale_color_manual(values = cycling.status.colors[c('G2M', 'S')]) +
        theme_void() +
        labs(color='')

pdf(file = '/media/ag-cherrmann/cramirez/hbv_cd8tcells_restoration/figures/cycling_status_C2_cluster_umap.pdf',
    height=4.5, width=6.5)
cyclingStatus.umap
dev.off()



## The C2 cluster has stem potential
## We were interested in the progenitor-to-differentiated relationship in our cell subpopulations. 
## One way is to use a stemness score, we used the tool cytotrace. The analysis is documented in the 
## ‘scripts/stemness_scoring.R’. Then, we load the results stored in the 
## ‘analysis/cytotrace/cytotrace_hypoxia.rds’ file.

cytotrace <- read_rds('/media/ag-cherrmann/cramirez/hbv_cd8tcells_restoration/analysis/cytotrace/cytotrace_hypoxia.rds')

## checking the order of barcodes in both analysis
any(names(cytotrace$CytoTRACE) != colnames(seurat))
#[1] FALSE

## Adding the results to the seurat object
seurat$'cytotrace' <- cytotrace$CytoTRACE
rm(cytotrace)


cytotrace_violin_plot <- seurat@meta.data %>%
        ggplot(aes(x=factor(cell_type_coarse, 
                            levels = sort(unique(as.character(seurat$cell_type_coarse)))), 
                   y = cytotrace, 
                   fill=cell_type_coarse)) +
        geom_violin()  +
        geom_boxplot(width=0.1,
                     fill='gray',
                     colour='black',
                     outlier.shape = NA) +
        scale_fill_manual(values = cell_types.coarse.colors) +
        theme_bw() +
        theme(legend.position = 'none') +
        labs(x='', y='Cytotrace score', fill='')


pdf('/media/ag-cherrmann/cramirez/hbv_cd8tcells_restoration/figures/cytotrace_violin_plot.pdf',
    width = 5, height = 3.2)
cytotrace_violin_plot
dev.off()

prolif.sign.plot + cytotrace_violin_plot


##----------------------------
## Heterogeneity in C2 subpopulation

## We further clustered subpopulations inside the C2 cells. 
## All the cells were clustered using a increased resolution of 0.5. 
## The following UMAP shows the so defined clusters in the C2 population. 
## Clustered were named P1-5 (which stands for proliferation).

seurat <- FindClusters(seurat, resolution = 0.5 , verbose = FALSE)
seurat$'cell_type_fine_grained' <- plyr::mapvalues(seurat$seurat_clusters,
                                                   from = c(8, 4, 5, 10, 6),
                                                   to = c('P1', 'P2', 'P3', 'P4', 'P5') ) 


C2.df <- FetchData(seurat, vars = c('UMAP_1', 'UMAP_2', 'cell_type_fine_grained', 'cell_type_coarse'))
C2_fine_grained.umap <- C2.df %>%
        subset(cell_type_coarse != 'C2') %>%
        ggplot(aes(x=UMAP_1, y=UMAP_2)) +
        geom_point(colour='gray80',
                   size=0.85) +
        geom_point(data = subset(C2.df, cell_type_coarse == 'C2'), 
                   aes(x=UMAP_1, y=UMAP_2,
                       colour=cell_type_fine_grained),
                   size=0.85) +
        scale_colour_manual(values = c2_fine_grained.colors) +
        theme_void() +
        labs(color='')
rm(C2.df)

pdf(file = '/media/ag-cherrmann/cramirez/hbv_cd8tcells_restoration/figures/C2_fine_grained_cluster_umap.pdf',
    height=4.5, width=6.5)
C2_fine_grained.umap
dev.off()


##-----------------------------------
## Comparing TCF7+ Cycling vs Quiescent populations

## Since the C1 subpopulation also express Tcf7. We wanted to evaluate the differences between both clusters. 
## The following UMAP show the Tcf7+ clusters that we compare.


tcf7.df <- FetchData(seurat, vars = c('UMAP_1', 'UMAP_2', 'cell_type_fine_grained', 'cell_type_coarse'))
tcf7.umap <- tcf7.df %>%
        ggplot(aes(x=UMAP_1, y=UMAP_2)) +
        geom_point(colour='gray80',
                   size=0.85) +
        geom_point(data = subset(tcf7.df, cell_type_coarse == 'C1'), 
                   aes(x=UMAP_1, y=UMAP_2,
                       colour=cell_type_coarse),
                   size=0.85) +
        geom_point(data = subset(tcf7.df, cell_type_fine_grained == 'P1'), 
                   aes(x=UMAP_1, y=UMAP_2,
                       colour=cell_type_fine_grained),
                   size=0.85) +
        scale_colour_manual(values = c(c2_fine_grained.colors,
                                       cell_types.coarse.colors)) +
        theme_void() +
        theme(legend.position = 'none') +
        labs(color='')


pdf(file = '/media/ag-cherrmann/cramirez/hbv_cd8tcells_restoration/figures/umap_fine_grained_cluster_C1VsP1.pdf',
    height=4.5, width=6.5)
tcf7.umap
dev.off()


##-------------------------
## Tcf7 expression

## The following violin plot show sthe expression of Tcf7 across the P1-5 subpopulations. 
## And the UMAP show that Tcf7 co-localise with the P1 cluster.

seurat$cell_type_fine_grained <- factor(seurat$cell_type_fine_grained,
                                        levels = sort(unique(seurat$cell_type_fine_grained)))

print('')
tcf7.p2.vlnplot <- VlnPlot(
        subset(seurat, cell_type_fine_grained %in% paste0('P', 1:5)),
        features = 'Tcf7', 
        group.by = 'cell_type_fine_grained',
        cols = c2_fine_grained.colors) +
        labs(x='', title = 'TCF7 gene expression') +
        theme(legend.position = 'none')
levs <- sort(as.character(unique(seurat$cell_type_fine_grained)))
tcf7.p2.vlnplot$data$ident <- factor(tcf7.p2.vlnplot$data$ident,
                                     levels = levs)


tfa.df <- FetchData(seurat, vars = c('cell_type_coarse', 
                                     'cell_type_fine_grained',
                                     'signature.proliferating6',
                                     'UMAP_1', 'UMAP_2',
                                     'signature.lcmv.up1', 
                                     'Tcf7',
                                     'cytotrace'))

tcf7.umap <- tfa.df %>%
        subset(cell_type_coarse != 'C2') %>%
        ggplot(aes(x=UMAP_1, y=UMAP_2)) +
        geom_point(colour='gray80',
                   size=0.85) +
        geom_point(data = subset(tfa.df, cell_type_coarse == 'C2' &
                                         cell_type_fine_grained %in% paste0('P', 1:5)), 
                   aes(x=UMAP_1, y=UMAP_2,
                       colour=`Tcf7`),
                   size=0.85) +
        scale_color_viridis() +
        theme_void() +
        labs(color='', 'TCF7 gene expression')

pdf('/media/ag-cherrmann/cramirez/hbv_cd8tcells_restoration/figures/tcf7_gene_expression.pdf',
    width=9, height=3.5)
gridExtra::grid.arrange(tcf7.p2.vlnplot,
                        tcf7.umap, ncol=2)
dev.off()



##-------------------------
##TFA analysis

## Beyond Tcf7 expression we wanted to evaluate whether Tcf7 is active in the P1 cluster. 
## We used SCENIC to infer and score regulons. We found Tcf7 as a TF active in our CD8 T cells.

## The output from SCENIC is stored in the folder:
        
##        /media/ag-cherrmann/cramirez/hbv_cd8tcells_restoration/analysis/scenic_Reads=300_30000_features=5000_pct=5

tfa <- read_csv('/media/ag-cherrmann/cramirez/hbv_cd8tcells_restoration/analysis/scenic_Reads=300_30000_features=5000_pct=5/aucell.csv')

## checking barcodes order
any(tfa$Cell != colnames(seurat))
#tfa[1:5, ]
colnames(seurat[[]])


tfa.df <- cbind(FetchData(seurat, vars = c('cell_type_coarse', 
                                           'cell_type_fine_grained',
                                           'signature.proliferating6',
                                           'UMAP_1', 'UMAP_2',
                                           'signature.lcmv.up1', 
                                           'Tcf7',
                                           'cytotrace')),
                select(tfa, `Tcf7(+)`))
head(tfa.df)


##---------------------------
## Distribution of P1-5 subpopulations

## The following barplot show the frequencies (top) and proportions (bottom) of P1-5 populations.

#seurat@meta.data$cell_type %>% table()
freq.plot <- FetchData(
        subset(seurat, 
               cell_type_fine_grained %in% paste0('P', 1:5)), 
        vars = c('cell_type_fine_grained', 'condition')) %>%
        table() %>%
        melt() %>%
        ggplot(aes(x=condition, y=value, fill=cell_type_fine_grained)) +
        geom_bar(position="stack", stat="identity") +
        theme_bw() +
        labs(x='', y='Frequency', fill='') +
        coord_flip() +
        scale_fill_manual(values = c2_fine_grained.colors) 

prop.plot <- FetchData(
        subset(seurat, 
               cell_type_fine_grained %in% paste0('P', 1:5)), 
        vars = c('cell_type_fine_grained', 'condition')) %>%
        table() %>%
        melt() %>%
        ggplot(aes(x=condition, y=value, fill=cell_type_fine_grained)) +
        geom_bar(position="fill", stat="identity") +
        theme_bw() +
        labs(x='', y='Frequency', fill='') +
        coord_flip() +
        scale_fill_manual(values = c2_fine_grained.colors) 

## Getting table of frequencies
freq.tab <- seurat@meta.data %>%
        subset(cell_type_fine_grained %in% paste0('P', 1:5)) %>%
        dplyr::select(condition, cell_type_fine_grained) %>%
        table() %>%
        as.matrix()
prop.tab <- apply(freq.tab, 1, function(condition) condition/sum(condition)) 
prop.tab <- prop.tab %>%
        as.data.frame() %>%
        add_rownames('cell_type_fine_grained') %>%
        filter(cell_type_fine_grained %in% paste0('P', 1:5)) %>%
        arrange(cell_type_fine_grained)

#writexl::write_xlsx(prop.tab, 
#                    path = paste0(path2project, 
#                                  'analysis/c2_frequencies_cell_types_table.xlsx'))


pdf(paste0(path2project, 'figures/final_figures/frequency_c2_subpopulations_all_conditions.pdf'),
    width=8, height=6)
gridExtra::grid.arrange(
        grobs = list(freq.plot, prop.plot),
        ncol = 1
)
dev.off()


##--------------------
##Differential TFA

## The following vulcano plot shows the Differential Transcription Factor Activity comparing P1 and C1 subpopulations. 
## At the right the TF with up-regulated activity are displayed. Most significant TF are labelled.


#any(colnames(seurat) != tfa$Cell)

seurat[["TFA"]] <- CreateAssayObject(t(column_to_rownames(tfa, var = 'Cell')))
DefaultAssay(seurat) <- 'TFA'

#dta <- FindMarkers(
#        subset(seurat, 
#               tcf7_cyclingVsQuiescent %in% c('P1', 'C1')), 
#        ident.1 = 'P1', 
#        group.by = 'tcf7_cyclingVsQuiescent', 
#        logfc.threshold = 0, 
#        min.pct = 0
#)
#dta <- arrange(dta, desc(avg_log2FC))
#dta <- rownames_to_column(dta, 'gene')

dta <- readxl::read_xlsx('/media/ag-cherrmann/cramirez/hbv_cd8tcells_restoration/analysis/dta/dta_P1_vs_C1.xlsx')
n.top <- 10
top.dta <- head(dta, n.top)$gene
bottom.dta <- tail(dta, n.top)$gene

#path2dta <- paste0(path2project, 'analysis/dta')
#dir.create(path2dta)
#writexl::write_xlsx(dta, 
#                    path = paste0(path2dta, '/dta_P1_vs_C1.xlsx'))

dta.vulcano <- dta %>%
        mutate(highlight=ifelse(25 < -log10(p_val_adj), TRUE, FALSE)) %>%
        mutate(gene_label=ifelse(highlight==TRUE, gene, '')) %>%
        mutate(gene_label=gsub('\\(\\+\\)', '', gene_label)) %>%
        ggplot(aes(x=avg_log2FC, y=-log10(p_val_adj),
                   colour=highlight,
                   label=gene_label)) +
        geom_point() +
        geom_vline(xintercept = 0, linetype='dashed') +
        geom_text_repel(max.overlaps = 100, force = 2) +
        scale_color_manual(values = c('black', 'red')) +
        theme_classic() +
        theme(panel.grid = element_blank(),
              legend.position = 'none') +
        labs(x='Average Log2 FC', y='-Log10(Adjusted p-val)')


pdf(file = '/media/ag-cherrmann/cramirez/hbv_cd8tcells_restoration/figures/dta_vulcano_plot_P1VsC1.pdf',
    width = 5, height = 5)
dta.vulcano
dev.off()


seurat[["TFA"]] <- CreateAssayObject(t(column_to_rownames(tfa, var = 'Cell')))
DefaultAssay(seurat) <- 'TFA'

n.top <- 20
top.dta <- head(dta, n.top)$gene
bottom.dta <- tail(dta, n.top)$gene

seurat$'tcf7_cyclingVsQuiescent' <- as.character(seurat$cell_type_fine_grained)
seurat$'tcf7_cyclingVsQuiescent'[seurat$cell_type_coarse == 'C1'] <- 'C1'

rownames(seurat) %>% head
seurat <- ScaleData(seurat)

pdf('/media/ag-cherrmann/cramirez/hbv_cd8tcells_restoration/figures/dta_heatmap_c1VsP1.pdf',
    width = 3, height = 8)
DoHeatmap(subset(seurat, 
                 tcf7_cyclingVsQuiescent %in% c('P1', 'C1')), 
          features = unique(c(top.dta, bottom.dta)), 
          group.by = 'tcf7_cyclingVsQuiescent', 
          group.colors = c(cell_types.coarse.colors, 
                           c2_fine_grained.colors)) + 
        NoLegend() +
        scale_fill_viridis()
dev.off()
