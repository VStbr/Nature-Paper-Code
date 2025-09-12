#R code to perform the signature analysis - Figure 4o-p
#loading packages
library(Seurat)
library(Rtsne)
library(dplyr)
library(cowplot)
library(DESeq2)
library(MAST)
library(readr)
library(patchwork)
library(data.table)
library(clustree)
library(gprofiler2)
library(ggplot2)
library(tibble)
library(limma)
library(RColorBrewer)
library(SCpubr)
library(UCell)
library(ggplot2)
library(Nebulosa)
library(scCustomize)
library(viridis)
library(ggsignif)
library(svglite)


#Reading the data cell ranger output files for merging data 

Il15<-readRDS(file = "../Week0_Tcells_updated.rds")

markers <- list(Progenitor_Signature=c("DNPH1","CRIP2","CDC6","PRDX4","TCF19","UHRF1","MLF1","RRM2","CHEK1","UNG","NRM","FAM81A","PBK","PCLAF","DSCC1","E2F2","AUNIP","EXO1","BRIP1","PAQR4","E2F1","MYBL2","CENPS","RAD51AP1","LRR1","E2F8","CDCA7","CCNE1","DNA2","STMN1","LIG1","CCNE2","ASF1B","RAD51","GINS2","DHFR","CDC45","BRCA1","FIGNL1","CENPM","RAD54L","TYMS","CHAF1A",
"FBXO5","RMI2","PDLIM1","CENPH","KNTC1","NT5DC2","CLSPN","SLC43A3","MND1","ESCO2","MCM7","MCM3","TIMELESS","PSMC3IP","NCAPG2","MCM10","MCM5","HIST1H1A","TRIP13","TAGLN2","PRIM1","E2F7","MELK","TEDC1","SAMD1","NEIL3","RFC4","TK1","CHAF1B","HIST1H1B","JPT2","POLE","GINS1","TIPIN","POLE2","ARL6IP6","CCNF","ROM1","ATAD5","CENPP","HELLS","KREMEN2","ORC6","PMM1","MCM2","GMNN","RCC1","CIT","CDCA5","ZFP367","WDR76","RFC5","SYCE2","RRM1","SKA1","SGO1","NUF2","HAUS1","NUSAP1","CRIP1","TMEM107","POLD1","HMGB3","AURKB","MCM4","CDK1","SPC24","CAR5B","NCAPH","EME1","STIL","HIST1H3B","SIVA1","CKS1B","SMC2","POLA1","NMRAL1","CDK2","RFC3","HIST1H2AF","CCDC34","DCK","FABP5","ECT2","PRIM2","TMEM109","HAUS4","CDCA8","TUBG1","CDT1","LMNB1",
"ZGRF1","DSN1","HAT1","TOP2A","HIRIP3",
"S100A4","BRCA2","SPAG5","PKMYT1","FEN1","ZWILCH","KIF20A","TTK","ANXA2","HIST1H2AB","KIF4","DUT","KIF22","NDC80",
"PPIL1","MT3","IQGAP2","TONSL","FKBP5","PCNA","DCTPP1","VIM","H2AFZ","SPDL1","MXD3","MBD4","EZH2","CD81","GCLM","TFDP1","TICRR","MBOAT1","ALMS1","KIF23","CDCA3","RPS6KA5","CDC7","BIRC5","RNASEH2B","GEMIN6","APOBEC2","MIS18BP1","CCNA2","HIST1H3C","MCM6","MBNL3","CDC25A","NCAPG","TUBA1B","DAPL1","CENPW","CSRP1","LGALS1","CCNB2","FLNA","TUBB5","MAD2L1","SKA3","H2AFX","UCK2","SHCBP1","GINS3","CXCR4","NBN","SGO2A","SLC16A3","DNMT1","HIST1H2AP","CKAP2L","SPC25","MMS22L","POC1A","CENPU","CTPS","BARD1","MKI67","MB21D1","TPX2","PXMP2","CBX5","POLD2","PLK1","RGCC","HIST1H2BJ","DTYMK","SDF2L1","PLP2",
"NCAPD2","HIST1H4I","RASGRP2","PGP","SLC36A3OS","NUP43","DNAJC9","KNL1","ASS1","BUB1","SAC3D1","CDCA2","CHCHD10","TACC3","CCNB1","AHCY","SHMT1","HMGN2","ASPM","KCNN4","ZDHHC2","CISD1","FOXM1","TMPO","POLA2","HMGB2","RBMXL1","HMGN1","ZMYND19","CDKN2D","INF2","CENPK","DIAPH3","PMF1","LGALS3","SIGMAR1","FAM69A","BLM","ANP32E","HPF1","RPA3","FXN","NXT1","HIST1H2AE","FKBP2","ALYREF","HIST1H2BM","BUB1B","SUV39H2","APOO","HIST1H2AK","RFC1","HAUS5","CTC1","PDXP","EXOSC8","KIF15","CENPN","PAICS","WEE1","PPIH","HMGA1","RAN","GART","SELENOH","CDCA7L","RASA3","PSMG1","DTL","UMPS","APIP","NUP62","TIMM8A1","RANBP1","LSM2","CARHSP1","GNG3","MSH6","USP1","DBI","NEFH","HIST2H2AC","PRC1","ETHE1","PRADC1","SELL","TEX30","RFC2","NCAPD3","NASP","FANCM","PYCARD","IPP","CCP110","IPO5",
"TADA2A","POLD3","KIF11","IDH2","RBL1","ATIC","IGSF8","HIST1H3F","KNSTRN","RNASEH2A","MASTL","RAD18","DEPDC1A","FAM111A","MTHFD1","PTMA","ZBTB32","PHGDH","NSD2","RBBP8","DEK","CTNNBIP1","PAXIP1","UBE2T","ANP32B","NUP37","RACGAP1","AURKA","IMPDH2","CNOT9","HIST1H3I","AKIP1","ITGB7","RBBP7","SUV39H1","H2AFV","CX3CR1","SLBP","GEMIN2","HMMR","DLGAP5","DAP3","RPP30","TUBGCP2","SNRPD1","VKORC1L1","HIST1H4H","DDX39","PSAT1","CSRP2","CEP128","ANAPC15","MTCH1","AB124611","NELFCD","GSTP3","CKS2","CACNA1S","HIST1H3A","NUP155","GLTP","AGFG2","WDHD1","E2F3","TESC","ANAPC5","RPUSD1","SNRNP25","SMC1A","UBE2C","CDK4","MRPL18","NUP107","BANF1","PTRH2","NELFE","CENPF","VRK1","CAPG","CLPB","CINP","MTBP","PNP","MYG1","PLK4","SUN1","ARSB","NDUFAF6","LEF1","NUP93","MIF4GD","NT5C3B","UBLCP1","GM47283","CKAP2","S100A6","INCENP","HIST1H4D",
"ATAD2","CDK2AP1","ARHGAP11A","CCDC167","TOPBP1","TBC1D7","HPRT",
"DPY30","SAE1","CEP55","NFYA","APEX1","PRELID3B","RPA1","SRSF7","SETD6","EMP3","IMPA2","PBDC1","CEP57L1","HAUS8","XIST","COPS3","BYSL","EIF1AX","UCHL5","PPAT","CMC2","NSMCE1","CPOX","GLIPR2","FH1","MRPS22","TMEM110","HNRNPAB","PGK1","FADD","TMEM14C","NXN","TXN1","RBMX2","ALG6","CLDND1","S1PR1","TXNDC5","SEPHS1","INTS7","CMTM4","ULBP1","KPNA3","CUX1","MCMBP","CDC25B","BCL7A","PGAM1","PPA1","LY6A","TUBB4B","TAF6","CASP8AP2","LYRM2","PARP1","EMC9","REXO2","CORO1C","AGPAT5","RAPH1","HEXB","SSRP1","LSM11","PYCRL","CENPV","HIST1H2BB","TAMM41","SP3OS","ALAD","PIH1D1","UAP1","TRIM37","MECR","LSM3"))
                                           
Il15 <- AddModuleScore_UCell(Il15, features = markers,name = NULL)
head(Il15[[]])
cd<-Il15@meta.data
write.csv(cd,file = "Liver_cirhossis_Progenitor_Signature_ucellscores_tcells.csv",sep = ",")

p<-FeaturePlot(Il15, reduction = "umap", features = names(markers)) & scale_color_viridis_c(option = "H")
ggsave(file="Progenitor_Signature_sig_Liver_cirhossis_tcellsWeek0.svg", plot=p, width=5.5, height=4.5)

my_comparisons <- list(c("8","0"),c("8","1"),c("8","3"),c("8","4"),c("8","5"))

      
#Plot
p3<-Il15@meta.data %>%
  ggplot(aes(
      x = RNA_snn_res.0.4,
      y = Progenitor_Signature,
      fill = RNA_snn_res.0.4)) +
  geom_violin() +
  geom_boxplot(width=0.1) + 
  theme_bw() +
  scale_x_discrete() + scale_fill_manual(values=c("#8dd3c7","#ffecb3","#bebada","#fb8072","#80b1d3","#fdb462","#b3de69","#fccde5","#d9d9d9","#bc80bd","#ccebc5")) +
   geom_signif(comparisons = my_comparisons,map_signif_level = function(p) sprintf("*p = %.2g", p),step_increase = 0.07) +
  xlab('Liver Cirhossis Tcells single cell RNA-seq clusters Week0') + 
  theme_bw()+theme_bw()+theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank(),
                              text = element_text(size=14,colour = "black"),
                              axis.line = element_line(colour = "black"),
                              panel.border = element_blank(),legend.position = 'none')
ggsave(file="Progenitor_Signature_integrateddatasets_Violinplot_stats_Tcells_week0.svg", plot=p3, width=6.5, height=5.5)
