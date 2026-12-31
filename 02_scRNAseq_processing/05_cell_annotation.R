library(patchwork)
library(Seurat)
library(ggplot2)
dir.create("analysis/annotation", recursive = TRUE, showWarnings = FALSE)
setwd("analysis")
load("QC/after_Harmony_clu.RData")

mouse <- FindClusters(mouse, resolution = c(0.6,0.8))

DimPlot(mouse,group.by = c("RNA_snn_res.0.4","RNA_snn_res.0.6","RNA_snn_res.0.8"),label=T)
Idents(mouse) = mouse$RNA_snn_res.0.6

VlnPlot(mouse,features = c("Aldoc","Cd79a","Cldn5","Foxj1","Hbb-bt","Dcn",
                           "Mrc1","Trem2","Lyz2","Mylk","Pdgfrb",
                           "Sox11","Meg3","S100a9","Cldn11","Pdgfra","Ppbp","Cd3d"),
        stack = T,flip = T,pt.size = 0,fill.by = "ident")

# Use the curated annotation for each sample-prefixed cell barcode.
cell_types <- read.delim("../02_scRNAseq_processing/P6_cell_types.tsv")
mouse$cell_anno <- cell_types$cell_type[match(colnames(mouse), cell_types$cell_id)]
stopifnot(!anyNA(mouse$cell_anno))

DimPlot(mouse, group.by = "cell_anno", label = T, reduction = "adjusted_umap")+scale_color_manual(values = paletteer::paletteer_d("khroma::soil")[-4])+
VlnPlot(mouse,features = c("Aldoc","Cd79a","Cldn5","Foxj1","Hbb-bt","Dcn",
                           "Mrc1","Trem2","Lyz2","Mylk","Pdgfrb",
                           "Sox11","Meg3","S100a9","Cldn11","Pdgfra","Ppbp","Cd3d"),
        stack = T,flip = T,pt.size = 0,fill.by = "ident", group.by = "cell_anno")+
  scale_fill_manual(values = paletteer::paletteer_d("khroma::soil")[-4])




mouse = RunUMAP(mouse,assay = "PCA",reduction = "harmony",dims = 1:40, min.dist = 0.15, reduction.name = "adjusted_umap")


save.image("annotation/after_anno.RData")
