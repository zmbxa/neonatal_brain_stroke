library(Seurat)
library(ggpubr)
setwd("analysis")
load("annotation/after_anno.RData")

### Endo subclustering
Endo = subset(mouse, cell_anno %in% c("Endo", "Endo_1"))
DefaultAssay(Endo)="RNA"

Endo = NormalizeData(object = Endo)
Endo = FindVariableFeatures(Endo,selection.method = "vst",nfeatures = 2000,assay = "RNA")

Endo = ScaleData(Endo,features = rownames(Endo))
Endo = RunPCA(Endo,features = VariableFeatures(Endo))

ElbowPlot(Endo,ndims = 50)

Endo <- FindNeighbors(Endo,dims = 1:34)
Endo = RunUMAP(Endo,assay = "PCA",dims = 1:45, reduction = "harmony")

Endo <- FindNeighbors(Endo,dims = 1:34,reduction = "harmony")
Endo <- FindClusters(Endo, resolution = 0.4)
Endo <- FindClusters(Endo, resolution = 0.2)

ggarrange(DimPlot(Endo, label = T)+ggtitle("Endothelial subcluster"),
          DimPlot(Endo, label = T, group.by = c("cell_anno", "time_age")), widths = c(1,2))


#####  Endo & Mural subclustering
EC.Mural = subset(mouse, cell_anno %in% c("Endo", "Endo_1","Mural"))
DefaultAssay(EC.Mural)="RNA"

EC.Mural = NormalizeData(object = EC.Mural)
EC.Mural = FindVariableFeatures(EC.Mural,selection.method = "vst",nfeatures = 2000,assay = "RNA")

EC.Mural = ScaleData(EC.Mural,features = rownames(EC.Mural))
EC.Mural = RunPCA(EC.Mural,features = VariableFeatures(EC.Mural))

ElbowPlot(EC.Mural,ndims = 50)

EC.Mural <- FindNeighbors(EC.Mural,dims = 1:34)
EC.Mural = RunUMAP(EC.Mural,assay = "PCA",dims = 1:45, reduction = "harmony")

EC.Mural <- FindNeighbors(EC.Mural,dims = 1:34,reduction = "harmony")
EC.Mural <- FindClusters(EC.Mural, resolution = 0.4)
EC.Mural <- FindClusters(EC.Mural, resolution = 0.2)

ggarrange(DimPlot(EC.Mural, label = T)+ggtitle("EC.Muralthelial subcluster"),
          DimPlot(EC.Mural, label = T, group.by = c("cell_anno", "time_age")), widths = c(1,2))
