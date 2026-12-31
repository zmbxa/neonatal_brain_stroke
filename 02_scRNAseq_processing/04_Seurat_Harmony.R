rm(list = ls());gc()
library(ggpubr)
library(tidyverse)
library(patchwork)
dir.create("analysis/QC", recursive = TRUE, showWarnings = FALSE)
setwd("analysis")

library(Seurat)
library(harmony)

### read from SoupX results
samples = read.delim("../02_scRNAseq_processing/samples.tsv")$sample
paths = file.path("../data/raw_data_all/results", samples, "outs/strained_Counts.RData")
so_list = mapply(samples, paths,
                 FUN=function(name,path){
                   print(name)
                   load(path)
                   return(CreateSeuratObject(sc_out,project = name, min.cells = 3, min.features = 200))
                 },SIMPLIFY = F)

mouse = merge(so_list[[1]], so_list[-1], add.cell.ids = names(so_list))

mouse[["RNA"]] <- JoinLayers(mouse[["RNA"]])

mouse$sample = mouse$orig.ident
mouse$age = factor(gsub("_.*","",mouse$orig.ident),levels = "P6")
mouse$time = factor(str_extract(mouse$orig.ident,"[0-9]+h"),levels = c("0h","2h","6h","24h"))
mouse$group = str_extract(mouse$orig.ident,"P.+h")
mouse$time_age = factor(paste0(mouse$time,"_",mouse$age),levels = paste0(c("0h","2h","6h","24h"),"_P6"))

##### -- basic QC metrics
VlnPlot(mouse,group.by = "age",features = "nFeature_RNA",raster = F,pt.size = 0)
VlnPlot(mouse,group.by = "sample",features = "nFeature_RNA",raster = F,pt.size = 0)

mouse$percent_mt = PercentageFeatureSet(mouse,"^mt-")
mouse[["percent_ribo"]]<-PercentageFeatureSet(mouse, "^Rp[sl]")
mouse[["percent_hb"]]<-PercentageFeatureSet(mouse, "^Hb[^(p)]-")

### feature scatter
ggarrange(FeatureScatter(mouse,feature1 = "nCount_RNA",feature2 = "percent_mt",group.by = c("age","time")),
          FeatureScatter(mouse,feature1 = "nCount_RNA",feature2 = "nFeature_RNA",group.by = c("age","time")),ncol = 1,nrow = 2)

VlnPlot(mouse,group.by = "group",features = "nFeature_RNA",raster = F,pt.size = 0)

VlnPlot(mouse, group.by = "sample",ncol = 3, pt.size = 0,
        features = c("nFeature_RNA", "nCount_RNA", "percent_mt", "percent_ribo", "percent_hb"))

##### -- filter
mouse = subset(mouse,subset = nFeature_RNA < 6000 & nFeature_RNA > 500)

##### -- Harmony to integrate
DefaultAssay(mouse)="RNA"

mouse = NormalizeData(object = mouse)
mouse = FindVariableFeatures(mouse,selection.method = "vst",nfeatures = 2000,assay = "RNA")
LabelPoints(VariableFeaturePlot(mouse),points = head(VariableFeatures(mouse),10),repel = F,xnudge = 0, ynudge = 0)
mouse = ScaleData(mouse,features = rownames(mouse))
mouse = RunPCA(mouse,features = VariableFeatures(mouse))

mouse <- RunHarmony(mouse, group.by.vars = "sample")

ElbowPlot(mouse,ndims = 50)

mouse <- FindNeighbors(mouse,dims = 1:34,reduction = "harmony")
mouse <- FindClusters(mouse, resolution = 0.4)
mouse = RunUMAP(mouse,assay = "PCA",reduction = "harmony",dims = 1:45)
mouse = RunUMAP(mouse,assay = "PCA",reduction = "harmony",dims = 1:40, min.dist = 0.15, reduction.name = "adjusted_umap")

ggarrange(DimPlot(mouse, label = T)+ggtitle("Harmony integrated"),
          DimPlot(mouse, label = T, reduction = "adjusted_umap")+ggtitle("Refined UMAP"))

mouse = RunUMAP(mouse,assay = "PCA",dims = 1:45,reduction.name = "pca_umap")

DimPlot(mouse,group.by=c("age","time","group","sample"),ncol = 2)

ggarrange(DimPlot(mouse,group.by="group",reduction="pca_umap", label = T)+ggtitle("Before Harmony"),
          DimPlot(mouse,group.by="group", label = T, reduction = "adjusted_umap")+ggtitle("After Harmony"))

##### -- check batches
batch_meta = as.data.frame(table(age=mouse$age,time=mouse$time)) %>% arrange(age)
batch_meta$batch = c("B4","B1","B3","B2")
rownames(batch_meta) = paste0(batch_meta$age,"_",batch_meta$time)

mouse$batch = batch_meta[mouse$group,"batch"]

ggarrange(DimPlot(mouse,group.by = c("batch"),label = T, reduction = "pca_umap")+ggtitle("before Harmony"),
          DimPlot(mouse,group.by="batch", label = T, reduction = "adjusted_umap")+ggtitle("after Harmony"))


##### --- Add scrublet score and definition

scrublet_res = Reduce(bind_rows,sapply(list.files("QC/scrublet/",pattern = "^P6_(0|2|6|24)h_s[12]_doublet[.]csv$",full.names = T),FUN = function(file){
  read.csv(file) 
},simplify = F))
scrublet_res = scrublet_res %>% mutate(cell_bc = paste0(sample,"_",barcode)) 

rownames(scrublet_res) = scrublet_res$cell_bc
mouse$scrublet_dbscore = scrublet_res[colnames(mouse),"doublet_scores"]
mouse$scrublet_doublets = scrublet_res[colnames(mouse),"predicted_doublets"]

ggarrange(FeaturePlot(mouse, "scrublet_dbscore", order = T, raster = F, reduction = "adjusted_umap"),
          DimPlot(mouse, group.by = "scrublet_doublets", order = T, reduction = "adjusted_umap", 
                  cells.highlight = colnames(subset(mouse,scrublet_doublets == "True")), raster = F)+
            ggtitle("Scrublet defined Doublets"))

save(mouse, batch_meta,file = "QC/after_Harmony_clu.RData")
