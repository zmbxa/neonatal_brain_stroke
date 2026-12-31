
### Perform SoupX per sample
library(Seurat)
library(SoupX)
library(dplyr)
library(tidyr)

# sample = "P6_0h_s1"
#### get sample from command line
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Usage: Rscript 02_SoupX.R <sample>")
}


sample <- args[1]
print(sample)

### get reduction for each sample
counts_c = Read10X(data.dir = paste0("data/raw_data_all/results/",sample,"/outs/filter_matrix/"),gene.column = 2)
counts_d = Read10X(data.dir = paste0("data/raw_data_all/results/",sample,"/outs/raw_matrix/"),gene.column = 2)

mouse = CreateSeuratObject(counts_c, project = sample, min.cells = 0, min.features = 0)

DefaultAssay(mouse)="RNA"

mouse = NormalizeData(object = mouse)
mouse = FindVariableFeatures(mouse,selection.method = "vst",nfeatures = 2000,assay = "RNA")

mouse = ScaleData(mouse,features = rownames(mouse))
mouse = RunPCA(mouse,features = VariableFeatures(mouse))

# ElbowPlot(mouse,ndims = 50)

mouse <- FindNeighbors(mouse,dims = 1:34)
mouse <- FindClusters(mouse, resolution = 0.4)
mouse = RunUMAP(mouse,assay = "PCA",dims = 1:45)

meta = mouse@meta.data %>% mutate(barcode = rownames(.))

meta = bind_cols(meta,Embeddings(mouse,"umap"))

### SoupX
sc = SoupChannel(toc = counts_c, tod = counts_d)

sc = setDR(sc, meta[colnames(sc$toc), c("umap_1", "umap_2")])
sc <- setClusters(sc, setNames(meta$RNA_snn_res.0.4,meta$barcode))


meta = cbind(meta,Embeddings(mouse,"umap"))


sc_auto = autoEstCont(sc)


# sc = setContaminationFraction(sc, 0.2)
sc_out = adjustCounts(sc_auto)

save(sc_out, file = paste0("data/raw_data_all/results/",sample,"/outs/strained_Counts.RData"))
