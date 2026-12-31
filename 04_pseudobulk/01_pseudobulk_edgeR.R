library(Seurat)
library(edgeR)
library(tidyverse)
source("00_functions/functions.R")
dir.create("analysis/DE_analysis", recursive = TRUE, showWarnings = FALSE)
setwd("analysis")
load("annotation/after_anno.RData")

# pb matrix
mtx = AggregateExpression(mouse,group.by = c("sample","cell_anno"))
counts = as.data.frame(mtx)


meta = data.frame(limma::strsplit2(gsub("RNA.","",colnames(counts)),split = "_")) %>% setNames(c("sample","cell_type")) %>% 
  tidyr::separate(sample, into = c("age","time","rep"),sep = "\\.",remove=F)
edgeR_PCA(counts,group = meta$cell_type,batch = meta$time,label = F)+ggtitle("pseudobulk PCA")

edgeR_PCA(setNames(dplyr::select(counts,ends_with("Endo")),gsub("RNA.","",colnames(dplyr::select(counts,ends_with("Endo"))))),
          group = filter(meta,cell_type == "Endo")$time,batch = filter(meta,cell_type == "Endo")$age)
edgeR_PCA(setNames(dplyr::select(counts,ends_with("Endo")),gsub("RNA.","",colnames(dplyr::select(counts,ends_with("Endo"))))),
          group = filter(left_join(meta,batch_meta),cell_type == "Endo")$batch,batch = filter(meta,cell_type == "Endo")$age)


### DE between timepoints within age
times = c("0h","2h","6h","24h")

timeDiff_edgeR = list()
for (x in 1:4) {
  for (x2 in (x+1):4) {
    y=times[x];  y2=times[x2]
    if(x2>4 || x2==x)
      next
    comp = paste0(y2,"V",y)
    print(comp)
    
    ### P6
    out = Reduce(bind_rows,sapply(unique(meta$cell_type), function(cellType){
      tmp_counts = counts %>% select(contains("P6") & ends_with(cellType,ignore.case = F) & (contains(y) | contains(y2)))
      if(cellType != "Doublet" & ncol(tmp_counts) == 4){
        print(paste0("P6 - ",cellType," : ",comp))
        tmp_out = get_EdgeR_DEout(tmp_counts,group = c(grepl(y2,colnames(tmp_counts))+1)) %>% mutate(cell_type = cellType)
        colnames(tmp_out) = gsub(paste0("_",cellType),"",colnames(tmp_out))
        return(tmp_out)
      }
    },simplify = F))
    
    out$comp = paste0("P6_",comp)
    timeDiff_edgeR[[paste0("P6_",comp)]] = out
    
  }
}
save.image("DE_analysis/DE_pseudoBulk.RData")






### save for each cell_type/condition
dir.create("DE_analysis/DEgene_tables/diff_timepoints/", recursive = T)
sapply(names(timeDiff_edgeR), function(comp){
  out_all = timeDiff_edgeR[[comp]]
  sapply(unique(out_all$cell_type), function(ct){
    print(paste(comp, ct))
    write.csv(filter(out_all, cell_type == ct), row.names = F,
              file = paste0("DE_analysis/DEgene_tables/diff_timepoints/",ct,"_",comp,"_DEgenes.csv"))
  })
})
