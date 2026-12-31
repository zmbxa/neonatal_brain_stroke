library(data.table)
### enrichment by fgsea
setwd("analysis")
load("DE_analysis/DE_pseudoBulk.RData")

library(fgsea)
library(org.Mm.eg.db)
library(msigdbr)
library(tidyverse)
library(tidyr)
library(dplyr)

key_cellTypes = c("Endo","Endo.1","Mgc","Fibro","Mural","Mgc.Inflam","Mgc.mitotic")

# msigdb of GO BP
msigdb = msigdbr(species = "Mus musculus",collection = "C5",subcollection = "GO:BP")
pathways = sapply(unique(msigdb$gs_name), function(pathway_name){
  as.character(filter(msigdb,gs_name==pathway_name)$"gene_symbol")
})

timeDiff_GSEA = sapply(names(timeDiff_edgeR), function(t){
  age = gsub("_.*","",t);  comp = gsub(".*_","",t)
  mtx=timeDiff_edgeR[[t]]
  sapply(unique(mtx$cell_type), function(ct){
    print(paste(t,ct))
    ranks <- deframe(filter(mtx,cell_type == ct) %>% 
                       arrange(desc(logFC)) %>% dplyr::select(gene_name, logFC))
    
    GSEA_out <- fgsea(pathways = pathways, stats = ranks) %>% arrange(padj)
    GSEA_out$Count = unlist(lapply(GSEA_out$leadingEdge, length))
    return(list(GSEA_out = GSEA_out,ranks = ranks))
  },simplify = F)
},simplify = F)

timeDiff_GSEA_key = sapply(timeDiff_GSEA, function(diff){
  return(diff[key_cellTypes])
}, simplify = F)


### 
save(timeDiff_GSEA_key,file = "DE_analysis/GSEA_res_keyCellTypes.RData")

save.image("DE_analysis/pb_GSEA.RData")
save(timeDiff_GSEA,file = "DE_analysis/GSEA_res.RData")

#### --- table writing
dir.create("DE_analysis/GO_enrichment_tables/time_diff_GSEA/", recursive = TRUE)

# time GSEA
sapply("P6_2hV0h", function(comp){
  sapply(c("Endo","Endo.1", "Mgc","Fibro","Mural"), function(cl){
    print(paste0(comp,"_",cl))
    fwrite(filter(timeDiff_GSEA_key[[comp]][[cl]][["GSEA_out"]], padj < 0.05) , #row.names = F, quote = T, 
           file = paste0("DE_analysis/GO_enrichment_tables/time_diff_GSEA/",comp,"_",cl,"_GSEAres.csv"))
  })
})
