######## GSEA GO CC and MF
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
msigdb = msigdbr(species = "Mus musculus",category = "C5")
pathways = sapply(unique(msigdb$gs_name), function(pathway_name){
  as.character(filter(msigdb,gs_name==pathway_name)$"gene_symbol")
})
pathways = pathways[grep("HP",names(pathways), invert = T)] 

####### ------ EC and MGC -----------
ECMGC.timeDiff_GSEA = sapply(names(timeDiff_edgeR), function(t){
  age = gsub("_.*","",t);  comp = gsub(".*_","",t)
  mtx=timeDiff_edgeR[[t]]
  sapply(c("Endo","Mgc"), function(ct){
    print(paste(t,ct))
    ranks <- deframe(filter(mtx,cell_type == ct) %>% 
                       arrange(desc(logFC)) %>% dplyr::select(gene_name, logFC))
    
    GSEA_out <- fgsea(pathways = pathways, stats = ranks) %>% arrange(padj)
    GSEA_out$Count = unlist(lapply(GSEA_out$leadingEdge, length))
    return(list(GSEA_out = GSEA_out,ranks = ranks))
  },simplify = F)
},simplify = F)

######## --- EC --- GSEA barplot --------
sapply(c("CC","MF","BP"), function(cate){
  print(cate)
  
  gsea_df <- ECMGC.timeDiff_GSEA$P6_2hV0h$Endo$GSEA_out %>% filter(grepl(paste0("^GO",cate,"_"), pathway)) %>% 
    mutate(direction = if_else(NES > 0, "Up", "Down"),log_padj = -log10(pmax(padj, .Machine$double.xmin)),
           pathway = gsub("TRNA","tRNA",gsub("Rna|rna", "RNA", str_to_title(gsub("_", " ", gsub("GO.._", "", pathway)))))) %>%
    filter(is.finite(NES), is.finite(log_padj)) %>%
    group_by(direction) %>% slice_head(n = 10) %>% ungroup() %>%
    mutate(direction = factor(direction, levels = c("Up", "Down"))) %>%
    arrange(direction) %>%
    mutate(pathway = factor(pathway, levels = rev(unique(pathway))))
  
  label_gap <- max(abs(gsea_df$NES), na.rm = TRUE) * 0.02
  
  p=ggplot() + geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.4) +
    geom_col(data = filter(gsea_df, direction == "Down"),
             aes(NES, pathway, fill = log_padj), width = 0.8) +
    scale_fill_gradient(low = "#C9D5F5", high = "royalblue", name = "Decreased\n-log10(padj)") +
    ggnewscale::new_scale_fill() +
    geom_col(data = filter(gsea_df, direction == "Up"),
             aes(NES, pathway, fill = log_padj), width = 0.8) +
    scale_fill_gradient(low = "#F4A08C", high = "firebrick", name = "Increased\n-log10(padj)") +
    geom_text(data = filter(gsea_df, direction == "Down"),
              aes(label_gap, pathway, label = pathway),
              hjust = 0, colour = "grey22", size = 4, inherit.aes = FALSE) +
    geom_text(data = filter(gsea_df, direction == "Up"),
              aes(-label_gap, pathway, label = pathway),
              hjust = 1, colour = "grey22", size = 4, inherit.aes = FALSE) +
    labs(title = paste0("GO-", cate," GSEA of P6 2h/0h, Endothelia Cells"), x = "Normalized Enrichment Score (NES)", y = NULL) +
    scale_x_continuous(expand = expansion(mult = c(0.2, 0.2))) +
    coord_cartesian(clip = "off") + theme_minimal(base_size = 14) +
    theme(
      axis.text.y = element_blank(), axis.ticks.y = element_blank(),axis.line.x = element_line(color = 'grey60',size = 1.1),
      panel.grid = element_blank(),plot.margin = margin(5.5, 90, 5.5, 120), plot.title = element_text(hjust = .5))
  
  pdf(paste0("plots/EC_GSEA_GO",cate ,"_TOPbarplot_P62v0.pdf"), height = 6, width = 10)
  print(p)
  dev.off()
  
}, simplify = F)



######## --- MGC --- GSEA barplot --------

sapply(c("CC","MF","BP"), function(cate){
  print(cate)
  
  gsea_df <- ECMGC.timeDiff_GSEA$P6_2hV0h$Mgc$GSEA_out %>% filter(grepl(paste0("^GO",cate,"_"), pathway)) %>% 
    mutate(direction = if_else(NES > 0, "Up", "Down"),log_padj = -log10(pmax(padj, .Machine$double.xmin)),
           pathway = gsub("TRNA","tRNA",gsub("Rna|rna", "RNA", str_to_title(gsub("_", " ", gsub("GO.._", "", pathway)))))) %>%
    filter(is.finite(NES), is.finite(log_padj)) %>%
    group_by(direction) %>% slice_head(n = 10) %>% ungroup() %>%
    mutate(direction = factor(direction, levels = c("Up", "Down"))) %>%
    arrange(direction) %>%
    mutate(pathway = factor(pathway, levels = rev(unique(pathway))))
  
  label_gap <- max(abs(gsea_df$NES), na.rm = TRUE) * 0.02
  
  p=ggplot() + geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.4) +
    geom_col(data = filter(gsea_df, direction == "Down"),
             aes(NES, pathway, fill = log_padj), width = 0.8) +
    scale_fill_gradient(low = "#C9D5F5", high = "royalblue", name = "Decreased\n-log10(padj)") +
    ggnewscale::new_scale_fill() +
    geom_col(data = filter(gsea_df, direction == "Up"),
             aes(NES, pathway, fill = log_padj), width = 0.8) +
    scale_fill_gradient(low = "#F4A08C", high = "firebrick", name = "Increased\n-log10(padj)") +
    geom_text(data = filter(gsea_df, direction == "Down"),
              aes(label_gap, pathway, label = pathway),
              hjust = 0, colour = "grey22", size = 4, inherit.aes = FALSE) +
    geom_text(data = filter(gsea_df, direction == "Up"),
              aes(-label_gap, pathway, label = pathway),
              hjust = 1, colour = "grey22", size = 4, inherit.aes = FALSE) +
    labs(title = paste0("GO-", cate," GSEA of P6 2h/0h, Microglials"), x = "Normalized Enrichment Score (NES)", y = NULL) +
    scale_x_continuous(expand = expansion(mult = c(0.2, 0.2))) +
    coord_cartesian(clip = "off") + theme_minimal(base_size = 14) +
    theme(
      axis.text.y = element_blank(), axis.ticks.y = element_blank(),axis.line.x = element_line(color = 'grey60',size = 1.1),
      panel.grid = element_blank(),plot.margin = margin(5.5, 90, 5.5, 120), plot.title = element_text(hjust = .5))
  
  pdf(paste0("plots/MGC_GSEA_GO",cate ,"_TOPbarplot_P62v0.pdf"), height = 6, width = 10)
  print(p)
  dev.off()
  
}, simplify = F)
