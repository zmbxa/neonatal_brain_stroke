# Optional sections from the bulk analysis. Run after Fig. 4b in the same R session.
library(patchwork)
library(ggsci)
library(org.Mm.eg.db)
library(dplyr)
#### --- PCA ---
edgeR_PCA(counts, group = meta_bulk$group, batch = meta_bulk$age)+scale_color_aaas()+theme_bw()+ggtitle("PCA plot of cortex SIMPLE bulk RNAseq")


#### P6 Ipsi vs. Contra, adjusted batch
edgeR_PCA(counts[, filter(meta_bulk, age == "P6")$sample], group = filter(meta_bulk, age == "P6")$group, batch = as.character(filter(meta_bulk, age == "P6")$batch))+
  theme_bw()+scale_color_aaas()+ggtitle("P6, SIMPLE cortex bulk RNAseq")+labs(color = "group", shape = "batch")+
  edgeR_PCA(counts[, filter(meta_bulk, age == "P6")$sample], group = filter(meta_bulk, age == "P6")$group, batch = as.character(filter(meta_bulk, age == "P6")$batch), batch_rm = T)+
  theme_bw()+scale_color_aaas()+ggtitle("Adjusted batch","P6, SIMPLE cortex bulk RNAseq")+labs(color = "group", shape = "batch")

edgeR_PCA(counts[, filter(meta_bulk, age == "P6", rep %in% 1:3)$sample], group = filter(meta_bulk, age == "P6", rep %in% 1:3)$group)+
  theme_bw()+scale_color_aaas()+ggtitle("P6 1st batch, SIMPLE cortex bulk RNAseq")+labs(color = "group")

### hemoglobin/Ribosomal CPM 
data.frame(cpm_hb = data.frame(cpm(counts), SYMBOL = rownames(counts)) %>% filter(grepl("^Hb[absq]", SYMBOL)) %>% select(-SYMBOL) %>% colSums()) %>% mutate(sample = rownames(.)) %>% 
  ggplot(aes(x=sample, y=cpm_hb))+geom_col()+ggtitle("Hemoglobin genes expression (blood contamination?)")+ylab("total hemoglobin CPM")
data.frame(cpm_ribo = data.frame(cpm(counts), SYMBOL = rownames(counts)) %>% filter(grepl("^Rp[sfpl]", SYMBOL)) %>% select(-SYMBOL) %>% colSums()) %>% mutate(sample = rownames(.)) %>% 
  ggplot(aes(x=sample, y=cpm_ribo))+geom_col()

out_P6_adj = get_EdgeR_DEout(counts[, filter(meta_bulk, age == "P6")$sample], group = (filter(meta_bulk, age == "P6")$group == "Ipsi")+1, 
                             batch = filter(meta_bulk, age == "P6")$batch, batch_rm = T)
out_P6_adj = out_P6_adj %>% mutate(status = ifelse(change == "Stable", change, paste(change, TE)))
plot_volcano(out_P6_adj, label_c = "gene_name", title = "DE genes of P6 Ipsi/Contra",subtitle = "bulk RNAseq")

### per batch
out_P6_batch1 = get_EdgeR_DEout(counts[, filter(meta_bulk, age == "P6",batch==1)$sample], group = (filter(meta_bulk, age == "P6",batch==1)$group == "Ipsi")+1) %>% 
    mutate(status = ifelse(change == "Stable", change, paste(change, TE)))
plot_volcano(out_P6_batch1, label_c = "gene_name", title = "DE genes of P6 Ipsi/Contra",subtitle = "bulk RNAseq 1st batch")

out_P6_batch1_3v1 = get_EdgeR_DEout(counts[, filter(meta_bulk, age == "P6",batch==1)$sample[-1:-2]], group = (filter(meta_bulk, age == "P6",batch==1)$group[-1:-2] == "Ipsi")+1) %>% 
  mutate(status = ifelse(change == "Stable", change, paste(change, TE)))
plot_volcano(out_P6_batch1_3v1, label_c = "gene_name", title = "DE genes of P6 Ipsi/Contra",subtitle = "bulk RNAseq 1st batch")

out_P6_batch3 = get_EdgeR_DEout(counts[, filter(meta_bulk, age == "P6",batch==3)$sample], group = (filter(meta_bulk, age == "P6",batch==3)$group == "Ipsi")+1) %>% 
  mutate(status = ifelse(change == "Stable", change, paste(change, TE)))
plot_volcano(out_P6_batch3, label_c = "gene_name", title = "DE genes of P6 Ipsi/Contra",subtitle = "bulk RNAseq 3rd batch")

out_P6_batch1_3v2 = get_EdgeR_DEout(counts[, filter(meta_bulk, age == "P6", batch==1)$sample[-3]], group = (filter(meta_bulk, age == "P6",batch==1)$group[-3] == "Ipsi")+1) %>% 
  mutate(status = ifelse(change == "Stable", change, paste(change, TE)))
plot_volcano(out_P6_batch1_3v2, label_c = "gene_name", title = "DE genes of P6 Ipsi[1-3] / Contra[1-2]",subtitle = "bulk RNAseq")


### P6, batch adj
ranks <- deframe(out_P6_adj %>% arrange(desc(logFC)) %>% dplyr::select(gene_name, logFC))
GSEA_out_P6adj <- fgsea(pathways = pathways, stats = ranks) %>% arrange(padj)
GSEA_out_P6adj$Count = unlist(lapply(GSEA_out_P6adj$leadingEdge, length))

GSEA_out_P6adj %>% mutate( pathway = gsub("_"," ", pathway)) %>% filter(grepl("Inflam|Chemo|NF-k|T|B", pathway, ignore.case = T))


# ranks <- deframe(out_P6_batch1 %>% arrange(desc(logFC)) %>% dplyr::select(gene_name, logFC))
# GSEA_out_P6batch1 <- fgsea(pathways = pathways, stats = ranks) %>% arrange(padj)
# GSEA_out_P6batch1$Count = unlist(lapply(GSEA_out_P6batch1$leadingEdge, length))

ranks <- deframe(out_P6_batch1_3v2 %>% arrange(desc(logFC)) %>% dplyr::select(gene_name, logFC))
GSEA_out_P6_batch1_3v2 <- fgsea(pathways = pathways, stats = ranks) %>% arrange(padj)
GSEA_out_P6_batch1_3v2$Count = unlist(lapply(GSEA_out_P6_batch1_3v2$leadingEdge, length))


## enrichGO
library(clusterProfiler)

enGO_P6all=list()
enGO_P6all = sapply(c("Up"), function(dir){
  print(dir)
  GO_res = enrichGO(gene = head(filter(out_P6_all, change == dir, TE == "gene")$gene_name, 1000),keyType = "SYMBOL", OrgDb = org.Mm.eg.db, ont = "BP",pAdjustMethod = "fdr")
  GO_res@result$FoldEnrichment = apply(GO_res@result, 1, function(x){
    eval(parse(text = x["GeneRatio"]))/eval(parse(text = x["BgRatio"]))})
  GO_res@result$direction = dir
  return(GO_res@result)
}, simplify = F)
enGO_P6all$Up %>% filter(grepl("Immune|response|Nf-k|chemo|inflam", Description, ignore.case = T)) %>% head(40) %>% 
  mutate(Description = factor(Description, levels = rev(Description))) %>% 
  ggplot(aes(x=FoldEnrichment, y=Description, fill = p.adjust))+geom_col()+scale_fill_distiller(palette = "Reds")+
  ggtitle("P6 Ipsi/Contra, Top Up-immune related pathways", "top 1k DEGs")+theme_bw()+theme(axis.title.y = element_blank())
# 
# enGO_P6all$Up %>% filter(grepl("Immune|inflam|Nf-k", Description, ignore.case = T)) %>% head(20) %>% 
#   mutate(Description = factor(Description, levels = rev(Description))) %>% 
#   ggplot(aes(x=FoldEnrichment, y=Description, fill = p.adjust))+geom_col()+scale_fill_distiller(palette = "Reds")+
#   ggtitle("P6 Ipsi/Contra, Top Up-immune related pathways", "top 1k DEGs, ** no significancy **")+theme_bw()+theme(axis.title.y = element_blank())
# 
# fwrite(out_P6_adj, file = "DEgenes_P6_adjustedBatch_IpsiVScontra_bulkRNAseq.csv", row.names = F)
# fwrite(enGO_P6all[["Up"]], file = "GO_enrichment_P6_Up_IpsiVScontra_bulkRNAseq.csv", row.names = F)
# fwrite(enGO_P6all[["Down"]], file = "GO_enrichment_P6_Down_IpsiVScontra_bulkRNAseq.csv", row.names = F)

enGO_P6all_allDEG = sapply(c("Up"), function(dir){
  print(dir)
  GO_res = enrichGO(gene = filter(out_P6_all, change == dir, TE == "gene")$gene_name, keyType = "SYMBOL", OrgDb = org.Mm.eg.db, ont = "BP",pAdjustMethod = "fdr")
  GO_res@result$FoldEnrichment = apply(GO_res@result, 1, function(x){
    eval(parse(text = x["GeneRatio"]))/eval(parse(text = x["BgRatio"]))})
  GO_res@result$direction = dir
  return(GO_res@result)
}, simplify = F)

enGO_P6all_allDEG$Up %>% filter(grepl("Immune|inflam|Nf-k", Description, ignore.case = T)) %>% head(30) %>% 
  mutate(Description = factor(Description, levels = rev(Description))) %>% 
  ggplot(aes(x=FoldEnrichment, y=Description, fill = p.adjust))+geom_col()+scale_fill_distiller(palette = "Reds")+
  ggtitle("P6 Ipsi/Contra, Top Up-immune related pathways", "all DEGs, *: signif")+theme_bw()+theme(axis.title.y = element_blank())# +
  enGO_P6all_allDEG$Down %>% filter(grepl("Immune|inflam|Nf-k", Description, ignore.case = T)) %>% head(30) %>% 
  mutate(Description = factor(Description, levels = rev(Description))) %>% 
  ggplot(aes(x=FoldEnrichment, y=Description, fill = p.adjust))+geom_col()+scale_fill_distiller(palette = "Blues")+
  geom_text(data=filter(head(enGO_P6all_allDEG$Down %>% filter(grepl("Immune|inflam|Nf-k", Description, ignore.case = T)), 30), p.adjust<0.05),
            aes(x=0,label="*"), vjust = .8, size=7,)+scale_y_discrete(labels=function(x) str_wrap(x, width=80))+
  ggtitle("P6 Ipsi/Contra, Top Down-immune related pathways", "all DEGs, *: signif")+theme_bw()+theme(axis.title.y = element_blank())


### P6 batch adjusted
enGO_P6adj = sapply(c("Up", "Down"), function(dir){
  print(dir)
  GO_res = enrichGO(gene = head(filter(out_P6_adj, change == dir, TE == "gene")$gene_name, 1000),keyType = "SYMBOL", OrgDb = org.Mm.eg.db, ont = "BP",pAdjustMethod = "fdr")
  GO_res@result$FoldEnrichment = apply(GO_res@result, 1, function(x){
    eval(parse(text = x["GeneRatio"]))/eval(parse(text = x["BgRatio"]))})
  GO_res@result$direction = dir
  return(GO_res@result)
}, simplify = F)
enGO_P6adj$Up %>% filter(p.adjust < 0.05, grepl("Immune|response|Nf-k|chemo|inflam", Description, ignore.case = T)) %>% head(40) %>% 
  mutate(Description = factor(Description, levels = rev(Description))) %>% 
  ggplot(aes(x=FoldEnrichment, y=Description, fill = p.adjust))+geom_col()+scale_fill_distiller(palette = "Reds")+
  ggtitle("P6 Ipsi/Contra, Top Up-immune related pathways", "top 1k DEGs")+theme_bw()+theme(axis.title.y = element_blank())

enGO_P6adj$Up %>% filter(grepl("Immune|inflam|Nf-k", Description, ignore.case = T)) %>% head(20) %>% 
  mutate(Description = factor(Description, levels = rev(Description))) %>% 
  ggplot(aes(x=FoldEnrichment, y=Description, fill = p.adjust))+geom_col()+scale_fill_distiller(palette = "Reds")+
  ggtitle("P6 Ipsi/Contra, Top Up-immune related pathways", "top 1k DEGs, ** no significancy **")+theme_bw()+theme(axis.title.y = element_blank())

fwrite(out_P6_adj, file = "DEgenes_P6_adjustedBatch_IpsiVScontra_bulkRNAseq.csv", row.names = F)
fwrite(enGO_P6adj[["Up"]], file = "GO_enrichment_P6_Up_IpsiVScontra_bulkRNAseq.csv", row.names = F)
fwrite(enGO_P6adj[["Down"]], file = "GO_enrichment_P6_Down_IpsiVScontra_bulkRNAseq.csv", row.names = F)

enGO_P6adj_allDEG = sapply(c("Up", "Down"), function(dir){
  print(dir)
  GO_res = enrichGO(gene = filter(out_P6_adj, change == dir, TE == "gene")$gene_name, keyType = "SYMBOL", OrgDb = org.Mm.eg.db, ont = "BP",pAdjustMethod = "fdr")
  GO_res@result$FoldEnrichment = apply(GO_res@result, 1, function(x){
    eval(parse(text = x["GeneRatio"]))/eval(parse(text = x["BgRatio"]))})
  GO_res@result$direction = dir
  return(GO_res@result)
}, simplify = F)

enGO_P6adj_allDEG$Up %>% filter(grepl("Immune|inflam|Nf-k", Description, ignore.case = T)) %>% head(30) %>% 
  mutate(Description = factor(Description, levels = rev(Description))) %>% 
  ggplot(aes(x=FoldEnrichment, y=Description, fill = p.adjust))+geom_col()+scale_fill_distiller(palette = "Reds")+
  ggtitle("P6 Ipsi/Contra, Top Up-immune related pathways", "all DEGs, *: signif")+theme_bw()+theme(axis.title.y = element_blank())+
  enGO_P6adj_allDEG$Down %>% filter(grepl("Immune|inflam|Nf-k", Description, ignore.case = T)) %>% head(30) %>% 
  mutate(Description = factor(Description, levels = rev(Description))) %>% 
  ggplot(aes(x=FoldEnrichment, y=Description, fill = p.adjust))+geom_col()+scale_fill_distiller(palette = "Blues")+
  geom_text(data=filter(head(enGO_P6adj_allDEG$Down %>% filter(grepl("Immune|inflam|Nf-k", Description, ignore.case = T)), 30), p.adjust<0.05),
            aes(x=0,label="*"), vjust = .8, size=7,)+scale_y_discrete(labels=function(x) str_wrap(x, width=80))+
  ggtitle("P6 Ipsi/Contra, Top Down-immune related pathways", "all DEGs, *: signif")+theme_bw()+theme(axis.title.y = element_blank())


# enGO_P6batch1 = sapply(c("Up", "Down"), function(dir){
#   print(dir)
#   GO_res = enrichGO(gene = head(filter(out_P6_batch1, change == dir, TE == "gene")$gene_name, 1000),keyType = "SYMBOL", OrgDb = org.Mm.eg.db, ont = "BP",pAdjustMethod = "fdr")
#   GO_res@result$FoldEnrichment = apply(GO_res@result, 1, function(x){
#     eval(parse(text = x["GeneRatio"]))/eval(parse(text = x["BgRatio"]))})
#   GO_res@result$direction = dir
#   return(GO_res@result)
# }, simplify = F)
# enGO_P6batch1$Up %>% filter(p.adjust < 0.05, grepl("Immune|response|Nf-k", Description, ignore.case = T)) %>% head(40) %>% 
#   mutate(Description = factor(Description, levels = rev(Description))) %>% 
#   ggplot(aes(x=FoldEnrichment, y=Description, fill = p.adjust))+geom_col()+scale_fill_distiller(palette = "Reds")+
#   ggtitle("P6 Ipsi/Contra, Top Up-immune related pathways", "top 1k DEGs")+theme_bw()+theme(axis.title.y = element_blank())

enGO_P6batch1_3v2 = sapply(c("Up", "Down"), function(dir){
  print(dir)
  GO_res = enrichGO(gene = head(filter(out_P6_batch1_3v2, change == dir, TE == "gene")$gene_name, 1000),keyType = "SYMBOL", OrgDb = org.Mm.eg.db, ont = "BP",pAdjustMethod = "fdr")
  GO_res@result$FoldEnrichment = apply(GO_res@result, 1, function(x){
    eval(parse(text = x["GeneRatio"]))/eval(parse(text = x["BgRatio"]))})
  GO_res@result$direction = dir
  return(GO_res@result)
}, simplify = F)
enGO_P6batch1_3v2$Up %>% filter(p.adjust < 0.05, grepl("Immune|response|Nf-k", Description, ignore.case = T)) %>% head(40) %>% 
  mutate(Description = factor(Description, levels = rev(Description))) %>% 
  ggplot(aes(x=FoldEnrichment, y=Description, fill = p.adjust))+geom_col()+scale_fill_distiller(palette = "Reds")+
  ggtitle("P6 Ipsi/Contra, Top Up-immune related pathways", "top 1k DEGs")+theme_bw()+theme(axis.title.y = element_blank())




##### ----- Immune gene expression -----
# out_P6_adj %>% filter(gene_name %in% c("Cxcl2","Cxcl1","Ccl1")) %>% dplyr::select(gene_name, starts_with("P6")) %>% 
#   pivot_longer(-gene_name, names_to = "sample", values_to = "CPM") %>% mutate(group = ifelse(grepl("Ipsi",sample), "Ipsi","Contra")) %>% 
#   group_by(gene_name, group) %>% summarize(CPM_mean = mean(CPM), max = max(CPM), min = min(CPM)) %>% 
#   ggplot(aes(x=gene_name, y=CPM_mean, fill = factor(group, levels = c("Contra","Ipsi")))) + ggtitle("Immune-gene expression, P6 SIMPLE/Contra")+
#   geom_bar(stat = "identity",position = position_dodge(width = 0.9), width = 0.8) + labs(fill = "Group")+
#   geom_errorbar(aes(ymin = min, ymax = max),position = position_dodge(width = 0.9), width = 0.2) + labs(fill = "Group")+
#   geom_point(data = out_P6_adj %>% filter(gene_name %in% c("Cxcl2","Cxcl1","Ccl1")) %>% dplyr::select(gene_name, starts_with("P6")) %>% 
#                pivot_longer(-gene_name, names_to = "sample", values_to = "CPM") %>% mutate(group = ifelse(grepl("Ipsi",sample), "Ipsi","Contra")),
#              aes(y=CPM),stat = "identity",position = position_dodge(width = 0.9), size = 0.4) + theme_bw() +
#   # geom_boxplot(data = data_topPlot, aes(y=CPM),position = position_dodge(width = 0.9), alpha = 0.5)+
#   scale_fill_aaas()+theme(axis.title.x = element_blank(), axis.text.x = element_text(angle = 35, hjust = 0.8,vjust = 1))
# 

save.image("DE_analysis.RData")
