rm(list=ls());gc()
library(data.table)
library(edgeR)
library(tidyverse)
library(msigdbr)
library(fgsea)
source("00_functions/functions.R")
dir.create("analysis_bulk_RNAseq/plots", recursive = TRUE, showWarnings = FALSE)
setwd("analysis_bulk_RNAseq")

meta_bulk = data.frame(sample = sort(unique(gsub("_SIMPLE|_[12].fa.*","",read.delim("../01_bulk_RNAseq/samples.tsv")$name)))) %>% 
  mutate(batch = ifelse(grepl("^P6.*[1-3]$", sample),1,3)) %>% separate(sample, into = c("age","groupNum"), remove = F) %>% 
  mutate(group = str_extract(groupNum, "[A-Za-z]+"),rep = str_extract(groupNum, "[0-9]")) %>% dplyr::select(-groupNum)
write.csv(meta_bulk, file = "../data/bulk_RNAseq/sample_meta.csv",row.names = F, quote = F)

mtx = fread("../data/bulk_RNAseq/te/intergenicTE_locus.counts", skip = 1)
colnames(mtx) = gsub("_SIMPLE","",sub(".*/(.*?)/\\1\\..*", "\\1", colnames(mtx)))


counts = aggregate(. ~ gene_name, data = mtx[,-1:-6], FUN = sum)
rownames(counts) = counts$gene_name

counts = counts[, meta_bulk$sample]

##

out_P6_all = get_EdgeR_DEout(counts[, filter(meta_bulk, age == "P6")$sample], group = (filter(meta_bulk, age == "P6")$group == "Ipsi")+1) %>%
  mutate(status = ifelse(change == "Stable", change, paste(change, TE)))
# plot_volcano(out_P6_all, label_c = "gene_name", title = "DE genes of P6 Ipsi/Contra",subtitle = "bulk RNAseq")
# rm(out_P6_all)
## GSEA
# msigdb of GO BP
msigdb = msigdbr(species = "Mus musculus",category = "C5")
pathways = sapply(unique(msigdb$gs_name), function(pathway_name){
  as.character(filter(msigdb,gs_name==pathway_name)$"gene_symbol")
})

### P6, without adjustment
ranks <- deframe(out_P6_all %>% arrange(desc(logFC)) %>% dplyr::select(gene_name, logFC))
GSEA_out_P6all <- fgsea(pathways = pathways, stats = ranks) %>% arrange(padj)
GSEA_out_P6all$Count = unlist(lapply(GSEA_out_P6all$leadingEdge, length))

GSEA_out_P6all %>% mutate( pathway = gsub("_"," ", pathway)) %>% filter(grepl("Inflam|Chemo|NF-k|T cell|B cell", pathway, ignore.case = T))
p=GSEA_out_P6all %>% mutate(pathway = gsub("_", " ", pathway), Direction = ifelse(NES > 0, "Positive", "Negative")) %>%
  filter(grepl("^GOBP", pathway)) %>% group_by(Direction) %>% slice_min(pval, n = 15, with_ties = FALSE) %>% ungroup() %>% 
  arrange(desc(NES > 0), pval) %>%
  mutate(Term = str_to_sentence(str_remove(pathway, "^GOBP ")),
         Term = factor(Term, levels = rev(unique(Term))),
         logP = -log10(pval)) %>%
  ggplot(aes(x = NES, y = Term, fill = Direction, alpha = logP)) +
  geom_col(width = 0.75) + 
  geom_vline(xintercept = 0, linewidth = 0.4, color = "grey30") +
  scale_fill_manual(values = c(Positive = "#D73027", Negative = "#2166AC")) +
  scale_alpha_continuous(range = c(0.3, 1), name = expression(-log[10](P))) +
  scale_y_discrete(labels = function(x) str_wrap(x, width = 65)) +
  labs(x = "Normalized Enrichment Score (NES)", y = "Term",
       title = "GSEA of P6 Ipsi vs Contra") +
  theme_bw(base_size = 12) +
  theme(axis.title.y = element_blank(),
        axis.text.y = element_text(size = 10, color = "black"),
        axis.text.x = element_text(color = "black"),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        legend.position = "right")
ggsave("plots/bulkP6_GSEA_IpsiVScontra.pdf", plot = p,
       width = 8, height = 7, units = "in")
