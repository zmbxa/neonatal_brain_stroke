library(tidyverse)
dir.create("analysis/plots", recursive = TRUE, showWarnings = FALSE)
setwd("analysis")
load("DE_analysis/DE_pseudoBulk.RData")

load("DE_analysis/GSEA_res_keyCellTypes.RData")

timeDiff_GSEA_key$P6_2hV0h$Endo$GSEA_out %>% group_by(NES>0) %>% slice_head(n=10) %>% na.omit() %>% 
  mutate(pathway = gsub("Rna|rna","RNA",str_to_title(gsub("_"," ",gsub("GOBP_","", pathway)))), pathway = factor(pathway, levels = rev(pathway))) %>% 
  ggplot(aes(x=NES,y=pathway,alpha = -log10(padj),fill = NES>0))+geom_col()+scale_fill_manual(values = c('TRUE' = "firebrick",'FALSE' = "royalblue"))+
  theme_light()+ggtitle("Endo, GSEA of P6 2h/0h")+
  theme(axis.title.y = element_blank())

immune_keywords <- paste(c('immune', 'T-cell', 'B-cell', 'antigen', 'MHC', 'immune response',"vir", "inflam",
                           'immunoregulatory', 'complement', 'innate immune', 'adaptive immune', 'immune system'), collapse = "|")

######## --- EC --- GSEA barplot --------
gsea_df <- timeDiff_GSEA_key$P6_2hV0h$Endo$GSEA_out %>% filter(grepl(immune_keywords, pathway, ignore.case = T)) %>% 
  mutate(direction = if_else(NES > 0, "Up", "Down"),log_padj = -log10(pmax(padj, .Machine$double.xmin)),
    pathway = gsub("TRNA","tRNA",gsub("Rna|rna", "RNA", str_to_title(gsub("_", " ", gsub("GOBP_", "", pathway)))))) %>%
  filter(is.finite(NES), is.finite(log_padj)) %>%
  group_by(direction) %>% slice_head(n = 10) %>% ungroup() %>%
  mutate(direction = factor(direction, levels = c("Up", "Down"))) %>%
  arrange(direction) %>%
  mutate(pathway = factor(pathway, levels = rev(unique(pathway))))

label_gap <- max(abs(gsea_df$NES), na.rm = TRUE) * 0.02


pdf("plots/EC_GSEAimmune_barplot_P62v0.pdf", height = 6, width = 16)

ggplot() + geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.4) +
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
  labs(title = "Immune-related pathways of P6 2h vs.0h Endothelia Cells", x = "Normalized Enrichment Score (NES)", y = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.2, 0.2))) +
  coord_cartesian(clip = "off") + theme_minimal(base_size = 14) +
  geom_text(data = filter(gsea_df, padj < 0.05), mapping = aes(x=0,y=pathway,label = "*"), vjust = .8, size=7, alpha = 1)+
  theme(
    axis.text.y = element_blank(), axis.ticks.y = element_blank(),axis.line.x = element_line(color = 'grey60',size = 1.1),
    panel.grid = element_blank(),plot.margin = margin(5.5, 90, 5.5, 120), plot.title = element_text(hjust = .5))
dev.off()


######## --- MGC --- GSEA barplot --------
gsea_df <- timeDiff_GSEA_key$P6_2hV0h$Mgc$GSEA_out %>% filter(grepl(immune_keywords, pathway, ignore.case = T)) %>% 
  mutate(direction = if_else(NES > 0, "Up", "Down"),log_padj = -log10(pmax(padj, .Machine$double.xmin)),
         pathway = gsub("TRNA","tRNA",gsub("Rna|rna", "RNA", str_to_title(gsub("_", " ", gsub("GOBP_", "", pathway)))))) %>%
  filter(is.finite(NES), is.finite(log_padj)) %>%
  group_by(direction) %>% slice_head(n = 10) %>% ungroup() %>%
  mutate(direction = factor(direction, levels = c("Up", "Down"))) %>%
  arrange(direction) %>%
  mutate(pathway = factor(pathway, levels = rev(unique(pathway))))

label_gap <- max(abs(gsea_df$NES), na.rm = TRUE) * 0.02


pdf("plots/MGC_GSEAimmune_barplot_P62v0.pdf", height = 6, width = 16)

ggplot() + geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.4) +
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
  labs(title = "Immune-related pathways of P6 2h vs.0h  Microglias", x = "Normalized Enrichment Score (NES)", y = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.2, 0.2))) +
  coord_cartesian(clip = "off") + theme_minimal(base_size = 14) +
  geom_text(data = filter(gsea_df, padj < 0.05), mapping = aes(x=0,y=pathway,label = "*"), vjust = .8, size=7, alpha = 1)+
  theme(
    axis.text.y = element_blank(), axis.ticks.y = element_blank(),axis.line.x = element_line(color = 'grey60',size = 1.1),
    panel.grid = element_blank(),plot.margin = margin(5.5, 90, 5.5, 120), plot.title = element_text(hjust = .5))


dev.off()
