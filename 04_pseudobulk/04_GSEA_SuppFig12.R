library(tidyverse)
dir.create("analysis/plots", recursive = TRUE, showWarnings = FALSE)
setwd("analysis")
rm(list = ls())
load("DE_analysis/GSEA_res.RData")

immune_keywords <- paste(c('immune', 'T-cell', 'B-cell', 'antigen', 'MHC', 'immune response',"vir", "inflam",
                           'immunoregulatory', 'complement', 'innate immune', 'adaptive immune', 'immune system'), collapse = "|")

### --- Fibro --------
## Fibro P6 2v0 barplot
gsea_df_Fibro <- timeDiff_GSEA$P6_2hV0h$Fibro$GSEA_out %>% filter(grepl(immune_keywords, pathway, ignore.case = T)) %>% 
  mutate(direction = if_else(NES > 0, "Up", "Down"),log_padj = -log10(pmax(padj, .Machine$double.xmin)),
         pathway = gsub("TRNA","tRNA",gsub("Rna|rna", "RNA", str_to_title(gsub("_", " ", gsub("GOBP_", "", pathway)))))) %>%
  filter(is.finite(NES), is.finite(log_padj)) %>%
  group_by(direction) %>% slice_head(n = 10) %>% ungroup() %>%
  mutate(direction = factor(direction, levels = c("Up", "Down"))) %>%
  arrange(direction) %>%
  mutate(pathway = factor(pathway, levels = rev(unique(pathway))))

label_gap <- max(abs(gsea_df_Fibro$NES), na.rm = TRUE) * 0.02


pdf("plots/Fibro_GSEAimmune_barplot_P62v0.pdf", height = 6, width = 16)
ggplot() + geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.4) +
  geom_col(data = filter(gsea_df_Fibro, direction == "Down"),
           aes(NES, pathway, fill = log_padj), width = 0.8) +
  scale_fill_gradient(low = "#C9D5F5", high = "royalblue", name = "Decreased\n-log10(padj)") +
  ggnewscale::new_scale_fill() +
  geom_col(data = filter(gsea_df_Fibro, direction == "Up"),
           aes(NES, pathway, fill = log_padj), width = 0.8) +
  scale_fill_gradient(low = "#F4A08C", high = "firebrick", name = "Increased\n-log10(padj)") +
  geom_text(data = filter(gsea_df_Fibro, direction == "Down"),
            aes(label_gap, pathway, label = pathway),
            hjust = 0, colour = "grey22", size = 4, inherit.aes = FALSE) +
  geom_text(data = filter(gsea_df_Fibro, direction == "Up"),
            aes(-label_gap, pathway, label = pathway),
            hjust = 1, colour = "grey22", size = 4, inherit.aes = FALSE) +
  labs(title = "Immune-related pathways of P6 2h vs.0h Fibroblasts", x = "Normalized Enrichment Score (NES)", y = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.2, 0.2))) +
  coord_cartesian(clip = "off") + theme_minimal(base_size = 14) +
  geom_text(data = filter(gsea_df_Fibro, padj < 0.05), mapping = aes(x=0,y=pathway,label = "*"), vjust = .8, size=7, alpha = 1)+
  theme(
    axis.text.y = element_blank(), axis.ticks.y = element_blank(),axis.line.x = element_line(color = 'grey60',size = 1.1),
    panel.grid = element_blank(),plot.margin = margin(5.5, 90, 5.5, 120), plot.title = element_text(hjust = .5))
dev.off()
### Mural
## Mural P6 2v0 barplot
gsea_df_Mural <- timeDiff_GSEA$P6_2hV0h$Mural$GSEA_out %>% filter(grepl(immune_keywords, pathway, ignore.case = T)) %>% 
  mutate(direction = if_else(NES > 0, "Up", "Down"),log_padj = -log10(pmax(padj, .Machine$double.xmin)),
         pathway = gsub("TRNA","tRNA",gsub("Rna|rna", "RNA", str_to_title(gsub("_", " ", gsub("GOBP_", "", pathway)))))) %>%
  filter(is.finite(NES), is.finite(log_padj)) %>%
  group_by(direction) %>% slice_head(n = 10) %>% ungroup() %>%
  mutate(direction = factor(direction, levels = c("Up", "Down"))) %>%
  arrange(direction) %>%
  mutate(pathway = factor(pathway, levels = rev(unique(pathway))))

label_gap <- max(abs(gsea_df_Mural$NES), na.rm = TRUE) * 0.02


pdf("plots/Mural_GSEAimmune_barplot_P62v0.pdf", height = 6, width = 16)
ggplot() + geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.4) +
  geom_col(data = filter(gsea_df_Mural, direction == "Down"),
           aes(NES, pathway, fill = log_padj), width = 0.8) +
  scale_fill_gradient(low = "#C9D5F5", high = "royalblue", name = "Decreased\n-log10(padj)") +
  ggnewscale::new_scale_fill() +
  geom_col(data = filter(gsea_df_Mural, direction == "Up"),
           aes(NES, pathway, fill = log_padj), width = 0.8) +
  scale_fill_gradient(low = "#F4A08C", high = "firebrick", name = "Increased\n-log10(padj)") +
  geom_text(data = filter(gsea_df_Mural, direction == "Down"),
            aes(label_gap, pathway, label = pathway),
            hjust = 0, colour = "grey22", size = 4, inherit.aes = FALSE) +
  geom_text(data = filter(gsea_df_Mural, direction == "Up"),
            aes(-label_gap, pathway, label = pathway),
            hjust = 1, colour = "grey22", size = 4, inherit.aes = FALSE) +
  labs(title = "Immune-related pathways of P6 2h vs.0h Mural Cells", x = "Normalized Enrichment Score (NES)", y = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.2, 0.2))) +
  coord_cartesian(clip = "off") + theme_minimal(base_size = 14) +
  geom_text(data = filter(gsea_df_Mural, padj < 0.05), mapping = aes(x=0,y=pathway,label = "*"), vjust = .8, size=7, alpha = 1)+
  theme(
    axis.text.y = element_blank(), axis.ticks.y = element_blank(),axis.line.x = element_line(color = 'grey60',size = 1.1),
    panel.grid = element_blank(),plot.margin = margin(5.5, 90, 5.5, 120), plot.title = element_text(hjust = .5))
dev.off()
### Macrophage
## Macro P6 2v0 barplot
gsea_df_Macro <- timeDiff_GSEA$P6_2hV0h$Macro$GSEA_out %>% filter(grepl(immune_keywords, pathway, ignore.case = T)) %>% 
  mutate(direction = if_else(NES > 0, "Up", "Down"),log_padj = -log10(pmax(padj, .Machine$double.xmin)),
         pathway = gsub("TRNA","tRNA",gsub("Rna|rna", "RNA", str_to_title(gsub("_", " ", gsub("GOBP_", "", pathway)))))) %>%
  filter(is.finite(NES), is.finite(log_padj)) %>%
  group_by(direction) %>% slice_head(n = 10) %>% ungroup() %>%
  mutate(direction = factor(direction, levels = c("Up", "Down"))) %>%
  arrange(direction) %>%
  mutate(pathway = factor(pathway, levels = rev(unique(pathway))))

label_gap <- max(abs(gsea_df_Macro$NES), na.rm = TRUE) * 0.02


pdf("plots/Macro_GSEAimmune_barplot_P62v0.pdf", height = 6, width = 16)
ggplot() + geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.4) +
  geom_col(data = filter(gsea_df_Macro, direction == "Down"),
           aes(NES, pathway, fill = log_padj), width = 0.8) +
  scale_fill_gradient(low = "#C9D5F5", high = "royalblue", name = "Decreased\n-log10(padj)") +
  ggnewscale::new_scale_fill() +
  geom_col(data = filter(gsea_df_Macro, direction == "Up"),
           aes(NES, pathway, fill = log_padj), width = 0.8) +
  scale_fill_gradient(low = "#F4A08C", high = "firebrick", name = "Increased\n-log10(padj)") +
  geom_text(data = filter(gsea_df_Macro, direction == "Down"),
            aes(label_gap, pathway, label = pathway),
            hjust = 0, colour = "grey22", size = 4, inherit.aes = FALSE) +
  geom_text(data = filter(gsea_df_Macro, direction == "Up"),
            aes(-label_gap, pathway, label = pathway),
            hjust = 1, colour = "grey22", size = 4, inherit.aes = FALSE) +
  labs(title = "Immune-related pathways of P6 2h vs.0h Macrophages", x = "Normalized Enrichment Score (NES)", y = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.2, 0.2))) +
  coord_cartesian(clip = "off") + theme_minimal(base_size = 14) +
  geom_text(data = filter(gsea_df_Macro, padj < 0.05), mapping = aes(x=0,y=pathway,label = "*"), vjust = .8, size=7, alpha = 1)+
  theme(
    axis.text.y = element_blank(), axis.ticks.y = element_blank(),axis.line.x = element_line(color = 'grey60',size = 1.1),
    panel.grid = element_blank(),plot.margin = margin(5.5, 90, 5.5, 120), plot.title = element_text(hjust = .5))
dev.off()
