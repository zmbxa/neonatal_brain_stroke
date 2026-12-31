library(Seurat)
library(ggplot2)
library(dplyr)
dir.create("analysis/plots", recursive = TRUE, showWarnings = FALSE)
setwd("analysis")
load("annotation/after_anno.RData")

cell_cols = c(
  ASC          = "#7B6FA6",
  B            = "#D9A0B5",
  # Doublet      = "#D9D9D9",
  EC           = "#F3D08A",
  Ependymal    = "#2A9D8F",
  Erythrocyte  = "#8F3E32",
  Fibro        = "#B5B991FF",
  Macrophage   = "#45A3C7",
  MGC          = "#5271A4",
  Monocyte     = "#777777",
  Mural        = "#668A8A",
  Neuroblast   = "#F2B08E",
  Neuron       = "#D45D5D",
  Neutrophil   = "#E9943A",
  OGC          = "#39A96B",
  OPC          = "#8BC9A7",
  T            = "#B23A8A"
)

mouse_P6 = base::subset(mouse, cell_anno != "Doublet")

mouse_P6 <- FindNeighbors(mouse_P6,dims = 1:45,reduction = "harmony")
mouse_P6 <- FindClusters(mouse_P6, resolution = 0.4)
# mouse_P6 = RunUMAP(mouse_P6,assay = "PCA",dims = 1:33)
mouse_P6 = RunUMAP(mouse_P6,assay = "PCA",reduction = "harmony",dims = 1:45,reduction.name = "harmony_umap")

DimPlot(mouse_P6,group.by=c("age","time","group","sample"),reduction="harmony_umap",ncol = 2)

mouse_P6$cell_anno_official = mouse_P6$cell_anno
mouse_P6$cell_anno_official[mouse_P6$cell_anno %in% c("Endo_1","Endo")] = "EC"
mouse_P6$cell_anno_official[mouse_P6$cell_anno %in% c("Mgc_Inflam","Mgc_mitotic","Mgc")] = "MGC"
mouse_P6$cell_anno_official[mouse_P6$cell_anno %in% c("Macro")] = "Macrophage"
mouse_P6$cell_anno_official[mouse_P6$cell_anno %in% c("Mono")] = "Monocyte"
mouse_P6$cell_anno_official[mouse_P6$cell_anno %in% c("Asc")] = "ASC"
mouse_P6$cell_anno_official[mouse_P6$cell_anno %in% c("Opc")] = "OPC"
mouse_P6$cell_anno_official[mouse_P6$cell_anno %in% c("Ogc")] = "OGC"

##### UMAP with number
cell_types <- c("ASC", "B", "EC", "Ependymal", "Erythrocyte", "Fibro", "MGC",
                "Monocyte", "Mural", "Macrophage", "Neuroblast", "Neuron", "Neutrophil",
                "OGC", "OPC", "T")

cell_cols_use <- cell_cols[cell_types]
cell_id <- setNames(seq_along(cell_types), cell_types)

umap_df <- as.data.frame(Embeddings(mouse_P6, "harmony_umap")[, 1:2])
colnames(umap_df) <- c("UMAP_1", "UMAP_2")
umap_df$cell_type <- mouse_P6@meta.data[rownames(umap_df), "cell_anno_official"]
umap_df$cell_id <- unname(cell_id[as.character(umap_df$cell_type)])

label_df <- umap_df %>%
  group_by(cell_type, cell_id) %>%
  summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop")

pdf("plots/UMAP_P6only_numLabeled_rmDoublets_HighRES.pdf", height = 4, width = 7)
ggplot(umap_df %>% filter(cell_type!="Doublet")  , aes(x = UMAP_1, y = UMAP_2, color = cell_type)) +
  # geom_point(size = 0.1, alpha = .3, shape = 19, stroke = 0) +
  ggrastr::geom_point_rast(size = 0.25, alpha = .6, shape = 19, stroke = 0, raster.dpi = getOption("ggrastr.default.dpi", 300),dev = "ragg") +
  scale_color_manual(values = cell_cols_use, breaks = cell_types, labels = paste0(unname(cell_id[cell_types]), "  ", cell_types), name = NULL, drop = FALSE) +
  geom_text(data = label_df, aes(x = UMAP_1, y = UMAP_2, label = cell_id), inherit.aes = FALSE, size = 4, fontface = "bold", color = "black") +
  labs(x = "UMAP 1", y = "UMAP 2") + theme_classic(base_size = 14, base_family = "Arial") + tidydr::theme_dr() + coord_equal() +  
  guides(color = guide_legend(ncol = 2, byrow = TRUE, override.aes = list(shape = 19, color = unname(cell_cols_use), size = 4, alpha = 1))) +
  theme(axis.title = element_text(size = 15, face = "bold", color = "black"), axis.line = element_line(linewidth = 0.6, color = "black"), 
        legend.position = "right", panel.grid = element_blank(), legend.text = element_text(size = 10, color = "black"), legend.key = element_blank(), 
        legend.spacing.x = grid::unit(.3, "cm"), plot.margin = margin(4,4,4,4))+
  ggtitle("num. Cells: 74958")
dev.off()

pdf("plots/markerGene_P6only_vlnPlot.pdf", height = 5, width = 7)
VlnPlot(base::subset(mouse_P6,cell_anno != "Doublet"),features = c("Aldoc","Cd79a","Cldn5","Foxj1","Hbb-bt","Dcn",
                                                    "Mrc1","Trem2","Lyz2","Mylk","Pdgfrb",
                                                    "Sox11","Meg3","S100a9","Cldn11","Pdgfra","Cd3d"),alpha = .7,
        stack = T,flip = T,pt.size = 0,group.by = "cell_anno_official",fill.by = "ident")+
  scale_fill_manual(values = cell_cols_use)+
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), 
        axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0, size = 11, color = "black"), 
        axis.title.x = element_blank(), axis.line.x.top = element_line(color = "black"), 
        # axis.line.x.bottom = element_line(color = "black"), strip.placement = "outside", strip.background = element_blank(), 
        strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold", size = 12, color = "black", margin = margin(r = 5)),
        # strip.text.y.right = element_blank(), panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6), 
        plot.caption = element_text(size = 14, hjust = 0.5, color = "black", margin = margin(t = 8)), 
        plot.margin = margin(t = 35, r = 8, b = 15, l = 8))
dev.off()
