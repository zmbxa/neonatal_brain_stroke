library(Seurat)
library(SeuratExtend)
library(ggsci)
library(msigdbr)
library(tidyverse)
setwd("analysis")
dir.create("plots", showWarnings = FALSE)
dir.create("DE_analysis", showWarnings = FALSE)
load("annotation/after_anno.RData")

# msigdb of GO BP
msigdb = msigdbr(species = "Mus musculus",collection = "C5",subcollection = "GO:BP")
pathways = sapply(unique(msigdb$gs_name), function(pathway_name){
  as.character(filter(msigdb,gs_name==pathway_name)$"gene_symbol")
})

mouse1 = subset(mouse, cell_anno != "Doublet")

mouse1$cell_anno_official = mouse1$cell_anno
mouse1$cell_anno_official[mouse1$cell_anno %in% c("Endo_1","Endo")] = "EC"
mouse1$cell_anno_official[mouse1$cell_anno %in% c("Mgc_Inflam","Mgc_mitotic","Mgc")] = "MGC"
mouse1$cell_anno_official[mouse1$cell_anno %in% c("Macro")] = "Macrophage"
mouse1$cell_anno_official[mouse1$cell_anno %in% c("Mono")] = "Monocyte"
mouse1$cell_anno_official[mouse1$cell_anno %in% c("Asc")] = "ASC"
mouse1$cell_anno_official[mouse1$cell_anno %in% c("Opc")] = "OPC"
mouse1$cell_anno_official[mouse1$cell_anno %in% c("Ogc")] = "OGC"


Idents(mouse1) = mouse1$cell_anno_official

### inflammatory-response
# length(pathways[["GOBP_INFLAMMATORY_RESPONSE"]]) # 849

mouse1 = AddModuleScore(mouse1,features = list(pathways[["GOBP_INFLAMMATORY_RESPONSE"]]),name = "Inflammatory")

FeaturePlot(mouse1, features = "Inflammatory1", label = T)
VlnPlot(subset(mouse1, time %in% c("0h","2h") & cell_anno_official!="Doublet" & age == "P6"), features = "Inflammatory1",
        group.by = "cell_anno_official", split.by = "time_age")
mouse1@meta.data %>% group_by(cell_anno_official, time_age) %>% summarise(mean_Inflammatory = mean(Inflammatory1)) %>% 
  filter(time_age %in% c("0h_P6","2h_P6"), cell_anno_official != "Doublet") %>% 
  ggplot(aes(x=cell_anno_official, y=mean_Inflammatory, fill = time_age ))+geom_col(position = position_dodge())+
  ylab("mean Inflammatory-score")+xlab("")



######## ----------   NF-kB score -----------
# length(pathways[["GOBP_CANONICAL_NF_KAPPAB_SIGNAL_TRANSDUCTION"]])
# [1] 299

mouse1 = AddModuleScore(mouse1,features = list(pathways[["GOBP_CANONICAL_NF_KAPPAB_SIGNAL_TRANSDUCTION"]]),name = "NfKappaB")
FeaturePlot(mouse1, features = "NfKappaB1", label = T)
VlnPlot(subset(mouse1, time %in% c("0h","2h") & age == "P6"), features = "NfKappaB1",
        group.by = "cell_anno_official", split.by = "time_age")

######## ----------   Myd88 score -----------
# length(pathways[["GOBP_MYD88_DEPENDENT_TOLL_LIKE_RECEPTOR_SIGNALING_PATHWAY"]])
# [1] 20

mouse1 = AddModuleScore(mouse1,features = list(pathways[["GOBP_MYD88_DEPENDENT_TOLL_LIKE_RECEPTOR_SIGNALING_PATHWAY"]]),name = "Myd88-dependent")
# FeaturePlot(mouse1, features = "Myd88-dependent1", label = T)
VlnPlot(subset(mouse1, time %in% c("0h","2h") & age == "P6"), features = "Myd88-dependent1",
        group.by = "cell_anno_official", split.by = "time_age")

######## ----------   Cytokine/chemokine score -----------
# length(pathways[["GOBP_CYTOKINE_PRODUCTION"]])
# [1] 786
# > length(pathways[["GOBP_CHEMOKINE_PRODUCTION"]])
# [1] 96

mouse1 = AddModuleScore(mouse1,features = list(pathways[["GOBP_CHEMOKINE_PRODUCTION"]]),name = "Chemokine")
mouse1 = AddModuleScore(mouse1,features = list(pathways[["GOBP_CYTOKINE_PRODUCTION"]]),name = "Cytokine")

mouse1 = AddModuleScore(mouse1,features = list(unique(c(pathways[["GOBP_CHEMOKINE_PRODUCTION"]],pathways[["GOBP_CYTOKINE_PRODUCTION"]]))),
                                               name = "Chemokine_Cytokine")

VlnPlot(subset(mouse1, time %in% c("0h","2h") & age == "P6"), features = "Chemokine1",
        group.by = "cell_anno_official", split.by = "time_age")







pdf("plots/immune-related_term_scores_combined.pdf", height = 8, width = 10)
VlnPlot2(subset(mouse1, time %in% c("0h","2h") & age == "P6"), features = c("NfKappaB1","Chemokine1","Cytokine1","Chemokine_Cytokine1"),
         group.by = "cell_anno_official", split.by = "time_age", ncol = 1, pt.size = 0, pt=F)+scale_fill_aaas()+
  facet_grid(rows = vars(feature), cols = vars(f), scales = "free_y", switch = "both",
             labeller = labeller(feature = as_labeller(c(NfKappaB1 = "NF-kappa B", Chemokine1 = "Chemokine", 
                                                         Cytokine1 = "Cytokine", Chemokine_Cytokine1 = "Chemokine & Cytokine" ))))+
  ggtitle("Gene score of Immune-related Terms, P6 0h and 2h")
dev.off()

pdf("plots/immune-related_term_scores_separated.pdf", height = 3, width = 10)
sapply(c("NfKappaB1","Chemokine1","Cytokine1","Chemokine_Cytokine1"), function(sc_t){
  title = c(NfKappaB1 = "NF-kappa B", Chemokine1 = "Chemokine", Cytokine1 = "Cytokine", Chemokine_Cytokine1 = "Chemokine & Cytokine" )[sc_t]
  print(paste(title, ":", sc_t))
  
  VlnPlot2(subset(mouse1, time %in% c("0h","2h") & age == "P6"), features = sc_t,
           group.by = "cell_anno_official", split.by = "time_age", ncol = 1, pt.size = 0, pt=F)+scale_fill_aaas()+
    facet_grid(rows = vars(feature), cols = vars(f), scales = "free_y", switch = "both",
               labeller = labeller(feature = as_labeller(c(NfKappaB1 = "NF-kappa B", Chemokine1 = "Chemokine", 
                                                           Cytokine1 = "Cytokine", Chemokine_Cytokine1 = "Chemokine & Cytokine" ))))+
    ggtitle(paste0(title," Gene score, P6 0h and 2h after SIMPLE"))+theme(plot.title = element_text(hjust = .5))
}, simplify = F)
dev.off()

VlnPlot2(subset(mouse1, time %in% c("0h","2h") & age == "P6"), features = c("Inflammatory1","NfKappaB1","Chemokine1","Cytokine1"),
         group.by = "cell_anno_official", split.by = "time_age", ncol = 1, pt.size = 0, pt=F)


save.image("DE_analysis/immune_term_score.RData")
