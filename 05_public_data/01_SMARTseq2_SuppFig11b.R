rm(list = ls());gc()
library(data.table);library(ggplot2);library(edgeR)
library(ggsci)
library(dplyr)
source("00_functions/functions.R")
dir.create("analysis/Immunity/SMARTseq2", recursive = TRUE, showWarnings = FALSE)
setwd("data/Immunity/SMARTseq2")

meta_SIMPLE = fread("../../../05_public_data/metadata.tsv", col.names = c("SampleID","group","name"))
mtx_SIMPLE = fread("te/intergenicTE_locus.counts", skip = 1, drop = 1:6, nThread = 4)
colnames(mtx_SIMPLE) = sub("\\.Aligned.*", "", basename(colnames(mtx_SIMPLE)))
stopifnot(!anyDuplicated(meta_SIMPLE$name), setequal(colnames(mtx_SIMPLE)[-1], meta_SIMPLE$name))

### TE subfamily counts
counts_SIMPLE = as.data.frame(mtx_SIMPLE[, lapply(.SD, sum), by = gene_name])
rownames(counts_SIMPLE) = counts_SIMPLE$gene_name
counts_SIMPLE = counts_SIMPLE[,meta_SIMPLE$name]
counts_TE = counts_SIMPLE[grepl(":TE$", rownames(counts_SIMPLE)),]
meta_SIMPLE$group = factor(meta_SIMPLE$group, levels = unique(meta_SIMPLE$group))



### PCA Plot
p_SIMPLE = edgeR_PCA(counts_TE, group = meta_SIMPLE$group, label = F)+
  ggrepel::geom_text_repel(aes(label = group), size = 3, seed = 1, max.overlaps = Inf, direction = "y",
    nudge_x = ifelse(meta_SIMPLE$group %in% "P6SIMPLE_contra", -4.6, 4.6), box.padding = .5, segment.alpha = .6)+
  scale_x_continuous(expand = expansion(mult = c(.06,.28)))+ggtitle("SIMPLE P6 & P28", "Intergenic TE subfamilies, SMART-seq2")+
  scale_color_manual(values = c("#2464A4","#008576","#7256A6","#CE681C","#AA376B","#846E16"))+theme_bw()+theme(legend.position = "none")
p_SIMPLE

meta_contra = droplevels(meta_SIMPLE[grepl("_contra$",group)])
p_contra = edgeR_PCA(counts_TE[,meta_contra$name], group = meta_contra$group, label = F)+
  ggrepel::geom_text_repel(aes(label = group), size = 3, seed = 1, nudge_x = ifelse(meta_contra$group=="P6SIMPLE_contra",4,-4), direction = "y", segment.alpha = .6)+
  ggtitle("SIMPLE P6 & P28, contralateral cortex", "Intergenic TE subfamilies, SMART-seq2")+
  scale_color_manual(values = c("#2464A4","#CE681C"))+theme_bw()+theme(legend.position = "none")
p_contra

### DE analysis, P6 contra / P28 contra
library(dplyr)
out_contra = get_EdgeR_DEout(counts_SIMPLE[,meta_contra$name], group = relevel(meta_contra$group, ref = "P28SIMPLE_contra"))
table(out_contra$TE, out_contra$change)
DEgenes_contra = out_contra %>% filter(TE == "gene", change != "Stable")

p_DE_contra = plot_volcano(filter(out_contra, TE=="gene"), label_c = "gene_name", title = "P6 contra / P28 contra")+
  xlab("log2FC (P6 contra / P28 contra)")
p_DE_contra

### GSEA, GO BP
library(fgsea);library(msigdbr)
msigdb = msigdbr(species = "Mus musculus", collection = "C5", subcollection = "GO:BP")
pathways = split(msigdb$gene_symbol, msigdb$gs_name)
ranks_contra = out_contra %>% filter(TE=="gene") %>% arrange(desc(logFC)) %>% dplyr::select(gene_name,logFC) %>% tibble::deframe()

set.seed(1)
GSEA_contra = fgsea(pathways = pathways, stats = ranks_contra, nproc = 4, eps = 0) %>% arrange(padj)
GSEA_contra$Count = lengths(GSEA_contra$leadingEdge)
GSEA_contra_sig = filter(GSEA_contra, padj < 0.05)

p_GSEA_contra = GSEA_contra_sig %>% mutate(Enriched = ifelse(NES>0,"P6 contra","P28 contra")) %>%
  group_by(Enriched) %>% slice_min(padj, n=15, with_ties=F) %>% ungroup() %>%
  mutate(term = stringr::str_wrap(tolower(gsub("_"," ",sub("^GOBP_","",pathway))),width=44),
    logFDR = sign(NES)*(-log(padj))) %>%
  ggplot(aes(x=NES,y=reorder(term,NES),fill=logFDR))+geom_col()+
  scale_fill_gradient2(low="royalblue",mid="white",high="firebrick",midpoint=0,limits=function(x) c(-1,1)*max(abs(x)),name="Signed -log(FDR)")+
  geom_text(data=~filter(.x,padj<0.05),x=0,label="*",size=5,vjust=.75)+
  ggtitle("P6 contra vs P28 contra","GO Biological Process, top 15 terms per direction by FDR")+
  xlab("Normalized Enrichment Score")+ylab(NULL)+theme(legend.position="bottom")
p_GSEA_contra

### IFN, complement, NF-kB and phagocytosis
GSEA_immune = GSEA_contra %>% mutate(term = sub("^GOBP_","",pathway), category = case_when(
  grepl("INTERFERON",term) ~ "IFN", grepl("COMPLEMENT",term) ~ "Complement",
  grepl("NF_KAPPAB|I_KAPPAB",term) ~ "NF-kB",
  grepl("_(PHAGOCYTOSIS|PHAGOSOME|PHAGOLYSOSOME|ENGULFMENT|EFFEROCYTOSIS|APOPTOTIC_CELL_CLEARANCE|SYNAPSE_PRUNING|OPSONIZATION|FC_GAMMA_RECEPTOR)",pathway) ~ "Phagocytosis",
  grepl("LYSOSOMAL_LUMEN|LYSOSOMAL_PROTEIN_CATABOLIC_PROCESS|^LYSOSOMAL_TRANSPORT$",term) ~ "Lysosome")) %>%
  filter(!is.na(category)) %>% mutate(category = factor(category,levels = c("IFN","Complement","NF-kB","Phagocytosis","Lysosome")))

# All significant terms and selected processes from each category
p_GSEA_immune = GSEA_immune %>% filter(padj<0.05 | term %in% c(
  "RESPONSE_TO_INTERFERON_ALPHA","TYPE_I_INTERFERON_PRODUCTION","TYPE_II_INTERFERON_PRODUCTION",
  "COMPLEMENT_ACTIVATION","COMPLEMENT_ACTIVATION_CLASSICAL_PATHWAY","COMPLEMENT_ACTIVATION_ALTERNATIVE_PATHWAY",
  "COMPLEMENT_ACTIVATION_LECTIN_PATHWAY","COMPLEMENT_RECEPTOR_MEDIATED_SIGNALING_PATHWAY",
  "CANONICAL_NF_KAPPAB_SIGNAL_TRANSDUCTION","NON_CANONICAL_NF_KAPPAB_SIGNAL_TRANSDUCTION",
  "POSITIVE_REGULATION_OF_CANONICAL_NF_KAPPAB_SIGNAL_TRANSDUCTION","I_KAPPAB_PHOSPHORYLATION",
  "PHAGOCYTOSIS","PHAGOCYTOSIS_RECOGNITION","PHAGOCYTOSIS_ENGULFMENT","FC_GAMMA_RECEPTOR_SIGNALING_PATHWAY",
  "POSITIVE_REGULATION_OF_APOPTOTIC_CELL_CLEARANCE","APOPTOTIC_CELL_CLEARANCE","SYNAPSE_PRUNING",
  "PHAGOSOME_MATURATION","PHAGOSOME_ACIDIFICATION","PHAGOSOME_LYSOSOME_FUSION","LYSOSOMAL_PROTEIN_CATABOLIC_PROCESS")) %>%
  mutate(term = stringr::str_replace_all(tolower(gsub("_"," ",term)), c("nf kappab"="NF-kB","i kappab"="IkB","interferon"="IFN",
    "type ii"="type II","type i "="type I ","fc gamma"="Fc gamma","lumen ph"="lumen pH")),
    logFDR = sign(NES)*(-log(padj))) %>%
  ggplot(aes(x=NES,y=reorder(term,NES),fill=logFDR))+geom_col()+
  scale_fill_gradient2(low="royalblue",mid="white",high="firebrick",midpoint=0,limits=function(x) c(-1,1)*max(abs(x)),name="Signed -log(FDR)")+
  geom_text(data=~filter(.x,padj<0.05),x=0,label="*",size=5,vjust=.75)+
  facet_grid(category~., scales="free_y", space="free_y")+
  ggtitle("P6 contra vs P28 contra","GO Biological Process")+
  xlab("Normalized Enrichment Score")+ylab(NULL)+theme(legend.position="bottom")
p_GSEA_immune

### GSEA, GO CC and MF
get_GSEA_GO = function(ranks, ontology){
  msigdb = msigdbr(species = "Mus musculus", collection = "C5", subcollection = paste0("GO:",ontology))
  pathways = split(msigdb$gene_symbol, msigdb$gs_name)
  set.seed(1)
  fgsea(pathways = pathways, stats = ranks, nproc = 4, eps = 0) %>% arrange(padj) %>% mutate(Count = lengths(leadingEdge))
}
GSEA_CC = get_GSEA_GO(ranks_contra,"CC")
GSEA_MF = get_GSEA_GO(ranks_contra,"MF")
GSEA_CC_sig = filter(GSEA_CC, padj < 0.05)
GSEA_MF_sig = filter(GSEA_MF, padj < 0.05)

plot_GSEA_GO = function(res, subtitle){
  res %>% mutate(term = tolower(gsub("_"," ",sub("^GO(CC|MF)_","",pathway))),
    term = stringr::str_replace_all(term,c("dna"="DNA","nf kappab"="NF-kB","ikappab"="IkB","fc receptor"="Fc receptor",
      "c3b"="C3b","c1q"="C1q","v type atpase"="V-type ATPase","proton transporting"="proton-transporting")),
    term = stringr::str_wrap(term,width=48), logFDR = sign(NES)*(-log(padj))) %>%
    ggplot(aes(x=NES,y=reorder(term,NES),fill=logFDR))+geom_col()+
    scale_fill_gradient2(low="royalblue",mid="white",high="firebrick",midpoint=0,limits=function(x) c(-1,1)*max(abs(x)),name="Signed -log(FDR)")+
    geom_text(data=~filter(.x,padj<0.05),x=0,label="*",size=5,vjust=.75)+
    facet_grid(GO~.,scales="free_y",space="free_y")+
    ggtitle("P6 contra vs P28 contra",subtitle)+xlab("Normalized Enrichment Score")+ylab(NULL)+theme(legend.position="bottom")
}

p_GSEA_CCMF = bind_rows(CC=GSEA_CC_sig, MF=GSEA_MF_sig, .id="GO") %>%
  group_by(GO,sign(NES)) %>% slice_min(padj,n=8,with_ties=F) %>% ungroup() %>%
  plot_GSEA_GO("GO CC and MF, top 8 terms per direction by FDR")
p_GSEA_CCMF

# Selected immune, phagocytic and proton transport terms
GSEA_immune_CCMF = bind_rows(CC=GSEA_CC, MF=GSEA_MF, .id="GO") %>%
  filter(grepl("INTERFERON|COMPLEMENT|KAPPAB|_PHAGOCYT|_PHAGOSOM|_PHAGOLYSOSOM|_LYSOSOM|_ENDOLYSOSOM|_FC_RECEPTOR|SCAVENGER_RECEPTOR|PHOSPHATIDYLSERINE_BINDING",pathway) |
    pathway %in% c("GOCC_PROTON_TRANSPORTING_V_TYPE_ATPASE_COMPLEX","GOMF_PROTON_TRANSMEMBRANE_TRANSPORTER_ACTIVITY","GOMF_PROTON_CHANNEL_ACTIVITY"))
p_GSEA_immune_CCMF = plot_GSEA_GO(GSEA_immune_CCMF,"GO CC and MF, selected immune, phagocytic and proton transport terms")
p_GSEA_immune_CCMF

### Immune-related GO BP, CC and MF
plot_GSEA_immune = function(res, facets, subtitle){
  res %>% mutate(term = stringr::str_wrap(term,width=48)) %>%
    ggplot(aes(x=NES,y=reorder(term,NES),fill=logFDR))+
    geom_col(colour="grey65",linewidth=.23)+geom_vline(xintercept=0,colour="grey45")+
    scale_fill_gradient2(low="royalblue",mid="white",high="firebrick",midpoint=0,limits=function(x) c(-1,1)*max(abs(x)),name="Signed -log(FDR)")+
    geom_text(data=~filter(.x,padj<.05),x=0,label="*",size=5,vjust=.75)+
    facet_grid(facets,scales="free_y",space="free_y")+
    ggtitle("P6 contra vs P28 contra",subtitle)+xlab("Normalized Enrichment Score")+ylab(NULL)+
    theme_bw(base_size=14)+theme(plot.title=element_text(hjust=.5),
      axis.text.y=element_text(size=11.6,colour="black",lineheight=.86),axis.text.x=element_text(size=11.5,colour="black"),
      axis.title.x=element_text(size=13),strip.text.y=element_text(size=11.5,colour="black"),panel.spacing.y=grid::unit(5,"pt"),
      legend.position="bottom",legend.title=element_text(size=12),legend.text=element_text(size=10.5),
      legend.key.width=grid::unit(.32,"in"),legend.key.height=grid::unit(.17,"in"),
      legend.margin=margin(2,0,0,0),plot.margin=margin(10,12,7,12))
}
p_immune_BP = p_GSEA_immune$data %>% mutate(category = factor(category,levels=c("Complement","IFN","Lysosome","NF-kB","Phagocytosis"))) %>%
  plot_GSEA_immune(category~.,"GO BP, selected immune,\nphagocytic and lysosomal processes")
p_immune_CCMF = plot_GSEA_immune(p_GSEA_immune_CCMF$data,GO~.,"GO CC and MF, selected immune,\nphagocytic and proton transport terms")

pdf("../../../analysis/Immunity/SMARTseq2/contra_P6vsP28_ImmuneRelated.pdf",width=15.4,height=12.3)
p_immune_combined = ggpubr::ggarrange(p_immune_BP,p_immune_CCMF,ncol=2,nrow=1,widths=c(28,27))
print(p_immune_combined)
dev.off()

### Export gene DE and GSEA tables
outdir = "../../../analysis/Immunity/SMARTseq2"
dir.create(outdir, recursive=T, showWarnings=F)
write_contra = function(x, name){
  if("leadingEdge" %in% names(x)){
    x = x %>% mutate(Enriched_group = ifelse(NES>0,"P6_contra","P28_contra"),
      leadingEdge = vapply(leadingEdge,paste,character(1),collapse=",")) %>% relocate(Enriched_group,.after=NES)
  } else {
    x = x %>% dplyr::select(gene_name,change,logFC,logCPM,LR,PValue,FDR_tag,all_of(meta_contra$name)) %>%
      rename_with(~paste0("CPM_",gsub("-","_",.x)),all_of(meta_contra$name))
  }
  fwrite(x,file.path(outdir,paste0("P6_contra_vs_P28_contra_",name,".tsv")),sep="\t",na="NA")
}
write_contra(filter(out_contra,TE=="gene"),"edgeR_all_genes")
write_contra(DEgenes_contra,"edgeR_DE_genes")
write_contra(GSEA_contra,"GSEA_GO_BP_all")
write_contra(GSEA_contra_sig,"GSEA_GO_BP_significant")
write_contra(GSEA_CC,"GSEA_GO_CC_all")
write_contra(GSEA_CC_sig,"GSEA_GO_CC_significant")
write_contra(GSEA_MF,"GSEA_GO_MF_all")
write_contra(GSEA_MF_sig,"GSEA_GO_MF_significant")
write_contra(GSEA_immune,"GSEA_GO_BP_immune")
write_contra(GSEA_immune_CCMF,"GSEA_GO_CC_MF_immune")

### Save contra DE and GSEA results
counts_contra = counts_SIMPLE[,meta_contra$name]
save(meta_contra,counts_contra,out_contra,DEgenes_contra,ranks_contra,pathways,
     GSEA_contra,GSEA_contra_sig,GSEA_CC,GSEA_CC_sig,GSEA_MF,GSEA_MF_sig,GSEA_immune,GSEA_immune_CCMF,
     p_contra,p_DE_contra,p_GSEA_contra,p_GSEA_CCMF,p_GSEA_immune,p_GSEA_immune_CCMF,
     p_immune_BP,p_immune_CCMF,p_immune_combined,plot_GSEA_GO,plot_GSEA_immune,
     file=file.path(outdir,"Contra_P6vP28_DEanalysis_GSEAplot.RData"))
