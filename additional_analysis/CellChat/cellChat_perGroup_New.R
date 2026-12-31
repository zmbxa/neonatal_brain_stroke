dir.create("analysis/cell_chat", showWarnings = FALSE)
setwd("analysis/cell_chat/")
load("../DE_analysis/DE_pseudoBulk.RData")

### try cell chat for each age-time
library(CellChat)
library(patchwork)
library(Seurat)
# library(patchwork)

## Set the ligand-receptor interaction database
CellChatDB <- CellChatDB.mouse
showDatabaseCategory(CellChatDB)

dplyr::glimpse(CellChatDB$interaction)
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling", key = "annotation") # use Secreted Signaling

### ---- anno overview ----
mouse_rmDB = subset(mouse, cell_anno != "Doublet")

mouse_rmDB$cell_anno_official = mouse_rmDB$cell_anno
mouse_rmDB$cell_anno_official[mouse_rmDB$cell_anno %in% c("Endo_1","Endo")] = "EC"
mouse_rmDB$cell_anno_official[mouse_rmDB$cell_anno %in% c("Mgc_Inflam","Mgc_mitotic","Mgc")] = "MGC"
mouse_rmDB$cell_anno_official[mouse_rmDB$cell_anno %in% c("Macro")] = "MΦ"
mouse_rmDB$cell_anno_official[mouse_rmDB$cell_anno %in% c("Mono")] = "Monocyte"
mouse_rmDB$cell_anno_official[mouse_rmDB$cell_anno %in% c("Asc")] = "ASC"
mouse_rmDB$cell_anno_official[mouse_rmDB$cell_anno %in% c("Opc")] = "OPC"
mouse_rmDB$cell_anno_official[mouse_rmDB$cell_anno %in% c("Ogc")] = "OGC"

######### CellChat
cellChat_resList = sapply(unique(mouse_rmDB$group), function(gr){
  print(gr)
  tmp_so = subset(mouse_rmDB,group == gr & cell_anno != "Doublet")
  data.input = tmp_so[["RNA"]]@layers$data
  
  labels <- tmp_so$cell_anno_official
  # meta_0 = meta  ##  save my meta used before
  meta <- data.frame(labels = labels, row.names = names(labels)) # create a dataframe of the cell labels
  
  
  ## Create a cellchat_P62h object
  cellchat <- createCellChat(object = tmp_so, group.by = "cell_anno_official", assay = "RNA")
  
  cellchat@DB <- CellChatDB.use
  
  ## Preprocessing the expression data for cell-cell communication analysis
  # subset the expression data of signaling genes for saving computation cost
  cellchat <- subsetData(cellchat) # This step is necessary even if using the whole database
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  
  ## *** Part II: Inference of cell-cell communication network ***
  # Compute the communication probability and infer cellular communication network
  cellchat <- computeCommunProb(cellchat, type = "triMean")
  #> triMean is used for calculating the average gene expression per cell group. 
  
  cellchat <- filterCommunication(cellchat, min.cells = 10)
  
  # Infer the cell-cell communication at a signaling pathway level
  cellchat <- computeCommunProbPathway(cellchat)
  
  # Calculate the aggregated cell-cell communication network
  cellchat <- aggregateNet(cellchat)
  
  return(cellchat)
},simplify = F)


save(cellChat_resList,file="cellChat_res_refinedAnno.RData")
