

# Rscript ./scripts/run_cellchat.R

library(CellChat)

genotype_to_run <- "CKO" 

# Build the custom database from prepared CellPhoneDB tables. 
source("./scripts/build_cellchat_db.R")

# Select one genotype and use cell.type to group cells.
metadata <- seurat_obj@meta.data
keep <- which(trimws(metadata$genotype) == genotype_to_run)
if (!length(keep)) stop("No cells found for genotype: ", genotype_to_run)
cells <- subset(seurat_obj, cells = rownames(metadata)[keep])

cellchat <- createCellChat(object = cells, group.by = "cell.type", assay = "RNA")
cellchat@DB <- CellChatDB.custom

cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(
  cellchat, raw.use = TRUE, population.size = FALSE, trim = 0.05
)
cellchat <- filterCommunication(cellchat, min.cells = 5)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
