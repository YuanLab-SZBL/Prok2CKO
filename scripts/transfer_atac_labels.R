
# Rscript ./scripts/transfer_atac_labels.R


library(Seurat)

# Run from the repository root.
atac_expr <- data.table::fread("./snATAC_gene_matrix.csv", data.table = FALSE)
atac_meta <- read.csv("./data/snATAC_obs.csv", row.names = 1)
rna_data <- readRDS("./data/snRNA_seurat_obj.rds")

# Create Seurat Object
snATAC_seurat_obj <- CreateSeuratObject(
  counts = counts,
  project = "SeuratObject",
  meta.data = atac_meta[colnames(counts), , drop = FALSE]
)

snATAC_seurat_obj <- snATAC_seurat_obj %>%  NormalizeData() %>%   FindVariableFeatures(selection.method = "vst", nfeatures = 3000) %>%
  ScaleData() %>%   RunPCA(npcs = 50) %>%  FindNeighbors(dims = 1:30) %>%  FindClusters(resolution = 1) %>%  RunUMAP(dims = 1:30)

# Transfer the RNA reference's type labels to ATAC cells.
features <- SelectIntegrationFeatures(list(rna_data, snATAC_seurat_obj), nfeatures = 5000)
anchors <- FindTransferAnchors(
  reference = rna_data,
  query = snATAC_seurat_obj,
  normalization.method = "LogNormalize",
  reduction = "pcaproject",
  reference.reduction = "pca",
  features = features,
  dims = 1:50,
  k.anchor = 50,
  k.filter = 200,
  k.score = 30
)

predictions <- TransferData(
  anchorset = anchors,
  refdata = setNames(rna_data@meta.data[["cell.type"]], colnames(rna_data)),
  weight.reduction = snATAC_seurat_obj[["pca"]],
  dims = 1:50,
  k.weight = 50
)
snATAC_seurat_obj <- AddMetaData(snATAC_seurat_obj, metadata = predictions)
