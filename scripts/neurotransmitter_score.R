


library(Seurat)

# neurotransmitter list
neurotransmitter_list <- read_excel("ligand_receptor_categorization.xlsx")

# neurotransmitter score
seurat_objseurat_obj <- AddModuleScore(seurat_objseurat_obj,
                                 features = neurotransmitter_list,
                                 seed = 962,
                                 ctrl = 10,
                                 nbin = 22,
                                 assay = "RNA")

