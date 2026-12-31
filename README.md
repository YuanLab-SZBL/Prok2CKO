# Prok2CKO

Analysis scripts for comparing Prok2 conditional knockout (CKO) and control samples using single-nucleus RNA-seq and ATAC-seq data. The workflows cover cell-type label transfer, differential chromatin accessibility, locus-level ATAC profiling, neurotransmitter-related module scoring, and cell–cell communication inference.

## Workflows

| Workflow | Script | Result |
| --- | --- | --- |
| Transfer snRNA-seq labels to snATAC-seq | [`transfer_atac_labels.R`](scripts/transfer_atac_labels.R) | Seurat object with transferred cell-type labels and prediction scores |
| Test differential accessibility by cell type | [`diff_atac_peaks.py`](scripts/diff_atac_peaks.py) | BED files in `./peak_diff/` |
| Compute Tn5 insertions, footprints, and TF binding scores | [`score_scprinter.py`](scripts/score_scprinter.py) | Tn5 insertion CSVs in `./results/tn5/` and score files in the scPrinter project |
| Score neurotransmitter-related gene sets | [`neurotransmitter_score.R`](scripts/neurotransmitter_score.R) | Module scores in Seurat cell metadata |
| Build the custom CellChat database | [`build_cellchat_db.R`](scripts/build_cellchat_db.R) | `CellChatDB.custom` in the active R session |
| Infer cell–cell communication | [`run_cellchat.R`](scripts/run_cellchat.R) | One `cellchat` object per run |

## Software and inputs

Run the examples from the repository root. Install only the packages required for the workflow you plan to run.

- **R** — Seurat and data.table for label transfer, Seurat and readxl for module scoring, and CellChat for communication analysis.
- **Python** — SnapATAC2 for differential accessibility, and scPrinter, NumPy, and pandas for locus-level profiling. Use a scPrinter environment with access to the dispersion and pretrained TF binding models.

| Workflow | Expected input |
| --- | --- |
| Label transfer | `./snATAC_gene_matrix.csv`, `./data/snATAC_obs.csv`, and `./data/snRNA_seurat_obj.rds`. The RNA reference contains `cell.type` metadata and a `pca` reduction with at least 50 components. ATAC metadata row names are cell barcodes. |
| Differential accessibility | One `./atac_data/atac_<cell_type>/_dataset.h5ads` per cell type, with `genotype` metadata and peak calls under `uns["macs3"]`. The script uses the mm10 genome. |
| scPrinter | An initialized `printer` object with `type` and `genotype` metadata, and `./gene_and_region.csv` with columns `gene`, `peakType`, and `specific_region`. Use `chr:start-end` for intervals and commas to separate multiple intervals in a field. |
| Module scoring | `./ligand_receptor_categorization.xlsx` and a Seurat object with an RNA assay. Convert the workbook rows into a list of gene-symbol vectors, one vector per module. |
| CellChat | `interaction_input.csv` and `gene_input.csv` under `./cellphonedb_V5/v5.0.0/`. Load a Seurat object as `seurat_obj`, with an RNA assay and `genotype` and `cell.type` metadata. |

## Run the analyses

### Transfer cell-type labels

The script expects `counts` in the active R session as a gene-by-cell matrix. If the CSV has one row per cell and the barcode in its first column, run:

```r
atac <- data.table::fread("./snATAC_gene_matrix.csv", data.table = FALSE)
rownames(atac) <- atac[[1]]
counts <- t(as.matrix(atac[, -1, drop = FALSE]))
source("./scripts/transfer_atac_labels.R")
```

The result is available as `snATAC_seurat_obj`.

### Test differential accessibility

```sh
python ./scripts/diff_atac_peaks.py
```

The script compares `CKO` with `control` for each cell type and skips groups with fewer than 10 cells per genotype. BED files include the peaks returned by the test in both directions.

### Compute Tn5 insertions, footprints, and TF binding scores

Before importing the script, move its example block at the end into the notebook or session where `printer` is initialized. Then run any of the three functions independently:

```python
from scripts.score_scprinter import (
    run_tn5_insertion,
    run_footprint_score,
    run_binding_score,
)

cell_type = "VGLUT1_IT"
run_tn5_insertion(printer, cell_type)
run_footprint_score(printer, cell_type)
run_binding_score(printer, cell_type)
```

Each function uses the smaller genotype group to set the number of cells per group. With the same `printer`, cell type, and seed, the three functions reuse the same cell selection. Score keys end in `_footprint` and `_binding`.

### Score neurotransmitter-related modules

In the module-scoring script, use `readxl::read_excel()` to read the workbook, pass the list of gene-symbol vectors to `AddModuleScore()`, and use the name of the Seurat object loaded in your R session.

### Infer cell–cell communication

In the database builder, ensure the gene annotation table has the `Symbol` field expected by CellChat, and include the `agonist`, `antagonist`, `co_A_receptor`, and `co_I_receptor` columns in the interaction table. These fields can be initialized as empty strings when those annotations are unavailable.

With `seurat_obj` loaded, set `genotype_to_run` in the script and run:

```r
source("./scripts/run_cellchat.R")
```

The script defaults to `CKO`, sources the custom database builder, and returns the inferred network in `cellchat`.
