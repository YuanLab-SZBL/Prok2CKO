import re
from pathlib import Path
from random import Random
import numpy as np
import pandas as pd
import scprinter as scp
from scprinter.io import get_group_atac


REGION_CSV = "./gene_and_region.csv"
GROUP_NAMES = ["control", "CKO"]


def _balanced_groups(printer, cell_type, seed):
    cell_groups = {group: [] for group in GROUP_NAMES}
    for barcode, label, genotype in zip(
        printer.obs_names, printer.obs["type"][:], printer.obs["genotype"][:]
    ):
        if label == cell_type and genotype in cell_groups:
            cell_groups[genotype].append(barcode)

    n_cells = min(len(cells) for cells in cell_groups.values())
    if not n_cells:
        raise ValueError(f"{cell_type}: both control and CKO cells are required.")

    rng = Random(seed)
    print(f"{cell_type}: using {n_cells} cells per genotype")
    return [rng.sample(cell_groups[group], n_cells) for group in GROUP_NAMES]


def _target_regions(region_csv, cell_type):
    targets = pd.read_csv(region_csv).dropna(subset=["specific_region"])
    for row_id, target in enumerate(targets.itertuples(index=False), start=1):
        for region_id, interval in enumerate(target.specific_region.split(","), start=1):
            interval = interval.strip()
            if not interval:
                continue
            chrom, coordinates = interval.split(":", 1)
            start, end = map(int, coordinates.split("-", 1))
            if not chrom or not 0 <= start < end:
                raise ValueError(f"Invalid genomic interval: {interval}")
            region = pd.DataFrame(
                [(chrom, start, end)], columns=["Chromosome", "Start", "End"]
            )

            label = f"{cell_type}_{target.gene}_{target.peakType}"
            prefix = re.sub(r"[^A-Za-z0-9_.-]+", "_", label)
            key = f"{prefix}_row{row_id}_region{region_id}"
            yield key, region


def run_tn5_insertion(
    printer, cell_type, region_csv=REGION_CSV, output_dir="./results/tn5", seed=42
):
    """Export position-level insertion counts for one cell type."""
    grouping = _balanced_groups(printer, cell_type, seed)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    for key, region in _target_regions(region_csv, cell_type):
        insertions = get_group_atac(printer, grouping, region)
        chrom, start, end = region.iloc[0]
        pd.DataFrame({
            "chrom": chrom,
            "position": np.arange(start, end),
            "control": insertions[0],
            "CKO": insertions[1],
        }).to_csv(output_dir / f"{key}_tn5.csv", index=False)


def run_footprint_score(printer, cell_type, region_csv=REGION_CSV, seed=42, n_jobs=8):
    """Calculate multiscale footprints for one cell type."""
    grouping = _balanced_groups(printer, cell_type, seed)
    printer.load_disp_model()
    for key, region in _target_regions(region_csv, cell_type):
        scp.tl.get_footprint_score(
            printer, grouping, GROUP_NAMES, region,
            modes=np.arange(2, 101), n_jobs=n_jobs,
            save_key=f"{key}_footprint", backed=True, overwrite=True,
        )


def run_binding_score(printer, cell_type, region_csv=REGION_CSV, seed=42, n_jobs=8):
    """Calculate TF binding scores for one cell type."""
    grouping = _balanced_groups(printer, cell_type, seed)
    printer.load_disp_model()
    printer.load_bindingscore_model("TF", scp.datasets.pretrained_TFBS_model)
    for key, region in _target_regions(region_csv, cell_type):
        scp.tl.get_binding_score(
            printer, grouping, GROUP_NAMES, region,
            model_key="TF", contextRadius=100, n_jobs=n_jobs,
            save_key=f"{key}_binding", backed=True, overwrite=True,
        )


from scripts.score_scprinter import (
    run_tn5_insertion,
    run_footprint_score,
    run_binding_score,
)

cell_type = cell_type # the name of cell type

run_tn5_insertion(printer, cell_type)     # Tn5 insertion
run_footprint_score(printer, cell_type)  # Footprint score
run_binding_score(printer, cell_type)    # TF binding score