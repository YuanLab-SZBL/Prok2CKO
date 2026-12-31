from pathlib import Path
import snapatac2 as snap

INPUT_DIR = Path("./atac_data")
OUTPUT_DIR = Path("./peak_diff")
MIN_CELLS = 10


def run_diff_peaks():
    datasets = sorted(INPUT_DIR.glob("atac_*/_dataset.h5ads"))
    if not datasets:
        raise FileNotFoundError(f"No atac_*/_dataset.h5ads files in {INPUT_DIR}")
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    for dataset_path in datasets:
        cell_type = dataset_path.parent.name[len("atac_"):]
        data = snap.read_dataset(str(dataset_path))
        try:
            genotype = data.obs["genotype"]
            cko = (genotype == "CKO").to_numpy()
            control = (genotype == "control").to_numpy()
            n_cko, n_control = cko.sum(), control.sum()
            if min(n_cko, n_control) < MIN_CELLS:
                print(f"{cell_type}: skipped (CKO={n_cko}, control={n_control})")
                continue

            peaks = snap.tl.merge_peaks(data.uns["macs3"], snap.genome.mm10)
            peak_matrix = snap.pp.make_peak_matrix(data, use_rep=peaks["Peaks"])

            try:
                result = snap.tl.diff_test(
                    peak_matrix, cell_group1=cko, cell_group2=control, min_pct=0.01
                )
            except Exception as error:
                print(f"{cell_type}: differential test failed ({error})")
                continue

            if len(result) == 0:
                print(f"{cell_type}: no peaks returned")
                continue

            bed_path = OUTPUT_DIR / f"diff_peaks_diff_{cell_type}.bed"
            with bed_path.open("w", encoding="utf-8", newline="\n") as bed:
                for peak in result["feature name"]:
                    chrom, interval = peak.rsplit(":", 1)
                    start, end = interval.split("-", 1)
                    bed.write(f"{chrom}\t{start}\t{end}\n")
            print(f"{cell_type}: wrote {len(result)} peaks to {bed_path}")
        finally:
            data.close()


if __name__ == "__main__":
    run_diff_peaks()
