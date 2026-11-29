'Run the PBMC scATAC-seq analysis. See README.md for setup and inputs.'
from pathlib import Path
from types import SimpleNamespace
import argparse
import importlib.util
import os
import subprocess


RUN_PEAK_CALLING = False
MACS_PROGRAM = "macs3"
SEED = 115
HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rscript", help="Rscript executable for the initial reference export")
    args = parser.parse_args()


    config = SimpleNamespace(
        HERE=HERE, ROOT=HERE, DATA=HERE / "data", PREPARED=HERE / "data" / "reference",
        OUT=HERE / ("results_recalled" if RUN_PEAK_CALLING else "results"),
        SEED=SEED, MACS_PROGRAM=MACS_PROGRAM,
    )
    packages = ["numpy", "pandas", "scipy", "sklearn", "statsmodels", "matplotlib",
                "h5py", "anndata", "scanpy", "igraph", "logomaker", "pyfaidx", "MOODS"]
    missing = [p for p in packages if importlib.util.find_spec(p) is None]
    if missing:
        raise RuntimeError("Missing Python packages: " + ", ".join(missing) + ". Install dependencies as described in README.md.")
    if RUN_PEAK_CALLING:
        if os.name == "nt":
            raise RuntimeError("Optional MACS peak calling requires Linux/WSL. Set RUN_PEAK_CALLING=False to skip it.")
        subprocess.run([MACS_PROGRAM, "--version"], check=True)

    import matplotlib
    matplotlib.use("Agg")

    import preprocessing
    import annotation
    import downstream


    preprocessing.prepare_workspace(config, args.rscript)
    atac = preprocessing.run_qc(config)
    activity = preprocessing.run_activity(config, atac)
    atac = preprocessing.run_clustering(config, atac)

    if RUN_PEAK_CALLING:
        atac = preprocessing.run_peak_recall(config, atac)

    atac = annotation.run_annotation(config, atac, activity)
    annotation.run_crosswalk(config, atac)
    da = downstream.run_differential(config, atac)
    downstream.run_motifs(config, atac, da)
    preprocessing.save_results(config, atac)


if __name__ == "__main__":
    main()
