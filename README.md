# PBMC scATAC-seq analysis in Python

A modular workflow for quality control, gene activity, ATAC clustering, RNA-reference label transfer, differential accessibility and motif enrichment. The workflow uses the 10x Genomics `atac_pbmc_5k_v1` dataset and the STAT115 RNA reference.

## Repository layout

| File | Purpose |
| --- | --- |
| `run_analysis.py` | Entry point and analysis settings |
| `preprocessing.py` | Input preparation, cell filtering, gene activity, TF-IDF/LSI and clustering |
| `annotation.py` | Reference label transfer and cluster-label heatmap |
| `downstream.py` | Differential peaks, coverage and motif enrichment |
| `download_data.py` | Download inputs and verify size and SHA256 |
| `prepare_inputs.R` | Export the supplied Seurat RDS and genomic resources once |
| `setup.R` | Install the R packages used for input export |
| `requirements.txt` | Pinned Python dependencies |
| `data/manifest.csv` | Input URLs, sizes and checksums |

## Environment

- Python 3.12.
- R 4.5.x and Bioconductor 3.22 for initial resource export.
- Approximately 730 MB of downloaded inputs, a 3.3 GB exported hg19 FASTA and additional space for dependencies and results. A machine with 32 GB RAM is suitable for this dataset.
- MOODS contains a C++ extension. Linux/WSL is the most straightforward installation target. Windows requires a compatible Visual C++ build environment. For MSVC, set `CL=/std:c++14 /permissive- /utf-8` while installing MOODS.

## Run

Run these commands from the repository root using an activated Python environment:

```sh
python -m pip install -r requirements.txt
Rscript setup.R
python download_data.py
python run_analysis.py
```

Create a local environment with `python -m venv .venv` if needed, then activate it using the command appropriate to your shell. If Rscript is outside PATH, pass its executable with `python run_analysis.py --rscript /path/to/Rscript`.

The first run calls `prepare_inputs.R` to export the RNA reference matrices, gene intervals, hg19 sequence and JASPAR2020 motifs into `data/reference/`. Subsequent runs reuse these resources after checking the RNA reference checksum. Re-run the export when changing annotation or motif resources. R exports inputs only; the ATAC analysis and figures are computed in Python. Each execution recomputes the analysis and overwrites its own output files.

## Analysis

1. Retain cells with `passed_filters >= 5000`, align metadata by barcode and remove zero-count peaks.
2. Count fragments overlapping protein-coding gene bodies plus strand-aware 2 kb upstream regions. Aggregate duplicate gene symbols.
3. Normalize gene activity to median cell totals, apply log1p, then center and scale genes.
4. Apply Signac-style method-1 TF-IDF, compute 50 LSI components, use components 2-20 for a 20-neighbor graph, UMAP and Leiden clustering at resolution 0.6.
5. Use shared RNA variable genes, cross-SVD mutual-neighbor anchors and ATAC LSI-distance weights to transfer reference labels.
6. Tabulate cluster-by-label counts and within-cluster proportions.
7. Compare Activated B and Memory B cells using a depth-adjusted binomial likelihood-ratio test. Use a 5% detection threshold and Bonferroni correction over all assay peaks. Report detection proportions and per-10,000-count mean differences.
8. Scan both strands with MOODS and JASPAR2020 human CORE motifs. Match backgrounds by GC content, length and total counts; perform hypergeometric enrichment with BH correction separately for each direction.

This Python implementation differs from Seurat/Signac in graph construction, clustering, anchor scoring, background matching and motif scanning. In particular, Leiden and the simplified cross-SVD anchor method do not reproduce Seurat SLM/CCA numerically. Gene activity estimates accessibility rather than directly measured RNA expression. The one-donor comparison supports exploratory cell-level interpretation.

Optional cluster-specific peak recall is disabled by default. Enable `RUN_PEAK_CALLING` in `run_analysis.py` only with MACS installed on Linux/WSL. Recalled-peak outputs are written to `results_recalled/`.

## Outputs

Results are written to `results/`:

- `01_qc.h5ad`, `activity.h5ad`, `pbmc_final.h5ad`: filtered counts, gene activity and final annotated peak data.
- `figures/`: cluster and label UMAPs, composition heatmap, two coverage plots and direction-specific motif logos.
- `tables/`: cell counts, label scores, anchors, differential peaks, detection fractions and motif statistics.
- `environment.json`: installed package versions.

Cells are rows and features are columns. Raw counts remain in `layers["counts"]`; the final ATAC `X` stores TF-IDF values. Interpret motif rankings together with BH q-values. Sequence enrichment alone does not establish transcription-factor binding.

## Data and method sources

- [10x Genomics PBMC v1.0 dataset](https://www.10xgenomics.com/datasets/5-k-peripheral-blood-mononuclear-cells-pbm-cs-from-a-healthy-donor-v-1-0-1-1-standard-1-2-0)
- [STAT115 HW5 Part II](https://github.com/stat115/Homework_2020/blob/master/HW5/code/STAT115_HW5_2020.Rmd) and [Lab09 RNA reference](https://github.com/stat115/Lab_2020/tree/master/Lab09/scrna_source)
- [Signac](https://stuartlab.org/signac/), [Scanpy](https://scanpy.readthedocs.io/), [MOODS](https://github.com/jhkorhonen/MOODS) and [JASPAR](https://jaspar.elixir.no/)

Input data, database assets and upstream software retain their respective licenses and attribution requirements. They are downloaded separately and are excluded from this repository. No license grant for upstream materials is implied by this repository.
