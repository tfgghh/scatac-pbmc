'Input preparation, quality control, gene activity and ATAC clustering.'
from pathlib import Path
from bisect import bisect_left, bisect_right
from collections import Counter
from importlib.metadata import version
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import numpy as np
import pandas as pd
from scipy import sparse, stats
from sklearn.utils.extmath import randomized_svd
import anndata as ad


def run_qc(config):
    table_dir = config.OUT / "tables"

    print("II.1: Loading peak counts and filtering cells", flush=True)
    counts, cells, regions = read_10x(config.DATA / "atac_pbmc_5k_v1_filtered_peak_bc_matrix.h5")
    metadata = pd.read_csv(config.DATA / "atac_pbmc_5k_v1_singlecell.csv", index_col=0)
    if not metadata.index.is_unique or not cells.isin(metadata.index).all():
        raise ValueError("Cell metadata contains duplicate or missing barcodes.")
    metadata = metadata.loc[cells].copy()
    if metadata.passed_filters.isna().any(): raise ValueError("Missing passed_filters values.")
    keep = metadata.passed_filters.to_numpy() >= 5000
    pd.DataFrame({"population": ["called", "retained", "excluded"],
                  "n": [len(cells), int(keep.sum()), int((~keep).sum())]}).to_csv(table_dir / "II1_cell_counts.csv", index=False)
    metadata[["passed_filters"]].assign(retained=keep).to_csv(table_dir / "II1_cell_filter.csv")
    counts, metadata = counts[keep], metadata.loc[keep].copy()
    nonzero = np.asarray(counts.sum(axis=0)).ravel() > 0
    counts, regions = counts[:, nonzero], regions.loc[nonzero].copy()
    if np.any(row_totals(counts) == 0): raise ValueError("Zero-count cells in the peak matrix.")


    atac = ad.AnnData(X=counts.copy(), obs=metadata, var=regions)
    atac.layers["counts"] = counts.copy()
    atac.obs["nCount_peaks"] = row_totals(counts)
    atac.write_h5ad(config.OUT / "01_qc.h5ad", compression="gzip")
    return atac


def run_activity(config, atac):
    table_dir = config.OUT / "tables"
    fragment_path = config.DATA / "atac_pbmc_5k_v1_fragments.tsv.gz"

    print("II.2: Quantifying fragments over gene bodies and 2 kb upstream", flush=True)
    genes = pd.read_csv(config.PREPARED / "gene_regions.csv")
    activity_counts, symbols = gene_activity(fragment_path, genes, atac.obs_names)
    nonzero_genes = int((np.asarray(activity_counts.sum(axis=0)).ravel() > 0).sum())
    if nonzero_genes < 10000: raise ValueError("Unexpectedly few nonzero activity genes for this PBMC dataset.")
    activity = ad.AnnData(X=activity_counts.copy(), obs=atac.obs.copy(), var=pd.DataFrame(index=symbols))
    activity.layers["counts"] = activity_counts.copy()
    pd.DataFrame([dict(genes=len(symbols), nonzero_genes=nonzero_genes)]).to_csv(table_dir / "II2_activity_summary.csv", index=False)


    print("II.3: Normalizing and scaling gene activity", flush=True)
    activity.X, sf = log_normalize(activity.layers["counts"])
    activity.layers["scaled"] = scale_genes(activity.X)
    activity.uns["matrix_semantics"] = {"X": "log1p library-normalized gene activity",
        "counts": "fragment-overlap gene activity counts", "scaled": "gene-centered sample-SD scaled, upper-clipped at 10"}
    pd.DataFrame([dict(method="LogNormalize", scale_factor=sf)]).to_csv(table_dir / "II3_normalization.csv", index=False)
    activity.write_h5ad(config.OUT / "activity.h5ad", compression="gzip")
    return activity


def run_clustering(config, atac):
    table_dir = config.OUT / "tables"
    figure_dir = config.OUT / "figures"

    print("II.4: LSI, UMAP and clustering", flush=True)
    cluster_atac(atac, config.SEED).to_csv(table_dir / "II4_depth.csv", index=False)
    plot_umap(atac, "cluster", figure_dir / "II4_clusters.png", "II.4: Python Leiden clusters")


    return atac


def run_peak_recall(config, atac):
    table_dir = config.OUT / "tables"
    figure_dir = config.OUT / "figures"
    fragment_path = config.DATA / "atac_pbmc_5k_v1_fragments.tsv.gz"
    atac.obs["cluster_before_recall"] = atac.obs.cluster.astype(str)
    atac.obs[["cluster_before_recall"]].to_csv(table_dir / "II4_initial_clusters.csv")
    chrom_sizes = pd.read_csv(config.PREPARED / "chrom_sizes.csv").set_index("chrom").length.to_dict()
    old_index, old_n = RegionIndex(atac.var), atac.n_vars
    new_counts, new_regions = recall_peaks(atac, fragment_path, config.OUT / "peak_calling", chrom_sizes, config.MACS_PROGRAM)
    overlap = [bool(old_index.overlaps(r.chrom, r.start, r.end)) for r in new_regions.itertuples()]
    new_regions.assign(overlaps_10x=overlap).to_csv(table_dir / "II4_recalled_peaks.csv")
    pd.DataFrame([dict(original_peaks=old_n, recalled_peaks=len(new_regions),
        recalled_without_10x_overlap=int(np.sum(~np.asarray(overlap))))]).to_csv(table_dir / "II4_recall_summary.csv", index=False)
    sparse.save_npz(config.OUT / "peak_calling" / "peak_counts.npz", new_counts)
    new_regions.to_csv(config.OUT / "peak_calling" / "peak_regions.csv")
    atac.obs_names.to_series().to_csv(config.OUT / "peak_calling" / "cells.csv", index=False)
    atac = ad.AnnData(X=new_counts.copy(), obs=atac.obs.copy(), var=new_regions)
    atac.layers["counts"] = new_counts.copy()
    atac.obs["nCount_peaks"] = row_totals(new_counts)
    cluster_atac(atac, config.SEED).to_csv(table_dir / "II4_depth_recalled.csv", index=False)
    plot_umap(atac, "cluster", figure_dir / "II4_clusters_recalled.png", "II.4: After peak calling")

    return atac


def read_10x(path):
    'Read a single modern or legacy 10X H5 peak matrix.'
    import h5py
    def strings(x):
        return [s.decode() if isinstance(s, bytes) else str(s) for s in x]
    with h5py.File(path) as f:
        keys = [k for k in f if isinstance(f[k], h5py.Group) and "data" in f[k]]
        if len(keys) != 1:
            raise ValueError("Expected exactly one count matrix in the H5 input.")
        g = f[keys[0]]
        x = sparse.csc_matrix((g["data"][:], g["indices"][:], g["indptr"][:]),
                              shape=tuple(g["shape"][:]))
        cells = strings(g["barcodes"][:])
        if "features" in g:
            names = strings(g["features"]["id"][:])
        else:
            key = next((k for k in ("genes", "peaks", "gene_names") if k in g), None)
            if key is None:
                raise ValueError("Peak identifiers were not found in the H5 input.")
            names = strings(g[key][:])
    if len(set(cells)) != len(cells) or len(set(names)) != len(names):
        raise ValueError("Duplicate cell or peak identifiers.")
    regions = []
    for name in names:
        m = re.fullmatch(r"(.+?)(?::|-)(\d+)-(\d+)", name)
        if not m:
            raise ValueError(f"Unrecognized peak coordinates: {name}")
        chrom, start, end = m.groups()

        regions.append((chrom, max(0, int(start) - 1), int(end)))
    var = pd.DataFrame(regions, columns=["chrom", "start", "end"], index=names)
    var.index.name = "peak"
    return x.T.tocsr(), pd.Index(cells, name="barcode"), var


def prepare_inputs(config, rscript=None):
    'Export the Seurat reference and genomic resources when necessary.'
    required = ["reference_counts.mtx", "reference_log_normalized.mtx", "reference_cells.csv",
                "reference_genes.csv", "gene_regions.csv", "hg19.fa", "chrom_sizes.csv", "motifs.csv", "ready.csv"]
    import pandas as pd
    ready = all((config.PREPARED / name).exists() for name in required)
    if ready:
        with (config.DATA / "PBMC5k_scRNAseq-for-integration.rds").open("rb") as handle:
            md5 = hashlib.file_digest(handle, "md5").hexdigest()
        stamp = pd.read_csv(config.PREPARED / "ready.csv")
        if stamp.reference_md5.iloc[0] != md5:
            raise ValueError("The RNA reference changed. Run prepare_inputs.R again.")
        catalog = pd.read_csv(config.PREPARED / "motifs.csv")
        ready = all((config.PREPARED / "motifs" / f"{i}.pfm").exists() for i in catalog.motif_id)
    if ready:
        return

    rscript = rscript or os.environ.get("SCATAC_RSCRIPT") or shutil.which("Rscript")
    if not rscript and os.name == "nt":
        candidates = sorted(Path(os.environ.get("ProgramFiles", "C:/Program Files")).glob("R/R-*/bin/Rscript.exe"))
        if candidates: rscript = str(candidates[-1])
    if not rscript:
        raise FileNotFoundError("The initial Seurat RDS export requires R; specify its executable with --rscript.")
    print("Exporting the RNA reference, gene annotations, hg19 sequences and JASPAR2020 motifs.", flush=True)
    subprocess.run([rscript, "--encoding=UTF-8", str(config.HERE / "prepare_inputs.R")], cwd=config.ROOT, check=True)
    if not all((config.PREPARED / name).exists() for name in required):
        raise RuntimeError("Reference export is incomplete; inspect the R output.")


def prepare_workspace(config, rscript=None):
    'Check raw inputs, prepare reference resources and create output directories.'
    inputs = pd.read_csv(config.DATA / "manifest.csv")
    missing = [name for name in inputs.filename if not (config.DATA / name).exists()]
    if missing: raise FileNotFoundError("Download the required inputs first: " + ", ".join(missing))
    prepare_inputs(config, rscript)
    for name in ("tables", "figures"):
        (config.OUT / name).mkdir(parents=True, exist_ok=True)


def save_results(config, atac):
    table_dir = config.OUT / "tables"

    atac.uns["method"] = "Python TF-IDF/LSI + Leiden; simplified cross-SVD/MNN anchors; depth-adjusted LR; MOODS enrichment"
    atac.uns["seed"] = config.SEED
    atac.obs.to_csv(table_dir / "cell_metadata.csv")
    atac.write_h5ad(config.OUT / "pbmc_final.h5ad", compression="gzip")
    distributions = ["numpy", "pandas", "scipy", "scikit-learn", "statsmodels", "matplotlib",
                     "h5py", "anndata", "scanpy", "igraph", "logomaker", "pyfaidx", "MOODS-python"]
    (config.OUT / "environment.json").write_text(json.dumps({p: version(p) for p in distributions}, indent=2), encoding="utf-8")
    print(f"Analysis complete. Results: {config.OUT}", flush=True)


def gene_activity(path, gene_regions, cells):
    'Count overlapping fragments per gene interval and aggregate duplicate symbols.'
    region_counts = count_regions(path, gene_regions, cells)
    symbols = pd.Index(pd.unique(gene_regions.symbol), name="gene")
    mapping = sparse.csr_matrix((np.ones(len(gene_regions)),
        (np.arange(len(gene_regions)), symbols.get_indexer(gene_regions.symbol))),
        shape=(len(gene_regions), len(symbols)))
    return (region_counts @ mapping).tocsr(), symbols


def log_normalize(counts):
    'Normalize to median cell totals and apply log1p, preserving raw counts.'
    totals = row_totals(counts)
    if np.any(totals <= 0):
        raise ValueError("Zero-total activity cells cannot be normalized.")
    sf = float(np.median(totals))
    x = (sparse.diags(sf / totals) @ counts).tocsr()
    x.data = np.log1p(x.data)
    return x, sf


def scale_genes(x):
    'Center genes and divide by sample SD; set constants to zero and clip above 10.'
    x = x.toarray().astype(np.float32) if sparse.issparse(x) else np.asarray(x, dtype=np.float32).copy()
    sd = x.std(axis=0, ddof=1)
    sd[sd == 0] = 1
    return np.minimum((x - x.mean(axis=0)) / sd, 10).astype(np.float32)


def tfidf(counts):
    'Signac method 1: log1p(1e4 * TF * number_of_cells / peak_total).'
    totals = row_totals(counts)
    peak_totals = np.asarray(counts.sum(axis=0)).ravel()
    if np.any(totals <= 0) or np.any(peak_totals <= 0):
        raise ValueError("TF-IDF requires nonzero cell and peak totals.")
    x = (sparse.diags(1 / totals) @ counts @ sparse.diags(counts.shape[0] / peak_totals)).tocsr()
    x.data = np.log1p(x.data * 1e4)
    return x


def cluster_atac(atac, seed=115):
    'Compute 50 LSI components; use components 2-20 for UMAP and Leiden clustering.'
    import scanpy as sc
    if min(atac.shape) <= 50:
        raise ValueError("At least 51 cells and 51 peaks are required for 50-component LSI.")
    atac.X = tfidf(atac.layers["counts"])
    u, _, _ = randomized_svd(atac.X, n_components=50, n_iter=7, random_state=seed)

    sd = u.std(axis=0, ddof=1)
    if np.any(sd == 0):
        raise ValueError("A constant LSI component was found.")
    atac.obsm["X_lsi"] = (u - u.mean(axis=0)) / sd
    atac.obsm["X_lsi_used"] = atac.obsm["X_lsi"][:, 1:20]
    sc.pp.neighbors(atac, use_rep="X_lsi_used", n_neighbors=20, random_state=seed)
    sc.tl.umap(atac, random_state=seed)
    sc.tl.leiden(atac, resolution=0.6, key_added="cluster", flavor="igraph",
                 n_iterations=2, directed=False, random_state=seed)
    depth = np.log10(atac.obs.passed_filters.to_numpy())
    return pd.DataFrame({"component": np.arange(1, 51), "spearman_r":
                         [stats.spearmanr(atac.obsm["X_lsi"][:, i], depth).statistic for i in range(50)]})


def merge_regions(regions):
    'Merge overlapping or adjacent intervals within each chromosome.'
    merged = []
    for chrom, start, end in regions.sort_values(["chrom", "start", "end"]).itertuples(index=False, name=None):
        if merged and merged[-1][0] == chrom and start <= merged[-1][2]:
            merged[-1][2] = max(merged[-1][2], end)
        else:
            merged.append([chrom, int(start), int(end)])
    result = pd.DataFrame(merged, columns=["chrom", "start", "end"])
    result.index = pd.Index([f"{r.chrom}-{r.start+1}-{r.end}" for r in result.itertuples()], name="peak")
    return result


def recall_peaks(atac, fragment_path, directory, chrom_sizes, macs="macs3"):
    'Call peaks per cluster with MACS, merge and recount fragments.'
    program = shutil.which(macs) if not Path(macs).is_file() else macs
    if not program:
        raise FileNotFoundError("MACS executable not found. Install it or disable RUN_PEAK_CALLING.")
    directory.mkdir(parents=True, exist_ok=True)
    version = subprocess.run([program, "--version"], capture_output=True, text=True, check=True)
    (directory / "MACS_version.txt").write_text(version.stdout + version.stderr, encoding="utf-8")
    labels = atac.obs.cluster.astype(str)
    codes = {label: f"cluster_{i}" for i, label in enumerate(sorted(labels.unique()))}
    paths = {label: directory / f"{code}.bed" for label, code in codes.items()}
    handles = {label: path.open("w", encoding="utf-8") for label, path in paths.items()}
    cell_labels = labels.to_dict()
    try:
        for chrom, start, end, cell in fragments(fragment_path):
            if cell in cell_labels:
                handles[cell_labels[cell]].write(f"{chrom}\t{start}\t{end}\n")
    finally:
        for handle in handles.values(): handle.close()
    all_regions = []
    for label, bed in paths.items():
        code = codes[label]
        subprocess.run([program, "callpeak", "-t", str(bed), "-f", "BED", "-g", "2.7e9",
            "--nomodel", "--extsize", "200", "--shift", "-100", "-n", code,
            "--outdir", str(directory)], check=True)
        result_path = directory / f"{code}_peaks.narrowPeak"
        if not result_path.exists(): raise FileNotFoundError(result_path)
        if result_path.stat().st_size:
            table = pd.read_csv(result_path, sep="\t", header=None, usecols=[0, 1, 2])
            table.columns = ["chrom", "start", "end"]
            all_regions.append(table)
        bed.unlink()
    if not all_regions: raise ValueError("No peaks were called in any cluster.")
    merged = merge_regions(pd.concat(all_regions, ignore_index=True))
    nuclear = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
    valid = merged.chrom.isin(nuclear) & (merged.start >= 0) & (merged.end <= merged.chrom.map(chrom_sizes))
    merged = merged.loc[valid].copy()
    counts = count_regions(fragment_path, merged, atac.obs_names)
    nonzero = np.asarray(counts.sum(axis=0)).ravel() > 0
    merged, counts = merged.iloc[nonzero].copy(), counts[:, nonzero]
    if counts.shape[1] <= 50 or np.any(row_totals(counts) == 0):
        raise ValueError("Recalled peaks contain too few features or zero-count cells.")
    return counts, merged


def row_totals(x):
    'Return sparse matrix row sums as a one-dimensional array.'
    return np.asarray(x.sum(axis=1)).ravel()


class RegionIndex:
    'Index intervals by chromosome, retaining nested overlaps with prefix maxima.'
    def __init__(self, regions):
        self.lookup = {}
        frame = regions.reset_index(drop=True)
        for chrom, g in frame.groupby("chrom", sort=False):
            g = g.sort_values("start", kind="stable")
            self.lookup[chrom] = (g.start.tolist(), g.end.tolist(),
                                  np.maximum.accumulate(g.end).tolist(), g.index.tolist())

    def overlaps(self, chrom, start, end):
        if chrom not in self.lookup:
            return []
        starts, ends, max_ends, ids = self.lookup[chrom]
        lo, hi = bisect_right(max_ends, start), bisect_left(starts, end)
        return [ids[i] for i in range(lo, hi) if ends[i] > start]


def fragments(path):
    'Stream compressed fragments without loading the entire file into memory.'
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            cols = line.rstrip().split("\t")
            yield cols[0], int(cols[1]), int(cols[2]), cols[3]


def count_regions(path, regions, cells):
    'Count each overlapping fragment once per region and retained cell.'
    lookup = RegionIndex(regions)
    cell_index = {cell: i for i, cell in enumerate(cells)}
    counters = [Counter() for _ in range(len(regions))]
    for chrom, start, end, cell in fragments(path):
        i = cell_index.get(cell)
        if i is None:
            continue
        for j in lookup.overlaps(chrom, start, end):
            counters[j][i] += 1
    rows, cols, values = [], [], []
    for j, counter in enumerate(counters):
        for i, value in counter.items():
            rows.append(i); cols.append(j); values.append(value)
    return sparse.csr_matrix((values, (rows, cols)), shape=(len(cells), len(regions)), dtype=np.int32)


def plot_umap(atac, field, path, title):
    'Plot saved UMAP coordinates colored by a cell metadata field.'
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(10, 6))
    values = atac.obs[field].astype(str)
    for label in sorted(values.unique()):
        points = atac.obsm["X_umap"][values.to_numpy() == label]
        ax.scatter(points[:, 0], points[:, 1], s=3, label=label, rasterized=True)
    ax.set(xlabel="UMAP 1", ylabel="UMAP 2", title=title)
    ax.legend(loc="center left", bbox_to_anchor=(1, .5), markerscale=3, fontsize=7)
    fig.savefig(path, dpi=180, bbox_inches="tight"); plt.close(fig)
