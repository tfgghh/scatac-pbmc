'B-cell differential accessibility, coverage and motif enrichment.'
import warnings
import numpy as np
import pandas as pd
from scipy import sparse, stats
from sklearn.neighbors import NearestNeighbors
from preprocessing import row_totals, fragments


def run_differential(config, atac):
    table_dir = config.OUT / "tables"
    figure_dir = config.OUT / "figures"
    fragment_path = config.DATA / "atac_pbmc_5k_v1_fragments.tsv.gz"

    print("II.7: Differential accessibility between B-cell states", flush=True)
    da, n_a, n_m = differential_peaks(atac)
    da.to_csv(table_dir / "II7_differential_peaks.csv", index=False)
    significant = da.loc[da.p_val_adj < .05]
    pd.DataFrame([dict(n_A=n_a, n_M=n_m, n_tested=len(da), n_significant=len(significant),
                      n_failed=int(da.p_val.isna().sum()))]).to_csv(table_dir / "II7_summary.csv", index=False)
    ranked = da.loc[da.p_val.notna()]
    if len(ranked) < 2: raise ValueError("Fewer than two peaks were tested successfully; inspect fit_status.")
    top = (significant if len(significant) >= 2 else ranked).head(2).peak.tolist()
    da.set_index("peak").loc[top].to_csv(table_dir / "II7_displayed_peaks.csv")
    plot_coverage(fragment_path, atac, top, figure_dir)
    detections = []
    for label in sorted(atac.obs.predicted_id.unique()):
        mask = atac.obs.predicted_id.to_numpy() == label
        values = atac.layers["counts"][mask][:, atac.var_names.get_indexer(top)]
        for peak, fraction in zip(top, np.asarray((values > 0).mean(axis=0)).ravel()):
            detections.append(dict(celltype=label, peak=peak, n_cells=int(mask.sum()), detected_fraction=fraction))
    pd.DataFrame(detections).to_csv(table_dir / "II7_detection_by_celltype.csv", index=False)

    return da


def run_motifs(config, atac, da):

    print("II.8: Motif enrichment and sequence logos", flush=True)
    motif_enrichment(atac, da, config.PREPARED, config.OUT, seed=config.SEED)


def differential_peaks(atac, group_a="Activated_Bcell", group_m="Memory_Bcell"):
    'Compare depth-only and depth-plus-peak binomial models by likelihood ratio.\n\n    Failed fits are recorded as missing p-values. Cells belong to one donor.'
    import statsmodels.api as sm
    from statsmodels.tools.sm_exceptions import PerfectSeparationError
    selected = atac.obs.predicted_id.isin([group_a, group_m]).to_numpy()
    labels = atac.obs.predicted_id.to_numpy()[selected]
    y = (labels == group_a).astype(float)
    if min(y.sum(), len(y)-y.sum()) < 20:
        raise ValueError("Each predicted B-cell group must contain at least 20 cells.")
    counts = atac.layers["counts"][selected].tocsr()
    values = atac.X[selected].tocsc()
    depth = row_totals(counts)
    z = (depth-depth.mean()) / depth.std() if depth.std() else np.zeros_like(depth)
    null_x = np.column_stack([np.ones(len(y)), z]) if depth.std() else np.ones((len(y), 1))
    with warnings.catch_warnings(record=True) as null_warnings:
        warnings.simplefilter("always")
        null = sm.GLM(y, null_x, family=sm.families.Binomial()).fit()
    if (not null.converged or not np.isfinite(null.llf)
            or any("separation" in str(w.message).lower() for w in null_warnings)):
        raise ValueError("The depth-only null model failed to converge.")
    a, m = y == 1, y == 0
    fa = np.asarray((counts[a] > 0).mean(axis=0)).ravel()
    fm = np.asarray((counts[m] > 0).mean(axis=0)).ravel()
    per10k = (sparse.diags(1e4 / depth) @ counts).tocsr()
    effect = np.asarray(per10k[a].mean(axis=0) - per10k[m].mean(axis=0)).ravel()
    tested = np.flatnonzero(np.maximum(fa, fm) >= 0.05)
    rows = []
    for j in tested:
        predictor = values[:, j].toarray().ravel()
        p, status = np.nan, "ok"
        try:
            design = np.column_stack([null_x, predictor])
            if np.linalg.matrix_rank(design) < design.shape[1]:
                raise ValueError("rank_deficient")
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                fit = sm.GLM(y, design, family=sm.families.Binomial()).fit(maxiter=100)
            if not fit.converged or not np.isfinite(fit.llf):
                raise ValueError("not_converged")
            if any("separation" in str(w.message).lower() for w in caught):
                raise ValueError("separation")
            p = stats.chi2.sf(max(0, 2 * (fit.llf-null.llf)), df=1)
            if caught:
                status = "; ".join(str(w.message) for w in caught)
        except (ValueError, np.linalg.LinAlgError, RuntimeError, PerfectSeparationError) as exc:
            status = str(exc)
        rows.append((atac.var_names[j], p, fa[j], fm[j], fa[j]-fm[j], effect[j], status))
    result = pd.DataFrame(rows, columns=["peak", "p_val", "fraction_A", "fraction_M",
                                         "detection_difference", "effect_per10k_difference", "fit_status"])

    result["p_val_adj"] = np.minimum(result.p_val * atac.n_vars, 1)
    return result.sort_values(["p_val_adj", "p_val"], na_position="last"), int(a.sum()), int(m.sum())


def plot_coverage(path, atac, peaks, out):
    'Plot fragment coverage within each peak and 5 kb flanks, normalized by group depth.'
    import matplotlib.pyplot as plt
    labels = sorted(atac.obs.predicted_id.unique())
    lookup = {cell: labels.index(label) for cell, label in atac.obs.predicted_id.items()}
    total_depth = atac.obs.groupby("predicted_id", observed=True).nCount_peaks.sum().reindex(labels).to_numpy()
    for number, peak in enumerate(peaks, 1):
        region = atac.var.loc[peak]
        left, right = max(0, int(region.start)-5000), int(region.end)+5000
        difference = np.zeros((len(labels), right-left+1), dtype=np.int64)
        for chrom, start, end, cell in fragments(path):
            group = lookup.get(cell)
            if group is not None and chrom == region.chrom and start < right and end > left:
                difference[group, max(start, left)-left] += 1
                difference[group, min(end, right)-left] -= 1
        coverage = np.cumsum(difference[:, :-1], axis=1) / total_depth[:, None] * 1e6
        fig, axes = plt.subplots(len(labels), 1, figsize=(11, max(5, len(labels))), sharex=True, squeeze=False)
        for i, label in enumerate(labels):
            axes[i, 0].fill_between(np.arange(left, right), coverage[i], alpha=.7)
            axes[i, 0].axvspan(region.start, region.end, alpha=.15, color="red")
            axes[i, 0].set_ylabel(label, rotation=0, ha="right", fontsize=7)
        axes[0, 0].set_title(f"{peak}: coverage per million group peak counts")
        axes[-1, 0].set_xlabel("hg19 position (0-based)")
        fig.tight_layout(); fig.savefig(out / f"II7_coverage_{number}.png", dpi=180, bbox_inches="tight"); plt.close(fig)


def motif_enrichment(atac, da, prepared, out, seed=115):
    'Scan both strands, match backgrounds and test enrichment separately by direction.'
    import MOODS.scan
    import MOODS.tools
    from pyfaidx import Fasta
    import logomaker
    import matplotlib.pyplot as plt
    from statsmodels.stats.multitest import multipletests
    b = atac.obs.predicted_id.isin(["Activated_Bcell", "Memory_Bcell"]).to_numpy()
    accessible = np.asarray((atac.layers["counts"][b] > 0).sum(axis=0)).ravel() >= max(1, int(np.ceil(.05*b.sum())))
    candidates = atac.var.loc[accessible].copy()
    motifs = pd.read_csv(prepared / "motifs.csv")
    fasta = Fasta(str(prepared / "hg19.fa"), as_raw=True, sequence_always_upper=True)
    try:
        sequences = [fasta[r.chrom][int(r.start):int(r.end)] for r in candidates.itertuples()]
    finally:
        fasta.close()
    if any(len(seq) != r.end-r.start for seq, r in zip(sequences, candidates.itertuples())):
        raise ValueError("Sequence lengths do not match peak coordinates; verify hg19.")
    candidates["GC"] = [(s.count("G")+s.count("C"))/len(s) for s in sequences]
    candidates["length"] = candidates.end-candidates.start
    candidates["count"] = np.asarray(atac.layers["counts"].sum(axis=0)).ravel()[accessible]

    bg = [0.25]*4


    matrices = []
    for motif_id in motifs.motif_id:
        pfm = np.loadtxt(prepared / "motifs" / f"{motif_id}.pfm", ndmin=2)
        if pfm.shape[0] != 4 or not np.isfinite(pfm).all() or (pfm < 0).any():
            raise ValueError(f"Invalid motif frequency matrix: {motif_id}")
        matrices.append(MOODS.tools.log_odds(pfm.tolist(), bg, .8))
    both = matrices + [MOODS.tools.reverse_complement(matrix, 4) for matrix in matrices]
    thresholds = [MOODS.tools.threshold_from_p(matrix, bg, 5e-5) for matrix in both]
    scanner = MOODS.scan.Scanner(7)
    scanner.set_motifs(both, bg, thresholds)
    hits = np.zeros((len(candidates), len(motifs)), dtype=bool)
    for i, sequence in enumerate(sequences):
        found = scanner.scan(sequence)
        hits[i] = [bool(found[j]) or bool(found[j+len(motifs)]) for j in range(len(motifs))]
    sig = da.loc[da.p_val_adj < .05]
    summary = []
    for direction in ("activated", "memory"):
        direction_mask = sig.effect_per10k_difference > 0 if direction == "activated" else sig.effect_per10k_difference < 0
        foreground = candidates.index.intersection(sig.loc[direction_mask, "peak"])
        if len(foreground) == 0:
            summary.append(dict(direction=direction, n_peaks=0, n_motifs_BH_005=None, status="not tested: no foreground"))
            continue

        features = candidates[["GC", "length", "count"]].to_numpy(float)
        features[:, 1:] = np.log1p(features[:, 1:])
        features = (features-features.mean(axis=0)) / np.maximum(features.std(axis=0), 1e-8)
        fi = candidates.index.get_indexer(foreground)
        pool = np.flatnonzero(~candidates.index.isin(foreground))
        if not len(pool): raise ValueError("No eligible motif background regions.")
        k = min(len(pool), max(1, int(np.ceil(10000/len(fi)))))
        neighbors = NearestNeighbors(n_neighbors=k).fit(features[pool]).kneighbors(features[fi], return_distance=False)
        bi = np.unique(pool[neighbors.ravel()])
        if len(bi) > 10000: bi = np.random.default_rng(seed).choice(bi, 10000, replace=False)
        observed, background = hits[fi].sum(axis=0), hits[bi].sum(axis=0)

        p = stats.hypergeom.sf(observed-1, len(fi)+len(bi), observed+background, len(fi))
        enrichment = motifs.copy()
        enrichment["observed"] = observed
        enrichment["background"] = background
        enrichment["fold_enrichment"] = np.divide(observed/len(fi), background/len(bi),
            out=np.full(len(motifs), np.inf), where=background > 0)
        enrichment.loc[(observed == 0) & (background == 0), "fold_enrichment"] = np.nan
        enrichment["pvalue"] = p
        enrichment["q_BH"] = multipletests(p, method="fdr_bh")[1]
        enrichment = enrichment.sort_values(["q_BH", "pvalue", "motif_id"])
        enrichment.to_csv(out / "tables" / f"II8_{direction}_motifs.csv", index=False)
        candidates.iloc[fi].to_csv(out / "tables" / f"II8_{direction}_foreground.csv")
        candidates.iloc[bi].to_csv(out / "tables" / f"II8_{direction}_background.csv")
        fig, axes = plt.subplots(1, 2, figsize=(10, 3))
        for ax, row in zip(axes, enrichment.head(2).itertuples()):
            pfm = np.loadtxt(prepared / "motifs" / f"{row.motif_id}.pfm") + .2
            probability = (pfm/pfm.sum(axis=0)).T
            information = probability * (2 + (probability*np.log2(probability)).sum(axis=1)[:, None])
            logomaker.Logo(pd.DataFrame(information, columns=list("ACGT")), ax=ax)
            ax.set_title(f"{row.name} ({row.motif_id})\nBH q={row.q_BH:.3g}")
        fig.suptitle(f"{direction}: top-ranked motifs, not necessarily significant")
        fig.tight_layout(); fig.savefig(out / "figures" / f"II8_{direction}_top2.png", dpi=180); plt.close(fig)
        summary.append(dict(direction=direction, n_peaks=len(fi), n_background=len(bi),
                            n_motifs_BH_005=int((enrichment.q_BH < .05).sum()),
                            status="small foreground; low power" if len(fi) < 10 else "tested"))
    pd.DataFrame(summary).to_csv(out / "tables" / "II8_summary.csv", index=False)
