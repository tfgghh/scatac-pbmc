'RNA-reference label transfer and cluster-label composition.'
import numpy as np
import pandas as pd
from scipy.io import mmread
from sklearn.utils.extmath import randomized_svd
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import normalize
import anndata as ad
import matplotlib.pyplot as plt
from preprocessing import scale_genes, plot_umap


def run_annotation(config, atac, activity):
    table_dir = config.OUT / "tables"
    figure_dir = config.OUT / "figures"

    print("II.5: Shared genes, mutual-neighbor anchors and label transfer", flush=True)
    ref_obs = pd.read_csv(config.PREPARED / "reference_cells.csv", index_col="barcode")
    ref_var = pd.read_csv(config.PREPARED / "reference_genes.csv", index_col="gene")
    ref_var["variable"] = ref_var.variable.astype(str).str.lower().eq("true")

    with (config.PREPARED / "reference_log_normalized.mtx").open("rb") as stream:
        normalized = mmread(stream, spmatrix=True).T.tocsr()
    ref = ad.AnnData(X=normalized, obs=ref_obs, var=ref_var)
    with (config.PREPARED / "reference_counts.mtx").open("rb") as stream:
        ref.layers["counts"] = mmread(stream, spmatrix=True).T.tocsr()
    if not ref.obs_names.is_unique or not ref.var_names.is_unique: raise ValueError("Duplicate RNA reference cell or gene identifiers.")
    if not ref.var.variable.any():
        raise ValueError("The RNA reference has no variable-gene annotations.")
    ref.uns["matrix_semantics"] = {"X": "original reference normalized RNA data", "counts": "original reference RNA counts"}
    ref.write_h5ad(config.PREPARED / "reference.h5ad", compression="gzip")
    scores, anchors = transfer_labels(activity, ref, atac, seed=config.SEED)
    atac.obs["predicted_id"] = scores.idxmax(axis=1)
    atac.obs["prediction_score_max"] = scores.max(axis=1)
    scores.to_csv(table_dir / "II5_label_scores.csv")
    anchors.to_csv(table_dir / "II5_anchors.csv", index=False)
    plot_umap(atac, "predicted_id", figure_dir / "II5_labels.png", "II.5: Predicted RNA labels")

    return atac


def run_crosswalk(config, atac):
    table_dir = config.OUT / "tables"
    figure_dir = config.OUT / "figures"

    print("II.6: Cluster-by-label heatmap", flush=True)
    cross = pd.crosstab(atac.obs.cluster, atac.obs.predicted_id)
    fractions = cross.div(cross.sum(axis=1), axis=0)
    cross.to_csv(table_dir / "II6_counts.csv")
    fractions.to_csv(table_dir / "II6_fractions.csv")
    fig, ax = plt.subplots(figsize=(11, 7))
    image = ax.imshow(fractions.to_numpy(), aspect="auto", cmap="Blues", vmin=0, vmax=1)
    ax.set_xticks(np.arange(len(fractions.columns)), fractions.columns, rotation=60, ha="right")
    ax.set_yticks(np.arange(len(fractions)), fractions.index)
    ax.set(xlabel="Predicted type", ylabel="ATAC cluster", title="II.6: Within-cluster label fractions")
    fig.colorbar(image, ax=ax, label="Fraction")
    fig.tight_layout(); fig.savefig(figure_dir / "II6_heatmap.png", dpi=180); plt.close(fig)


def transfer_labels(activity, ref, atac, n_dims=30, k_anchor=5, seed=115):
    'Transfer labels using cross-SVD mutual neighbors and LSI-distance weighting.\n\n    This simplified Python implementation differs from Seurat CCA anchor scoring.'
    genes = ref.var_names[ref.var["variable"].to_numpy(dtype=bool)].intersection(activity.var_names)
    if len(genes) < 500:
        raise ValueError("Fewer than 500 shared reference variable genes and ATAC activity genes.")
    r = scale_genes(ref[:, genes].X)
    q = scale_genes(activity[:, genes].X)

    u, _, vt = randomized_svd(r @ q.T / len(genes), n_components=min(n_dims, len(r)-1, len(q)-1),
                              n_iter=7, random_state=seed)
    r_embed, q_embed = normalize(u), normalize(vt.T)
    qr = NearestNeighbors(n_neighbors=min(k_anchor, len(r))).fit(r_embed).kneighbors(q_embed, return_distance=False)
    rq = NearestNeighbors(n_neighbors=min(k_anchor, len(q))).fit(q_embed).kneighbors(r_embed, return_distance=False)
    pairs = [(qi, int(ri)) for qi, neighbors in enumerate(qr) for ri in neighbors if qi in rq[ri]]
    if not pairs:
        raise ValueError("No mutual-neighbor anchors were found.")
    pairs = np.asarray(pairs)
    labels = pd.Index(sorted(ref.obs.celltype.unique()))
    label_ids = labels.get_indexer(ref.obs.celltype.iloc[pairs[:, 1]])

    lsi = atac.obsm["X_lsi_used"]
    distance, neighbor = NearestNeighbors(n_neighbors=min(50, len(pairs))).fit(lsi[pairs[:, 0]]).kneighbors(lsi)
    bandwidth = np.maximum(distance[:, -1:], 1e-8)
    weights = np.exp(-0.5 * (distance / bandwidth) ** 2)
    scores = np.zeros((atac.n_obs, len(labels)))
    for i in range(atac.n_obs):
        np.add.at(scores[i], label_ids[neighbor[i]], weights[i])
    scores /= scores.sum(axis=1, keepdims=True)
    score_table = pd.DataFrame(scores, index=atac.obs_names, columns=labels)
    anchors = pd.DataFrame({"atac_cell": atac.obs_names[pairs[:, 0]],
                            "rna_cell": ref.obs_names[pairs[:, 1]]})
    return score_table, anchors
