"""Example counts and downstream analysis of fitted cells."""

from importlib.resources import files
from inspect import signature

import numpy as np
import pandas as pd


def load_example() -> pd.DataFrame:
    """Return raw counts for 15,113 cells and 8 tags from Stoeckius et al. (2018)."""
    path = files("demultiplex2").joinpath("data", "stoeckius_pbmc.tsv.gz")
    with path.open("rb") as stream:
        return pd.read_csv(stream, sep="\t", compression="gzip", index_col=0)


def load_multiseq_oligos() -> dict[str, str]:
    """Return the R package's MULTI-seq sample indices keyed by well name."""
    path = files("demultiplex2").joinpath("data", "multiseq_oligos.tsv")
    with path.open("rb") as stream:
        table = pd.read_csv(stream, sep="\t", dtype=str, keep_default_na=False)
    return dict(zip(table["well"], table["index"]))


def compute_umap(matrix, n_neighbors, seed, **kwargs):
    if not isinstance(n_neighbors, (int, np.integer)) or not 2 <= n_neighbors < len(matrix):
        raise ValueError("n_neighbors must be between 2 and the number of retained cells minus 1.")
    if not np.isfinite(matrix.to_numpy()).all():
        raise ValueError("UMAP requires finite residuals. Inspect fit_summary for failed tags.")
    try:
        from umap import UMAP
    except ImportError as error:
        raise ImportError(
            "Install the 'umap' extra or umap-learn to compute an embedding."
        ) from error
    # Keep the layout stable across umap-learn's change of default optimizer.
    if "compatibility_layout" in signature(UMAP).parameters:
        kwargs.setdefault("compatibility_layout", True)
    kwargs.setdefault("n_jobs", 1)
    model = UMAP(n_neighbors=n_neighbors, random_state=seed, **kwargs)
    xy = model.fit_transform(matrix.to_numpy())
    return pd.DataFrame(
        xy, index=matrix.index, columns=[f"UMAP_{j + 1}" for j in range(xy.shape[1])]
    )


def cluster_labels(assignments, clusters):
    if isinstance(clusters, pd.Series):
        if not clusters.index.is_unique:
            raise ValueError("Provide unique cell IDs for cluster labels.")
        groups = clusters.reindex(assignments.index)
    else:
        if np.ndim(clusters) != 1 or len(clusters) != len(assignments):
            raise ValueError("Supply one cluster per retained cell.")
        groups = pd.Series(clusters, index=assignments.index)
    if groups.isna().any() or groups.astype(str).str.strip().eq("").any():
        raise ValueError("Supply a nonempty cluster for every retained cell.")
    labels = {}
    for group, calls in assignments["barcode_assign"].groupby(groups, sort=False, observed=True):
        n = calls.dropna().value_counts()
        if n.empty:
            labels[group] = "No singlets"
        else:
            top = sorted(n.index[n == n.max()])
            labels[group] = top[0] if len(top) == 1 else "Tie " + " / ".join(top)
    return pd.Series(labels, name="dominant_barcode").rename_axis("cluster")
