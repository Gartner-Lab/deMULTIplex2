"""Write labeled outputs without dropping observations or touching expression data."""

import pandas as pd


def write_result(result, adata, key, overwrite):
    if not isinstance(key, str) or not key.strip() or "/" in key:
        raise ValueError("Choose a nonempty output key without a slash.")
    if getattr(adata, "is_view", False):
        raise ValueError("Copy the AnnData view before writing results.")
    ids = adata.obs_names
    expected = result.assignments.index.append(result.excluded_cells)
    if not ids.is_unique or len(ids) != len(expected) or not ids.isin(expected).all():
        raise ValueError(
            "AnnData must contain exactly the original cell IDs, including exclusions."
        )
    labels = result.assignments.reindex(ids).copy()
    for col in ("barcode_assign", "droplet_type", "final_assign"):
        labels[col] = pd.Categorical(labels[col])
    labels["excluded"] = ids.isin(result.excluded_cells)
    labels = labels.add_prefix(key + "_")
    matrices = {
        key + "_probabilities": result.probabilities.reindex(ids),
        key + "_residuals": result.residuals.reindex(ids),
    }
    clashes = set(labels).intersection(adata.obs) | set(matrices).intersection(adata.obsm)
    if clashes and not overwrite:
        raise ValueError(
            f"Output already exists: {sorted(clashes)}. Choose a new key or overwrite=True."
        )
    for name, matrix in matrices.items():
        adata.obsm[name] = matrix
    adata.obs[labels.columns] = labels
