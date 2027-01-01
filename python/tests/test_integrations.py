import numpy as np
import pandas as pd
import pytest
from scipy import sparse

import demultiplex2 as dm


def test_tag_reference_to_sparse_counts():
    ref = dm.load_multiseq_oligos()
    assert len(ref) == len(set(ref.values())) == 96
    cells = ["one", "two"]
    table = pd.DataFrame({"Cell": cells, "Sample": [ref["A1"], ref["H12"]], "UMI": ["x", "y"]})
    counts = dm.align_tags(table, ref)
    assert counts.loc["one", "A1"] == counts.loc["two", "H12"] == 1
    assert list(counts.columns) == list(ref)


def test_anndata_roundtrip(tmp_path):
    ad = pytest.importorskip("anndata")
    x = dm.load_example().iloc[:384].copy()
    x.loc["empty"] = 0
    a = ad.AnnData(X=np.zeros((len(x), 1)), obs=pd.DataFrame(index=x.index))
    a.obsm["HTO"] = x
    r = dm.demultiplex(a, tag_key="HTO", max_iter=2, inplace=True)
    assert a.obs.loc["empty", "demultiplex2_excluded"]
    assert pd.isna(a.obs.loc["empty", "demultiplex2_final_assign"])
    assert a.obsm["demultiplex2_residuals"].loc["empty"].isna().all()
    assert len(r.assignments) == 384
    with pytest.raises(ValueError, match="exists"):
        r.write_to_adata(a)
    b = a[::-1].copy()
    r.write_to_adata(b, key="rerun")
    assert b.obsm["rerun_probabilities"].index.equals(b.obs_names)
    pd.testing.assert_frame_equal(
        b.obsm["rerun_probabilities"].loc[r.assignments.index], r.probabilities
    )
    with pytest.raises(ValueError, match="original cell IDs"):
        r.write_to_adata(b[1:].copy())
    filename = tmp_path / "calls.h5ad"
    b.write_h5ad(filename)
    restored = ad.read_h5ad(filename)
    assert restored.obs_names.equals(b.obs_names)
    assert restored.obs["rerun_excluded"].sum() == 1
    assert (restored.X == 0).all()


def test_sparse_anndata():
    ad = pytest.importorskip("anndata")
    x = dm.load_example().iloc[:384]
    a = ad.AnnData(X=np.zeros((len(x), 1)), obs=pd.DataFrame(index=x.index))
    a.obsm["HTO"] = sparse.csr_matrix(x)
    r = dm.demultiplex(a, tag_key="HTO", tag_names=x.columns, max_iter=2)
    pd.testing.assert_frame_equal(r.probabilities, dm.demultiplex(x, max_iter=2).probabilities)
    assert len(a.obs.columns) == 0


def test_optional_umap():
    pytest.importorskip("umap")
    r = dm.demultiplex(dm.load_example().iloc[:384], max_iter=2)
    before = r.umap_input.copy()
    xy = r.compute_umap(n_neighbors=15, n_jobs=1, n_epochs=20)
    assert xy.shape == (384, 2)
    assert xy.index.equals(before.index)
    assert np.isfinite(xy.to_numpy()).all()
    pd.testing.assert_frame_equal(r.umap_input, before)
