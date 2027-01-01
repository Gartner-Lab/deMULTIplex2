"""Headless checks for the optional summary, diagnostic and PDF plots."""

import re
from pathlib import Path
from unittest.mock import Mock

import numpy as np
import pandas as pd
import pytest

import demultiplex2 as dm

mpl = pytest.importorskip("matplotlib")
mpl.use("Agg")
plt = pytest.importorskip("matplotlib.pyplot")


@pytest.fixture(scope="module")
def fitted():
    counts = dm.load_example().iloc[:384].copy()
    counts.loc["excluded"] = 0
    result = dm.demultiplex(counts, max_iter=2)
    x = np.linspace(-2, 2, len(result.assignments))
    xy = pd.DataFrame({"x": x, "y": np.sin(x)}, index=result.assignments.index)
    return result, xy


@pytest.fixture(autouse=True)
def no_figure_leaks():
    before = set(plt.get_fignums())
    yield
    leaked = set(plt.get_fignums()) - before
    for number in leaked:
        plt.close(number)
    assert not leaked, "Plotting left figures open"


def test_embedding_is_aligned_by_cell_id(fitted, monkeypatch):
    result, xy = fitted
    shuffled = xy.iloc[::-1].copy()
    shuffled.loc["excluded"] = [999, 999]
    monkeypatch.setattr(result, "compute_umap", Mock(side_effect=AssertionError("unexpected UMAP")))

    def points(embedding):
        fig = result.plot_summary(embedding=embedding)
        try:
            assert isinstance(fig, mpl.figure.Figure)
            return [
                c.get_offsets().copy()
                for ax in fig.axes
                for c in ax.collections
                if isinstance(c, mpl.collections.PathCollection)
            ]
        finally:
            plt.close(fig)

    expected = points(xy.to_numpy())
    actual = points(shuffled)
    assert len(actual) == len(expected) > 0
    for a, b in zip(actual, expected):
        np.testing.assert_allclose(a, b)
    np.testing.assert_allclose(np.unique(np.vstack(actual)[:, 0]), xy["x"])

    fig = result.plot_diagnostics("HTO_B", embedding=shuffled)
    try:
        assert isinstance(fig, mpl.figure.Figure)
        fig.canvas.draw()
    finally:
        plt.close(fig)


def test_invalid_coordinates_and_tags(fitted, tmp_path):
    result, xy = fitted
    values = xy.to_numpy()
    nonfinite = xy.copy()
    nonfinite.iloc[0, 0] = np.nan
    for bad in (
        xy.rename(index={xy.index[0]: "unknown"}),
        pd.concat([xy, xy.iloc[:1]]),
        values[:-1],
        values[:, 0],
        values[:, :1],
        np.column_stack([values, values[:, 0]]),
        nonfinite,
        np.full_like(values, np.inf),
    ):
        with pytest.raises(ValueError):
            result.plot_summary(embedding=bad)
    with pytest.raises(ValueError):
        result.plot_diagnostics("unknown", embedding=xy)
    path = tmp_path / "invalid.pdf"
    for tags in ([], ["unknown"], ["HTO_A", "HTO_A"]):
        with pytest.raises(ValueError):
            result.save_diagnostics(path, embedding=xy, tags=tags)
        assert not path.exists()


def test_pdf_page_count_reuse_and_overwrite(fitted, monkeypatch, tmp_path):
    result, xy = fitted
    compute = Mock(return_value=xy)
    monkeypatch.setattr(result, "compute_umap", compute)
    path = tmp_path / "diagnostics.pdf"
    saved = result.save_diagnostics(str(path), tags=["HTO_B", "HTO_A"])
    assert isinstance(saved, Path) and saved == path
    compute.assert_called_once()
    data = path.read_bytes()
    assert data.startswith(b"%PDF-")
    # Matplotlib writes page dictionaries outside compressed content streams.
    assert len(re.findall(rb"/Type\s*/Page\b", data)) == 3
    with pytest.raises(FileExistsError):
        result.save_diagnostics(path, embedding=xy)
    assert path.read_bytes() == data
    result.save_diagnostics(path, embedding=xy, overwrite=True)
    assert len(re.findall(rb"/Type\s*/Page\b", path.read_bytes())) == 1 + len(result.diagnostics)
    compute.assert_called_once()


def test_selected_tag_colours_and_log_filtering(fitted):
    result, xy = fitted
    tag = "HTO_B"
    fig = result.plot_diagnostics(tag, embedding=xy)
    cells = result.diagnostics[tag]
    # Each log panel filters only its own undefined values.
    main = [ax for ax in fig.axes if ax.get_xlabel()]
    assert len(main) == 6
    assert [len(ax.collections[0].get_offsets()) for ax in main[:4]] == [
        (cells["bc.umi"] > 0).sum(),
        (cells["bc.umi"] > 0).sum(),
        (cells["diff"] > 0).sum(),
        len(cells),
    ]
    assert len(main[4].collections[0].get_offsets()) == len(cells)
    grey = main[-1].collections[0].get_offsets()
    np.testing.assert_allclose(grey, xy.loc[result.probabilities[tag] <= 0.5].to_numpy())
    assert sum(len(c.get_offsets()) for c in main[-1].collections) == len(cells)


def test_plot_after_refit_uses_new_threshold(fitted):
    result, xy = fitted
    trial = result.refit_tag("HTO_B", 0.35)
    fig = trial.plot_diagnostics("HTO_B", embedding=xy)
    cosine = next(ax for ax in fig.axes if ax.get_ylabel() == "Cosine similarity")
    np.testing.assert_allclose(cosine.lines[0].get_ydata(), 0.35)
    assert result.fit_summary.at["HTO_B", "init_cos_cut"] == 0.5
