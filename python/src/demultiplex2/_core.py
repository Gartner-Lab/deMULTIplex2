"""Matrix classification, labeled results and single-tag refitting."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from ._em import Options, TagFit, fit_tag
from ._input import cutoffs, number, prepare
from ._nb import FitError
from ._rng import RRNG


@dataclass(repr=False)
class DemultiplexResult:
    """Cell labels and model outputs. Rows follow input order after zero filtering.

    Both coefficient tables have one row per tag. Diagnostics retain uncapped
    residuals and the per-cell statistics from the last successful iteration.
    Keep these frames intact for refitting. Use copies for downstream edits.
    """

    assignments: pd.DataFrame
    probabilities: pd.DataFrame
    residuals: pd.DataFrame
    coefficients: pd.DataFrame
    positive_coefficients: pd.DataFrame
    diagnostics: dict[str, pd.DataFrame]
    fit_summary: pd.DataFrame
    excluded_cells: pd.Index
    _options: Options = field(repr=False)
    _rng_states: dict[str, np.ndarray] = field(repr=False)
    _rng_end: np.ndarray = field(repr=False)

    def __repr__(self):
        return (
            f"DemultiplexResult({len(self.assignments)} cells, "
            f"{len(self.diagnostics)} tags, {len(self.excluded_cells)} excluded)"
        )

    @property
    def umap_input(self):
        """The cells-by-tags residual matrix, ready for clustering or embedding."""
        return self.residuals

    def refit_tag(self, tag: str, init_cos_cut: float) -> DemultiplexResult:
        """Return an updated result, replaying only this tag's original random stream.

        Other fits stay fixed. A fresh multi-tag run with a changed cutoff may
        use different random draws for later tags. Failed trials raise FitError
        without changing the original result.
        """
        if tag not in self.diagnostics:
            raise ValueError(f"Unknown tag: {tag!r}.")
        cutoff = number(init_cos_cut, "init_cos_cut", upper=1)
        cells, tags = self.probabilities.axes
        if (
            list(self.diagnostics) != list(tags)
            or not self.fit_summary.index.equals(tags)
            or not self.coefficients.index.equals(tags)
            or not self.positive_coefficients.index.equals(tags)
            or not self.assignments.index.equals(cells)
            or any(not df.index.equals(cells) for df in self.diagnostics.values())
        ):
            raise ValueError("Inconsistent cell or tag order. Use the complete original result.")
        rng = RRNG(1)
        rng.set_state(self._rng_states[tag])
        data = self.diagnostics[tag]
        totals = data["tt.umi"].to_numpy()
        replacement = fit_tag(
            tag,
            cells,
            data["bc.umi"].to_numpy(),
            data["cos.umi"].to_numpy(),
            totals,
            self._options.fit_rows(totals),
            cutoff,
            self._options,
            rng,
        )
        if not replacement.iterations:
            raise FitError(
                f"No successful fit for {tag} at this cutoff. Original result unchanged."
            )

        previous = self.fit_summary
        fits = {}
        for name in tags:
            if name == tag:
                fits[name] = replacement
            else:
                fits[name] = TagFit(
                    self.diagnostics[name].copy(),
                    self.coefficients.loc[name].to_numpy(),
                    self.positive_coefficients.loc[name].to_numpy(),
                    previous.at[name, "iterations"],
                    previous.at[name, "change"],
                    previous.at[name, "status"],
                )
        new_cuts = previous["init_cos_cut"].to_dict()
        new_cuts[tag] = cutoff
        return _assemble(
            cells,
            tags,
            fits,
            new_cuts,
            self.excluded_cells,
            self._options,
            self._rng_states,
            self._rng_end,
        )

    def write_to_adata(self, adata, *, key="demultiplex2", overwrite=False):
        """Store calls in obs and tag matrices in obsm, matched by cell ID."""
        from ._anndata import write_result

        write_result(self, adata, key, overwrite)

    def compute_umap(self, *, n_neighbors=30, seed=1, **kwargs):
        """Embed the residual matrix using the optional umap-learn package."""
        from ._downstream import compute_umap

        return compute_umap(self.umap_input, n_neighbors, seed, **kwargs)

    def plot_summary(self, *, embedding=None):
        """Return a Matplotlib figure of singlet assignments and positive tag counts.

        Supply a two-column DataFrame indexed by cell ID or a numeric array
        in retained-cell order. By default compute a fresh residual UMAP.
        """
        from . import _plots

        return _plots.summary(self, _plots.coordinates(self, embedding))

    def plot_diagnostics(self, tag, *, embedding=None):
        """Return a six-panel figure for one tag using the same values as R.

        Supply coordinates as in plot_summary to reuse a previous embedding.
        Only the count panels omit cells with undefined natural logarithms.
        """
        from . import _plots

        _plots.check_tag(self, tag)
        return _plots.diagnostics(self, tag, _plots.coordinates(self, embedding))

    def save_diagnostics(self, path, *, embedding=None, tags=None, overwrite=False):
        """Write a summary and one diagnostic page per tag to a PDF and return its path.

        A single UMAP is computed for the report unless coordinates are supplied.
        Use tags to select one tag or an ordered sequence of tag names.
        """
        from . import _plots

        return _plots.save(self, path, embedding, tags, overwrite)

    def cluster_labels(self, clusters):
        """Return the most frequent singlet tag per cluster, with ties explicit."""
        from ._downstream import cluster_labels

        return cluster_labels(self.assignments, clusters)


def _assemble(cells, tags, fits, cuts, excluded, opt, states, end):
    diagnostics = {tag: fit.frame for tag, fit in fits.items()}
    probs = np.column_stack([df["post1"] for df in diagnostics.values()])
    column = "rqr" if opt.residual_type == "rqr" else "pearson_residual"
    residuals = np.column_stack([df[column] for df in diagnostics.values()])
    if column == "rqr":
        residuals[np.isnan(residuals)] = 0.0
        finite = residuals[np.isfinite(residuals)]
        if finite.size:
            residuals[np.isposinf(residuals)] = finite.max() + 1
            residuals[np.isneginf(residuals)] = finite.min() - 1

    called = probs > opt.prob_cut
    n = called.sum(axis=1)
    kind = np.select([n == 0, n == 1], ["negative", "singlet"], default="multiplet")
    single = n == 1
    barcode = np.full(len(cells), None, dtype=object)
    barcode[single] = tags.to_numpy()[called[single].argmax(axis=1)]
    assignments = pd.DataFrame(
        {
            "barcode_assign": barcode,
            "barcode_count": n,
            "droplet_type": kind,
            "final_assign": np.where(single, barcode, kind),
        },
        index=cells,
    )
    columns = ["intercept", "slope", "theta"]
    summary = pd.DataFrame(
        {
            "init_cos_cut": [cuts[name] for name in tags],
            "iterations": [f.iterations for f in fits.values()],
            "change": [f.change for f in fits.values()],
            "status": [f.status for f in fits.values()],
        },
        index=tags,
    )
    return DemultiplexResult(
        assignments,
        pd.DataFrame(probs, index=cells, columns=tags),
        pd.DataFrame(residuals, index=cells, columns=tags),
        pd.DataFrame([f.negative for f in fits.values()], index=tags, columns=columns),
        pd.DataFrame([f.positive for f in fits.values()], index=tags, columns=columns),
        diagnostics,
        summary,
        excluded,
        opt,
        states,
        end,
    )


def demultiplex(
    counts,
    *,
    cell_names=None,
    tag_names=None,
    init_cos_cut=0.5,
    max_iter=10,
    converge_threshold=1e-3,
    prob_cut=0.5,
    min_cell_fit=10,
    max_cell_fit=10_000,
    min_quantile_fit=0.05,
    max_quantile_fit=0.95,
    residual_type="rqr",
    seed=1,
    tag_key=None,
    inplace=False,
) -> DemultiplexResult:
    """Assign sample labels from raw, cells-by-tags UMI counts.

    Pass a DataFrame, a NumPy array, a SciPy sparse matrix, or AnnData with
    tag_key naming an obsm entry. Arrays accept explicit cell_names and
    tag_names. Rows with no counts are recorded in result.excluded_cells.

    init_cos_cut accepts a scalar, a sequence in tag order, or a mapping
    of overrides. Missing keys default to 0.5. Each tag stops when the
    absolute change in the summed mixture log score is strictly below
    converge_threshold or max_iter is reached. Positive and negative groups
    are sampled separately after quantile filtering. np.inf disables the cap.
    prob_cut controls only the final calls. residual_type is 'rqr' or 'pearson'.

    The local seed does not affect NumPy's global random state. No embedding
    or plots are generated. With AnnData, inplace=True additionally writes
    the aligned results to obs and obsm, refusing to overwrite existing keys.
    """
    adata = None
    if tag_key is not None:
        if (
            not hasattr(counts, "obsm")
            or not isinstance(tag_key, str)
            or tag_key not in counts.obsm
        ):
            raise ValueError("tag_key must name an existing AnnData.obsm entry.")
        if cell_names is not None:
            raise ValueError("AnnData supplies cell_names through obs_names.")
        adata = counts
        counts = adata.obsm[tag_key]
        if isinstance(counts, pd.DataFrame):
            if not counts.index.equals(adata.obs_names):
                raise ValueError("Tag count rows must match AnnData.obs_names.")
        else:
            cell_names = adata.obs_names
    elif inplace or hasattr(counts, "obsm"):
        raise ValueError("Specify tag_key to use a raw tag matrix in AnnData.obsm.")

    if residual_type not in ("rqr", "pearson"):
        raise ValueError("residual_type must be 'rqr' or 'pearson'.")
    opt = Options(
        number(max_iter, "max_iter", integer=True),
        number(converge_threshold, "converge_threshold"),
        number(prob_cut, "prob_cut", upper=1),
        number(min_cell_fit, "min_cell_fit", integer=True),
        number(max_cell_fit, "max_cell_fit", integer=True, allow_inf=True),
        number(min_quantile_fit, "min_quantile_fit", upper=1),
        number(max_quantile_fit, "max_quantile_fit", upper=1),
        residual_type,
    )
    if opt.min_quantile_fit > opt.max_quantile_fit:
        raise ValueError("min_quantile_fit cannot exceed max_quantile_fit.")
    rng = RRNG(seed)
    x = prepare(counts, cell_names, tag_names)
    cuts = cutoffs(init_cos_cut, x.tags)
    rows = opt.fit_rows(x.totals)
    fits, states = {}, {}
    for i, tag in enumerate(x.tags):
        y = x.column(i)
        states[tag] = rng.get_state()
        fits[tag] = fit_tag(tag, x.cells, y, y / x.norms, x.totals, rows, cuts[tag], opt, rng)
    result = _assemble(x.cells, x.tags, fits, cuts, x.excluded, opt, states, rng.get_state())
    if inplace:
        result.write_to_adata(adata)
    return result
