"""Optional, post-fit diagnostic figures. Classification never imports Matplotlib."""

from pathlib import Path
from shutil import copyfileobj
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

try:
    from matplotlib import colormaps
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import LinearSegmentedColormap, Normalize
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D
except ImportError as error:
    raise ImportError("Install the 'plots' extra or matplotlib to draw diagnostics.") from error


_INK = "#152f44"
_MUTED = "#476073"
_LINE = "#d8e2e7"
_TEAL = "#007f78"
_OTHER = "#c9d3da"
_COUNTS = ("#52657b", _TEAL, "#7853b3", "#e38821")
_TAGS = ("#2465a2", "#009780", "#e08226", "#8752b1", "#bb436f", "#579738", "#3899bd", "#c74830")
_SCALE = LinearSegmentedColormap.from_list(
    "tag_score", ["#264985", "#228d9c", "#f1d071", "#ef7a40", "#b8203e"]
)


def check_tag(result, tag):
    if not isinstance(tag, str) or tag not in result.diagnostics:
        raise ValueError(f"Unknown tag: {tag!r}.")


def coordinates(result, embedding):
    """Align by cell ID before converting a labeled embedding to a numeric array."""
    cells = result.assignments.index
    if not result.probabilities.index.equals(cells) or not result.residuals.index.equals(cells):
        raise ValueError("The result tables have inconsistent cell order.")
    if embedding is None:
        embedding = result.compute_umap()
    if isinstance(embedding, pd.DataFrame):
        if not embedding.index.is_unique or not cells.isin(embedding.index).all():
            raise ValueError("Embedding must have a unique row for every retained cell ID.")
        embedding = embedding.loc[cells]
    xy = np.asarray(embedding)
    if xy.shape != (len(cells), 2) or xy.dtype.kind not in "iuf" or not np.isfinite(xy).all():
        raise ValueError("Embedding must contain two finite numeric coordinates per retained cell.")
    return xy


def _page(title, subtitle, category):
    # Unmanaged figures work in headless workflows without changing pyplot's current figure.
    fig = Figure(figsize=(15, 9), facecolor="white")
    fig.text(
        0.055, 0.957, f"deMULTIplex2     /     {category}", color=_TEAL, fontsize=10, weight="bold"
    )
    fig.text(0.054, 0.91, title, color=_INK, fontsize=22, weight="bold", parse_math=False)
    fig.text(0.055, 0.877, subtitle, color=_MUTED, fontsize=11, parse_math=False)
    fig.add_artist(
        Line2D([0.055, 0.972], [0.85, 0.85], color=_LINE, lw=1, transform=fig.transFigure)
    )
    return fig


def _count_key(fig, left, *, selected=False):
    title = "Positive tags per cell  ·  F" if selected else "Positive tags per cell"
    fig.text(left, 0.943, title, color=_INK, fontsize=11, weight="bold")
    entries = list(zip(["0", "1", "2", "3+"], _COUNTS))
    if selected:
        entries = entries[1:] + [("Other cells", _OTHER)]
    for i, (label, color) in enumerate(entries):
        x = left + i * 0.048
        fig.add_artist(
            Line2D(
                [x + 0.005],
                [0.901],
                marker="o",
                markersize=8,
                color=color,
                transform=fig.transFigure,
            )
        )
        fig.text(x + 0.016, 0.901, label, color=_INK, va="center", fontsize=10)


def _format(ax, xlabel, ylabel):
    ax.set_xlabel(xlabel, color=_INK, fontsize=10, labelpad=4)
    ax.set_ylabel(ylabel, color=_INK, fontsize=10, labelpad=5)
    ax.tick_params(colors=_MUTED, labelsize=9, length=3, width=0.65)
    ax.spines[["top", "right"]].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#91a6b3")
    ax.grid(color="#eaf0f2", linewidth=0.65)
    ax.set_axisbelow(True)
    ax.margins(0.05)


def _panel(fig, spec, letter, title):
    box = spec.get_position(fig)
    fig.text(box.x0, box.y1 + 0.014, letter, color=_TEAL, weight="bold", fontsize=13)
    fig.text(box.x0 + 0.019, box.y1 + 0.014, title, color=_INK, weight="bold", fontsize=12)


def _points(ax, xy, colors, *, size=5, alpha=0.75):
    ax.scatter(
        xy[:, 0], xy[:, 1], c=colors, s=size, alpha=alpha, edgecolors="none", rasterized=True
    )


def _map(fig, spec, xy):
    ax = fig.add_subplot(spec)
    _format(ax, "UMAP 1", "UMAP 2")
    ax.set_aspect("equal", adjustable="datalim")
    # Establish consistent limits even if the foreground is a small subset.
    ax.update_datalim(xy)
    ax.autoscale_view()
    return ax


def _counts(ax, xy, counts, positive=None):
    if positive is None:
        positive = np.ones(len(xy), dtype=bool)
    else:
        _points(ax, xy[~positive], _OTHER, size=4, alpha=0.52)
    for level, color in enumerate(_COUNTS):
        keep = positive & (np.minimum(counts, 3) == level)
        if keep.any():
            _points(ax, xy[keep], color, size=6 if level > 1 else 5, alpha=0.85)


def summary(result, xy):
    calls = result.assignments
    labels = calls["barcode_assign"]
    totals = calls["droplet_type"].value_counts()
    subtitle = "   ·   ".join(
        f"{totals.get(k, 0):,} {k}s" for k in ("singlet", "multiplet", "negative")
    )
    fig = _page("Sample assignments", subtitle, "OVERVIEW")
    fig.text(
        0.51,
        0.915,
        f"{len(calls):,} cells   ·   {len(result.diagnostics)} tags",
        ha="center",
        color=_INK,
        fontsize=13,
        weight="bold",
    )
    _count_key(fig, 0.765)
    grid = fig.add_gridspec(1, 2, left=0.065, right=0.969, top=0.768, bottom=0.117, wspace=0.16)
    _panel(fig, grid[0], "A", "Singlet assignments")
    _panel(fig, grid[1], "B", "Number of positive tags")
    ax = _map(fig, grid[0], xy)
    _points(ax, xy[labels.isna().to_numpy()], _OTHER, alpha=0.62)
    tags = result.probabilities.columns
    palette = (
        _TAGS if len(tags) <= len(_TAGS) else colormaps["turbo"](np.linspace(0.05, 0.95, len(tags)))
    )
    for tag, color in zip(tags, palette):
        keep = labels.eq(tag).fillna(False).to_numpy(dtype=bool)
        if keep.any():
            _points(ax, xy[keep], color, size=6, alpha=0.85)
        if keep.sum() > 50:
            ax.text(
                *np.median(xy[keep], axis=0),
                tag,
                ha="center",
                va="center",
                fontsize=10,
                color=_INK,
                weight="bold",
                parse_math=False,
                bbox={
                    "boxstyle": "round,pad=0.25",
                    "facecolor": "white",
                    "edgecolor": "none",
                    "alpha": 0.92,
                },
            )
    _counts(_map(fig, grid[1], xy), xy, calls["barcode_count"].to_numpy())
    fig.text(
        0.055,
        0.03,
        "A   Gray points are multiplets and negatives. Labels mark tags with more than 50 singlets.",
        color=_MUTED,
        fontsize=10,
    )
    return fig


def _scatter(fig, spec, x, y, score, xlabel, ylabel):
    """Use the same finite observations for the scatter and its two histograms."""
    sub = spec.subgridspec(
        2, 2, height_ratios=[1, 7], width_ratios=[8, 1], hspace=0.04, wspace=0.04
    )
    ax = fig.add_subplot(sub[1, 0])
    _format(ax, xlabel, ylabel)
    valid = np.isfinite(x) & np.isfinite(y)
    if not valid.any():
        ax.text(
            0.5,
            0.5,
            "No finite observations",
            transform=ax.transAxes,
            color=_MUTED,
            ha="center",
            va="center",
        )
        return ax
    x, y = x[valid], y[valid]
    ax.scatter(
        x,
        y,
        c=score[valid],
        s=4,
        alpha=0.67,
        edgecolors="none",
        vmin=0,
        vmax=1,
        cmap=_SCALE,
        rasterized=True,
    )
    for values, hist, direction in (
        (x, fig.add_subplot(sub[0, 0], sharex=ax), "vertical"),
        (y, fig.add_subplot(sub[1, 1], sharey=ax), "horizontal"),
    ):
        hist.hist(values, bins=40, color="#91adb9", orientation=direction, linewidth=0)
        hist.set_axis_off()
    return ax


def diagnostics(result, tag, xy):
    d = result.diagnostics[tag]
    if not d.index.equals(result.assignments.index):
        raise ValueError(f"Inconsistent cell order in diagnostics for {tag}.")
    prob = result.probabilities[tag].to_numpy()
    positive = prob > result._options.prob_cut
    counts = result.assignments["barcode_count"].to_numpy()
    n, singlets = positive.sum(), (positive & (counts == 1)).sum()
    subtitle = f"{n:,} positive cells   ·   {singlets:,} singlets   ·   {n - singlets:,} multiplets"
    fig = _page(tag, subtitle, "TAG DIAGNOSTICS")
    fig.text(
        0.415,
        0.943,
        "Cosine (A)   ·   Posterior probability (B–E)",
        fontsize=11,
        weight="bold",
        color=_INK,
    )
    bar = fig.colorbar(
        ScalarMappable(norm=Normalize(0, 1), cmap=_SCALE),
        cax=fig.add_axes([0.415, 0.903, 0.238, 0.013]),
        orientation="horizontal",
        ticks=[0, 0.5, 1],
    )
    bar.outline.set_visible(False)
    bar.ax.tick_params(labelsize=9, colors=_MUTED, length=0)
    _count_key(fig, 0.739, selected=True)
    grid = fig.add_gridspec(
        2, 3, left=0.062, right=0.966, top=0.78, bottom=0.118, hspace=0.51, wspace=0.285
    )
    with np.errstate(divide="ignore"):
        y = np.log(d["bc.umi"].to_numpy())
        total = np.log(d["tt.umi"].to_numpy())
        other = np.log(d["diff"].to_numpy())
    cos = d["cos.umi"].to_numpy()
    residual = result.residuals[tag].to_numpy()
    residual_name = (
        "Randomized quantile residual"
        if result._options.residual_type == "rqr"
        else "Pearson residual"
    )
    _panel(fig, grid[0, 0], "A", "Initialization")
    ax = _scatter(fig, grid[0, 0], y, cos, cos, "ln(tag UMIs)", "Cosine similarity")
    cutoff = result.fit_summary.at[tag, "init_cos_cut"]
    ax.axhline(cutoff, color=_INK, lw=1, ls="--")
    for i, (letter, title, values, label) in enumerate(
        (
            ("B", "Selected tag", y, "ln(tag UMIs)"),
            ("C", "All other tags", other, "ln(other tag UMIs)"),
            ("D", "Model residuals", residual, residual_name),
        ),
        1,
    ):
        spec = grid[i // 3, i % 3]
        _panel(fig, spec, letter, title)
        _scatter(fig, spec, total, values, prob, "ln(total tag UMIs)", label)
    _panel(fig, grid[1, 1], "E", "Posterior probability")
    _panel(fig, grid[1, 2], "F", "Positive cells by tag count")
    order = np.argsort(prob, kind="stable")
    _points(_map(fig, grid[1, 1], xy), xy[order], _SCALE(prob[order]))
    _counts(_map(fig, grid[1, 2], xy), xy, counts, positive)
    status = result.fit_summary.at[tag, "status"]
    note = {"failed": "No successful fit", "fallback": "Last successful fit"}.get(status, "")
    footer = (
        f"{len(d):,} cells    ·    A   Dashed line at starting cosine cutoff {cutoff:g}"
        f"    ·    F   Color shows tag count for cells with posterior > {result._options.prob_cut:g}"
    )
    fig.text(0.055, 0.024, footer, color=_MUTED, fontsize=10)
    if note:
        fig.text(0.97, 0.024, note, ha="right", color="#b8203e", weight="bold")
    return fig


def save(result, path, embedding, tags, overwrite):
    path = Path(path).expanduser()
    if path.suffix.lower() != ".pdf":
        raise ValueError("Choose a .pdf file for the diagnostic report.")
    if not overwrite and path.exists():
        raise FileExistsError(path)
    if tags is None:
        tags = list(result.diagnostics)
    elif isinstance(tags, (set, frozenset)):
        raise ValueError("Provide tags in the desired page order.")
    else:
        tags = [tags] if isinstance(tags, str) else list(tags)
    if not tags:
        raise ValueError("Choose at least one tag.")
    for tag in tags:
        check_tag(result, tag)
    if len(set(tags)) != len(tags):
        raise ValueError("Choose unique tags for the report.")
    xy = coordinates(result, embedding)
    # Stream one page at a time. Commit only a fully rendered report.
    with TemporaryDirectory(dir=path.parent) as folder:
        report = Path(folder) / "diagnostics.pdf"
        with PdfPages(report, metadata={"Title": "deMULTIplex2 sample assignments"}) as pdf:
            for tag in [None, *tags]:
                fig = summary(result, xy) if tag is None else diagnostics(result, tag, xy)
                pdf.savefig(fig, dpi=165)
                fig.clear()
        if overwrite:
            report.replace(path)
        else:
            with report.open("rb") as source, path.open("xb") as destination:
                copyfileobj(source, destination)
    return path
