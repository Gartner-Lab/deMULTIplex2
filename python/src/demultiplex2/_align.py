"""Count distinct UMIs after matching observed sample tags to references."""

from collections import defaultdict
from collections.abc import Mapping
from numbers import Real

import numpy as np
import pandas as pd
from scipy import sparse


def _strings(values, field):
    if isinstance(values, (str, bytes, set, frozenset)) or not hasattr(values, "__iter__"):
        raise ValueError(f"{field} must be an ordered collection of strings.")
    values = list(values)
    if any(not isinstance(s, str) or not s for s in values) or len(set(values)) != len(values):
        raise ValueError(f"{field} must contain unique, nonempty strings.")
    return values


def _tag_indices(observed, references, distance):
    """Map each unique sequence once. A negative index means no unique match."""
    indices = pd.Index(references).get_indexer(observed)
    if not distance:
        return indices

    by_length = defaultdict(list)
    for j, ref in enumerate(references):
        if len(ref) >= distance:
            by_length[len(ref)].append(j)
    unmatched = defaultdict(list)
    for i in np.flatnonzero(indices < 0):
        width = len(observed[i])
        if width in by_length:
            unmatched[width].append(i)

    for width, rows in unmatched.items():
        cols = np.asarray(by_length[width])
        # One Unicode code point per position. Compare equal-length strings
        # only and keep each working distance matrix under ~1M entries.
        ref = np.asarray([references[j] for j in cols], dtype=f"U{width}")
        ref = ref.view(np.uint32).reshape(-1, width)
        batch = max(1, 1_000_000 // max(len(cols), width))
        for start in range(0, len(rows), batch):
            chunk = np.asarray(rows[start : start + batch])
            reads = np.asarray(observed[chunk], dtype=f"U{width}").view(np.uint32)
            reads = reads.reshape(-1, width)
            differences = np.zeros((len(chunk), len(cols)), dtype=np.int32)
            for k in range(width):
                differences += reads[:, k, None] != ref[:, k]
            hits = differences == distance
            unique = hits.sum(axis=1) == 1
            indices[chunk[unique]] = cols[hits.argmax(axis=1)[unique]]
    return indices


def align_tags(read_table, tag_ref, *, filter_cells=None, max_dist=1) -> pd.DataFrame:
    """Return a sparse integer DataFrame of cells by tags, as in R alignTags().

    read_table must have Cell, Sample and UMI columns. Supply tag_ref as an
    ordered mapping from tag names to sequences, or a sequence list for
    automatic names Tag1, Tag2, etc. Exact matches always win. Otherwise
    only a unique reference at exactly max_dist mismatches is accepted.
    Set max_dist to zero for exact matching only.

    With filter_cells, rows follow the specified order and include missing
    cells as zeros. Otherwise cells follow first appearance, excluding null
    or empty IDs and the 16-G barcode. Reads with missing fields are skipped.
    UMIs are deduplicated within each cell and corrected tag.
    """
    required = ("Cell", "Sample", "UMI")
    if not isinstance(read_table, pd.DataFrame) or any(
        list(read_table.columns).count(field) != 1 for field in required
    ):
        raise ValueError("read_table must have exactly one Cell, Sample and UMI column each.")
    if (
        isinstance(max_dist, (bool, np.bool_))
        or not isinstance(max_dist, Real)
        or not np.isfinite(max_dist)
        or max_dist < 0
        or max_dist != int(max_dist)
    ):
        raise ValueError("max_dist must be a nonnegative integer.")
    if isinstance(tag_ref, Mapping):
        tags = _strings(tag_ref.keys(), "tag_ref names")
        references = _strings(tag_ref.values(), "tag_ref sequences")
    else:
        references = _strings(tag_ref, "tag_ref sequences")
        tags = [f"Tag{i + 1}" for i in range(len(references))]
    if not references:
        raise ValueError("Provide at least one sequence in tag_ref.")

    cell = read_table["Cell"].astype("string")
    if filter_cells is None:
        cells = pd.Index(cell.dropna().unique())
        cells = cells[~cells.isin(["", "G" * 16])]
    else:
        cells = pd.Index(_strings(filter_cells, "filter_cells"))
    cell_ids = cells.get_indexer(cell)
    codes, observed = pd.factorize(read_table["Sample"].astype("string"), sort=False)
    indices = _tag_indices(observed, references, int(max_dist))
    # factorize uses -1 for null sample sequences, so extend the lookup
    # with an explicit unmatched sentinel at that position.
    tag_ids = np.append(indices, -1)[codes]
    keep = (cell_ids >= 0) & (tag_ids >= 0)
    mapped = pd.DataFrame(
        {
            "cell": cell_ids[keep],
            "tag": tag_ids[keep],
            "umi": read_table["UMI"].astype("string").array[keep],
        }
    )
    counts = mapped.groupby(["cell", "tag"], sort=False)["umi"].nunique()
    positions = (counts.index.get_level_values(0), counts.index.get_level_values(1))
    matrix = sparse.csc_matrix(
        (counts.to_numpy(dtype=np.int64), positions), shape=(len(cells), len(tags))
    )
    matrix.eliminate_zeros()
    return pd.DataFrame.sparse.from_spmatrix(matrix, index=cells, columns=tags)
