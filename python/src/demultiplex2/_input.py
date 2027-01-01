"""Validation and preparation of ordered cells-by-tags counts."""

from collections.abc import Mapping
from dataclasses import dataclass
from numbers import Real

import numpy as np
import pandas as pd
from scipy import sparse


def _labels(labels, length, kind):
    if labels is None:
        prefix = "Tag" if kind == "tag" else ""
        return pd.Index([f"{prefix}{i + 1}" for i in range(length)])
    if isinstance(labels, (str, bytes)):
        raise TypeError(f"Expected a sequence of {length} {kind} names.")
    ids = pd.Index(labels)
    if (
        isinstance(ids, pd.MultiIndex)
        or len(ids) != length
        or ids.hasnans
        or not ids.is_unique
        or any(not str(k).strip() for k in ids)
    ):
        raise ValueError(f"Provide {length} unique, nonempty {kind} names.")
    if kind == "tag" and not all(isinstance(k, str) for k in ids):
        raise ValueError("Tag names must be strings.")
    return ids


@dataclass
class Counts:
    data: object
    cells: pd.Index
    tags: pd.Index
    excluded: pd.Index
    totals: np.ndarray
    norms: np.ndarray

    def column(self, i):
        if sparse.issparse(self.data):
            return self.data[:, [i]].toarray().ravel()
        return self.data[:, i]


def _norms(x):
    # A single-column SVD reduces to the scaled hypotenuse of the leading
    # element and the remaining column norm. Preserve this order at strict
    # cosine boundaries, e.g. 7 / norm(c(7,1,5,11)) on reference R.
    if sparse.issparse(x):
        first = x[:, [0]].toarray().ravel()
        tail = x[:, 1:]
        rest = np.sqrt(np.asarray(tail.multiply(tail).sum(axis=1)).ravel())
    else:
        first = x[:, 0]
        rest = np.sqrt(np.einsum("ij,ij->i", x[:, 1:], x[:, 1:]))
    high, low = np.maximum(first, rest), np.minimum(first, rest)
    return high * np.sqrt(1.0 + (low / high) ** 2)


def prepare(x, cell_names, tag_names):
    if isinstance(x, pd.DataFrame):
        if cell_names is not None or tag_names is not None:
            raise ValueError("Use the DataFrame index and columns to name cells and tags.")
        cell_names, tag_names = x.index, x.columns
        if isinstance(tag_names, pd.RangeIndex) and tag_names.equals(pd.RangeIndex(x.shape[1])):
            tag_names = None
        if (
            all(isinstance(dt, pd.SparseDtype) and dt.fill_value == 0 for dt in x.dtypes)
            and x.shape[1]
        ):
            x = x.sparse.to_coo()
        else:
            x = x.to_numpy()
    is_sparse = sparse.issparse(x)
    if not is_sparse:
        x = np.asarray(x)
    if x.ndim != 2 or min(x.shape) == 0:
        raise ValueError("Expected a matrix with at least one cell and one tag.")
    cells = _labels(cell_names, x.shape[0], "cell")
    tags = _labels(tag_names, x.shape[1], "tag")
    if x.dtype.kind not in "uif":
        raise ValueError("Raw UMI counts must be numeric.")
    if is_sparse:
        x = x.astype(np.float64, copy=False).tocsc()
        if not x.has_canonical_format:
            x = x.copy()
            x.sum_duplicates()
    else:
        x = np.asarray(x, dtype=np.float64)
    v = x.data if is_sparse else x
    if not np.isfinite(v).all() or (v < 0).any() or (v != np.floor(v)).any():
        raise ValueError("Expected finite, non-negative whole UMI counts.")
    totals = np.asarray(x.sum(axis=1)).ravel()
    keep = totals > 0
    if not keep.any():
        raise ValueError("All cells have zero total tag counts.")
    if not keep.all():
        x = x[keep, :]
    return Counts(x, cells[keep], tags, cells[~keep], totals[keep], _norms(x))


def number(value, name, *, upper=np.inf, integer=False, allow_inf=False):
    if isinstance(value, Real) and not isinstance(value, (bool, np.bool_)):
        if allow_inf and value == np.inf:
            return np.inf
        if np.isfinite(value) and 0 <= value <= upper:
            if not integer:
                return float(value)
            if value >= 1 and value == int(value):
                return int(value)
    limit = (
        "a positive integer"
        if integer
        else ("a number in [0, 1]" if upper == 1 else "a finite non-negative number")
    )
    raise ValueError(f"{name} must be {limit}.")


def cutoffs(values, tags):
    if isinstance(values, pd.Series):
        if not values.index.is_unique:
            raise ValueError("Duplicate tag names in init_cos_cut.")
        values = (
            values.to_dict() if not isinstance(values.index, pd.RangeIndex) else values.to_numpy()
        )
    if isinstance(values, Mapping):
        if not values:
            raise ValueError("Provide at least one init_cos_cut.")
        for name in values:
            if name not in tags:
                raise ValueError(f"Unknown tag in init_cos_cut: {name!r}.")
        values = [values.get(name, 0.5) for name in tags]
    elif np.isscalar(values):
        values = [values] * len(tags)
    else:
        if np.ndim(values) != 1 or len(values) not in (1, len(tags)):
            raise ValueError("init_cos_cut must have length one or one value per tag.")
        if len(values) == 1:
            values = list(values) * len(tags)
    return {name: number(cut, "init_cos_cut", upper=1) for name, cut in zip(tags, values)}
