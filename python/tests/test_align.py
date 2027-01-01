"""Synthetic read tables for the R alignTags compatibility rules."""

import numpy as np
import pandas as pd
import pytest

from demultiplex2 import align_tags


def reads(*rows):
    return pd.DataFrame(rows, columns=["Cell", "Sample", "UMI"])


def test_correct_before_deduplication_and_keep_cell_and_tag_order():
    table = reads(
        ("z", "CCTT", "u1"),
        ("a", "CCCA", "u1"),
        ("a", "CCCA", "u1"),  # PCR duplicate
        ("a", "TCCA", "u1"),  # corrects to the same tag and UMI
        ("a", "TCCA", "u2"),  # new UMI
        ("a", "CCTT", "u1"),  # same UMI, different tag
        ("a", "CCTA", "u3"),  # tied at one mismatch
        ("b", "TGGC", "u4"),  # no match, but retains its row
    )
    table.index = [2] * len(table)  # input row numbers do not identify cells
    ref = {"second": "CCTT", "first": "CCCA", "empty": "ACTGG"}
    result = align_tags(table, ref)
    assert result.index.tolist() == ["z", "a", "b"]
    assert result.columns.tolist() == list(ref)
    assert all(isinstance(dtype, pd.SparseDtype) for dtype in result.dtypes)
    np.testing.assert_array_equal(result.to_numpy(), [[1, 0, 0], [1, 2, 0], [0, 0, 0]])
    pd.testing.assert_frame_equal(align_tags(table.astype("category"), ref), result)
    exact = align_tags(table, ref, max_dist=0)
    np.testing.assert_array_equal(exact.to_numpy(), [[1, 0, 0], [1, 1, 0], [0, 0, 0]])


def test_distance_two_is_exact_and_exact_sequence_matches_win():
    # CCTT is one mismatch from CCTA but two from GGTT.
    table = reads(("a", "CCTT", "u"), ("b", "CCTA", "v"), ("c", "CCT", "w"))
    ref = ["CCTA", "GGTT", "TTTA"]
    result = align_tags(table, ref, max_dist=2)
    assert result.columns.tolist() == ["Tag1", "Tag2", "Tag3"]
    # CCTA itself must map to Tag1 despite being two mismatches from TTTA.
    np.testing.assert_array_equal(result.to_numpy(), [[0, 1, 0], [1, 0, 0], [0, 0, 0]])
    np.testing.assert_array_equal(align_tags(table, ref).to_numpy()[0], [1, 0, 0])


def test_missing_fields_and_explicit_cell_selection():
    poly_g = "G" * 16
    table = reads(
        (None, "ATC", "u1"),
        ("", "ATC", "u1"),
        ("b", pd.NA, "u1"),
        ("a", "ATC", None),
        ("a", "ATC", "u1"),
        (poly_g, "ATC", "u1"),
        ("c", "ANT", "u2"),
    )
    result = align_tags(table, ["ATC"])
    assert result.index.tolist() == ["b", "a", "c"]
    np.testing.assert_array_equal(result.to_numpy(), [[0], [1], [0]])
    order = ["a", "absent", poly_g, "b"]
    filtered = align_tags(table, ["ATC"], filter_cells=order)
    assert filtered.index.tolist() == order
    np.testing.assert_array_equal(filtered.to_numpy(), [[1], [0], [1], [0]])
    assert align_tags(table, ["ATC"], filter_cells=[]).shape == (0, 1)


def test_empty_and_unmatched_tables_preserve_dimensions():
    ref = ["AT", "CGTC"]
    assert align_tags(reads(), ref).shape == (0, 2)
    empty = align_tags(reads(), ref, filter_cells=["x", "y"])
    np.testing.assert_array_equal(empty.to_numpy(), np.zeros((2, 2), dtype=int))
    table = reads(("a", "TG", "u"), ("b", "CGT", "u"), ("c", "CGTC", "u"))
    np.testing.assert_array_equal(align_tags(table, ref).to_numpy(), [[0, 0], [0, 0], [0, 1]])


@pytest.mark.parametrize("refs", [[], "AC", [None], ["AC", "AC"], {"": "AC"}, {"x": ""}])
def test_invalid_references(refs):
    with pytest.raises(ValueError, match="tag_ref"):
        align_tags(reads(), refs)


@pytest.mark.parametrize("cells", [["x", "x"], ["x", ""], [None], "xy"])
def test_invalid_cell_filters(cells):
    with pytest.raises(ValueError, match="filter_cells"):
        align_tags(reads(), ["TC"], filter_cells=cells)


@pytest.mark.parametrize("distance", [-1, 0.25, True, np.nan, np.inf, "1"])
def test_invalid_distance(distance):
    with pytest.raises(ValueError, match="max_dist"):
        align_tags(reads(), ["TC"], max_dist=distance)


def test_missing_or_duplicate_input_columns():
    for table in (None, reads().drop(columns="Sample"), pd.concat([reads(), reads()], axis=1)):
        with pytest.raises(ValueError, match="read_table"):
            align_tags(table, ["TC"])
