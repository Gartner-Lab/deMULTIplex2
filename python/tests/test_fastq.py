"""Synthetic paired reads covering the layouts supported by R readTags()."""

import gzip

import pandas as pd
import pytest

from demultiplex2._fastq import read_tags


def _write(path, records):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", encoding="ascii") as stream:
        for identifier, sequence in records:
            stream.write(f"@{identifier}\n{sequence}\n+\n{'I' * len(sequence)}\n")
    return path


def test_rna_mixed_compression_and_filtering_preserve_order_and_duplicates(tmp_path):
    a = _write(
        tmp_path / "a.fq",
        [
            ("a/1/1 comment", "a" * 16 + "G" * 12),
            ("b/1\tcomment", "C" * 16 + "T" * 12),
            ("c 1:N:0:AT", "A" * 16 + "G" * 12),
        ],
    )
    b = _write(
        tmp_path / "b.fq.gz",
        [
            ("a/1/2", "ACGTACGTNN"),
            ("b/2 other", "TTTGGGAA"),
            ("c 2:N:0:AT", "ACGTACGT"),
        ],
    )
    reads = read_tags(str(a), b)
    assert list(reads) == ["Cell", "Sample", "UMI"]
    assert all(pd.api.types.is_string_dtype(dtype) for dtype in reads.dtypes)
    assert reads.values.tolist() == [
        ["A" * 16, "ACGTACGT", "G" * 12],
        ["C" * 16, "TTTGGGAA", "T" * 12],
        ["A" * 16, "ACGTACGT", "G" * 12],
    ]
    kept = read_tags(a, b, filter_cells=["A" * 16])
    assert kept.values.tolist() == reads.iloc[[0, 2]].values.tolist()
    assert read_tags(a, b, filter_cells=[]).shape == (0, 3)


@pytest.mark.parametrize(
    "barcode_type, assay, expected",
    [
        ("MULTIseq", "Multiome", ["T" * 8 + "C" * 8, "AAAACCCC", "G" * 8 + "A" * 4]),
        ("MULTI-ATAC", "ATAC", ["T" * 8 + "C" * 8, "AAAACCCC", "TTTTGGGG"]),
        ("MULTI-ATAC", "Multiome", ["C" * 8 + "G" * 8, "AAAACCCC", "TTTTGGGG"]),
    ],
)
def test_mate_roles_and_assay_coordinates(tmp_path, barcode_type, assay, expected):
    mate = "read/1" if barcode_type == "MULTIseq" else "read/2"
    a = _write(tmp_path / "a.fq.gz", [(mate, "T" * 8 + "C" * 8 + "G" * 8 + "A" * 4)])
    b = _write(tmp_path / "b.fq", [("read/3", "AAAACCCCTTTTGGGG")])
    assert read_tags(a, b, barcode_type=barcode_type, assay=assay).values.tolist() == [expected]


def test_custom_intervals_are_one_based_inclusive(tmp_path):
    a = _write(tmp_path / "a.fq", [("r/1", "ACGTACGN")])
    b = _write(tmp_path / "b.fq", [("r/2", "TGCTA")])
    options = {"barcode_type": "custom", "pos_sbc": (2, 4), "pos_umi": (8, 8)}
    reads = read_tags(a, b, pos_cbc=(1, 4), **options)
    assert reads.values.tolist() == [["ACGT", "GCT", "N"]]
    for pair in (None, (1,), (0, 3), (2, 1), (1, 1.5)):
        with pytest.raises(ValueError, match="pos_cbc"):
            read_tags(a, b, pos_cbc=pair, **options)


@pytest.mark.parametrize(
    "ids_a, ids_b, message",
    [
        (["a", "b"], ["a"], "different read counts"),
        (["a"], ["a", "b"], "different read counts"),
        (["a", "b", "c"], ["a", "c", "b"], "pair 2"),
        (["a/1x"], ["a/2x"], "pair 1"),
        (["/1 extra"], ["/2"], "empty"),
        ([], [], "no reads"),
    ],
)
def test_checks_all_mates_even_when_filtered_out(tmp_path, ids_a, ids_b, message):
    a = _write(tmp_path / "a.fq", [(i, "A" * 28) for i in ids_a])
    b = _write(tmp_path / "b.fq", [(i, "G" * 8) for i in ids_b])
    with pytest.raises(ValueError, match=message):
        read_tags(a, b, filter_cells=[])


def test_invalid_layouts_files_and_short_reads(tmp_path):
    a = _write(tmp_path / "a.fq", [("read", "A" * 28)])
    b = _write(tmp_path / "b.fq", [("read", "G" * 7)])
    with pytest.raises(ValueError, match="different files"):
        read_tags(a, a)
    with pytest.raises(FileNotFoundError):
        read_tags(a, tmp_path / "missing.fq")
    with pytest.raises(ValueError, match="assay"):
        read_tags(a, b, assay="ATAC")
    with pytest.raises(ValueError, match="assay"):
        read_tags(a, b, barcode_type="MULTI-ATAC")
    with pytest.raises(ValueError, match="fastq_b.*short"):
        read_tags(a, b)
    with pytest.raises(ValueError, match="fastq_a.*short"):
        read_tags(b, a)
    b.write_text("@read\nACGTACGT\n+\n")
    with pytest.raises(ValueError, match="Truncated"):
        read_tags(a, b)
    b.write_text("@read\nACGTACGT\n+\nI\n")
    with pytest.raises(ValueError, match="quality"):
        read_tags(a, b)
