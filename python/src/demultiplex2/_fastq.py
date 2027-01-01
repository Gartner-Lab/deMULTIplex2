"""Extract cell barcodes, sample tags and UMIs from paired FASTQ records."""

import gzip
import re
from contextlib import ExitStack
from itertools import zip_longest
from numbers import Real
from pathlib import Path

import pandas as pd

_DNA = re.compile(rb"[ACGTRYSWKMBDHVN+-]+")


def _interval(pair, field):
    try:
        start, end = pair
    except (TypeError, ValueError):
        raise ValueError(f"{field} requires a start and end position") from None
    if (
        not all(
            isinstance(x, Real) and not isinstance(x, bool) and x >= 1 and x % 1 == 0
            for x in (start, end)
        )
        or end < start
    ):
        raise ValueError(f"{field} must have positive integer positions with start <= end")
    return slice(int(start) - 1, int(end))


def _layout(barcode_type, assay, pos_cbc, pos_sbc, pos_umi):
    if assay not in ("RNA", "ATAC", "Multiome"):
        raise ValueError("assay must be 'RNA', 'ATAC' or 'Multiome'")
    if barcode_type == "MULTIseq":
        if assay == "ATAC":
            raise ValueError("MULTIseq requires assay='RNA' or 'Multiome'")
        return slice(0, 16), slice(0, 8), slice(16, 28)
    if barcode_type == "MULTI-ATAC":
        if assay == "RNA":
            raise ValueError("MULTI-ATAC requires assay='ATAC' or 'Multiome'")
        cell = slice(0, 16) if assay == "ATAC" else slice(8, 24)
        return cell, slice(0, 8), slice(8, 16)
    if barcode_type != "custom":
        raise ValueError("barcode_type must be 'MULTIseq', 'MULTI-ATAC' or 'custom'")
    return (
        _interval(pos_cbc, "pos_cbc"),
        _interval(pos_sbc, "pos_sbc"),
        _interval(pos_umi, "pos_umi"),
    )


def _open_fastq(stack, path):
    raw = stack.enter_context(path.open("rb"))
    if raw.peek(2).startswith(b"\x1f\x8b"):
        return stack.enter_context(gzip.GzipFile(fileobj=raw))
    return raw


def _records(stream, field, minimum):
    for index, header in enumerate(stream, 1):
        seq = stream.readline().rstrip(b"\r\n").upper().replace(b".", b"-")
        separator = stream.readline()
        quality = stream.readline()
        if not quality:
            raise ValueError(f"Truncated FASTQ record in {field} at pair {index}")
        if not header.startswith(b"@") or not separator.startswith(b"+"):
            raise ValueError(f"Invalid FASTQ header or separator in {field} at pair {index}")
        if len(seq) != len(quality.rstrip(b"\r\n")):
            raise ValueError(f"Sequence and quality lengths differ in {field} at pair {index}")
        if len(seq) < minimum:
            raise ValueError(f"{field} read at pair {index} is too short, need {minimum} bases")
        if not _DNA.fullmatch(seq):
            raise ValueError(f"Invalid DNA character in {field} at pair {index}")
        identifier = header.split(None, 1)[0][1:]
        if identifier.endswith((b"/1", b"/2", b"/3")):
            identifier = identifier[:-2]
        yield identifier, seq


def read_tags(
    fastq_a,
    fastq_b,
    *,
    barcode_type="MULTIseq",
    assay="RNA",
    filter_cells=None,
    pos_cbc=None,
    pos_sbc=None,
    pos_umi=None,
) -> pd.DataFrame:
    """Read one ordered pair of plain or gzip-compressed four-line FASTQ files.

    Supply R1 and R2 for MULTIseq RNA, R1 and R3 for MULTIseq Multiome, or
    R2 and R3 for MULTI-ATAC (ATAC or Multiome). For barcode_type="custom",
    specify one-based inclusive (start, end) pairs. Cell and UMI intervals
    use file A, and the sample interval uses file B.

    All pairs are checked even when filter_cells selects a subset. Return
    Cell, Sample and UMI strings in input order, retaining duplicate reads.
    """
    cell, sample, umi = _layout(barcode_type, assay, pos_cbc, pos_sbc, pos_umi)
    atac = barcode_type == "MULTI-ATAC"
    min_a = cell.stop if atac else max(cell.stop, umi.stop)
    min_b = max(sample.stop, umi.stop) if atac else sample.stop
    a, b = Path(fastq_a).expanduser(), Path(fastq_b).expanduser()
    if a.samefile(b):
        raise ValueError("fastq_a and fastq_b must refer to different files")
    keep = None
    if filter_cells is not None:
        keep = {filter_cells} if isinstance(filter_cells, str) else set(filter_cells)
        if not all(isinstance(value, str) for value in keep):
            raise ValueError("filter_cells must contain cell barcode strings")

    cells, samples, umis = [], [], []
    with ExitStack() as stack:
        left = _records(_open_fastq(stack, a), "fastq_a", min_a)
        right = _records(_open_fastq(stack, b), "fastq_b", min_b)
        index = 0
        for index, (record_a, record_b) in enumerate(zip_longest(left, right), 1):
            if record_a is None or record_b is None:
                raise ValueError(f"FASTQ files have different read counts at pair {index}")
            id_a, seq_a = record_a
            id_b, seq_b = record_b
            if not id_a or id_a != id_b:
                raise ValueError(f"FASTQ read IDs do not match or are empty at pair {index}")
            barcode = seq_a[cell].decode("ascii")
            if keep is None or barcode in keep:
                cells.append(barcode)
                samples.append(seq_b[sample].decode("ascii"))
                umis.append((seq_b if atac else seq_a)[umi].decode("ascii"))
        if index == 0:
            raise ValueError("FASTQ files contain no reads")
    return pd.DataFrame({"Cell": cells, "Sample": samples, "UMI": umis}, dtype="string")
