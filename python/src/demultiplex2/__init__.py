"""Native Python deMULTIplex2 for single-cell tag counts."""

from ._align import align_tags
from ._core import DemultiplexResult, demultiplex
from ._downstream import load_example, load_multiseq_oligos
from ._em import FitWarning
from ._fastq import read_tags
from ._nb import FitError

__all__ = [
    "DemultiplexResult",
    "FitError",
    "FitWarning",
    "align_tags",
    "demultiplex",
    "load_example",
    "load_multiseq_oligos",
    "read_tags",
]
