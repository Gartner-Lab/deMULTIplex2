# From tag reads to counts

Use one row per read and one reference sequence per tag. This synthetic
example counts a corrected read and an exact read with the same UMI once.

```python
import pandas as pd
from demultiplex2 import align_tags

reads = pd.DataFrame(
    {
        "Cell": ["cell1", "cell1", "cell1", "cell2"],
        "Sample": ["CCCA", "TCCA", "CCTT", "CCTA"],
        "UMI": ["u1", "u1", "u1", "u2"],
    }
)
counts = align_tags(reads, {"left": "CCCA", "right": "CCTT"})
assert counts.to_numpy().tolist() == [[1, 1], [0, 0]]
```

`CCTA` is one mismatch from both tags, so its read is discarded. Exact
matches take priority. Other sequences must match exactly one reference
of the same length at the specified Hamming distance. Set `max_dist=0` for
exact matches only. As in R, `max_dist=2` tests exactly two mismatches.

The returned pandas DataFrame has sparse integer columns. Rows follow the
first appearance of each cell. Pass `filter_cells` to set the output row
order and include absent cells with zero counts. A list of reference
sequences gives column names `Tag1`, `Tag2`, and so on.
