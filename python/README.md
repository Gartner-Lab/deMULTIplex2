# deMULTIplex2 for Python

Assign cells to samples from raw tag counts with the [deMULTIplex2 model](https://doi.org/10.1186/s13059-024-03177-y).
The Python package runs with NumPy, SciPy and pandas. It needs no R installation.

[Documentation](https://gartner-lab.github.io/deMULTIplex2/) · [Diagnostic plots](https://gartner-lab.github.io/deMULTIplex2/diagnostics.html) · [R comparison](https://gartner-lab.github.io/deMULTIplex2/validation.html)

### Install deMULTIplex2

Use Python 3.10 or later. Choose one command to install the package or
upgrade from an earlier version.

```sh
# Core package for tag counts and paired reads
python -m pip install --upgrade demultiplex2

# Include AnnData, UMAP and diagnostic plots
python -m pip install --upgrade "demultiplex2[anndata,plots]"
```

To reproduce [version 0.1.0](https://pypi.org/project/demultiplex2/0.1.0/)
with all three features, run `python -m pip install "demultiplex2[anndata,plots]==0.1.0"`.

To install from the [GitHub repository](https://github.com/Gartner-Lab/deMULTIplex2),
run `python -m pip install "./python[anndata,plots]"` from its root directory.
The R and Python packages have separate version numbers.

### Try eight sample tags

```python
import demultiplex2 as dm

counts = dm.load_example()
result = dm.demultiplex(counts)
print(result.assignments["droplet_type"].value_counts())
print(result.assignments.head())
```

The example has 15,113 cells. The reference run returns **12,591 singlets,
2,471 multiplets and 51 negatives**. These numbers describe the model's calls.

### Plot the fit

Install the `plots` extra for Matplotlib and umap-learn. The simplest way
to inspect every sample is a single PDF. The first page shows singlet
assignments and tag counts. The next eight pages show one tag each.

```python
result.save_diagnostics("pbmc-diagnostics.pdf")
```

For separate figures or a shorter report, compute the embedding once.

```python
xy = result.compute_umap()
summary = result.plot_summary(embedding=xy)
fig = result.plot_diagnostics("HTO_B", embedding=xy)
fig.savefig("HTO_B.png", dpi=180)
result.save_diagnostics("selected.pdf", tags=["HTO_B", "HTO_E"], embedding=xy)
```

Both plotting methods return Matplotlib figures. Without `embedding`,
each call computes a new UMAP. You can also supply an existing UMAP
as a two-column DataFrame indexed by cell ID, or a numeric array in
retained-cell order. With supplied coordinates only Matplotlib is required.
The report uses one embedding for all pages and protects existing files
unless you pass `overwrite=True`.

In panel A the dashed line marks the starting cosine cutoff. Panels B–E
show the posterior probability that the cell carries this tag. In panel F,
colored cells pass the final probability cutoff. Colors distinguish one,
two and three or more positive tags. Gray points do not pass the cutoff
for this tag. Log-count panels omit points with zero on a logged axis.
For HTO_B, 2,451 cells pass the cutoff, including 1,705 singlets and 746
multiplets.

### Use your own counts

Pass raw, non-negative integer UMI counts with **cells in rows and tags in
columns**. Remove empty droplets first. A pandas DataFrame preserves its
index and column names. For NumPy or SciPy matrices use
`dm.demultiplex(matrix, cell_names=barcodes, tag_names=samples)`.
Without labels, arrays receive row IDs starting at `"1"` and tag names
starting at `"Tag1"`. Cells with zero tag counts are listed in
`result.excluded_cells` and omitted from the fitted tables.

| Output | What it contains |
| --- | --- |
| `result.assignments` | Final label, singlet tag, number of positive tags and droplet type |
| `result.probabilities` | Posterior probability of each positive tag per cell |
| `result.residuals` or `result.umap_input` | Labeled cells-by-tags matrix for clustering and embedding |
| `result.fit_summary` | Starting cutoff, successful iterations, final change and stopping reason per tag |
| `result.coefficients`, `result.positive_coefficients` | Intercept, slope and negative binomial size per component |
| `result.diagnostics["HTO_B"]` | Per-cell inputs, predictions, adjusted scores, posteriors and raw residuals |

### Investigate one tag

```python
# Change one starting cutoff and keep the other fits fixed.
trial = result.refit_tag("HTO_B", init_cos_cut=0.35)
changed = result.assignments.final_assign != trial.assignments.final_assign
print(trial.assignments.loc[changed])
# Optional with the plots extra. Fix the coordinates for direct comparison.
# trial.plot_diagnostics("HTO_B", embedding=xy).savefig("HTO_B-trial.png")

# Or provide selected cutoffs at the start of a full analysis.
custom = dm.demultiplex(counts, init_cos_cut={"HTO_B": 0.35, "HTO_E": 0.6})
```

The example refit changes one cell from an HTO_H singlet to a multiplet.
The value 0.35 illustrates sensitivity. Choose cutoffs by inspecting the fit
for your own data. Keep the complete result intact for refitting. A new
full run can change later tags because sampling uses one random stream.

If a fit fails, inspect `fit_summary` and the warning for that tag.
`failed` means all its positive probabilities are zero. `fallback` uses
the last successful iteration. An unsuccessful refit raises `FitError`
and leaves the original result intact. `max_iter` means the score change
did not fall below the threshold within the iteration budget. This can
happen with repeated subsampling even when labels look stable.

### AnnData and Scanpy

Store the raw hashtag table in `adata.obsm["HTO"]`. For a sparse or
unlabeled matrix also pass `tag_names`. The result is returned in both
modes. Use `inplace=True` to additionally store outputs on the object.

```python
from anndata import AnnData

adata = AnnData(obs=counts.index.to_frame(index=True))
adata.obsm["HTO"] = counts
fit = dm.demultiplex(adata, tag_key="HTO", inplace=True)
print(adata.obs["demultiplex2_final_assign"].value_counts())
```

The call columns and an `excluded` flag use the `demultiplex2_` prefix in
`obs`. The `demultiplex2_probabilities` and `demultiplex2_residuals`
tables in `obsm` preserve observation order, with missing values for
excluded cells. Filter those rows before clustering. Save a refit under
another prefix with `trial.write_to_adata(adata, key="trial")`. Existing
entries are protected unless you pass `overwrite=True`.

### Reuse the exact matrix for clustering

```python
result.umap_input.to_csv("tag_residuals.csv")
xy = result.compute_umap(n_neighbors=30, seed=1)  # requires the umap extra
```

Provide your own cluster IDs as a Series indexed by cell barcode, for
example `result.cluster_labels(adata.obs["leiden"])`. Each cluster label
is its most frequent singlet tag. Ties and clusters without singlets are
reported explicitly. Embedding uses umap-learn, so the coordinates can
differ from R's uwot. Clustering and embedding do not affect the calls.

### Start with paired reads

```python
reads = dm.read_tags("sample_R1.fastq.gz", "sample_R2.fastq.gz")
reference = dm.load_multiseq_oligos()
# Select the wells actually used in this run.
wells = ["A1", "A2", "A3", "A4"]
tag_counts = dm.align_tags(reads, {w: reference[w] for w in wells})
```

Use explicit paths to paired, ordered four-line FASTQ files, plain or
gzipped. For other layouts, see `help(dm.read_tags)`. Alignment returns
a sparse DataFrame. Exact matches take priority and ambiguous corrections
are discarded. `max_dist` tests exactly that distance for unmatched reads.
Specify `filter_cells` in `align_tags` to retain a particular cell list
in order. The returned reads table and per-cell model diagnostics can
require substantial memory.

### Compatibility with R

Python retains the strict cosine cutoff of 0.5, a 0.5 final probability
cutoff, the central 5th to 95th percentile fitting range, at least 10 cells
per class before filtering and up to 10,000 sampled per class. Each tag
stops when the absolute change in the summed log score falls below 0.001
or after 10 iterations. The default seed is 1. Use `max_cell_fit=float("inf")`
to remove the cap. Both randomized residual draws are preserved even
with `residual_type="pearson"`.

The R and Python comparisons in the repository's `python/validation`
directory cover default, sparse, subsampled and failed fits. Numerical
rounding can affect borderline calls on other data, especially for nearly
Poisson fits with very large dispersion estimates.

### Citation and licensing

Zhu Q, Conrad DN, Gartner ZJ (2024). [deMULTIplex2: robust sample
demultiplexing for scRNA-seq](https://doi.org/10.1186/s13059-024-03177-y).
Genome Biology 25, 37. Licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
The distribution includes a NOTICE with data sources and method credits.
