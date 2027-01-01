# Validation against R

We generated the reference with the local R 1.1.1 development package on
macOS arm64 with R 4.4.2. Its classifier matched the published R 1.1.0
on the same six cases. These tests measure agreement between implementations.

## Reproduce the comparison

The installed Python package requires no R runtime. Generating fresh reference
files is the only step here that needs R. From the repository root with
deMULTIplex2 1.1.0 or 1.1.1 installed in R, choose a new output directory.

```sh
refdir=$(mktemp -d)
Rscript --vanilla python/validation/generate_reference.R "$refdir/reference"
python -m pip install './python[test,anndata,plots]'
python -I -m pytest -q python/tests
python -I python/validation/compare_reference.py "$refdir/reference" --report "$refdir/report.json"
```

This runs five cases with the built-in data. To add the sixth case, append
the path to the gzipped count CSV from [GSM3501447](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3501447)
to the R command. The reference file's MD5 was
`c2c679125c8135185092294766e60f80`. The test uses the first 12 HTO columns
and keeps cells with at least 100 total tag counts.

The comparator passes counts, labels and settings to the public Python API.
It never supplies R's fitted values, coefficients or random states to the
classifier. It checks cell and tag order, every assignment column, boolean
tag calls, and full random states at the start of every tag and end of each
run exactly. For probabilities, residuals, negative model coefficients and
per-cell diagnostics it checks nonfinite values and uses NumPy tolerances
`atol=1e-8` and `rtol=1e-6`. A mismatch produces a nonzero exit code.

The [iteration fixture](iteration_fixture.R) records both models of HTO_A
after each of ten EM iterations on the 1,200-cell subset, using seed 42 and
a cap of 120 per class. The Python tests also check every cell in the
[384-cell R release fixture](../../tests/testthat/fixtures/pbmc-v1.0.2.tsv),
the strict cosine boundary, early stopping, failure recovery and refitting.

## Local results

Version 0.1.0 uses the same Python implementation and bundled data as
0.1.0a2. Only the release metadata and documentation changed.

All six comparisons passed with the installed 0.1.0a2 wheel on Python 3.10
(NumPy 1.24.4, pandas 2.0.3, SciPy 1.13.1) and Python 3.12 (NumPy 2.5.5,
pandas 3.1.2, SciPy 1.18.1). All 59 random-state comparisons matched in
each environment. The last column shows the largest absolute difference
in positive posterior probability on Python 3.12.

| Case | Input cells × tags | Changed calls | Max probability difference |
| --- | ---: | ---: | ---: |
| PBMC defaults | 15,113 × 8 | 0 | 3.94e-12 |
| Sparse PBMC, Pearson, seed 2 | 15,113 × 8 | 0 | 4.01e-12 |
| PBMC subset, per-tag cutoffs | 1,200 × 8 | 0 | 4.30e-13 |
| PBMC subset, cap of 120 | 1,200 × 8 | 0 | 5.04e-13 |
| Zero row and deliberately rare tag | 1,200 × 9 | 0 | 2.39e-13 |
| Cell lines | 11,170 × 12 | 0 | 3.92e-13 |

The rare tag should issue a failed-fit warning and return zero positive
probabilities. The all-zero row is excluded in both implementations.
For fits near the Poisson limit, iteration limits and floating-point
rounding can affect the inferred size and may change borderline calls.
Agreement here does not guarantee identical results for every dataset
or math library.

## Local classifier timing

Median elapsed time from three single-threaded runs per workload, without
import, input loading, plots or UMAP, using the Python 3.12 environment above.
The [R benchmark](../../tools/benchmark-r.R) supplied both input matrices.
The second input was a simulated sparse matrix, distinct from sparse PBMC.
All assignment columns matched on both workloads.

| Input | R 1.1.1 | Python | Speedup |
| --- | ---: | ---: | ---: |
| PBMC, 15,113 × 8 | 4.877 s | 1.108 s | 4.4× |
| Sparse simulation, 32,000 × 16 | 12.494 s | 1.925 s | 6.5× |

These measurements describe this machine and these inputs. The read
processing checks are separate. Paired FASTQ extraction matched the R
output across five synthetic layouts. The [alignment tests](alignment.md)
covered 12 synthetic comparisons with 30,072 matching count entries.
