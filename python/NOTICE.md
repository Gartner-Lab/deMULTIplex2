# deMULTIplex2 for Python

Qin Zhu, Daniel N. Conrad and Zev J. Gartner. Distributed under
[Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/).
The Python implementation adapts the algorithms in the
[deMULTIplex2 R package](https://github.com/Gartner-Lab/deMULTIplex2) and uses
NumPy, SciPy and pandas. The [published method](https://doi.org/10.1186/s13059-024-03177-y)
describes the demultiplexing model.

The negative binomial solver implements the alternating regression and dispersion
estimation method of Venables and Ripley (`MASS::glm.nb` and `theta.ml`) for
the two-column designs used here. Randomized quantile residuals follow
[Dunn and Smyth (1996)](https://doi.org/10.2307/1390802) and are checked against
Gordon Smyth's `statmod::qres.nbinom`. The local MT19937 stream uses NumPy's
generator with R-compatible seeding, uniform conversion and rejection sampling.
These routines are written in Python. R, MASS and statmod are external validation
references. Read processing and alignment follow the R package's adaptations of
Chris McGinnis's [deMULTIplex](https://github.com/chris-mcginnis-ucsf/MULTI-seq).

Both example data files were converted from the R package's RData files to
tab-separated text, with no changes to values, identifiers or order.
The source files are the same as those in the authors'
[CC BY 4.0 archive](https://zenodo.org/records/8429613).

- `stoeckius_pbmc.tsv.gz` contains the eight-donor hashtag counts from
  [Stoeckius et al. (2018)](https://doi.org/10.1186/s13059-018-1603-1),
  GEO GSE108313. The deMULTIplex2 authors transposed the
  [Seurat vignette](https://satijalab.org/seurat/articles/hashing_vignette)
  matrix and kept cell IDs shared with the RNA and Vireo results.
- `multiseq_oligos.tsv` contains well labels and sample indices from the November
  2019 MULTI-seq reference workbook. See
  [McGinnis, Patterson et al. (2019)](https://doi.org/10.1038/s41592-019-0433-8).
