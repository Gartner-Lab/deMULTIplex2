# deMULTIplex2 1.1.0

## R fixes

* The classifier retains the v1.0.2 model and defaults, including up to 10,000
  cells per class per tag for each fit and up to 10 EM iterations.
* Duplicate or blank identifiers, invalid counts and incompatible fitting
  options now produce errors before fitting. Zero-total cells are still
  excluded. Fit warnings identify the tag, iteration and fallback used.
* In `df_list`, `prob0` now reports the negative score used by the E-step
  below the fitted mean. This diagnostic correction leaves `post1`,
  `prob_mtx` and cell assignments unchanged.
* `readTags()` now resolves its RNA defaults, validates file layouts, and
  stops on unequal read counts, mismatched mate IDs or short reads.
  `alignTags()` reports exact matches correctly when correction is disabled.
  The historical exact-distance and ambiguous-match rules are unchanged.
* Heatmaps handle one-cell groups and absent tags. Fixed ROC cutoffs, AUC
  ordering at tied false positive rates, benchmarking arguments, barcode
  alignment, and small or sparse simulation and downsampling cases.
* All exports have help pages. Examples run from a clean session and
  `citation("deMULTIplex2")` includes the 2024 Genome Biology article.

## Performance

* Reuse row totals, quantile filters and final predictions. Build only the
  requested residual matrix and avoid redundant sparse conversions. Preserve
  both randomized residual draws and the order of class subsampling.
* Match distinct tag sequences in bounded batches and deduplicate corrected
  UMIs. Load the FASTQ reader when needed so matrix workflows start with
  fewer packages in memory.

## Optional clustering workflow

* Set `return.umap.input = TRUE` in `demultiplexTags()` to return the exact
  cell-by-tag UMAP input in `umap_input`, or set `umap.input.path` to a new
  RDS path to save it. Both options are off by default.
* Use `plotTagClusters()` to color the existing embedding by supplied clusters.
  Set `label.by = "barcode"` to label each cluster by its most frequent
  singlet barcode. Ties and clusters without singlets get explicit labels.

## Per-barcode initialization and refitting

* Supply named `init.cos.cut` values to override selected tags. Unspecified
  tags keep the 0.5 default. Unnamed vectors still follow column order.
  Named vectors are now matched by exact tag name, including named scalars.
* `refitTag(result, "HTO_B", init.cos.cut = 0.35)` refits only HTO_B. It
  updates the calls, diagnostics and residual embedding while preserving
  every other fit. A complete result created with this version is required.
  See the troubleshooting FAQ for a worked example.

# deMULTIplex2 1.0.2

* If negative binomial fitting fails in a later EM iteration, keep the last
  successful fit.
