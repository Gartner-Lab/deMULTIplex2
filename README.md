<img src="inst/img/Logo.gif" width="50%"> <br>
by Qin Zhu, Daniel N. Conrad and Zev J. Gartner

## [Start here → Documentation website](https://gartner-lab.github.io/deMULTIplex2/)

New to deMULTIplex2? **We recommend starting on the website** with the
[eight-donor quick start](https://gartner-lab.github.io/deMULTIplex2/start.html).
To analyze your own data, choose
[paired FASTQ files](https://gartner-lab.github.io/deMULTIplex2/fastq.html)
or a [tag count matrix](https://gartner-lab.github.io/deMULTIplex2/counts.html).

[Run with AI](https://gartner-lab.github.io/deMULTIplex2/assistant.html) · [Interpret diagnostic plots](https://gartner-lab.github.io/deMULTIplex2/diagnostics.html) · [Troubleshooting](https://gartner-lab.github.io/deMULTIplex2/troubleshooting.html) · [DoubletFinder and CONCORD](#downstream-analysis-with-gartner-lab-tools)

**deMULTIplex2** is a mechanism-guided classification algorithm for multiplexed scRNA-seq data that successfully recovers many more cells across a spectrum of challenging datasets compared to existing methods. deMULTIplex2 is built on a statistical model of tag read counts derived from the physical mechanism of tag cross-contamination. Using generalized linear models and expectation-maximization, deMULTIplex2 probabilistically infers the sample identity of each cell and classifies singlets with high accuracy. 

<img src="inst/img/Figure_1A.png" width="80%" alt="Fig1A"> <br>

## Native Python

Install [deMULTIplex2 0.1.0 from PyPI](https://pypi.org/project/demultiplex2/0.1.0/)
with Python 3.10 or later. Python runs independently of R. This command installs
or upgrades the package with AnnData, UMAP and diagnostic plots.

```sh
python -m pip install --upgrade "demultiplex2[anndata,plots]"
```

For the core package alone, run `python -m pip install --upgrade demultiplex2`.
The [Python guide](python/README.md) covers the eight-donor example, paired FASTQ
files, plotting and refitting one tag. It also includes installation from a
local checkout.

## What's new in R 1.1.0

[Refit one barcode](#how-do-i-refit-just-one-barcode) without rerunning the other
fits, or [export the UMAP input and plot your own clusters](#cluster-the-umap-input-and-label-the-clusters).
The classifier keeps the same model and fitting defaults as v1.0.2.
See the [release notes](NEWS.md) for performance improvements and bug fixes.

## Compatibility

**deMULTIplex2** is broadly applicable to datasets generated from technologies that label cells or nuclei with a sample-specific tag (e.g., DNA oligonucleotides) for pooled processing, including but not limited to:

* [MULTI-seq](https://www.nature.com/articles/s41592-019-0433-8) (2019)
* [Cell Hashing](https://link.springer.com/article/10.1186/s13059-018-1603-1) (2018)
* [CellPlex](https://cdn.10xgenomics.com/image/upload/v1722285843/support-documents/CG000388_ChromiumNextGEMSingleCell3_v3.1_CellMultiplexing_RevD.pdf) (10x Genomics)

## Installation

```
Sys.setenv(R_REMOTES_NO_ERRORS_FROM_WARNINGS="true")

if (!require("devtools", quietly = TRUE))
    install.packages("devtools")  # devtools must be correctly installed to install deMULTIplex2 from github source.

devtools::install_github("Gartner-Lab/deMULTIplex2") # install deMULTIplex2
library(deMULTIplex2) # load deMULTIplex2 into session
```

It is **recommended** (not required) to install ggrastr using `install.packages("ggrastr")`, because summary and diagnostic plots may have a lot of points (cells). deMULTIplex2 will use ggrastr to plot if it is correctly installed. 

## Starting with tag count matrix
**`demultiplexTags()`** is the core function of deMULTIplex2. User must provide a tag count matrix where rows are individual cells and columns represent unique sample tags. You can load an example tag matrix from Stoeckius et al. (2018) by calling `data(stoeckius_pbmc);tag_mtx <- stoeckius_pbmc`. Use `?demultiplexTags` in R to check details. It is **strongly recommended** to pre-filter the matrix to remove majority of the empty droplets for robust classification (See Troubleshooting for details). 

```
tag_mtx <- tag_mtx[cell_barcodes, ] 
res <- demultiplexTags(tag_mtx, # Required, the tag count matrix from your experiment, can be either dense or sparse
                       plot.path = "~/", # Where to output a summary plot
                       plot.name = "test", # text append to the name of the summary plot file
                       plot.diagnostics = FALSE) # Whether to output diagnostics plots for each tag
                       # set plot.umap = "none" to not produce any plots
table(res$final_assign)
```

To set different starting cutoffs for individual sample barcodes, use named
values such as `init.cos.cut = c(HTO_B = 0.35, HTO_E = 0.6)`. Other tags
start at 0.5. If you already have a result, [refit just one barcode](#how-do-i-refit-just-one-barcode).

For 10x Genomics 3’ CellPlex Multiplexing datasets, the latest version of Seurat can grab the CMO matrix from the raw matrix folder:
```
library(Seurat);library(Matrix)
seu1 <- Read10X("lib1/outs/multi/count/raw_feature_bc_matrix/") # Change this to your cellranger output path
tag_mtx <- t(seu1$`Multiplexing Capture`[, cells_pass_filter]) # Strongly suggest define and filter cells using transcriptome prior to demultiplexing
```


## Starting with raw sequencing data (Illumina FASTQs)

Make sure you have your barcode library sequenced and the reads saved in FASTQ format (can be gzipped). 

```
~/Experiment2
| Exp2MULTI_S3_L002_R1_001.fastq.gz
| Exp2MULTI_S3_L002_R2_001.fastq.gz
```

Provide **`readTags()`** with the location of the files, the prefix of the FASTQ file names for the library you want to process, and the type of barcode and assay you used. You may also provide a vector of cell barcodes (i.e. from the barcodes.tsv file output by cellranger) to pre-filter your barcode reads. Use `?readTags` in R to check details.

```
read_table <- readTags(dir = "~/Experiment2",
                       name = "Exp2MULTI",
                       barcode.type = "MULTIseq",
                       assay = "RNA",
                       filter.cells = exp2_cells)
```
<img src="inst/img/read_table.png" width="60%">

Next, **`alignTags()`** will take this read table and count the number of UMIs detected per tag, per cell. Sample tag reads are error-corrected by aligning them to a provided vector of tag sequences used in the experiment. You can manually supply these sequences, or they can be subset from the full vector of MULTI-seq barcodes provided with this package.  Use `?alignTags` in R to check details. 

```
data(multiseq_oligos) # Current MULTI-seq oligo sequence provided with the package
tag.ref <- multiseq_oligos[1:24] # Assuming the first 24 tags are used
tag_mtx <- alignTags(read_table, tag.ref)
```
<img src="inst/img/tag_mtx.png" width="60%">

The produced tag matrix can then be used as input for the `demultiplexTags` function. 

See below for a complete code example with fastq files from McGinnis et al(Download from https://github.com/Gartner-Lab/deMULTIplex2_test_data/):

```
fastq_dir <- "McGinnis_BAR_fastq/"
read_table <- readTags(dir = fastq_dir,
                       name = "TGACCA",
                       barcode.type = "MULTIseq",
                       assay = "RNA")

data(multiseq_oligos) # Current MULTI-seq oligo sequence provided with the package
tag.ref <- multiseq_oligos
tag_mtx <- alignTags(read_table, tag.ref)
cell_ids <- Matrix::rowSums(tag_mtx) > 100 # Filter for cells (it's better to use your own cell filter criteria based on RNA count)
tag_used <- Matrix::colSums(tag_mtx) > 1e4 # Filter for used tags
tag_mtx <- tag_mtx[cell_ids,tag_used]

res <- demultiplexTags(tag_mtx,
                       plot.path = "./",
                       plot.name = "demux2_",
                       plot.diagnostics = T)
```

## Visualization tools

You can find a summary plot in your specified directory after running `demultiplexTags`. If you set `plot.diagnostics = TRUE`, the pdf file will also contain key diagnostic plots for each tag. Check out our paper if you would like to use these plots to investigate the distribution of individual tag counts. We provide some additional visualization functions for data diagnostics:

```
tagHist(tag_mtx = stoeckius_pbmc, 
        minUMI = 100, 
        plotnUMI = T)
```
<img src="inst/img/tagHist.png" width="60%"> <br>
```
tagCallHeatmap(tag_mtx = stoeckius_pbmc, 
               calls = res$final_assign)
```
<img src="inst/img/tagCallHeatmap.png" width="60%"> <br>

### Cluster the UMAP input and label the clusters

Use the same cells-by-tags matrix that deMULTIplex2 passed to UMAP. This
example clusters the residuals for the bundled eight-donor PBMC dataset.
You can substitute your own clustering method.

```r
library(deMULTIplex2)
data(stoeckius_pbmc)
res <- demultiplexTags(stoeckius_pbmc, return.umap.input = TRUE)

set.seed(1)
clusters <- kmeans(res$umap_input, centers = 8, nstart = 10, iter.max = 100)$cluster
plotTagClusters(res, clusters, label.by = "barcode")
```

<img src="inst/img/pbmc-clusters.png" width="75%" alt="PBMC UMAP colored by eight k-means clusters with dominant singlet barcodes HTO_A through HTO_H">

For a file export, pass `umap.input.path = "tag-input.rds"` to
`demultiplexTags()` and load it with `readRDS("tag-input.rds")`. Use a new
filename. The matrix contains residuals by default or raw tag counts with
`plot.umap = "umi"`. It excludes zero-total cells and retains the cell and
tag order. With `plot.umap = "none"`, residuals remain available in
`res$res_mtx` without computing an embedding.

For externally computed clusters, name the vector by cell barcode. The
plot uses the existing coordinates and colors cells by cluster. Labels show
the most frequent **singlet** barcode within each cluster, with ties and
clusters without singlets marked explicitly. These labels leave the original
cell assignments unchanged. Use `label.by = "cluster"` for cluster IDs or
`"none"` to hide labels.

## Downstream analysis with Gartner Lab tools

Match your deMULTIplex2 assignments to gene expression data by cell barcode within each capture.

### DoubletFinder

**Screen for doublets before integration.** A droplet containing a T cell and a B cell from the same sample can look like a singlet because both cells share one tag. DoubletFinder can flag these doublets in Seurat by recognizing the mixed RNA profile.

[Try DoubletFinder in Seurat →](https://github.com/chris-mcginnis-ucsf/DoubletFinder) · [Cell Systems paper](https://doi.org/10.1016/j.cels.2019.03.003)

### CONCORD

**Compare cell states across experiments.** CONCORD learns a shared embedding that reduces technical batch effects. Use it in Python with AnnData or in R with Seurat to cluster cells and explore how cell states vary across samples.

[Get started with CONCORD →](https://qinzhu.github.io/Concord_documentation/) · [Nature Biotechnology paper](https://doi.org/10.1038/s41587-025-02950-z)

## Troubleshooting FAQ

### How do I refit just one barcode?

If a warning names one sample tag or its diagnostic plots look unusual, first
check the tag name and counts. A tag with no successful fit has missing
coefficients and zero positive probabilities. If a later iteration fails,
deMULTIplex2 keeps the last successful fit.

```r
library(deMULTIplex2)
data(stoeckius_pbmc)
res <- demultiplexTags(stoeckius_pbmc, plot.umap = "none")

# Use a sample tag from the columns, not a cell ID from the rows.
colnames(res$prob_mtx)
res$coefs[["HTO_B"]]
summary(res$df_list[["HTO_B"]]$cos.umi)

# Try a new starting cutoff for HTO_B only. Keep res for comparison.
trial <- refitTag(res, "HTO_B", init.cos.cut = 0.35)
trial$coefs[["HTO_B"]]
attr(trial, "fit_settings")$init.cos.cut
table(before = res$final_assign, after = trial$final_assign)
sum(res$final_assign != trial$final_assign)

# After reviewing the changes, keep the new result with res <- trial
```

**What does the cutoff change?** A cell starts in the positive group when
its cosine similarity to that tag is strictly above `init.cos.cut`. Lowering
the cutoff includes more cells in this starting group. Raising it includes
fewer. The example value 0.35 illustrates the syntax. Choose a value after
inspecting the data. The final probability threshold `prob.cut` stays the same.

**What gets updated?** Only HTO_B is fitted again. Its probabilities,
coefficients and diagnostics are replaced. The function updates cell calls
across all tags, so a singlet can become a multiplet or vice versa. It
recalculates residual limits across the matrix, refreshes residual UMAP if
its input changed, and reuses raw-count UMAP. If you requested
`umap_input`, the returned matrix is updated too. Rerun your own clustering
if you want it to reflect revised residuals.

**Can I compare plots?** If the original run included UMAP, use
`trial <- refitTag(res, "HTO_B", 0.35, plot.path = ".", plot.diagnostics = TRUE)`
for a new PDF. The refit writes no files by default. If the new cutoff
produces no successful fit, the refit stops and the original result is
still available.

**Can I refit later?** Save the complete result with `saveRDS()` and load it
with `readRDS()`. Results from older releases lack the saved settings and
require one new full run. A single-tag refit reuses the original random
state for that tag and preserves all other fits. A full rerun can change
later tags if the new cutoff changes how many random draws the fit uses.

### How do I choose cutoffs before the first run?

```r
res <- demultiplexTags(stoeckius_pbmc, plot.umap = "none",
                       init.cos.cut = c(HTO_B = 0.35, HTO_E = 0.6))
```

Named values match exact column names in any order. Omitted tags use 0.5.
An unnamed number applies to every tag. An unnamed vector must have one
value per column in matrix order. Unknown, duplicate or missing names in
a named vector are rejected.

### Should I remove empty droplets first?

Yes. Use transcriptome UMI counts or detected genes to identify cells when
available. A large excess of empty droplets can distort the fitted groups.
Rows with zero total tag counts are excluded from the results.

### What if installation fails on macOS?

If the error mentions X11, check whether [XQuartz](https://www.xquartz.org/)
is installed.

## Cite deMULTIplex2

preprint: <br> Zhu Q, Conrad DN, & Gartner ZJ. (2023). deMULTIplex2: robust sample demultiplexing for scRNA-seq. bioRxiv, 2023.04.11.536275. https://doi.org/10.1101/2023.04.11.536275 <br><br>
publication: <br> Zhu Q, Conrad DN, & Gartner ZJ. (2024). deMULTIplex2: robust sample demultiplexing for scRNA-seq. Genome Biology 25, 37. https://doi.org/10.1186/s13059-024-03177-y


## License

<a rel="license" href="http://creativecommons.org/licenses/by/4.0/"><img alt="Creative Commons License" style="border-width:0" src="https://i.creativecommons.org/l/by/4.0/88x31.png" /></a><br />This work is licensed under a <a rel="license" href="http://creativecommons.org/licenses/by/4.0/">Creative Commons Attribution 4.0 International License</a>.




