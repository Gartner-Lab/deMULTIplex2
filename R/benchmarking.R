
#' Evaluate sample assignments against known identities
#'
#' `confusion_stats()` scores existing calls. The benchmark functions run
#' the indicated method first. The optional comparisons require the
#' corresponding deMULTIplex, Seurat, or demuxmix package.
#'
#' @param call_label Predicted tag or droplet label for each cell.
#' @param true_label Reference identities. Use cell barcodes as names to
#'   align calls by cell. Unnamed vectors must have matching length and order.
#' @param tag_mapping Data frame with `tag` (predicted tag name) and
#'   `true_label` (reference identity) columns.
#' @param call.multiplet,true.multiplet Labels denoting multiplets in the
#'   predictions and reference, respectively.
#' @param tag_mtx Cell-by-tag UMI count matrix.
#' @param rna_mtx Gene-by-cell count matrix for the same cells.
#' @param plot.path,plot.name Directory and file prefix for deMULTIplex2
#'   plots. Other methods retain these arguments for compatibility.
#' @param width,height Retained for compatibility. No effect on output.
#' @inheritParams demultiplexTags
#' @return A list containing the confusion table (`acc_mtx`), per-identity
#'   statistics (`tag_stats`), and singlet and doublet summaries
#'   (`singlet_avg_stats`, `doublet_avg_stats`). Benchmark functions also
#'   return elapsed time and method results (`res`, or `call` for demuxmix).
#' @examples
#' mapping <- data.frame(tag = c("A", "B"), true_label = c("one", "two"))
#' confusion_stats(c("A", "B", "Multiplet"), c("one", "two", "doublet"), mapping)
#' @rdname benchmarking
#' @export
confusion_stats <- function(call_label, true_label,
                            tag_mapping,
                            call.multiplet = 'Multiplet',
                            true.multiplet = "doublet",
                            plot.path =getwd(), plot.name = 'benchmark_', width = 3.5, height = 2.5) {
    if (!is.null(names(true_label)) && !is.null(names(call_label))) {
        if (anyDuplicated(names(true_label)) || anyDuplicated(names(call_label)))
            stop("Cell names must be unique.")
        call_label <- call_label[names(true_label)]
    } else if (length(true_label) != length(call_label)) {
        stop("Unnamed calls and reference labels must have equal lengths.")
    }
    call_label <- as.character(call_label)
    call_label[is.na(call_label)] <- 'NA'
    acc_mtx <- as.data.frame.matrix(table(call_label, true_label))
    if (!all(c("tag", "true_label") %in% names(tag_mapping)) || !length(tag_mapping$tag))
        stop("tag_mapping must contain tag and true_label columns.")
    tags <- as.character(tag_mapping$tag)
    identities <- as.character(tag_mapping$true_label)
    unq_true_label <- unique(identities)
    tag_stats <- list()
    for(tb in unq_true_label) {
        predicted <- call_label %in% tags[identities == tb]
        observed <- true_label %in% tb
        tp <- sum(predicted & observed)
        fp <- sum(predicted & !observed)
        fn <- sum(!predicted & observed)
        tn <- sum(!predicted & !observed)
        precision = tp/(tp+fp); if(is.na(precision)) precision = 0
        recall = tp/(tp+fn); if(is.na(recall)) recall = 0
        f_score <- tp / (tp + 0.5 * (fp + fn)); if(is.na(f_score)) f_score = 0
        tag_stats[[tb]] <- c(
            tp = tp, fp=fp, fn=fn,tn=tn,
            precision=precision,
            recall=recall,
            f_score=f_score
        )
    }
    singlet_stats <- c(
        precision = mean(sapply(tag_stats, function(x)x['precision'])), # na.rm?
        recall = mean(sapply(tag_stats, function(x)x['recall'])),
        f_score = mean(sapply(tag_stats, function(x)x['f_score']))
    )

    doublet_called_singlet_rate <- sum(true_label == true.multiplet & call_label %in% tags, na.rm=T) / sum(true_label == true.multiplet, na.rm=T)
    doublet_called_negative_rate <- sum(true_label == true.multiplet & !call_label %in% c(tags, call.multiplet), na.rm=T) / sum(true_label == true.multiplet, na.rm=T)
    doublet_called_doublet_rate <- sum(true_label == true.multiplet & call_label == call.multiplet, na.rm=T) / sum(true_label == true.multiplet, na.rm=T)
    doublet_stats <- c(recall = doublet_called_doublet_rate , doublet_called_singlet = doublet_called_singlet_rate, doublet_called_negative = doublet_called_negative_rate)

    return(list(
        acc_mtx = acc_mtx,
        tag_stats = tag_stats,
        singlet_avg_stats = singlet_stats,
        doublet_avg_stats = doublet_stats
    ))
}

#' @rdname benchmarking
#' @export
benchmark_demultiplex2 <- function(tag_mtx, true_label,
                                   tag_mapping,
                                   true.multiplet = "doublet",
                                   plot.path =getwd(), plot.name = 'benchmark_demultiplex2', width = 3.5, height = 2.5,
                                   seed = 1,
                                   init.cos.cut = .5,
                                   converge.threshold = 1e-3,
                                   prob.cut = 0.5,
                                   min.cell.fit=10,
                                   max.cell.fit = 1000,
                                   max.iter = 30,
                                   min.quantile.fit = 0.05, # Remove cells with total umi less than the specified quantile, which could be beads
                                   max.quantile.fit = 0.95, # Remove cells with total umi greater than the specified quantile, which could be multiplets
                                   residual.type = c("rqr", 'pearson'),
                                   plot.umap = c("residual", "umi", "none"),
                                   plot.diagnostics = T) {
    plot.umap <- match.arg(plot.umap)
    residual.type <- match.arg(residual.type)
    if (missing(plot.diagnostics) && plot.umap == "none") plot.diagnostics <- FALSE
    start_time <- Sys.time()
    res <- demultiplexTags(tag_mtx,
                           init.cos.cut = init.cos.cut,
                           converge.threshold = converge.threshold,
                           max.iter = max.iter,
                           prob.cut = prob.cut,
                           min.cell.fit = min.cell.fit,
                           max.cell.fit = max.cell.fit,
                           min.quantile.fit = min.quantile.fit, # Remove cells with total umi less than the specified quantile, which could be beads
                           max.quantile.fit = max.quantile.fit, # Remove cells with total umi greater than the specified quantile, which could be multiplets
                           residual.type = residual.type,
                           plot.umap = plot.umap,
                           plot.diagnostics = plot.diagnostics,
                           plot.path = plot.path,
                           plot.name = plot.name,
                           umap.nn = 30L,
                           seed = seed,
                           point.size = 1,
                           label.size = 3)
    end_time <- Sys.time()
    calls <- res$assign_table$barcode_assign
    calls[res$assign_table$barcode_count == 0] = "Negative"
    calls[res$assign_table$barcode_count > 1] = "Multiplet"
    names(calls) <- rownames(res$assign_table)

    use_time = end_time - start_time
    # Benchmarking
    conf_stats <- confusion_stats(calls, true_label,
                             tag_mapping,
                             call.multiplet = 'Multiplet',
                             true.multiplet = true.multiplet,
                             plot.path = plot.path, plot.name = plot.name, width = width, height = height)
    return(
        c(
            list(res = res),
            conf_stats,
            time = use_time
        )
    )
}


#' @rdname benchmarking
#' @export
benchmark_demultiplex1 <- function(tag_mtx, true_label,
                                   tag_mapping,
                                   true.multiplet = "doublet",
                                   plot.path =getwd(), plot.name = 'benchmark_demultiplex1', width = 3.5, height = 2.5) {
    if (!requireNamespace("deMULTIplex", quietly = TRUE))
        stop("Install deMULTIplex to run benchmark_demultiplex1().")

    start_time <- Sys.time()
    # The original deMULTIplex classifier takes log2 followed by
    # as.data.frame(), which cannot coerce a Matrix object.
    tag_mtx <- as.matrix(tag_mtx)
    sweep_quantiles <- function(counts) {
        qs <- seq(0.01, 0.99, by = 0.02)
        calls <- lapply(qs, function(q) deMULTIplex::classifyCells(counts, q = q))
        names(calls) <- paste0("q=", qs)
        thresholds <- deMULTIplex::findThresh(call.list = calls)
        q <- deMULTIplex::findQ(thresholds$res, thresholds$extrema)
        if (length(q) != 1L || !is.finite(q))
            stop("deMULTIplex could not determine a quantile for these counts.")
        deMULTIplex::classifyCells(counts, q = q)
    }
    # The second sweep already includes any newly identified negatives.
    first <- sweep_quantiles(tag_mtx)
    negatives <- first[which(first == "Negative")]
    keep <- !rownames(tag_mtx) %in% names(negatives)
    final.calls <- if (length(negatives) && any(keep)) {
        c(sweep_quantiles(tag_mtx[keep, , drop = FALSE]), negatives)
    } else {
        first
    }
    end_time <- Sys.time()

    use_time = end_time - start_time
    # Benchmarking
    conf_stats = confusion_stats(final.calls, true_label,
                                 tag_mapping,
                                 call.multiplet = 'Doublet',
                                 true.multiplet = true.multiplet,
                                 plot.path = plot.path, plot.name =plot.name, width = width, height = height)

    return(
        c(list(res = final.calls),
          conf_stats,
          time = use_time)
    )
}


# Both comparisons use tag-matrix order for cell-specific covariates.
align_benchmark_rna <- function(rna_mtx, tag_mtx) {
    ids <- rownames(tag_mtx)
    if (is.null(ids) || is.null(colnames(rna_mtx))) {
        if (ncol(rna_mtx) != nrow(tag_mtx)) stop("Cell counts differ between matrices.")
        return(rna_mtx)
    }
    idx <- match(ids, colnames(rna_mtx))
    if (anyNA(idx) || anyDuplicated(ids) || anyDuplicated(colnames(rna_mtx)))
        stop("Each tag-matrix cell must match a unique RNA cell.")
    rna_mtx[, idx, drop = FALSE]
}

#' @rdname benchmarking
#' @export
benchmark_HTODemux <- function(tag_mtx, rna_mtx,
                               true_label,
                               tag_mapping,
                               true.multiplet = "doublet",
                               plot.path =getwd(), plot.name = 'benchmark_HTODemux', width = 3.5, height = 2.5) {
    if (!requireNamespace("Seurat", quietly = TRUE))
        stop("Install Seurat to run benchmark_HTODemux().")
    rna_mtx <- align_benchmark_rna(rna_mtx, tag_mtx)
    start_time <- Sys.time()
    seu_obj <- Seurat::CreateSeuratObject(counts = rna_mtx)
    seu_obj[["HTO"]] <- Seurat::CreateAssayObject(counts = Matrix::t(tag_mtx))
    # Normalize HTO data, here we use centered log-ratio (CLR) transformation
    seu_obj <- Seurat::NormalizeData(seu_obj, assay = "HTO", normalization.method = "CLR")
    seu_obj <- Seurat::HTODemux(seu_obj, assay = "HTO", positive.quantile = 0.99)
    seu_call <- as.character(seu_obj$hash.ID)
    # Seurat may replace underscores in feature names with hyphens.
    tag_index <- match(seu_call, rownames(seu_obj[["HTO"]]))
    singlets <- !is.na(tag_index)
    seu_call[singlets] <- colnames(tag_mtx)[tag_index[singlets]]
    names(seu_call) <- colnames(seu_obj)
    end_time <- Sys.time()
    use_time = end_time - start_time
    conf_stats = confusion_stats(seu_call, true_label,
                                 tag_mapping,
                                 call.multiplet = 'Doublet',
                                 true.multiplet = true.multiplet,
                                 plot.path = plot.path, plot.name = plot.name, width = width, height = height)
    return(
        c(list(res=seu_call), conf_stats, time = use_time)
    )
}


demuxmix_calls <- function(dmm) {
    labels <- demuxmix::dmmClassify(dmm)
    calls <- as.character(labels$HTO)
    other <- which(labels$Type != "singlet")
    calls[other] <- as.character(labels$Type[other])
    names(calls) <- rownames(labels)
    calls
}

#' @rdname benchmarking
#' @export
benchmark_demuxmix_full <- function(tag_mtx, rna_mtx,
                                    true_label,
                                    tag_mapping,
                                    true.multiplet = "doublet",
                                    plot.path = getwd(), plot.name = 'benchmark_demuxmix_full_', width = 3.5, height = 2.5) {
    if (!requireNamespace("demuxmix", quietly = TRUE))
        stop("Install demuxmix to run benchmark_demuxmix_full().")
    rna_mtx <- align_benchmark_rna(rna_mtx, tag_mtx)
    start_time <- Sys.time()
    dmm <- demuxmix::demuxmix(as.matrix(Matrix::t(tag_mtx)), rna = Matrix::colSums(rna_mtx > 0))
    call_demuxmixfull <- demuxmix_calls(dmm)
    end_time <- Sys.time()
    use_time = end_time - start_time
    conf_stats <- confusion_stats(call_demuxmixfull, true_label,
                                  tag_mapping = tag_mapping,
                                  call.multiplet = 'multiplet',
                                  true.multiplet = true.multiplet,
                                  plot.path = plot.path , plot.name = plot.name, width = width, height = height)
    return(
        c(list(call=call_demuxmixfull), conf_stats, time = use_time)
    )
}


#' @rdname benchmarking
#' @export
benchmark_demuxmix_naive <- function(tag_mtx,
                                     true_label,
                                     tag_mapping,
                                     true.multiplet = "doublet",
                                     plot.path = getwd(), plot.name = 'benchmark_demuxmix_naive', width = 3.5, height = 2.5) {
    if (!requireNamespace("demuxmix", quietly = TRUE))
        stop("Install demuxmix to run benchmark_demuxmix_naive().")
    start_time <- Sys.time()
    dmmNaive <- demuxmix::demuxmix(as.matrix(Matrix::t(tag_mtx)), model = "naive")
    call_demuxmixNaive <- demuxmix_calls(dmmNaive)
    end_time <- Sys.time()
    use_time = end_time - start_time
    conf_stats <- confusion_stats(call_demuxmixNaive, true_label,
                                  tag_mapping = tag_mapping,
                                  call.multiplet = 'multiplet',
                                  true.multiplet = true.multiplet,
                                  plot.path = plot.path , plot.name = plot.name, width = width, height = height)
    return(
        c(list(call=call_demuxmixNaive), conf_stats, time = use_time)
    )
}





#' Calculate ROC curves and area under the curve
#'
#' A cell is positive when its probability exceeds the cutoff. The mean
#' curve averages the true and false positive rates over tags at each cutoff.
#' If a class has no reference cells, its rate is undefined.
#'
#' @param tl Logical or binary reference labels, one per cell.
#' @param prob Positive-class probabilities in the same order as `tl`.
#' @param cuts Numeric probability cutoffs.
#' @param prob_mtx Cell-by-tag probability matrix with named columns.
#' @param true_label Reference tag names for each cell. If both row names
#'   and label names are available, cells are matched by name.
#' @param x,y False and true positive rates, respectively.
#' @return `roc_stats()` returns a matrix with columns `tpr` and `fpr`.
#'   `prob_to_mean_roc()` returns a data frame with columns `mean_fpr` and
#'   `mean_tpr`. `compute_auc()` returns the trapezoidal area over the supplied
#'   range of false positive rates.
#' @examples
#' rates <- roc_stats(c(TRUE, FALSE), c(0.9, 0.2), cuts = c(0, 0.5, 1))
#' compute_auc(rates[, "fpr"], rates[, "tpr"])
#' @rdname roc_stats
#' @export
roc_stats <- function(tl, prob, cuts = seq(0, 1, .01)) {
    if (length(tl) != length(prob)) stop("tl and prob must have equal lengths.")
    if (!all(is.na(tl) | tl %in% c(0, 1))) stop("tl must contain binary labels.")
    # Locate every cutoff in each sorted class instead of scanning all cells
    # once per cutoff. Values equal to the cutoff remain negative.
    rate <- function(idx) {
        values <- sort(prob[idx])
        (length(values) - findInterval(cuts, values)) / sum(idx, na.rm = TRUE)
    }
    rates <- cbind(tpr = rate(tl == 1), fpr = rate(tl == 0))
    rownames(rates) <- names(cuts)
    rates
}

#' @rdname roc_stats
#' @export
prob_to_mean_roc <- function(prob_mtx, true_label, cuts = seq(0, 1, .01)) {
    if (is.null(colnames(prob_mtx)) || !ncol(prob_mtx) || anyDuplicated(colnames(prob_mtx)))
        stop("prob_mtx must have unique tag names.")
    if (!is.null(rownames(prob_mtx)) && !is.null(names(true_label))) {
        idx <- match(rownames(prob_mtx), names(true_label))
        if (anyNA(idx) || anyDuplicated(names(true_label)) || anyDuplicated(rownames(prob_mtx)))
            stop("Each probability row must match a unique reference label.")
        true_label <- true_label[idx]
    }
    roc_res <- lapply(colnames(prob_mtx), function(bc) {
        roc_stats(true_label == bc, prob_mtx[, bc], cuts = cuts)
    })
    rates <- Reduce(`+`, roc_res) / length(roc_res)
    data.frame(mean_fpr = unname(rates[, "fpr"]), mean_tpr = unname(rates[, "tpr"]))
}

#' @rdname roc_stats
#' @export
compute_auc <- function(x, y) {
    if (length(x) != length(y)) stop("x and y must have equal lengths.")
    if (length(x) < 2L) return(0)
    # Increasing cutoffs produce descending ROC coordinates. Sort ties by
    # TPR to preserve vertical segments when traversing the curve forwards.
    id <- order(x, y)
    y <- y[id]
    sum(diff(x[id]) * (y[-1L] + y[-length(y)])) / 2
}


