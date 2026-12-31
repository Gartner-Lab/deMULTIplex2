
#' Simulate sample tag UMI counts
#'
#' Generate stained cells for each tag. Optionally add surface and ambient
#' contamination, doublets and dropout. Row names encode the original tag
#' or the two constituent cells of a simulated doublet.
#'
#' @param n.cell Number of singlets per tag, or a vector with one count per tag.
#' @param n.bc Number of tags.
#' @param seed Random seed.
#' @param nb.theta Size parameter of the negative binomial contamination model.
#' @param cell.staining.meanlog Mean log staining count, shared or one per tag.
#' @param cell.staining.sdlog Standard deviation of log staining counts.
#' @param ambient.meanlog Log mean of ambient counts, shared or one per tag.
#' @param b0 Log ratio of mean surface contamination to true staining.
#' @param doublet.rate Number of doublets to add per singlet, between 0 and 1.
#'   The total number of doublets is rounded down.
#' @param dropout.lambda Dropout probability is exp(-lambda * count^2).
#'   Use Inf to disable dropout.
#' @param cell.contam,ambient.contam Include surface or ambient contamination.
#' @param return.all Include simulation parameters and intermediate results.
#' @return A cell-by-tag data frame, or a list containing it as
#'   `final.umi.mtx` and all intermediate results if `return.all = TRUE`.
#' @examples
#' simulateTags(n.cell = 5, n.bc = 2)
#' @importFrom MASS rnegbin
#' @export
simulateTags <- function(n.cell = 1000, # If supplied as a vector, then has to be same length as barcode, apply to each of the barcode
                         n.bc = 10,
                         seed = 1,
                         nb.theta = 10,
                         cell.staining.meanlog = 6, # Initial average log level of cell staining for each tag (before pooling), if supplied as vector must equal to number of tags
                         cell.staining.sdlog = 1, # Variance in initial staining (log scale), assume same sdlog across tags for simplicity
                         ambient.meanlog = 4, # Ambient average log level of each tag (before pooling), if supplied as vector must equal to number of tags
                         b0 = -3, # Controls surface bound contamination rate, exp(-3) ~ 5% tag reads are surface bound contamination
                         doublet.rate = .1,
                         dropout.lambda = Inf,
                         #separate.sim = TRUE,
                         cell.contam = T,
                         ambient.contam = T,
                         return.all = FALSE) {
    if (length(n.bc) != 1L || !is.finite(n.bc) || n.bc < 1 || n.bc != floor(n.bc))
        stop("n.bc must be a positive integer.")
    if (!length(n.cell) || any(!is.finite(n.cell) | n.cell < 0 | n.cell != floor(n.cell)) ||
        sum(n.cell) == 0)
        stop("n.cell must contain non-negative integers with at least one cell.")
    if (length(doublet.rate) != 1L || !is.finite(doublet.rate) ||
        doublet.rate < 0 || doublet.rate > 1)
        stop("doublet.rate must be between 0 and 1.")
    set.seed(seed)
    bcs <- paste0("bc", seq_len(n.bc))

    # 1. Simulation of true initial staining
    if(length(n.cell) > 1){ # If supplied as a vector, then has to be same length as barcode, apply to each of the barcode
        if(length(n.cell) != n.bc) stop("If n.cell is a vector, then its length must be equal to the number of tags.")
        n.cell.bc <- n.cell
    } else {
        n.cell.bc <- rep(n.cell, n.bc)
    }
    names(n.cell.bc) <- bcs

    if(length(cell.staining.meanlog) > 1) {
        if(length(cell.staining.meanlog) != n.bc) stop("If cell.staining.meanlog is a vector, then its length must be equal to the number of tags.")
        cell.staining.meanlog.bc <- cell.staining.meanlog
    } else {
        cell.staining.meanlog.bc <- rep(cell.staining.meanlog, n.bc)
    }
    names(cell.staining.meanlog.bc) <- bcs

    # Keep one draw per tag, in the original order, even for uneven groups.
    cell.ids <- paste0(rep(bcs, n.cell.bc), "_", sequence(n.cell.bc))
    cell.true.umi.mtx <- matrix(0, sum(n.cell.bc), n.bc, dimnames = list(cell.ids, bcs))
    offset <- 0L
    for (bc in bcs) {
        n <- n.cell.bc[bc]
        cell.true.umi.mtx[offset + seq_len(n), bc] <-
            ceiling(stats::rlnorm(n, meanlog = cell.staining.meanlog.bc[bc], sdlog = cell.staining.sdlog))
        offset <- offset + n
    }
    cell.true.umi.mtx <- as.data.frame(cell.true.umi.mtx)

    # 2. Simulation of cell surface contamination
    cell.surface.size= log(rowSums(cell.true.umi.mtx)) # Note here direct sum because 0 on other entries

    if(cell.contam) {
        mu = exp(1*cell.surface.size + b0)
        cell.contam.umi.mtx = sapply(bcs, function(bc) {
            rnegbin(length(cell.surface.size), mu = mu, theta = nb.theta)
        })
        if (length(cell.surface.size) == 1L)
            cell.contam.umi.mtx <- matrix(cell.contam.umi.mtx, 1L, dimnames = list(NULL, bcs))
    } else {
        cell.contam.umi.mtx = cell.true.umi.mtx *0
    }

    # 3. Simulation of floating barcodes contaminating ambient
    if(ambient.contam) {
        if(length(ambient.meanlog) > 1) {
            if(length(ambient.meanlog) != n.bc) stop("If ambient.meanlog is a vector, then its length must be equal to the number of tags.")
            ambient.meanlog.bc <- ambient.meanlog
        } else {
            ambient.meanlog.bc <- rep(ambient.meanlog, n.bc)
        }
        names(ambient.meanlog.bc) <- bcs
        if(any(ambient.meanlog.bc > cell.staining.meanlog.bc)) stop("Ambient contamination level cannot be greater than initial staining level.")
        ambient.contam.umi.mtx = sapply(bcs, function(bc) {
            rnegbin(n = length(cell.surface.size), mu = exp(ambient.meanlog.bc[bc]), theta = nb.theta)
        })
        if (length(cell.surface.size) == 1L)
            ambient.contam.umi.mtx <- matrix(ambient.contam.umi.mtx, 1L, dimnames = list(NULL, bcs))
    } else {
        ambient.contam.umi.mtx = cell.true.umi.mtx *0
    }

    actual.umi.mtx = cell.true.umi.mtx + cell.contam.umi.mtx + ambient.contam.umi.mtx

    # Simulate doublet
    ndoublet <- floor(nrow(actual.umi.mtx) * doublet.rate)
    if (ndoublet > 0) {
        doub.idx1 = sample(1:nrow(actual.umi.mtx), ndoublet)
        doub.idx2 = sample(1:nrow(actual.umi.mtx), ndoublet)
        ambient.contam.idx = sample(1:nrow(ambient.contam.umi.mtx), ndoublet)
        doub.umi.mtx = cell.true.umi.mtx[doub.idx1, , drop = FALSE] +
            cell.contam.umi.mtx[doub.idx1, , drop = FALSE] +
            cell.true.umi.mtx[doub.idx2, , drop = FALSE] +
            cell.contam.umi.mtx[doub.idx2, , drop = FALSE] +
            ambient.contam.umi.mtx[ambient.contam.idx, , drop = FALSE]
        rownames(doub.umi.mtx) <- paste0('doublet_', 1:nrow(doub.umi.mtx), "|", rownames(actual.umi.mtx)[doub.idx1], "_", rownames(actual.umi.mtx)[doub.idx2])
        actual.umi.mtx <- rbind(actual.umi.mtx, doub.umi.mtx)
    }

    # Simulate drop out events
    if(!is.infinite(dropout.lambda)) {
        # Compute drop out probablity based on actual umi count
        dropout.prob.mtx <- as.matrix(exp(-dropout.lambda * actual.umi.mtx^2))
        # Determine for each barcode and each cell if the value should be dropped out (create indicator)
        dropout.indicator <- matrix(stats::rbinom(length(dropout.prob.mtx),prob=dropout.prob.mtx,size=1),nrow=nrow(dropout.prob.mtx))
        final.umi.mtx <- actual.umi.mtx * (1-dropout.indicator)
    } else {
        dropout.prob.mtx <- matrix(0,nrow(actual.umi.mtx), ncol(actual.umi.mtx))
        dropout.indicator <- dropout.prob.mtx
        final.umi.mtx <- actual.umi.mtx
    }



    if(return.all) {
        res <- list(
            input.parameters = list(
                n.cell = n.cell, # If supplied as a vector, then has to be same length as barcode, apply to each of the barcode
                n.bc = n.bc,
                seed = seed,
                nb.theta = nb.theta,
                cell.staining.meanlog = cell.staining.meanlog, # Initial average log level of cell staining for each tag (before pooling), if supplied as vector must equal to number of tags
                cell.staining.sdlog = cell.staining.sdlog, # Variance in initial staining (log scale), assume same sdlog across tags for simplicity
                ambient.meanlog = ambient.meanlog, # Ambient average log level of each tag (before pooling), if supplied as vector must equal to number of tags
                b0 = b0, # Controls surface bound contamination rate, exp(-3) ~ 5% tag reads are surface bound contamination
                doublet.rate = doublet.rate,
                dropout.lambda = dropout.lambda,
                cell.contam =cell.contam,
                ambient.contam = ambient.contam
            ),

            cell.true.umi.mtx = cell.true.umi.mtx,
            cell.contam.umi.mtx = cell.contam.umi.mtx,
            ambient.contam.umi.mtx = ambient.contam.umi.mtx,
            actual.umi.mtx = actual.umi.mtx,
            dropout.prob.mtx = dropout.prob.mtx,
            dropout.indicator = dropout.indicator,
            final.umi.mtx = final.umi.mtx
        )
    } else {
        res <- final.umi.mtx
    }
    return(res)
}



#' Downsample tag UMIs within cells
#'
#' @param mtx Cell-by-tag matrix of non-negative integer counts.
#' @param ratio Fraction of UMIs to keep per cell, rounded down.
#' @param seed Random seed for sampling without replacement.
#' @return An integer matrix with the dimensions and names of `mtx`.
#' @examples
#' downsample_mtx_umi(matrix(c(0, 2, 5, 4), nrow = 2), ratio = 0.5)
#' @export
downsample_mtx_umi <- function(mtx, ratio = .1, seed = 1) {
    if (length(ratio) != 1L || !is.finite(ratio) || ratio < 0 || ratio > 1)
        stop("ratio must be between 0 and 1.")
    if (is.data.frame(mtx)) mtx <- as.matrix(mtx)
    if (length(dim(mtx)) != 2L) stop("mtx must be a cell-by-tag matrix.")
    set.seed(seed)
    ds_mtx <- matrix(0L, nrow(mtx), ncol(mtx), dimnames = dimnames(mtx))
    for (i in seq_len(nrow(mtx))) {
        x <- as.numeric(mtx[i, ])
        if (any(!is.finite(x) | x < 0 | x != floor(x)))
            stop("mtx must contain non-negative integer counts.")
        total <- sum(x)
        n <- floor(total * ratio)
        if (n == 0) next
        # Map zero-based read positions to their tags. Repeated boundaries
        # represent zero-count tags, including leading and trailing zeros.
        pos <- sample.int(total, n) - 1
        ds_mtx[i, ] <- tabulate(findInterval(pos, c(0, cumsum(x))), nbins = ncol(mtx))
    }
    ds_mtx
}

