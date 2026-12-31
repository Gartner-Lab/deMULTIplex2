

#' Demultiplex tag count matrix
#'
#' Demultiplex tag count matrix to assign each cell the most probable sample identity using the deMULTIplex2 algorithm.
#' deMULTIplex2 is built on a statistical model of tag read counts derived from the physical mechanism of tag cross-contamination.
#' It uses generalized linear models and expectation-maximization to probabilistically infer the sample identity of each cell.
#'
#' @param tag_mtx A dense or sparse matrix or numeric data frame of raw tag UMI
#' counts. Rows are cells and columns are uniquely named tags. Supply unique
#' cell barcodes as row names and filter out empty droplets before fitting.
#' Rows with zero total tag counts are excluded from every output.
#' @param init.cos.cut Cosine cutoff to initialize the EM algorithm. If input is a single value, same cosine cutoff will be applied to all tags (recommended).
#' If input is a vector, must be the same length as the number of tags. EM will be initialized with the specified cosine cutoff for each tag.
#' @param max.iter Maximum number of EM iterations. For most datasets the default value should suffice.
#' @param converge.threshold Stop if the absolute change in log likelihood is below this value.
#' In practice, parameter estimation will stabilize in a few iterations even with down-sampled cells, so Q difference not reaching this threshold is generally fine.
#' @param prob.cut A tag is called positive when its posterior probability is strictly above this cutoff.
#' @param min.cell.fit Minimum number of cells in each of the positive and negative
#' groups before quantile filtering. If a later iteration fails, the last
#' successful fit is used. If the initial fit fails, the tag receives zero
#' posterior probability and missing coefficients.
#' @param max.cell.fit Robust estimation of GLM generally does not require using all cells. For large datasets,
#' deMULTIplex2 downsample the positive cells and negative cells to the amount specified by this parameter to speed up processing.
#' @param min.quantile.fit If a cell has total tag count below this quantile, it will be excluded from fitting for robustness.
#' @param max.quantile.fit If a cell has total tag count above this quantile, it will be excluded from fitting for robustness.
#' @param residual.type Report which type of residual and use which residual for computing UMAP. "`rqr`": Randomized Quantile Residual. "`pearson`": Pearson residual.
#' @param plot.umap Compute and plot UMAP with residual ("`residual`"), raw umi count ("`umi`") or do not output UMAP summary plots ("`none`").
#' @param plot.diagnostics Include per-tag diagnostic plots in the PDF. Requires UMAP.
#' @param plot.path Path to output the plots.
#' @param plot.name Text string to append to the output file name.
#' @param umap.nn Number of neighbors for UMAP. Must be smaller than the number of retained cells.
#' @param seed Random seed for reproducibility.
#' @param point.size Size of point in the summary and diagnostic plots.
#' @param label.size Label size in the summary plot.
#' @param min.tag.show Tags with positive cells below this threshold will not be labeled on the summary plot.
#' @return A list containing the assignment results.
#' `final_assign` is the final assignment in a single character vector.
#' `assign_table` stores the detailed assignment result, including the assigned tag for singlets, the total positive tag count of each cell,
#' and whether a cell is a singlet, a multiplet or is not tagged.
#' `umap` is the umap coordinates.
#' `res_mtx` is the residual matrix.
#' `prob_mtx` is the posterior probability of each cell being positively tagged by each tag.
#' `coefs` contains coefficients and dispersion of each tag's negative model.
#' `df_list` contains per-tag statistics from the last successful iteration.
#' The adjusted likelihoods `prob0` and `prob1` are the scores used in the
#' E-step. The posterior probabilities are `post0` and `post1`.
#' @references Zhu Q, Conrad DN, Gartner ZJ (2024). deMULTIplex2: robust sample
#' demultiplexing for scRNA-seq. Genome Biology 25, 37. \doi{10.1186/s13059-024-03177-y}
#'
#' @examples
#' data(stoeckius_pbmc)
#' res <- demultiplexTags(stoeckius_pbmc, plot.umap = "none")
#' table(res$final_assign)
#'
#' @importFrom Matrix Matrix rowSums
#' @importFrom gridExtra arrangeGrob
#' @importFrom magrittr %>%
#' @importFrom grid grid.draw grid.newpage
#' @export
demultiplexTags <- function(tag_mtx,
                            init.cos.cut = 0.5,
                            max.iter = 10,
                            converge.threshold = 1e-3,
                            prob.cut = 0.5,
                            min.cell.fit = 10,
                            max.cell.fit = 1e4,
                            min.quantile.fit = 0.05, # Remove cells with total umi less than the specified quantile, which could be beads
                            max.quantile.fit = 0.95, # Remove cells with total umi greater than the specified quantile, which could be multiplets
                            residual.type = c("rqr", 'pearson'),
                            plot.umap = c("residual", "umi", "none"),
                            plot.diagnostics = F,
                            plot.path = getwd(),
                            plot.name = "",
                            umap.nn = 30L,
                            seed = 1,
                            point.size = 1,
                            label.size = 3,
                            min.tag.show = 50) {
    plot.umap <- match.arg(plot.umap)
    residual.type <- match.arg(residual.type)
    tag_mtx <- validate_tag_counts(tag_mtx)
    if (!length(init.cos.cut) %in% c(1L, ncol(tag_mtx))) {
        stop("init.cos.cut must have length one or one value per tag.")
    }
    check_cutoff(init.cos.cut, "init.cos.cut", length(init.cos.cut))
    check_cutoff(prob.cut, "prob.cut")
    check_cutoff(min.quantile.fit, "min.quantile.fit")
    check_cutoff(max.quantile.fit, "max.quantile.fit")
    if (min.quantile.fit > max.quantile.fit) {
        stop("min.quantile.fit cannot exceed max.quantile.fit.")
    }
    check_fit_limit(max.iter, "max.iter")
    check_fit_limit(min.cell.fit, "min.cell.fit")
    check_fit_limit(max.cell.fit, "max.cell.fit", allow_inf = TRUE)
    if (!is.numeric(converge.threshold) || length(converge.threshold) != 1L ||
        !is.finite(converge.threshold) || converge.threshold < 0) {
        stop("converge.threshold must be a finite non-negative number.")
    }
    if (plot.diagnostics && plot.umap == "none") {
        stop("plot.diagnostics requires plot.umap = 'umi' or 'residual'.")
    }
    if (plot.umap != "none") {
        check_fit_limit(umap.nn, "umap.nn")
        if (umap.nn < 2 || umap.nn >= nrow(tag_mtx)) {
            stop("umap.nn must be at least 2 and smaller than the number of retained cells. ",
                 "Use plot.umap = 'none' to skip UMAP.")
        }
    }

    set.seed(seed)
    barcodes <- colnames(tag_mtx)
    # Calculate cosine similarity matrix
    tag_mtx <- Matrix(as.matrix(tag_mtx), sparse = T)
    vec_norm2 <- apply(tag_mtx, 1, function(x) norm(x, type = "2")) # for each cell, calculate its L2 norm (Euclidean distance from origin)
    cos.umi_mtx <- tag_mtx / vec_norm2 # divide matrix by L2 norms to get cosine distances

    pr_mtx <- matrix(nrow = nrow(tag_mtx), ncol = ncol(tag_mtx), data = NA)
    rownames(pr_mtx) <- rownames(tag_mtx)
    colnames(pr_mtx) <- colnames(tag_mtx)
    rqr_mtx <- pr_mtx
    prob_mtx <- pr_mtx

    coef_list <- list()
    df_list<-list()
    for(bc in barcodes) {
        df <- data.frame(bc.umi = tag_mtx[, bc],
                         cos.umi = cos.umi_mtx[,bc], row.names = rownames(tag_mtx))
        df$tt.umi <- rowSums(tag_mtx)

        cat("Running EM for ", bc, sep = "", fill = T)
        if(length(init.cos.cut) > 1) cos.cut = init.cos.cut[which(barcodes == bc)] else cos.cut = init.cos.cut
        res <- fit.em(df,init.cos.cut = cos.cut, converge.threshold = converge.threshold, max.iter = max.iter, min.cell.fit = min.cell.fit, max.cell.fit = max.cell.fit,
                      min.quantile.fit = min.quantile.fit, max.quantile.fit = max.quantile.fit,
                      tag = bc)

        df <- res$df
        df_list[[bc]] <- df
        pr_mtx[,bc] <- df$pearson_residual
        rqr_mtx[,bc] <- df$rqr
        prob_mtx[,bc] <- df$post1
        coef_list[[bc]] <- res$fit0
    }


    # Use finite residuals for RQR output and visualization.
    if(residual.type == "pearson") {
        res_mtx = pr_mtx
    } else if(residual.type == "rqr") {
        res_mtx = rqr_mtx
        res_mtx[is.na(res_mtx)] = 0 # Set to 0 for now
        max.rqr = max(res_mtx[is.finite(res_mtx)]) + 1 # Best to cut inf?
        res_mtx[res_mtx > max.rqr] = max.rqr
        min.rqr = min(res_mtx[is.finite(res_mtx)]) - 1
        res_mtx[res_mtx < min.rqr] = min.rqr
    }

    res_mtx <- Matrix(as.matrix(res_mtx), sparse = T)

    # Assign barcodes to cells
    call_mtx <- prob_mtx > prob.cut
    barcode_count = rowSums(call_mtx)
    barcode_assign <- apply(call_mtx, 1, function(x) {
        if (sum(x) == 1) colnames(call_mtx)[which(x)] else NA
    })

    assign_table = data.frame(barcode_assign = barcode_assign,
                              barcode_count = barcode_count,
                              droplet_type = ifelse(barcode_count == 1, 'singlet', ifelse(barcode_count == 0, 'negative', 'multiplet')),
                              stringsAsFactors = FALSE)
    assign_table$final_assign <- assign_table$barcode_assign
    assign_table$final_assign[is.na(assign_table$final_assign)] <- assign_table$droplet_type[is.na(assign_table$final_assign)]

    final_assign <- stats::setNames(assign_table[, "final_assign"], rownames(assign_table))


    # UMAP plotting options
    if (plot.umap == "umi") { # Raw UMI Counts
        umap_res <- compute_umap(tag_mtx, use_dim = ncol(tag_mtx), n_component=2, n_neighbors = umap.nn)
    } else if (plot.umap == "residual") {
        if (anyNA(res_mtx)) {
            stop("Residual UMAP requires finite residuals. Check failed tag fits ",
                 "or use plot.umap = 'umi' or 'none'.")
        }
        umap_res <- compute_umap(res_mtx, use_dim = ncol(res_mtx), n_component=2, n_neighbors = umap.nn)
    } else {
        umap_res <-  NA
    }

    glist <- list()

    if (plot.umap != "none") {
        # Building the grobs can start a graphics device. Open the target first
        # so a non-interactive run does not also create an empty Rplots.pdf.
        time <- (Sys.time() %>% make.names() %>% strsplit(split = "X") %>% unlist())[2]
        grDevices::pdf(file.path(plot.path, paste0(plot.name, "_", time, "_assignment.pdf")), width = 15, height = 8)
        on.exit(grDevices::dev.off(), add = TRUE)
        message("Plotting final umap...")
        umap_df <- cbind(umap_res, assign_table)
        umap_df$barcode_count = as.character(umap_df$barcode_count)
        umap_df$barcode_count[barcode_count >= 3] = ">=3"
        umap_df$barcode_count <- factor(umap_df$barcode_count, c("0", "1", "2" ,">=3"))

        glist[["summary"]] <- plotSummary(umap_df, point.size = point.size, label.size = label.size, min.tag.show = min.tag.show)
    }

    # Diagnostic Plots
    if (plot.diagnostics) {
        for (bc in barcodes) {
            df <- data.frame(
                bc.umi = tag_mtx[, bc],
                res = res_mtx[,bc],
                cos.umi = cos.umi_mtx[,bc],
                prob.pos = prob_mtx[,bc])
            df$tt.umi <- rowSums(tag_mtx)
            df <- cbind(df, umap_df)
            df$barcode_count[!call_mtx[, bc]] <- NA
            panel <- plot_all_diagnostics(df, bc, point.size)
            glist <- c(glist, stats::setNames(list(panel), bc))
        }
    }

    for (i in seq_along(glist)) {
        if (i > 1L) grid.newpage()
        message("Plotting ", names(glist)[i])
        grid.draw(glist[[i]])
    }

    return(
        list(
            final_assign = final_assign,
            assign_table = assign_table,
            umap = umap_res %>% as.matrix(),
            res_mtx = res_mtx %>% as.matrix(),
            #rqr_mtx = rqr_mtx,
            #pr_mtx = pr_mtx,
            prob_mtx = prob_mtx,
            coefs = coef_list,
            df_list = df_list
        )
    )
}




validate_tag_counts <- function(tag_mtx) {
    if (is.data.frame(tag_mtx)) tag_mtx <- as.matrix(tag_mtx)
    if (inherits(tag_mtx, "dMatrix")) {
        values <- tag_mtx@x
    } else if (is.matrix(tag_mtx) && is.numeric(tag_mtx)) {
        values <- tag_mtx
    } else {
        stop("tag_mtx must be a numeric matrix or data frame of raw UMI counts.")
    }
    if (!nrow(tag_mtx) || !ncol(tag_mtx)) {
        stop("tag_mtx must contain at least one cell and one tag.")
    }
    if (any(!is.finite(values)) || any(values < 0) || any(values != floor(values))) {
        stop("tag_mtx must contain finite, non-negative whole UMI counts.")
    }
    tags <- as.character(colnames(tag_mtx))
    if (!length(tags) || anyNA(tags) || any(!nzchar(trimws(tags))) || anyDuplicated(tags)) {
        stop("Provide unique, non-empty tag names as column names of tag_mtx.")
    }
    colnames(tag_mtx) <- tags
    cells <- rownames(tag_mtx)
    if (!is.null(cells) && (anyNA(cells) || any(!nzchar(trimws(cells))) || anyDuplicated(cells))) {
        stop("Cell names in tag_mtx must be unique and non-empty.")
    }
    zero <- rowSums(tag_mtx) == 0
    if (all(zero)) stop("All cells have zero total tag counts.")
    if (any(zero)) {
        message("Detected ", sum(zero), " cells with zero total tag counts. ",
                "These cells will not be classified.")
        if (is.null(cells)) rownames(tag_mtx) <- as.character(seq_len(nrow(tag_mtx)))
        tag_mtx <- tag_mtx[!zero, , drop = FALSE]
    }
    tag_mtx
}

check_cutoff <- function(value, name, n = 1L) {
    if (!is.numeric(value) || length(value) != n ||
        any(!is.finite(value)) || any(value < 0 | value > 1)) {
        stop(name, " must contain ", n, " finite value(s) between 0 and 1.")
    }
}

check_fit_limit <- function(value, name, allow_inf = FALSE) {
    if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
        (!allow_inf && !is.finite(value)) || value < 1 || value != floor(value)) {
        stop(name, " must be a positive whole number.", if (allow_inf) " Inf is also supported.")
    }
}

# Compute rqr for poisson regression, function adapted from qresiduals {statmod}
rqr.poisson <- function(df, y, fit = "fit") {
    y = df[[y]]
    mu = df[[fit]]
    a <- stats::ppois(y - 1, mu)
    b <- stats::ppois(y, mu)
    u <- stats::runif(n = length(y), min = a, max = b)
    stats::qnorm(u)
}


# Compute rqr for negative binomial regression, function adapted from qresiduals {statmod}
rqr.nb <- function (df, y, fit = "fit", model)
{
    y = df[[y]]
    if (is.null(model$theta)) {
        size <- model$call$family[[2]]
    }
    else {
        size <- model$theta
    }
    mu <- df[[fit]]
    p <- size/(mu + size)
    a <- ifelse(y > 0, stats::pbeta(p, size, pmax(y, 1)), 0)
    b <- stats::pbeta(p, size, y + 1)
    u <- stats::runif(n = length(y), min = a, max = b)
    stats::qnorm(u)
}


point_layer <- function() {
    if (requireNamespace("ggrastr", quietly = TRUE)) ggrastr::geom_point_rast else ggplot2::geom_point
}

#' @importFrom magrittr %>%
#' @importFrom dplyr summarize_at group_by_at
#' @importFrom gridExtra arrangeGrob
#' @importFrom ggplot2 ggplot aes scale_color_manual theme_bw ggtitle guides geom_text
plotSummary <- function(df, point.size = 1, label.size = 3, min.tag.show = 50) {
    geom_point_plot <- point_layer()
    tags <- unique(df$barcode_assign[!is.na(df$barcode_assign)])
    g1 <- ggplot(df, aes(.data$UMAP_1, .data$UMAP_2)) +
        theme_bw() + ggtitle("barcode_assign") + guides(color = "none")
    if (length(tags)) {
        colors <- stats::setNames(get_factor_color(tags, "Set1"), tags)
        g1 <- g1 + geom_point_plot(aes(color = .data$barcode_assign), stroke = 0, size = point.size) +
            scale_color_manual(values = colors, na.value = "lightgrey")
        show_bc <- names(which(table(df$barcode_assign) > min.tag.show))
        label_data <- df %>% group_by_at("barcode_assign") %>%
            summarize_at(c("UMAP_1", "UMAP_2"), stats::median)
        label_data <- label_data[label_data$barcode_assign %in% show_bc, , drop = FALSE]
        g1 <- g1 + geom_text(aes(label = .data$barcode_assign), color = "black",
                             size = label.size, data = label_data)
    } else {
        g1 <- g1 + geom_point_plot(color = "lightgrey", stroke = 0, size = point.size)
    }

    g2 <- ggplot(df, aes(.data$UMAP_1, .data$UMAP_2)) +
        geom_point_plot(aes(color = .data$barcode_count), stroke = 0, size = point.size) +
        count_color_scale(df$barcode_count) +
        theme_bw() + ggtitle("barcode_count")
    arrangeGrob(g1, g2, ncol = 2)
}

count_color_scale <- function(counts) {
    colors <- get_gradient_color("BlueGreenRed", cnum = nlevels(counts))
    scale_color_manual(values = stats::setNames(colors, levels(counts)), na.value = "lightgrey")
}

#' @importFrom gridExtra arrangeGrob
#' @importFrom ggExtra ggMarginal
#' @importFrom ggplot2 ggplot aes scale_color_gradientn theme_bw ggtitle labs
plot_all_diagnostics <- function(df, bc, point.size = 1) {
    geom_point_plot <- point_layer()
    df[["log(bc.umi)"]] <- log(df$bc.umi)
    df[["log(tt.umi)"]] <- log(df$tt.umi)
    df[["log(tt.umi-bc.umi)"]] <- log(df$tt.umi - df$bc.umi)

    panel <- function(x, y, color) {
        keep <- is.finite(df[[x]]) & is.finite(df[[y]])
        p <- ggplot(df[keep, , drop = FALSE], aes(.data[[x]], .data[[y]])) +
            geom_point_plot(aes(color = .data[[color]]), stroke = 0, size = point.size) +
            ggtitle(bc) + theme_bw() + labs(color = gsub("_", "\n", color))
        if (color == "barcode_count") {
            p <- p + count_color_scale(df$barcode_count)
        } else {
            p <- p + scale_color_gradientn(colors = get_gradient_color("BlueGreenRed"))
        }
        if (x != "UMAP_1" && any(keep)) p <- ggMarginal(p, type = "histogram")
        p
    }
    arrangeGrob(
        panel("log(bc.umi)", "cos.umi", "cos.umi"),
        panel("log(tt.umi)", "log(bc.umi)", "prob.pos"),
        panel("log(tt.umi)", "log(tt.umi-bc.umi)", "prob.pos"),
        panel("log(tt.umi)", "res", "prob.pos"),
        panel("UMAP_1", "UMAP_2", "prob.pos"),
        panel("UMAP_1", "UMAP_2", "barcode_count"),
        ncol = 3
    )
}
