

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
#' @param init.cos.cut Initial positives have cosine similarity strictly above
#' this value. Use a single unnamed value for every tag (default 0.5), an
#' unnamed vector in column order, or named overrides such as
#' `c(HTO_B = 0.35, HTO_E = 0.6)`. Unspecified tags use 0.5. Names must match
#' tag columns exactly. Use [refitTag()] to change one existing fit.
#' @param max.iter Maximum number of EM iterations. For most datasets the default value should suffice.
#' @param converge.threshold Stop if the absolute change in log likelihood is below this value.
#' In practice, parameter estimation will stabilize in a few iterations even with down-sampled cells, so Q difference not reaching this threshold is generally fine.
#' @param prob.cut A tag is called positive when its posterior probability is strictly above this cutoff.
#' @param min.cell.fit Minimum number of cells in each of the positive and negative
#' groups before quantile filtering. If a later iteration fails, the last
#' successful fit is used. If the initial fit fails, the tag receives zero
#' posterior probability and missing coefficients.
#' @param max.cell.fit Maximum cells sampled separately from each positive
#' and negative group per fit. All retained cells are scored.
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
#' @param return.umap.input If TRUE, include the dense cells-by-tags matrix
#' passed to UMAP as `umap_input`. This is the selected residual matrix for
#' `plot.umap = "residual"` or filtered counts for `plot.umap = "umi"`.
#' @param umap.input.path Optionally save that matrix as an RDS file using
#' a new file path. Both options require UMAP. With `plot.umap = "none"`,
#' use the existing `res_mtx` to cluster residuals without an embedding.
#' @seealso [plotTagClusters()], [refitTag()]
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
#' The `fit_settings` attribute stores the resolved cutoffs and fitting
#' options. Save the complete result with `saveRDS()` for later refitting.
#' @references Zhu Q, Conrad DN, Gartner ZJ (2024). deMULTIplex2: robust sample
#' demultiplexing for scRNA-seq. Genome Biology 25, 37. \doi{10.1186/s13059-024-03177-y}
#'
#' @examples
#' data(stoeckius_pbmc)
#' res <- demultiplexTags(stoeckius_pbmc[1:384, ], plot.umap = "none")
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
                            min.tag.show = 50,
                            return.umap.input = FALSE,
                            umap.input.path = NULL) {
    plot.umap <- match.arg(plot.umap)
    residual.type <- match.arg(residual.type)
    if (!is.logical(return.umap.input) || length(return.umap.input) != 1L ||
        is.na(return.umap.input)) stop("return.umap.input must be TRUE or FALSE.")
    if (plot.umap == "none" && (return.umap.input || !is.null(umap.input.path))) {
        stop("Set plot.umap to 'umi' or 'residual' to export its input. ",
             "With 'none', the residual matrix is still available as res_mtx.")
    }
    if (!is.null(umap.input.path)) {
        if (!is.character(umap.input.path) || length(umap.input.path) != 1L ||
            is.na(umap.input.path) || !nzchar(umap.input.path) ||
            !dir.exists(dirname(umap.input.path))) {
            stop("Supply one umap.input.path in an existing directory.")
        }
        if (file.exists(umap.input.path)) stop("The file at umap.input.path already exists.")
    }
    validated <- validate_tag_counts(tag_mtx)
    tag_mtx <- validated$counts
    totals <- validated$totals
    init.cos.cut <- resolve_cos_cutoffs(init.cos.cut, colnames(tag_mtx))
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
    # Use the released SVD-based norm. sqrt(rowSums(x^2)) can change a
    # strict cutoff comparison for rows such as c(7, 1, 5, 11).
    vec_norm2 <- apply(tag_mtx, 1, function(x) norm(x, type = "2"))
    fit.rows <- fit_rows(totals, min.quantile.fit, max.quantile.fit)
    settings <- list(init.cos.cut = init.cos.cut, prob.cut = prob.cut,
                     min.quantile.fit = min.quantile.fit, max.quantile.fit = max.quantile.fit,
                     min.cell.fit = min.cell.fit, max.cell.fit = max.cell.fit,
                     max.iter = max.iter, converge.threshold = converge.threshold,
                     residual.type = residual.type, seed = seed, plot.umap = plot.umap,
                     umap.nn = umap.nn, point.size = point.size, label.size = label.size,
                     min.tag.show = min.tag.show)
    # Store the start of each random stream without drawing any extra numbers.
    # A single-tag refit can then replay its own subsampling and residual draws.
    rng <- coef_list <- df_list <- stats::setNames(vector("list", length(barcodes)), barcodes)
    for (j in seq_along(barcodes)) {
        bc <- barcodes[j]
        counts <- as.numeric(tag_mtx[, j])
        df <- data.frame(bc.umi = counts, cos.umi = counts / vec_norm2,
                         row.names = rownames(tag_mtx))
        df$tt.umi <- totals
        cat("Running EM for ", bc, sep = "", fill = TRUE)
        rng[[j]] <- get(".Random.seed", envir = .GlobalEnv)
        res <- fit_one_tag(df, bc, settings, fit.rows)
        df_list[[j]] <- res$df
        coef_list[[j]] <- res$fit0
    }

    prob_mtx <- matrix(NA_real_, nrow(tag_mtx), ncol(tag_mtx),
                       dimnames = list(rownames(tag_mtx), barcodes))
    for (j in seq_along(barcodes)) prob_mtx[, j] <- df_list[[j]]$post1
    result <- assemble_calls(prob_mtx, coef_list, df_list, settings)
    if (plot.umap != "none") {
        umap_input <- if (plot.umap == "umi") as.matrix(tag_mtx) else result$res_mtx
        attr(result, "umap_rng") <- get(".Random.seed", envir = .GlobalEnv)
        result$umap <- embed_tags(umap_input, umap.nn)
        write_assignment_plots(result, plot.path, plot.name, plot.diagnostics)
        if (return.umap.input) result$umap_input <- umap_input
        if (!is.null(umap.input.path)) saveRDS(umap_input, umap.input.path)
    }
    attr(result, "tag_rng") <- rng
    result
}

fit_one_tag <- function(df, tag, settings, fit.rows) {
    fit.em(df, init.cos.cut = settings$init.cos.cut[[tag]],
           converge.threshold = settings$converge.threshold, max.iter = settings$max.iter,
           min.cell.fit = settings$min.cell.fit, max.cell.fit = settings$max.cell.fit,
           fit.rows = fit.rows, tag = tag)
}

assemble_calls <- function(prob_mtx, coef_list, df_list, settings) {
    barcodes <- colnames(prob_mtx)
    residual.type <- settings$residual.type
    res_mtx <- matrix(NA_real_, nrow(prob_mtx), ncol(prob_mtx), dimnames = dimnames(prob_mtx))
    for (j in seq_along(barcodes)) {
        res_mtx[, j] <- if (residual.type == "pearson") df_list[[j]]$pearson_residual else df_list[[j]]$rqr
    }
    # Keep raw residuals in df_list. Cap infinite RQR values only in res_mtx.
    if (residual.type == "rqr") {
        res_mtx[is.na(res_mtx)] <- 0
        limits <- range(res_mtx, finite = TRUE)
        res_mtx[res_mtx == Inf] <- limits[2] + 1
        res_mtx[res_mtx == -Inf] <- limits[1] - 1
    }

    call_mtx <- prob_mtx > settings$prob.cut
    barcode_count <- rowSums(call_mtx)
    singlet <- barcode_count == 1
    barcode_assign <- rep(NA, nrow(prob_mtx))
    if (any(singlet)) {
        # Do not consume random numbers on tied rows before UMAP.
        selected <- max.col(call_mtx[singlet, , drop = FALSE], ties.method = "first")
        barcode_assign[singlet] <- barcodes[selected]
    }

    assign_table = data.frame(barcode_assign = barcode_assign,
                              barcode_count = barcode_count,
                              droplet_type = ifelse(barcode_count == 1, 'singlet', ifelse(barcode_count == 0, 'negative', 'multiplet')),
                              row.names = rownames(prob_mtx), stringsAsFactors = FALSE)
    assign_table$final_assign <- assign_table$barcode_assign
    assign_table$final_assign[is.na(assign_table$final_assign)] <- assign_table$droplet_type[is.na(assign_table$final_assign)]

    final_assign <- stats::setNames(assign_table[, "final_assign"], rownames(assign_table))

    result <- list(final_assign = final_assign, assign_table = assign_table,
                   umap = as.matrix(NA), res_mtx = res_mtx, prob_mtx = prob_mtx,
                   coefs = coef_list, df_list = df_list)
    attr(result, "fit_settings") <- settings
    result
}

embed_tags <- function(umap_input, umap.nn) {
    if (any(!is.finite(umap_input))) {
        stop("UMAP requires finite inputs. Check failed tag fits ",
             "or use plot.umap = 'umi' or 'none'.")
    }
    as.matrix(compute_umap(umap_input, use_dim = ncol(umap_input),
                           n_component = 2, n_neighbors = umap.nn))
}

write_assignment_plots <- function(result, plot.path, plot.name, plot.diagnostics) {
    settings <- attr(result, "fit_settings")
    point.size <- settings$point.size
    label.size <- settings$label.size
    min.tag.show <- settings$min.tag.show
    assign_table <- result$assign_table
    barcode_count <- assign_table$barcode_count
    glist <- list()
    # Building the grobs can start a graphics device. Open the target first
    # so a non-interactive run does not also create an empty Rplots.pdf.
    time <- (Sys.time() %>% make.names() %>% strsplit(split = "X") %>% unlist())[2]
    grDevices::pdf(file.path(plot.path, paste0(plot.name, "_", time, "_assignment.pdf")), width = 15, height = 8)
    on.exit(grDevices::dev.off(), add = TRUE)
    message("Plotting final umap...")
    umap_df <- cbind(result$umap, assign_table)
    umap_df$barcode_count = as.character(umap_df$barcode_count)
    umap_df$barcode_count[barcode_count >= 3] = ">=3"
    umap_df$barcode_count <- factor(umap_df$barcode_count, c("0", "1", "2" ,">=3"))

    glist[["summary"]] <- plotSummary(umap_df, point.size = point.size, label.size = label.size, min.tag.show = min.tag.show)

    if (plot.diagnostics) {
        df_list <- result$df_list
        prob_mtx <- result$prob_mtx
        res_mtx <- result$res_mtx
        for (bc in colnames(prob_mtx)) {
            df <- data.frame(
                bc.umi = df_list[[bc]]$bc.umi,
                res = res_mtx[,bc],
                cos.umi = df_list[[bc]]$cos.umi,
                prob.pos = prob_mtx[,bc])
            df$tt.umi <- df_list[[bc]]$tt.umi
            df <- cbind(df, umap_df)
            df$barcode_count[prob_mtx[, bc] <= settings$prob.cut] <- NA
            panel <- plot_all_diagnostics(df, bc, point.size)
            glist <- c(glist, stats::setNames(list(panel), bc))
        }
    }

    for (i in seq_along(glist)) {
        if (i > 1L) grid.newpage()
        message("Plotting ", names(glist)[i])
        grid.draw(glist[[i]])
    }
    invisible(NULL)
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
    totals <- unname(rowSums(tag_mtx))
    zero <- totals == 0
    if (all(zero)) stop("All cells have zero total tag counts.")
    if (any(zero)) {
        message("Detected ", sum(zero), " cells with zero total tag counts. ",
                "These cells will not be classified.")
        if (is.null(cells)) rownames(tag_mtx) <- as.character(seq_len(nrow(tag_mtx)))
        tag_mtx <- tag_mtx[!zero, , drop = FALSE]
        totals <- totals[!zero]
    }
    list(counts = tag_mtx, totals = totals)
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
