#' Test for non-membership
#'
#' @param x Vector of values to check.
#' @param table Vector of possible matches.
#' @return A logical vector indicating which values of `x` are absent from `table`.
#' @examples
#' c("A", "B") %ni% c("B", "C")
#' @export
`%ni%` <- function(x, table) !x %in% table

#' Colour palettes for tags and continuous measurements
#'
#' Use `factor_color_opt()` and `numeric_color_opt()` to list common
#' discrete and continuous palettes. `get_brewer_set()` lists ColorBrewer
#' palettes by category. `gg_color_hue()` and `gg_color_hue2()` use the
#' same hue sequence.
#'
#' @param labels Values to colour. Repeated labels receive the same colour.
#' @param pal ColorBrewer palette name for discrete labels.
#' @param maxCol Number of source colours to interpolate.
#' @param nogrey Exclude grey from the source colours.
#' @param n,cnum Number of colours to generate.
#' @param palette Gradient name, or one or more palette categories for
#'   `get_brewer_set()`. The optional gradients `diverge_hcl` and `redgreen`
#'   require colorspace and gplots, respectively.
#' @param col Vector of R colour names or hexadecimal codes.
#' @param zgrey Start the RGB scale at zero with grey.
#' @return A character vector of colours or palette names. `get_brewer_set()`
#'   returns a named list of palettes and `numeric_rgb_range()` returns
#'   a list of position and RGB string pairs.
#' @examples
#' get_factor_color(c("A", "B", "A"))
#' get_gradient_color("BlueGreenRed", 5)
#' @rdname tag_colours
#' @export
factor_color_opt <- function() {
    allowed_pals <- c("Set1", "Set2", "Paired", "Dark2", "Accent")
    return(allowed_pals)
}

#' @rdname tag_colours
#' @export
get_factor_color <-function (labels, pal = "Set1", maxCol = 9, nogrey = T)
{
    unq <- unique(labels)
    if (!length(unq)) return(character())
    if (pal %in% rownames(RColorBrewer::brewer.pal.info))
        maxCol <- min(maxCol, RColorBrewer::brewer.pal.info[pal, "maxcolors"])
    hmcol <- RColorBrewer::brewer.pal(maxCol, pal)
    if(nogrey) {
        hmcol <- hmcol[!hmcol %in% c("#999999","#B3B3B3")]
    }
    hmcol <- grDevices::colorRampPalette(hmcol)(length(unq))
    colv <- hmcol[match(labels, unq)]
    colv[is.na(labels)] <- NA_character_
    colv
}


#' @rdname tag_colours
#' @export
gg_color_hue2 <- function(n) {
    gg_color_hue(n)
}


#' @rdname tag_colours
#' @export
numeric_color_opt <- function() {
    allowed_pals <- c("BlueGreenRed", 'RdYlBu', 'RdBu','RdOgYl', 'viridis', 'magma', 'plasma', 'inferno', 'rainbow', 'gg_color_hue', 'grey&red')
    return(allowed_pals)
}

#' @rdname tag_colours
#' @importFrom viridis viridis
#' @importFrom grDevices colorRampPalette
#' @export
get_gradient_color <- function(palette = NULL, cnum = 100) {
    if(is.null(palette)) stop("please specify a palette")
    if(palette %in% get_brewer_set(c("sequential", "diverging"))) {
        colorRampPalette(rev(RColorBrewer::brewer.pal(9,palette)))(cnum)
    } else if(palette %in% list("viridis" = "viridis", "magma" = "magma", "plasma" = "plasma", "inferno" = "inferno")) {
        viridis(n = cnum, option = palette)
    } else if(palette == "diverge_hcl") {
        if (!requireNamespace("colorspace", quietly = TRUE))
            stop("Install colorspace to use the 'diverge_hcl' palette.")
        colorRampPalette(colorspace::diverge_hcl(7))(cnum)
    } else if(palette == "redgreen") {
        if (!requireNamespace("gplots", quietly = TRUE))
            stop("Install gplots to use the 'redgreen' palette.")
        rev(gplots::redgreen(cnum))
    } else if(palette == "rainbow") {
        colorRampPalette(rev(grDevices::rainbow(10)))(cnum)
    } else if(palette == "grey&red") {
        colorRampPalette(c("grey", "#b2182b"))(cnum)
    } else if(palette == "RdOgYl") {
        colorRampPalette(c("grey85", "red", "orange", "yellow"))(cnum)
    } else if(palette == "gg_color_hue") {
        gg_color_hue2(cnum)
    } else if(palette == "blue_green_gold"){
        colorRampPalette(c("grey85", "blue", "green", "#FFD200", "gold"))(cnum)
    } else if(palette == "black_red_gold"){
        colorRampPalette(c("grey85", "black", "red", "#FFD200"))(cnum)
    } else if(palette == "black_red") {
        colorRampPalette(c("grey85", "black", "red"))(cnum)
    } else if(palette == "red_yellow") {
        colorRampPalette(c("grey85",  "red", "yellow"))(cnum)
    } else if(palette == "black_yellow") {
        colorRampPalette(c("grey85",  "black", "yellow"))(cnum)
    } else if(palette == "black_yellow_gold") {
        colorRampPalette(c("grey85",  "black", "yellow", "gold"))(cnum)
    } else if(palette == "BlueGreenRed") {
        colorRampPalette(c("midnightblue", "dodgerblue", "seagreen", "#00C000", "gold2", "darkorange1", "red1"))(cnum)
    } else {
        stop("Unknown gradient palette: ", palette)
    }
}

#' @rdname tag_colours
#' @export
gg_color_hue <- function(n) {
    hues = seq(15, 375, length = n + 1)
    grDevices::hcl(h = hues, l = 65, c = 100)[seq_len(n)]
}


#' @rdname tag_colours
#' @export
numeric_rgb_range <- function(col = NULL, zgrey=F) {
    rgb_scale <- apply(grDevices::col2rgb(col),2,function(x){paste0(x,collapse =",")})
    rgb_scale_text<-paste0("rgb(", rgb_scale, ")")
    if(zgrey) {
        cus_range <- seq(1e-10, 1, length.out =length(rgb_scale))
        rgb_scale_list<- list(c(0, "rgb(178, 178, 178)"))
    } else {
        cus_range <- seq(0, 1, length.out =length(rgb_scale))
        rgb_scale_list<- list()
    }
    for(i in seq_along(rgb_scale)) {
        rgb_scale_list[[length(rgb_scale_list) + 1]] <- c(cus_range[i], rgb_scale_text[i])
    }
    return(rgb_scale_list)
}

#' @rdname tag_colours
#' @export
get_brewer_set <- function(palette = c("sequential", "diverging", "qualitative")) {
    palette <- match.arg(palette, several.ok = TRUE)

    sequential_palette <- c('Blues', 'BuGn', 'BuPu', 'GnBu', 'Greens', 'Greys',
                            'Oranges', 'OrRd', 'PuBu', 'PuBuGn', 'PuRd', 'Purples', 'RdPu', 'Reds',
                            'YlGn', 'YlGnBu', 'YlOrBr', 'YlOrRd')
    names(sequential_palette) <- sequential_palette
    diverging_palette <- c("BrBG", "PiYG", "PRGn", "PuOr", "RdBu", "RdGy", "RdYlBu", "RdYlGn", "Spectral")
    names(diverging_palette) <- diverging_palette
    qualitative_palette <- c('Accent','Dark2','Paired', 'Pastel1', 'Pastel2','Set1', 'Set2', 'Set3')
    names(qualitative_palette) <- qualitative_palette
    return_palette = list()
    if("qualitative" %in% palette) {
        return_palette <- c(return_palette, as.list(qualitative_palette))
    }
    if("diverging" %in% palette) {
        return_palette <- c(return_palette, as.list(diverging_palette))
    }
    if("sequential" %in% palette) {
        return_palette <- c(return_palette, as.list(sequential_palette))
    }

    return(return_palette)
}



#' Embed tag counts or residuals with UMAP
#'
#' @param input_data Matrix with cells in rows and features in columns.
#' @param use_dim Maximum number of leading input columns to use.
#' @param n_component Number of UMAP coordinates per cell.
#' @param metric Distance metric for nearest-neighbour search.
#' @param min_dist Minimum distance between embedded points.
#' @param n_neighbors Number of neighbours per point, fewer than the cell count.
#' @param fast_sgd Enable fast stochastic gradient descent.
#' @param nn_method Nearest-neighbour search method.
#' @param cores Number of threads.
#' @param verbose Print progress information.
#' @param ... Additional arguments passed to [uwot::umap()].
#' @return Matrix of UMAP coordinates with input cell names as row names.
#' @export
compute_umap <- function(input_data, use_dim = 50,
                         n_component=2,
                         metric = "cosine",
                         min_dist = 0.1,
                         n_neighbors = 15L,
                         fast_sgd = FALSE,
                         nn_method = "annoy",
                         cores=1,
                         verbose=T, ...) {
    if (length(use_dim) != 1L || !is.finite(use_dim) || use_dim < 1 ||
        use_dim != floor(use_dim) || ncol(input_data) < 1L)
        stop("Provide a positive integer use_dim and at least one input column.")
    if (use_dim < ncol(input_data)) input_data <- input_data[, seq_len(use_dim), drop = FALSE]
    umap_proj <- uwot::umap(as.matrix(input_data),
                            n_components = n_component,
                            metric = metric,
                            min_dist = min_dist,
                            n_neighbors = n_neighbors,
                            fast_sgd = fast_sgd,
                            n_threads=cores,
                            verbose=verbose,
                            nn_method = nn_method,
                            ...)
    colnames(umap_proj) <- paste0("UMAP_", 1:n_component)
    rownames(umap_proj) <- rownames(input_data)
    return(umap_proj)
}





