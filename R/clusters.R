#' Color the existing UMAP by user-supplied clusters
#'
#' The embedding and sample calls are left unchanged. With `label.by = "barcode"`,
#' each label is the most frequent barcode among that cluster's singlets.
#' The label describes a plurality. Tied barcodes and clusters without singlets
#' are marked explicitly. Multiplets and negatives are still displayed.
#'
#' @param result A [demultiplexTags()] result with UMAP coordinates.
#' @param clusters One cluster per cell. Named vectors are aligned by cell ID
#'   and may include excluded cells. Unnamed vectors must be in UMAP row order
#'   and have exactly one value per retained cell.
#' @param label.by Use cluster names, dominant singlet barcodes, or no labels.
#' @param point.size Size of cell points.
#' @param label.size Size of the labels.
#' @return A ggplot object. Its data contain the UMAP coordinates and cluster
#'   for each retained cell.
#' @examples
#' data(stoeckius_pbmc)
#' result <- demultiplexTags(stoeckius_pbmc[1:384, ], plot.path = tempdir(),
#'                           return.umap.input = TRUE)
#' set.seed(1)
#' groups <- stats::kmeans(result$umap_input, centers = 8, nstart = 5)$cluster
#' plotTagClusters(result, groups, label.by = "barcode")
#' @export
plotTagClusters <- function(result, clusters, label.by = c("cluster", "barcode", "none"),
                            point.size = 1, label.size = 3) {
    label.by <- match.arg(label.by)
    xy <- result[["umap"]]
    if (!is.matrix(xy) || !is.numeric(xy) || ncol(xy) != 2L ||
        !nrow(xy) || any(!is.finite(xy))) {
        stop("A result with two finite UMAP coordinates per cell is required.")
    }
    ids <- rownames(xy)
    if (is.null(ids)) ids <- as.character(seq_len(nrow(xy)))
    if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
        stop("UMAP cell IDs must be unique and nonempty.")
    }
    if (!is.atomic(clusters) || !is.null(dim(clusters))) {
        stop("Provide clusters as a vector or factor.")
    }
    keys <- names(clusters)
    if (!is.null(keys)) {
        if (anyNA(keys) || any(!nzchar(trimws(keys))) || anyDuplicated(keys) ||
            !all(ids %in% keys)) {
            stop("Named clusters must match every retained cell once, with unique, nonempty IDs.")
        }
        clusters <- clusters[match(ids, keys)]
    }
    if (length(clusters) != length(ids) || anyNA(clusters) ||
        any(!nzchar(trimws(as.character(clusters))))) {
        stop("Supply one nonempty cluster per retained cell.")
    }
    df <- data.frame(UMAP_1 = xy[, 1], UMAP_2 = xy[, 2],
                     cluster = droplevels(as.factor(unname(clusters))), row.names = ids)
    p <- ggplot(df, aes(.data$UMAP_1, .data$UMAP_2)) +
        point_layer()(aes(color = .data$cluster), size = point.size, stroke = 0) +
        labs(x = "UMAP 1", y = "UMAP 2", color = "Cluster") +
        ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(size = 3))) +
        theme_classic() + ggplot2::coord_equal()
    if (label.by == "none") return(p)

    if (label.by == "barcode") {
        calls <- result[["assign_table"]]
        if (!all(c("droplet_type", "barcode_assign") %in% names(calls)) ||
            anyDuplicated(rownames(calls)) || !all(ids %in% rownames(calls))) {
            stop("Barcode labels require an assignment table matching the UMAP cells.")
        }
        calls <- calls[ids, , drop = FALSE]
        barcodes <- as.character(calls$barcode_assign)
        barcodes[calls$droplet_type != "singlet"] <- NA_character_
    }
    # Anchor each label to an observed cell near its cluster's coordinate medians.
    groups <- split(seq_along(ids), df$cluster)
    anchors <- vapply(groups, function(i) {
        x <- df$UMAP_1[i]
        y <- df$UMAP_2[i]
        i[which.min((x - stats::median(x))^2 + (y - stats::median(y))^2)]
    }, integer(1))
    labels <- df[anchors, , drop = FALSE]
    labels$text <- if (label.by == "cluster") names(groups) else {
        vapply(groups, function(i) {
            counts <- table(barcodes[i])
            if (!length(counts)) return("No singlets")
            top <- names(counts)[counts == max(counts)]
            if (length(top) == 1L) top else paste("Tie", paste(top, collapse = " / "))
        }, character(1))
    }
    p + ggplot2::geom_label(data = labels, aes(label = .data$text), size = label.size,
                            fill = "white", color = "black", show.legend = FALSE)
}
