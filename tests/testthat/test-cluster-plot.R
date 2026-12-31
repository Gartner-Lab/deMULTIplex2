cluster_plot_fixture <- function() {
    ids <- paste0("cell_", c(9, 7, 5, 1, 12, 8, 10, 6, 4, 2, 3, 11))
    groups <- rep(c("North", "West", "East", "South"), c(6, 3, 2, 1))
    # Separate clusters on the x axis so we can check which text belongs
    # to each group without requiring a particular label placement method.
    xy <- cbind(UMAP_1 = rep(c(0, 10, 20, 30), c(6, 3, 2, 1)) + seq_along(ids)/100,
                UMAP_2 = seq_along(ids) * -0.5)
    rownames(xy) <- ids
    tbl <- data.frame(
        barcode_assign = c("tag-B", "tag-A", "tag-A", NA, NA, NA,
                           "tag-B", "tag-C", NA, NA, NA, "tag-D"),
        droplet_type = c(rep("singlet", 3), rep("multiplet", 3),
                         "singlet", "singlet", "negative", "multiplet", "negative", "singlet"),
        row.names = ids, stringsAsFactors = FALSE
    )
    list(result = list(umap = xy, assign_table = tbl),
         clusters = stats::setNames(groups, ids))
}

cluster_plot_labels <- function(plot) {
    layers <- ggplot2::ggplot_build(plot)$data
    text <- Filter(function(layer) "label" %in% names(layer), layers)
    if (!length(text)) return(character())
    x <- unlist(lapply(text, function(layer) layer$x), use.names = FALSE)
    labels <- unlist(lapply(text, function(layer) as.character(layer$label)), use.names = FALSE)
    labels[order(x)]
}

test_that("user clusters align to retained cells without changing the UMAP", {
    f <- cluster_plot_fixture()
    clusters <- c(excluded = "unused", rev(f$clusters))
    p <- plotTagClusters(f$result, clusters)
    expect_true(inherits(p, "ggplot"))
    expect_equal(p$data$UMAP_1, unname(f$result$umap[, 1]))
    expect_equal(p$data$UMAP_2, unname(f$result$umap[, 2]))
    expect_identical(as.character(p$data$cluster), unname(f$clusters))
    expect_identical(cluster_plot_labels(p), c("North", "West", "East", "South"))

    ids <- rep(c(7L, 0L, 12L, 5L), c(6, 3, 2, 1))
    unlabelled <- plotTagClusters(f$result, ids, label.by = "none")
    expect_identical(as.character(unlabelled$data$cluster), as.character(ids))
    expect_length(cluster_plot_labels(unlabelled), 0L)
})

test_that("barcode labels distinguish the dominant singlet, ties and absent singlets", {
    f <- cluster_plot_fixture()
    # Reorder assignments independently of both the coordinates and clusters.
    f$result$assign_table <- f$result$assign_table[rev(seq_len(nrow(f$result$umap))), ]
    p <- plotTagClusters(f$result, rev(f$clusters), label.by = "barcode")
    labels <- cluster_plot_labels(p)
    expect_length(labels, 4L)
    expect_match(labels[1], "tag-A", fixed = TRUE)
    expect_match(tolower(labels[2]), "tie|ambiguous|mixed")
    expect_match(tolower(labels[3]), "no[ _-]*singlet|none|unassigned|no[ _-]*barcode")
    expect_match(labels[4], "tag-D", fixed = TRUE)
    expect_identical(as.character(p$data$cluster), unname(f$clusters))
})

test_that("invalid cluster assignments cannot silently shift cells", {
    f <- cluster_plot_fixture()
    ids <- f$clusters
    expect_error(plotTagClusters(f$result, ids[-1]))
    expect_error(plotTagClusters(f$result, c(ids[-1], unrelated = "North")))
    expect_error(plotTagClusters(f$result, c(ids, ids[1])))
    expect_error(plotTagClusters(f$result, unname(ids[-1])))
    expect_error(plotTagClusters(f$result, c(unname(ids), "extra")))
    expect_error(plotTagClusters(f$result, replace(ids, 1, NA_character_)))
    expect_error(plotTagClusters(f$result, replace(ids, 1, "")))
    names(ids)[2] <- ""
    expect_error(plotTagClusters(f$result, ids))
    names(ids)[2] <- NA_character_
    expect_error(plotTagClusters(f$result, ids))
})

test_that("missing coordinates and misaligned assignment tables are reported", {
    f <- cluster_plot_fixture()
    incomplete <- f$result
    incomplete$assign_table <- incomplete$assign_table[-1, ]
    expect_error(plotTagClusters(incomplete, f$clusters, label.by = "barcode"))
    no_umap <- f$result
    no_umap$umap <- as.matrix(NA) # deMULTIplex2 output for plot.umap = "none"
    expect_error(plotTagClusters(no_umap, f$clusters))
    no_umap$umap <- NULL
    expect_error(plotTagClusters(no_umap, f$clusters))
})
