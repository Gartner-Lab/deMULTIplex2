test_that("heatmaps align cell IDs, retain singleton groups and omit absent calls", {
    x <- matrix(c(1, 3, 5, 7, 0, 10, 20, 30), 4, 2,
                dimnames = list(letters[1:4], c("A", "B")))
    calls <- c(c = "negative", a = "A", d = "multiplet", b = "A")
    plot <- tagCallHeatmap(Matrix::Matrix(x, sparse = TRUE), calls, log = FALSE)
    expect_identical(levels(plot$data$Call), c("A", "multiplet", "negative"))
    expect_equal(plot$data$Mean, c(2, 7, 5, 5, 30, 20))
    expect_equal(tagCallHeatmap(x, c(a = "A", b = "A"))$data$Mean, c(log10(3)/2, 0.5))
    expect_equal(tagCallHeatmap(x[, 1, drop = FALSE], c("A", "A", NA, NA),
                                log = FALSE)$data$Mean, 2)
    expect_error(tagCallHeatmap(x, c(z = "A")), "barcodes")
    expect_error(tagCallHeatmap(x, "A"), "one value")
})

test_that("a histogram handles equal totals and a single selected tag", {
    x <- cbind(A = 1:3, B = 19:17)
    p <- tagHist(x, select = 1, plotnUMI = FALSE, scale_y_sqrt = TRUE)
    expect_equal(p$data$Count, 1:3)
    expect_identical(levels(p$data$Barcode), "A")
    expect_error(tagHist(x, minUMI = 30), "No cells")
})

test_that("ROC helpers respect strict, custom and single cutoffs and label order", {
    prob <- cbind(A = c(0.9, 0.5, 0.1), B = c(0.1, 0.5, 0.9))
    rownames(prob) <- letters[1:3]
    truth <- c(c = "B", a = "A", b = "A")
    r <- prob_to_mean_roc(prob, truth, cuts = c(0.5, 0, 1))
    expect_equal(r$mean_tpr, c(0.75, 1, 0))
    expect_equal(r$mean_fpr, c(0, 1, 0))
    expect_equal(prob_to_mean_roc(prob, truth, cuts = 0.5), r[1, , drop = FALSE])
    expect_equal(prob_to_mean_roc(prob[, 1, drop = FALSE], truth, 0.5)$mean_tpr, 0.5)
    expect_error(roc_stats(1, c(0, 1)), "equal lengths")
    rates <- roc_stats(c(TRUE, FALSE), c(0.9, 0.1), cuts = c(0, 0.5, 1))
    expect_equal(compute_auc(rates[, "fpr"], rates[, "tpr"]), 1)
    expect_equal(compute_auc(c(1, 0), c(1, 0)), 0.5)
})

test_that("benchmark statistics align named calls and combine tags for each identity", {
    mapping <- data.frame(tag = factor(c("A", "A2", "B")), true_label = factor(c("x", "x", "y")))
    reference <- c(a = "x", b = "x", c = "y", d = "doublet")
    calls <- c(d = "Multiplet", b = "A2", a = "A", c = "B")
    result <- confusion_stats(calls, reference, mapping)
    expect_equal(unname(result$tag_stats$x["tp"]), 2)
    expect_equal(unname(result$singlet_avg_stats), rep(1, 3))
    expect_equal(unname(result$doublet_avg_stats), c(1, 0, 0))
    expect_equal(confusion_stats(unname(calls[names(reference)]), unname(reference), mapping),
                 result)
    expect_error(confusion_stats("A", reference, mapping), "lengths")
})

test_that("the benchmark passes the seed and fit options to the classifier", {
    data(stoeckius_pbmc, package = "deMULTIplex2")
    x <- stoeckius_pbmc[seq_len(384), , drop = FALSE]
    mapping <- data.frame(tag = colnames(x), true_label = colnames(x))
    truth <- setNames(colnames(x)[max.col(x, ties.method = "first")], rownames(x))
    capture.output(direct <- suppressMessages(demultiplexTags(
        x, seed = 42, max.iter = 2, max.cell.fit = 100, plot.umap = "none"
    )))
    capture.output(bench <- suppressMessages(benchmark_demultiplex2(
        x, truth, mapping, seed = 42, max.iter = 2, max.cell.fit = 100, plot.umap = "none"
    )))
    expect_identical(bench$res$prob_mtx, direct$prob_mtx)
    expect_identical(bench$res$res_mtx, direct$res_mtx)
})

test_that("simulation handles small groups and keeps released seeded values", {
    expect_equal(dim(simulateTags(n.cell = 2, n.bc = 2)), c(4, 2))
    expect_equal(dim(simulateTags(n.cell = c(1, 0), n.bc = 2)), c(1, 2))
    expect_equal(dim(simulateTags(n.cell = 10, n.bc = 1)), c(11, 1))
    expect_error(simulateTags(n.cell = c(-1, 3), n.bc = 2), "n.cell")
    skip_if(getRversion() < "3.6.0", "Reference sampling uses R 3.6+ defaults")
    sim <- simulateTags(n.cell = 5, n.bc = 2, return.all = TRUE)
    expect_s3_class(sim$final.umi.mtx, "data.frame")
    expect_identical(sim$final.umi.mtx$bc1, c(273, 565, 238, 2130, 627, 33, 102, 100, 160, 83, 416))
    expect_identical(sim$final.umi.mtx$bc2, c(68, 81, 61, 198, 80, 260, 761, 909, 817, 400, 60))
})

test_that("downsampling handles zeros, sparse counts and single tags", {
    x <- rbind(a = c(0, 10, 0, 4), b = rep(0, 4), c = c(2, 0, 1, 0))
    colnames(x) <- LETTERS[1:4]
    sampled <- downsample_mtx_umi(x, 0.5)
    expect_identical(dimnames(sampled), dimnames(x))
    expect_equal(rowSums(sampled), floor(rowSums(x) * 0.5))
    expect_true(all(sampled <= x))
    expect_identical(downsample_mtx_umi(Matrix::Matrix(x, sparse = TRUE), 0.5), sampled)
    expect_equal(downsample_mtx_umi(x[, 2, drop = FALSE], 1), x[, 2, drop = FALSE])
    expect_error(downsample_mtx_umi(x, 1.1), "ratio")
    expect_error(downsample_mtx_umi(x / 3), "integer")
})

test_that("palette helpers handle empty and repeated labels", {
    expect_identical(gg_color_hue(0), character())
    expect_identical(get_factor_color(character()), character())
    expect_identical(get_brewer_set("div"), get_brewer_set("diverging"))
    colours <- get_factor_color(c("x", "y", "x", NA), "Set2")
    expect_identical(colours[1], colours[3])
    expect_true(is.na(colours[4]))
    expect_length(get_gradient_color("BlueGreenRed", 3), 3)
    expect_error(get_gradient_color("unknown"), "Unknown")
})

test_that("UMAP accepts fewer than 50 columns and preserves cell names", {
    x <- cbind(a = 1:20, b = (1:20) %% 3, c = 20:1)
    rownames(x) <- paste0("cell", seq_len(nrow(x)))
    set.seed(1)
    u <- compute_umap(x, n_neighbors = 5, n_epochs = 5, init = "random", verbose = FALSE)
    expect_identical(dimnames(u), list(rownames(x), c("UMAP_1", "UMAP_2")))
})
