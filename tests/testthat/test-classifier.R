test_that("ambiguous identifiers and invalid raw counts fail before fitting", {
    x <- matrix(1:6, 3, dimnames = list(c("c1", "c2", "c3"), c("t1", "t2")))
    expect_error(demultiplexTags(x[, c(1, 1)]), "unique.*tag names")
    expect_error(demultiplexTags(unname(x)), "tag names")
    expect_error(demultiplexTags(x[c(1, 1), ]), "Cell names")
    expect_error(demultiplexTags(x[0, ]), "at least one cell")
    expect_error(demultiplexTags(x * 0), "zero total")
    expect_error(demultiplexTags(as.character(x)), "numeric matrix")
    for (invalid in c(-1, 0.1, NA, Inf, NaN)) {
        bad <- x
        bad[1, 1] <- invalid
        expect_error(demultiplexTags(bad), "whole UMI counts")
        expect_error(demultiplexTags(Matrix::Matrix(bad, sparse = TRUE)), "whole UMI counts")
    }
    colnames(x) <- c("t1", "  ")
    expect_error(demultiplexTags(x), "tag names")
})

test_that("cutoffs, fitting limits and incompatible plotting options are checked", {
    x <- cbind(A = 1:50, B = 50:1)
    expect_error(demultiplexTags(x, init.cos.cut = rep(0.5, 3)), "init.cos.cut")
    expect_error(demultiplexTags(x, init.cos.cut = c(0.5, NA)), "init.cos.cut")
    expect_error(demultiplexTags(x, prob.cut = -1), "prob.cut")
    expect_error(demultiplexTags(x, min.quantile.fit = 0.96), "min.quantile.fit")
    expect_error(demultiplexTags(x, max.iter = 0), "max.iter")
    expect_error(demultiplexTags(x, max.cell.fit = NA_real_), "max.cell.fit")
    expect_error(demultiplexTags(x, converge.threshold = NA_real_), "converge.threshold")
    expect_error(demultiplexTags(x, umap.nn = 50), "umap.nn")
    expect_error(demultiplexTags(x, plot.diagnostics = TRUE, plot.umap = "none"),
                 "plot.diagnostics")
})

test_that("a single retained cell keeps its name and dimensions on initial failure", {
    x <- matrix(c(0, 2, 0), ncol = 1, dimnames = list(c("a", "b", "c"), "tag"))
    expect_warning(
        capture.output(result <- suppressMessages(demultiplexTags(x, plot.umap = "none"))),
        "Tag tag, iteration 1 failed.*No fit available"
    )
    expect_identical(result$final_assign, c(b = "negative"))
    expect_identical(dimnames(result$prob_mtx), list("b", "tag"))
    expect_identical(rownames(result$df_list$tag), "b")
    expect_equal(result$prob_mtx[1, 1], 0)
    expect_true(is.na(result$coefs$tag[["theta"]]))
})

test_that("the diagnostics reproduce both E-step scores and the posterior", {
    data(stoeckius_pbmc, package = "deMULTIplex2")
    x <- stoeckius_pbmc[seq_len(384), ]
    capture.output(result <- suppressMessages(demultiplexTags(
        as.data.frame(x), max.iter = 1, plot.umap = "none", max.cell.fit = Inf
    )))
    for (bc in colnames(x)) {
        d <- result$df_list[[bc]]
        below <- d$bc.umi < d$pred0
        expect_true(any(below))
        expect_true(all(d$prob0[below] == 1))
        expect_equal(d$prob0[!below], stats::dnbinom(
            d$bc.umi[!below], mu = d$pred0[!below], size = result$coefs[[bc]][["theta"]]
        ))
        prior <- mean(d$cos.umi > 0.5)
        mixture <- (1 - prior) * d$prob0 + prior * d$prob1
        expect_equal(d$post1, prior * d$prob1 / mixture)
        expect_identical(d$post1, unname(result$prob_mtx[, bc]))
    }
})

test_that("a failed later M-step retains the entire previous fit", {
    data(stoeckius_pbmc, package = "deMULTIplex2")
    x <- stoeckius_pbmc[seq_len(384), ]
    d <- data.frame(bc.umi = x[, 3], tt.umi = rowSums(x),
                    cos.umi = x[, 3] / sqrt(rowSums(x^2)))
    # Initially 80 positive cells, then 55 after updating memberships.
    run <- function(n) {
        set.seed(1)
        suppressMessages(fit.em(d, init.cos.cut = 0.05, max.iter = n, min.cell.fit = 70))
    }
    first <- run(1)
    expect_warning(last <- run(2), "iteration 2 failed.*last successful fit")
    expect_identical(last, first)
})

test_that("likelihood underflow is distinguished from a failed M-step", {
    data(stoeckius_pbmc, package = "deMULTIplex2")
    x <- stoeckius_pbmc[seq_len(384), ]
    # The outlier is outside fitting quantiles but must still be scored.
    outlier <- rbind(x, outlier = c(1e12, 1e12, rep(0, 6)))
    expect_error(capture.output(suppressMessages(demultiplexTags(
        outlier, max.iter = 1, plot.umap = "none"
    ))), "iteration 1 produced a non-finite mixture likelihood")

    d <- data.frame(bc.umi = x[, 2], tt.umi = rowSums(x),
                    cos.umi = x[, 2] / sqrt(rowSums(x^2)))
    d <- rbind(d, c(1e10, 2e10, 1 / sqrt(2)))
    expect_warning(result <- suppressMessages(fit.em(d, init.cos.cut = 0.75, max.iter = 2)),
                   "iteration 2 produced a non-finite mixture likelihood")
    expect_true(all(result$df$post1 == 0))
    expect_true(is.na(result$fit0[["theta"]]))
})

test_that("sparse input and Pearson output preserve calls and random draws", {
    data(stoeckius_pbmc, package = "deMULTIplex2")
    border <- c(7, 1, 5, 11, 0, 0, 0, 0)
    x <- rbind(stoeckius_pbmc[seq_len(384), ], border = border, empty = rep(0, 8))
    run <- function(counts, residual) {
        capture.output(result <- suppressMessages(demultiplexTags(
            counts, plot.umap = "none", residual.type = residual,
            init.cos.cut = rep(0.5, 8), seed = 10, max.cell.fit = 100, max.iter = 3
        )))
        list(result = result, next.draw = stats::runif(1))
    }
    dense <- run(x, "rqr")
    sparse <- run(Matrix::Matrix(x, sparse = TRUE), "pearson")
    expect_identical(dense$next.draw, sparse$next.draw)
    expect_identical(dense$result$df_list, sparse$result$df_list)
    expect_identical(dense$result$final_assign, sparse$result$final_assign)
    expect_identical(names(dense$result$final_assign), rownames(x)[-nrow(x)])
    expect_identical(tail(dense$result$df_list[[1]]$cos.umi, 1),
                     border[1] / norm(border, type = "2"))
    expect_identical(unname(sparse$result$res_mtx[, 1]),
                     sparse$result$df_list[[1]]$pearson_residual)
})

test_that("assignments use strict probability comparisons without random tie breaks", {
    data(stoeckius_pbmc, package = "deMULTIplex2")
    x <- stoeckius_pbmc[seq_len(384), ]
    run <- function(cut) {
        capture.output(result <- suppressMessages(demultiplexTags(
            x, plot.umap = "none", max.iter = 1, prob.cut = cut
        )))
        list(result = result, next.draw = stats::runif(1))
    }
    initial <- run(0.5)
    p <- initial$result$prob_mtx
    cut <- p[which.min(abs(p - 0.5))]
    tied <- run(cut)
    expect_identical(tied$next.draw, initial$next.draw)
    expect_identical(tied$result$assign_table$barcode_count, unname(rowSums(p > cut)))
    expect_false(identical(rowSums(p > cut), rowSums(p >= cut)))
})
