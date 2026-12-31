test_that("the public classifier retains its released fitting and calling defaults", {
    defaults <- formals(demultiplexTags)
    expect_equal(defaults$max.cell.fit, 10000)
    expect_equal(defaults$max.iter, 10)
    expect_equal(defaults$init.cos.cut, 0.5)
    expect_equal(defaults$prob.cut, 0.5)
    expect_equal(defaults$converge.threshold, 1e-3)
    expect_equal(defaults$min.quantile.fit, 0.05)
    expect_equal(defaults$max.quantile.fit, 0.95)
    expect_equal(defaults$seed, 1)
})

test_that("each cell agrees with v1.0.2 with and without class subsampling", {
    skip_if(getRversion() < "3.6.0", "Reference sampling uses R 3.6+ defaults")
    data(stoeckius_pbmc, package = "deMULTIplex2")
    expected <- read.delim(test_path("fixtures", "pbmc-v1.0.2.tsv"),
                           stringsAsFactors = FALSE)
    x <- stoeckius_pbmc[seq_len(384), , drop = FALSE]
    expect_identical(rownames(x), expected$cell)
    for (cap in c(10000, 100)) {
        capture.output(result <- suppressMessages(demultiplexTags(
            x, seed = 1, max.iter = 3, max.cell.fit = cap, plot.umap = "none"
        )))
        calls <- if (cap == 100) expected$capped else expected$uncapped
        expect_identical(result$final_assign, setNames(calls, expected$cell))
        expect_identical(dimnames(result$prob_mtx), dimnames(x))
        expect_equal(result$assign_table$barcode_count,
                     unname(rowSums(result$prob_mtx > 0.5)))
    }
})
