test_that("the optional matrix is exactly the UMAP input, in retained-cell order", {
    data(stoeckius_pbmc, package = "deMULTIplex2")
    x <- rbind(stoeckius_pbmc[seq_len(384), ], empty = 0)
    dir <- tempfile()
    dir.create(dir)
    for (mode in c("residual", "umi")) {
        path <- file.path(dir, paste0(mode, ".rds"))
        capture.output(res <- suppressMessages(demultiplexTags(
            Matrix::Matrix(x, sparse = TRUE), max.iter = 1,
            plot.umap = mode, plot.path = dir, plot.name = mode,
            return.umap.input = TRUE, umap.input.path = path
        )))
        expected <- if (mode == "residual") res$res_mtx else x[seq_len(384), ]
        expect_identical(res$umap_input, expected)
        expect_identical(rownames(res$umap_input), rownames(res$umap))
        expect_identical(readRDS(path), res$umap_input)
        expect_identical(colnames(res$umap_input), colnames(x))
        expect_error(demultiplexTags(x, umap.input.path = path), "exists")
    }
    expect_length(list.files(dir, pattern = "[.]pdf$"), 2)
    capture.output(default <- suppressMessages(demultiplexTags(
        x, plot.umap = "none", max.iter = 1
    )))
    expect_false("umap_input" %in% names(default))
    expect_identical(default$final_assign, res$final_assign)
    expect_error(demultiplexTags(x, plot.umap = "none", return.umap.input = TRUE),
                 "plot.umap")
})
