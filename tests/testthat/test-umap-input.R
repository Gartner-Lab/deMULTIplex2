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

test_that("refitting keeps exported inputs and UMAP coordinates consistent", {
    data(stoeckius_pbmc, package = "deMULTIplex2")
    dir <- tempfile()
    dir.create(dir)
    x <- stoeckius_pbmc[seq_len(384), ]
    for (mode in c("residual", "umi")) {
        capture.output(original <- suppressMessages(demultiplexTags(
            x, plot.path = dir, plot.name = mode, plot.umap = mode,
            max.iter = 2, max.cell.fit = 100, return.umap.input = TRUE
        )))
        path <- file.path(dir, "saved-result.rds")
        saveRDS(original, path)
        capture.output(trial <- suppressMessages(refitTag(
            readRDS(path), "HTO_B", 0.35, plot.path = dir, plot.name = paste0(mode, "-new")
        )))
        expect_false(identical(original$res_mtx, trial$res_mtx))
        expect_identical(rownames(trial$umap), rownames(x))
        if (mode == "residual") {
            expect_identical(trial$umap_input, trial$res_mtx)
            expect_false(identical(trial$umap, original$umap))
        } else {
            expect_identical(trial$umap_input, original$umap_input)
            expect_identical(trial$umap, original$umap)
        }
        expect_identical(readRDS(path), original)
    }
    expect_length(list.files(dir, pattern = "[.]pdf$"), 4)
    expect_error(refitTag(unclass(list()), "HTO_B", 0.3), "demultiplexTags")
    expect_error(refitTag(original, "HTO_B", c(HTO_C = 0.3)), "match")
    expect_error(suppressWarnings(suppressMessages(refitTag(original, "HTO_B", 1))),
                 "No successful fit")
    expect_error(refitTag(original, "HTO_B", 0.3, plot.diagnostics = TRUE), "plot.path")
})
