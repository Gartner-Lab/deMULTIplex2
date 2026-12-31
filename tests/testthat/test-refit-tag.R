fit_refit_example <- function(cutoff, residual = "rqr") {
    data(stoeckius_pbmc, package = "deMULTIplex2", envir = environment())
    capture.output(result <- suppressMessages(demultiplexTags(
        stoeckius_pbmc[seq_len(384), ], init.cos.cut = cutoff, seed = 23,
        max.iter = 2, max.cell.fit = 100, min.quantile.fit = 0.08,
        max.quantile.fit = 0.9, prob.cut = 0.8, residual.type = residual,
        plot.umap = "none"
    )))
    result
}

expect_refit_calls <- function(result) {
    # Derive all cell-level outputs independently from the revised posteriors.
    positive <- result$prob_mtx > 0.8
    counts <- rowSums(positive)
    types <- c("negative", "singlet", "multiplet")[pmin(counts, 2) + 1L]
    tags <- vapply(seq_len(nrow(positive)), function(i) {
        if (counts[i] == 1L) colnames(positive)[positive[i, ]] else NA_character_
    }, character(1))
    calls <- ifelse(is.na(tags), types, tags)
    expected <- data.frame(barcode_assign = tags, barcode_count = unname(counts),
                           droplet_type = types, final_assign = calls,
                           row.names = rownames(positive), stringsAsFactors = FALSE)
    expect_identical(result$assign_table, expected)
    expect_identical(result$final_assign, stats::setNames(calls, rownames(positive)))
}

test_that("partial and reordered cutoffs are matched by tag name", {
    partial <- fit_refit_example(c(HTO_B = 0.4))
    cuts <- stats::setNames(rep(0.5, 8), colnames(partial$prob_mtx))
    cuts["HTO_B"] <- 0.4
    reordered <- fit_refit_example(rev(cuts))
    positional <- fit_refit_example(unname(cuts))
    expect_identical(attr(partial, "fit_settings")$init.cos.cut, cuts)
    expect_identical(attr(reordered, "fit_settings")$init.cos.cut, cuts)
    expect_identical(partial$prob_mtx, positional$prob_mtx)
    expect_identical(reordered$df_list, positional$df_list)
})

test_that("ambiguous tag names and invalid cutoffs fail before fitting", {
    x <- cbind(HTO_A = 1:30, HTO_B = 30:1)
    for (cuts in list(c(HTO_B = 0.4, HTO_B = 0.5), c(unknown = 0.3),
                      c(HTO_B = 0.4, 0.3), stats::setNames(0.4, NA_character_),
                      c(HTO_A = -0.1), c(HTO_A = 1.1), c(HTO_B = NA_real_),
                      c(HTO_A = Inf), c(HTO_A = "0.3"))) {
        expect_error(demultiplexTags(x, init.cos.cut = cuts, plot.umap = "none"))
    }
})

test_that("a refit reproduces the target's capped fit without rerunning other tags", {
    original <- fit_refit_example(0.5)
    target <- "HTO_B"
    others <- setdiff(colnames(original$prob_mtx), target)
    full <- fit_refit_example(c(HTO_B = 0.35))
    # The target is downstream of a sampled fit and two residual draws.
    # Reusing the initial seed alone would therefore give different results.
    expect_false(identical(original$prob_mtx[, target], full$prob_mtx[, target]))

    # Older testthat versions lack binding mocks. Keep all numerical tests
    # active there and count actual EM calls when mocking is available.
    can_count <- "local_mocked_bindings" %in% getNamespaceExports("testthat")
    if (can_count) {
        original_em <- fit.em
        n_fits <- 0L
        testthat::local_mocked_bindings(fit.em = function(...) {
            n_fits <<- n_fits + 1L
            original_em(...)
        }, .package = "deMULTIplex2")
    }
    set.seed(833)
    caller_state <- get(".Random.seed", envir = .GlobalEnv)
    capture.output(revised <- suppressMessages(refitTag(original, target, 0.35)))
    expect_identical(get(".Random.seed", envir = .GlobalEnv), caller_state)
    if (can_count) expect_identical(n_fits, 1L)
    expect_identical(attr(revised, "fit_settings")$init.cos.cut,
                     attr(full, "fit_settings")$init.cos.cut)
    expect_identical(revised$prob_mtx[, target], full$prob_mtx[, target])
    expect_identical(revised$coefs[[target]], full$coefs[[target]])
    expect_identical(revised$df_list[[target]], full$df_list[[target]])
    expect_identical(revised$prob_mtx[, others], original$prob_mtx[, others])
    expect_identical(revised$coefs[others], original$coefs[others])
    expect_identical(revised$df_list[others], original$df_list[others])
    expect_refit_calls(revised)

    # RQR bounds depend on all raw columns, including the refitted tag.
    raw <- vapply(revised$df_list, function(d) d$rqr, numeric(nrow(revised$prob_mtx)))
    dimnames(raw) <- dimnames(revised$prob_mtx)
    expect_true(any(is.infinite(raw)))
    raw[is.na(raw)] <- 0
    finite <- raw[is.finite(raw)]
    raw[raw == Inf] <- max(finite) + 1
    raw[raw == -Inf] <- min(finite) - 1
    expect_identical(revised$res_mtx, raw)
})

test_that("a failed tag can be recovered and its Pearson residuals restored", {
    expect_warning(failed <- fit_refit_example(c(HTO_B = 1), residual = "pearson"),
                   "HTO_B.*No fit available")
    expect_true(all(failed$prob_mtx[, "HTO_B"] == 0))
    expect_true(is.na(failed$coefs$HTO_B[["theta"]]))
    capture.output(recovered <- suppressMessages(refitTag(failed, "HTO_B", 0.5)))
    expect_true(is.finite(recovered$coefs$HTO_B[["theta"]]))
    expect_true(any(recovered$final_assign == "HTO_B"))
    expect_identical(unname(recovered$res_mtx[, "HTO_B"]),
                     recovered$df_list$HTO_B$pearson_residual)
    expect_identical(recovered$df_list[-2], failed$df_list[-2])
    expect_refit_calls(recovered)

    for (tag in list("unknown", "", NA_character_, c("HTO_A", "HTO_B"))) {
        expect_error(refitTag(recovered, tag, 0.3))
    }
    for (cut in list(-0.1, 1.1, Inf, NA_real_, "0.4", numeric(), c(0.3, 0.4))) {
        expect_error(refitTag(recovered, "HTO_B", cut))
    }
})
