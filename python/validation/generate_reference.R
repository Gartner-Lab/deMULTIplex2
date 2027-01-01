#!/usr/bin/env Rscript
# Run from the repository root with deMULTIplex2 installed in R.
# Rscript --vanilla python/validation/generate_reference.R OUT [GSM3501447.csv.gz]
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 1:2) stop("Provide a new directory and optionally a GSM3501447 CSV.")
if (length(args) == 2L && !file.exists(args[2L])) stop("Missing GEO input.")
library(deMULTIplex2)
if (packageVersion("deMULTIplex2") < "1.1.0") stop("Use deMULTIplex2 >= 1.1.0.")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
data(stoeckius_pbmc)
out <- args[1L]
if (!dir.create(out, recursive = TRUE)) stop("Use a new reference directory.")
writeLines(c(capture.output(sessionInfo()), paste("RNG:", paste(RNGkind(), collapse = ", ")),
             if (length(args) == 2L) paste("GSM3501447 MD5:", tools::md5sum(args[2L]))),
           file.path(out, "session.txt"))

# Keep double precision, including tiny probabilities, across the text interchange.
write_frame <- function(x, path, key = "cell") {
    frame <- as.data.frame(x, stringsAsFactors = FALSE)
    stopifnot(!is.null(rownames(x)), !anyDuplicated(rownames(x)))
    for (j in seq_along(frame)) {
        if (is.double(frame[[j]])) frame[[j]] <- sprintf("%.17g", frame[[j]])
    }
    frame <- data.frame(id = rownames(x), frame, check.names = FALSE)
    names(frame)[1L] <- key
    stream <- gzfile(path, "wt", compression = 1)
    on.exit(close(stream))
    write.table(frame, stream, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}

run_case <- function(label, x, ...) {
    message("Generating ", label, " (", nrow(x), " x ", ncol(x), ")")
    path <- file.path(out, label)
    stopifnot(dir.create(path))
    capture.output(result <- suppressMessages(demultiplexTags(x, plot.umap = "none", ...)))
    state <- .Random.seed
    s <- attr(result, "fit_settings")
    tags <- colnames(x)
    stopifnot(identical(names(result$df_list), tags),
              identical(result$final_assign, setNames(result$assign_table$final_assign,
                                                       rownames(result$assign_table))))
    cuts <- if (length(unique(s$init.cos.cut)) == 1L) s$init.cos.cut[1L] else s$init.cos.cut
    settings <- data.frame(sparse = inherits(x, "sparseMatrix"), seed = s$seed,
                           max_iter = s$max.iter, max_cell_fit = s$max.cell.fit,
                           init_cos_cut = paste(cuts, collapse = ","), prob_cut = s$prob.cut,
                           residual_type = s$residual.type)
    write.table(settings, file.path(path, "settings.tsv"), sep = "\t",
                quote = FALSE, row.names = FALSE)
    write_frame(as.matrix(x), file.path(path, "counts.tsv.gz"))
    write_frame(result$assign_table, file.path(path, "assignments.tsv.gz"))
    write_frame(result$prob_mtx, file.path(path, "probabilities.tsv.gz"))
    write_frame(result$res_mtx, file.path(path, "residuals.tsv.gz"))
    write_frame(1L * (result$prob_mtx > s$prob.cut), file.path(path, "calls.tsv.gz"))
    # An initially failed tag returns only an NA coefficient and NA theta in R.
    coefs <- t(vapply(result$coefs, function(fit) {
        unname(fit[c("(Intercept)", "log(tt.umi)", "theta")])
    }, numeric(3)))
    colnames(coefs) <- c("intercept", "slope", "theta")
    write_frame(coefs, file.path(path, "coefficients.tsv.gz"), "tag")
    for (j in seq_along(tags)) {
        write_frame(result$df_list[[j]], file.path(path, sprintf("diagnostics-%02d.tsv.gz", j)))
    }
    # These states aid debugging and are never passed to the Python classifier.
    streams <- do.call(cbind, c(attr(result, "tag_rng"), list(end = state)))
    rownames(streams) <- seq_len(nrow(streams))
    write_frame(streams, file.path(path, "rng.tsv.gz"), "position")
    print(table(result$assign_table$droplet_type))
    label
}

# Keep these cases in step with tools/compare-release.R.
subset <- stoeckius_pbmc[seq_len(1200), , drop = FALSE]
cases <- c(
    run_case("pbmc", stoeckius_pbmc),
    run_case("sparse", Matrix::Matrix(stoeckius_pbmc, sparse = TRUE),
             residual.type = "pearson", seed = 2),
    run_case("uncapped", subset, max.cell.fit = 10000, prob.cut = 0.7,
             init.cos.cut = rep(c(0.45, 0.5), 4)),
    run_case("small-cap", subset, max.cell.fit = 120, seed = 42)
)
rare <- cbind(subset, rare = as.numeric(seq_len(nrow(subset)) <= 2) * 100)
rare[1, ] <- 0
cases <- c(cases, run_case("zero-and-rare", rare, max.iter = 3))
if (length(args) == 2L) {
    # Fixed software test subset. This is not RNA quality control or an accuracy study.
    d <- read.csv(gzfile(args[2L]), row.names = 1)
    x <- as.matrix(d[, seq_len(12)])
    stopifnot(identical(colnames(x), paste0(rep(c("HEK", "THP1", "K562", "KG1"),
                                                each = 3), "_", LETTERS[1:3])))
    cases <- c(cases, run_case("cell-lines", x[rowSums(x) >= 100, , drop = FALSE]))
}
writeLines(cases, file.path(out, "cases.txt"))
