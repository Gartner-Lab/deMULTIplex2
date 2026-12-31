# Invoke with each installed library separately, e.g.
# R_LIBS=/path/to/library Rscript --vanilla tools/benchmark-r.R sparse 3
# Include process peak memory using /usr/bin/time -l (macOS) or -v (Linux).
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
scenario <- match.arg(args[1], c("pbmc", "sparse", "alignment", "summary", "diagnostics"))
reps <- as.integer(args[2])
stopifnot(reps >= 1L)
library(deMULTIplex2)
data.table::setDTthreads(1L)
data(stoeckius_pbmc)
data(multiseq_oligos)
setwd(tempdir())
set.seed(36)
if (scenario == "sparse") {
    n <- 32000L
    k <- 16L
    x <- matrix(rnbinom(n * k, size = 2, mu = 0.25), n, k,
                dimnames = list(paste0("cell", seq_len(n)), paste0("tag", seq_len(k))))
    x[cbind(seq_len(n), sample.int(k, n, replace = TRUE))] <- rnbinom(n, size = 4, mu = 100) + 1
    x <- Matrix::Matrix(x, sparse = TRUE)
    run <- function() demultiplexTags(x, plot.umap = "none")
} else if (scenario == "alignment") {
    refs <- multiseq_oligos[seq_len(24)]
    n <- 100000L
    dna <- function(n, size) do.call(paste0, replicate(size, sample(c("A", "C", "G", "T"),
                                                                       n, TRUE), simplify = FALSE))
    reads <- data.frame(Cell = sample(dna(2000, 16), n, TRUE),
                        Sample = c(sample(unname(refs), n - 5000, TRUE), dna(5000, 8)),
                        UMI = dna(n, 10), stringsAsFactors = FALSE)
    reads <- rbind(reads, reads[seq_len(500), ])
    run <- function() alignTags(reads, refs)
} else if (scenario == "summary") {
    run <- function() demultiplexTags(stoeckius_pbmc, plot.path = tempdir())
} else if (scenario == "diagnostics") {
    x <- stoeckius_pbmc[seq_len(384), ]
    run <- function() demultiplexTags(x, plot.diagnostics = TRUE, plot.path = tempdir())
} else {
    run <- function() demultiplexTags(stoeckius_pbmc, plot.umap = "none")
}
cat("R", as.character(getRversion()), "deMULTIplex2", as.character(packageVersion("deMULTIplex2")),
    scenario, "\n")
for (i in seq_len(reps)) {
    gc(reset = TRUE)
    elapsed <- system.time(invisible(capture.output(out <- suppressMessages(run()))))[["elapsed"]]
    heap <- gc()
    cat("run", i, "seconds", elapsed, "peak-vector-heap-MiB", heap["Vcells", "max used"] * 8 / 1024^2, "\n")
    if (scenario == "alignment") {
        cat("counted", sum(out), "\n")
    } else {
        print(table(out$assign_table$droplet_type))
    }
    dest <- Sys.getenv("DEMULTIPLEX2_BENCH_OUTPUT")
    if (i == 1L && nzchar(dest)) {
        saveRDS(if (scenario == "alignment") out else out[c("assign_table", "prob_mtx", "res_mtx", "coefs")],
                dest, compress = FALSE)
    }
    rm(out)
}
