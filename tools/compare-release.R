# Run in separate R processes with the v1.0.2 and candidate libraries.
# Rscript tools/compare-release.R record /tmp/reference [GSM3501447.csv.gz]
# Rscript tools/compare-release.R check  /tmp/reference [GSM3501447.csv.gz]
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 2:3, args[1] %in% c("record", "check"))
library(deMULTIplex2)
data(stoeckius_pbmc)
record <- args[1] == "record"
if (record) {
    stopifnot(packageVersion("deMULTIplex2") == "1.0.2")
    if (!dir.create(args[2])) stop("Use a new directory for reference results")
}
print(sessionInfo())
print(RNGkind())

run_case <- function(label, x, ...) {
    path <- file.path(args[2], paste0(label, ".rds"))
    capture.output(result <- suppressMessages(demultiplexTags(x, plot.umap = "none", ...)))
    # Preserve the generator state too. RQR draws affect sampling of later tags.
    result$rng <- .Random.seed
    cat(label, nrow(x), "cells,", ncol(x), "tags\n")
    print(table(result$assign_table$droplet_type))
    if (record) {
        saveRDS(result, path, compress = FALSE)
        return(invisible(NULL))
    }

    ref <- readRDS(path)
    stopifnot(identical(names(result), names(ref)),
              identical(names(result$df_list), names(ref$df_list)))
    # The only intended numerical change is the below-mean diagnostic in
    # df_list. The release already used 1 in the E-step itself.
    if (packageVersion("deMULTIplex2") > "1.0.2") for (tag in names(ref$df_list)) {
        old <- ref$df_list[[tag]]
        below <- which(old$bc.umi < old$pred0)
        if (length(below)) old$prob0[below] <- 1
        ref$df_list[[tag]] <- old
    }
    for (field in names(ref)) {
        if (!identical(result[[field]], ref[[field]])) {
            detail <- all.equal(result[[field]], ref[[field]], tolerance = 0)
            stop(label, " differs from v1.0.2 in ", field, " — ",
                 paste(head(detail, 4), collapse = ", "))
        }
    }
    cat("Exact agreement for", label, "after the documented diagnostic correction\n")
}

run_case("pbmc", stoeckius_pbmc)
run_case("sparse", Matrix::Matrix(stoeckius_pbmc, sparse = TRUE),
         residual.type = "pearson", seed = 2)
x <- stoeckius_pbmc[seq_len(1200), , drop = FALSE]
run_case("uncapped", x, max.cell.fit = 10000, prob.cut = 0.7,
         init.cos.cut = rep(c(0.45, 0.5), 4))
run_case("small-cap", x, max.cell.fit = 120, seed = 42)
x <- cbind(x, rare = as.numeric(seq_len(nrow(x)) <= 2) * 100)
x[1, ] <- 0
run_case("zero-and-rare", x, max.iter = 3)
if (length(args) == 3) {
    # Public GEO GSM3501447, first 12 fields after cell ID are the HTOs.
    d <- read.csv(gzfile(args[3]), row.names = 1)
    x <- as.matrix(d[, seq_len(12)])
    stopifnot(identical(colnames(x), paste0(rep(c("HEK","THP1","K562","KG1"),
                                               each = 3), "_", LETTERS[1:3])))
    # Fixed software test subset only. No transcriptome QC or accuracy claims.
    run_case("cell-lines", x[rowSums(x) >= 100, , drop = FALSE])
}
