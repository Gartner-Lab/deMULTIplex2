# Run from the repository root to reproduce the two-model EM regression fixture.
library(deMULTIplex2)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
data(stoeckius_pbmc)
x <- stoeckius_pbmc[seq_len(1200), ]
d <- data.frame(bc.umi = x[, 1], cos.umi = x[, 1] / apply(x, 1, norm, type = "2"),
                tt.umi = rowSums(x))
trace <- t(vapply(seq_len(10), function(i) {
    set.seed(42)
    fit <- suppressMessages(deMULTIplex2:::fit.em(
        d, init.cos.cut = 0.5, max.iter = i, max.cell.fit = 120
    ))
    c(fit$fit0, fit$fit1)
}, numeric(6)))
write.table(trace, "python/tests/data/iteration-trace.tsv", sep = "\t",
            col.names = FALSE, row.names = FALSE, quote = FALSE)
