write_test_fastq <- function(path, ids, reads) {
    stopifnot(length(ids) == length(reads))
    lines <- rbind(paste0("@", ids), reads, "+", strrep("I", nchar(reads)))
    writeLines(as.vector(lines), path)
    path
}

test_that("readTags uses RNA defaults and matches a literal library prefix", {
    d <- tempfile()
    dir.create(d)
    cells <- strrep(c("A", "C"), 16)
    umis <- strrep(c("G", "T"), 12)
    tags <- c("ACGTACGT", "TTTGGGAA")
    write_test_fastq(file.path(d, "lib.1_R1_001.fastq"), c("a/1", "b 1:N:0:AT"), paste0(cells, umis))
    write_test_fastq(file.path(d, "lib.1_R2_001.fastq"), c("a/2", "b 2:N:0:AT"), tags)
    file.create(file.path(d, "libx1_R1_001.fastq"))
    capture.output(out <- readTags(d, "lib.1", filter.cells = cells[1]))
    expect_equal(out, data.frame(Cell = cells[1], Sample = tags[1], UMI = umis[1],
                                 stringsAsFactors = FALSE))
    file.create(file.path(d, "lib.1_R1_002.fastq"))
    expect_error(readTags(d, "lib.1"), "multiple|more than one")
    expect_error(readTags(d, "missing"), "not found|no matching")
})

test_that("readTags refuses unequal or out-of-order mates", {
    a <- write_test_fastq(tempfile(fileext = ".fastq"), c("a/1", "b/1"), strrep(c("A", "C"), 28))
    b <- write_test_fastq(tempfile(fileext = ".fastq"), "a/2", strrep("G", 8))
    read_pair <- function() readTags(barcode.type = "MULTIseq", assay = "RNA",
                                     fastq.A = a, fastq.B = b)
    expect_error(capture.output(read_pair()), "number of reads|read counts")
    write_test_fastq(b, c("b/2", "a/2"), strrep(c("G", "T"), 8))
    expect_error(capture.output(read_pair()), "identifiers|read IDs")
    write_test_fastq(b, c("a/2", "b/2"), strrep(c("G", "T"), 7))
    expect_error(capture.output(read_pair()), "short")
})

test_that("paired IDs retain internal slashes and ignore comments and mate suffixes", {
    check <- deMULTIplex2:::check_fastq_pairs
    expect_silent(check(c("read/1/1 extra", "b/2\tcomment", "plain"),
                        c("read/1/2", "b/3 other", "plain 2:N:0:AC")))
    expect_error(check("read/1x", "read/2x"), "pair 1")
    expect_error(check("/1 extra", "/2"), "empty")
})

test_that("readTags validates paths, assays and custom coordinates", {
    d <- tempfile()
    dir.create(d)
    a <- write_test_fastq(file.path(d, "test_R1.fastq"), "a", strrep("A", 28))
    b <- write_test_fastq(file.path(d, "test_R2.fastq"), "a", strrep("G", 8))
    expect_error(readTags(d, "test", "MULTIseq", "RNA", fastq.A = tempfile()), "fastq.A")
    expect_error(readTags(d, "test", "MULTIseq", "RNA", fastq.B = a), "different|same")
    expect_error(readTags(d, "test", "MULTIseq", "ATAC"), "assay")
    expect_error(readTags(d, "test", "MULTI-ATAC", "RNA"), "assay")
    expect_error(readTags(d, "test", "custom"), "fastq.A|fastq.B")
    custom <- function(pos) readTags(barcode.type = "custom", fastq.A = a, fastq.B = b,
                                     pos.cbc = pos, pos.sbc = c(1, 3), pos.umi = c(7, 8))
    expect_error(custom(c(0, 4)), "pos.cbc")
    expect_error(custom(c(4, 2)), "pos.cbc")
    capture.output(out <- custom(c(1, 4)))
    expect_identical(unlist(out, use.names = FALSE), c("AAAA", "GGG", "AA"))
})

test_that("ATAC and Multiome select the right mates and coordinates", {
    d <- tempfile()
    dir.create(d)
    write_test_fastq(file.path(d, "test_R1.fastq"), "a/1", strrep("A", 28))
    write_test_fastq(file.path(d, "test_R2.fastq"), "a/2", "TTTTTTTTCCCCCCCCGGGGGGGG")
    write_test_fastq(file.path(d, "test_R3.fastq"), "a/3", "AAAACCCCTTTTGGGG")
    capture.output(atac <- readTags(d, "test", "MULTI-ATAC", "ATAC"))
    capture.output(multi <- readTags(d, "test", "MULTI-ATAC", "Multiome"))
    capture.output(rna <- readTags(d, "test", "MULTIseq", "Multiome"))
    expect_identical(unlist(atac, use.names = FALSE), c("TTTTTTTTCCCCCCCC", "AAAACCCC", "TTTTGGGG"))
    expect_identical(unlist(multi, use.names = FALSE), c("CCCCCCCCGGGGGGGG", "AAAACCCC", "TTTTGGGG"))
    expect_identical(unlist(rna, use.names = FALSE), c(strrep("A", 16), "AAAACCCC", strrep("A", 12)))
})

test_that("exact-only mapping statistics exclude unmatched reads", {
    reads <- data.frame(Cell = "x", Sample = c("AAAA", "AAAA", "AAAT", "GGGG"),
                        UMI = c("a", "a", "b", "c"), stringsAsFactors = FALSE)
    log <- capture.output(m <- alignTags(reads, c(A = "AAAA"), max.dist = 0))
    expect_equal(m["x", "A"], 1)
    expect_true(any(grepl("50% (2)", log, fixed = TRUE)))
    expect_true(any(grepl("Sequencing Saturation: 50%", log, fixed = TRUE)))
})

test_that("alignment preserves deduplication, tie handling, and exact distance semantics", {
    refs <- c(A = "AAAA", B = "AATT")
    reads <- data.frame(Cell = c("y", "x", "x", "x", "x", "x"),
                        Sample = c("AATT", "AAAA", "CAAA", "AAAT", "AATT", "AAAA"),
                        UMI = c("u", "u", "u", "v", "u", "w"), stringsAsFactors = FALSE)
    capture.output(m <- alignTags(reads, refs, filter.cells = c("x", "y", "z")))
    expect_equal(as.matrix(m), matrix(c(2, 0, 0, 1, 1, 0), 3,
                                      dimnames = list(c("x", "y", "z"), c("A", "B"))))
    reads$Sample <- factor(reads$Sample)
    capture.output(f <- alignTags(reads, refs, filter.cells = c("x", "y", "z")))
    expect_equal(f, m)
    # At distance 2, the legacy rule selects TTAT, even with AAAA at distance 1.
    capture.output(two <- alignTags(reads[4, ], c(A = "AAAA", B = "TTAT"), max.dist = 2))
    expect_equal(two["x", "B"], 1)
    expect_equal(two["x", "A"], 0)
    expect_error(alignTags(reads, refs, string.dist.method = "lv"), "hamming")
})

test_that("empty or unmapped reads give stable shapes and no undefined statistics", {
    reads <- data.frame(Cell = "x", Sample = "TTTT", UMI = "u", stringsAsFactors = FALSE)
    refs <- c(A = "AAAA")
    log <- capture.output(m <- alignTags(reads, refs))
    expect_equal(m["x", "A"], 0)
    expect_false(any(grepl("NaN|Inf", log)))
    log <- capture.output(m <- alignTags(reads[0, ], refs))
    expect_equal(dim(m), c(0L, 1L))
    expect_false(any(grepl("NaN|Inf", log)))
    capture.output(m <- alignTags(reads[0, ], refs, filter.cells = c("x", "y")))
    expect_equal(dim(m), c(2L, 1L))
    expect_equal(rownames(m), c("x", "y"))
})

test_that("alignTags rejects ambiguous references and invalid options", {
    reads <- data.frame(Cell = "x", Sample = "AAAA", UMI = "u", stringsAsFactors = FALSE)
    expect_error(alignTags(reads, c(A = "AAAA", B = "AAAA")), "tag.ref")
    expect_error(alignTags(reads, c(A = "AAAA", A = "CCCC")), "tag.ref")
    expect_error(alignTags(reads, c(A = "AAAA"), max.dist = -1), "max.dist")
    expect_error(alignTags(reads, c(A = "AAAA"), filter.cells = c("x", "x")), "filter.cells")
    expect_error(alignTags(reads["Cell"], c(A = "AAAA")), "read_table")
})

test_that("reverse-complementing preserves barcode formatting when requested", {
    x <- c("ATCG-1", "Sample#ATCG", "GGNC")
    expect_identical(revComplement(x, 4), c("CGAT", "CGAT", "GNCC"))
    expect_identical(revComplement(x, 4, TRUE), c("CGAT-1", "Sample#CGAT", "GNCC"))
    expect_error(revComplement(c("A,C)", "ATCG"), 4), "barcode")
})
