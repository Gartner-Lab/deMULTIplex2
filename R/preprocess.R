#' Read paired tag FASTQ files
#'
#' Extract cell barcodes, sample tags and UMIs from a single pair of FASTQ
#' files, optionally compressed with gzip. Files are read one at a time into
#' memory. The reads must be in the same order in both files. Read identifiers
#' are compared without whitespace-delimited metadata or a trailing /1, /2 or /3.
#'
#' @param dir Directory containing the FASTQ files. Can be omitted if both
#'   file paths are given explicitly.
#' @param name Literal filename prefix for the library. Can be omitted if both
#'   file paths are given explicitly.
#' @param barcode.type One of "MULTIseq" (default), "MULTI-ATAC" or "custom".
#'   For "custom", supply both paths and all three coordinate pairs.
#' @param assay For "MULTIseq", use "RNA" (default, R1 and R2) or "Multiome"
#'   (R1 and R3). For "MULTI-ATAC", use "ATAC" or "Multiome" (R2 and R3).
#' @param filter.cells Optional character vector of cell barcodes to retain.
#' @param fastq.A,fastq.B Explicit paths to the cell barcode and sample tag files.
#'   If omitted, exactly one file must match each read in the directory.
#' @param pos.cbc,pos.sbc,pos.umi For "custom", give each interval as a pair of
#'   one-based, inclusive start and end positions. The cell barcode and UMI come
#'   from file A and the sample tag from file B.
#'
#' @return A data frame with character columns Cell, Sample and UMI.
#' @seealso [alignTags()]
#' @examples
#' a <- tempfile(fileext = ".fastq")
#' b <- tempfile(fileext = ".fastq")
#' writeLines(c("@read/1", "ACGTACGTACGTACGTAAAACCCCGGGG", "+", strrep("I", 28)), a)
#' writeLines(c("@read/2", "GGAGAAGA", "+", strrep("I", 8)), b)
#' readTags(fastq.A = a, fastq.B = b)
#' unlink(c(a, b))
#' @export
readTags <- function(dir,
                     name,
                     barcode.type = c("MULTIseq", "MULTI-ATAC", "custom"),
                     assay = c("RNA", "ATAC", "Multiome"),
                     filter.cells = NULL,
                     fastq.A = NA, fastq.B = NA,
                     pos.cbc, pos.sbc, pos.umi) {
    t0 <- Sys.time()
    barcode.type <- match.arg(barcode.type)
    assay <- match.arg(assay)
    atac <- barcode.type == "MULTI-ATAC"

    if (barcode.type == "MULTIseq") {
        if (assay == "ATAC") stop("MULTIseq requires assay = 'RNA' or 'Multiome'.")
        read.A <- "R1"
        read.B <- if (assay == "RNA") "R2" else "R3"
        pos.cbc <- c(1, 16)
        pos.sbc <- c(1, 8)
        pos.umi <- c(17, 28)
    } else if (atac) {
        if (assay == "RNA") stop("MULTI-ATAC requires assay = 'ATAC' or 'Multiome'.")
        read.A <- "R2"
        read.B <- "R3"
        pos.cbc <- if (assay == "ATAC") c(1, 16) else c(9, 24)
        pos.sbc <- c(1, 8)
        pos.umi <- c(9, 16)
    } else {
        if (anyNA(fastq.A) || anyNA(fastq.B)) {
            stop("Custom layouts require both fastq.A and fastq.B.")
        }
        if (missing(pos.cbc) || missing(pos.sbc) || missing(pos.umi)) {
            stop("Custom layouts require pos.cbc, pos.sbc and pos.umi.")
        }
        positions <- list(pos.cbc = pos.cbc, pos.sbc = pos.sbc, pos.umi = pos.umi)
        for (field in names(positions)) {
            p <- positions[[field]]
            if (!is.numeric(p) || length(p) != 2L || any(!is.finite(p)) ||
                any(p != floor(p)) || p[1] < 1 || p[2] < p[1]) {
                stop(field, " must be a pair of positive integer positions with start <= end.")
            }
        }
        read.A <- read.B <- NULL
    }

    path.A <- resolve_fastq(fastq.A, "fastq.A", dir, name, read.A)
    path.B <- resolve_fastq(fastq.B, "fastq.B", dir, name, read.B)
    if (normalizePath(path.A) == normalizePath(path.B)) {
        stop("fastq.A and fastq.B must refer to different files.")
    }

    cat("Reading cell barcodes from", path.A, "\n")
    r <- ShortRead::readFastq(path.A)
    ids <- ShortRead::id(r)
    if (!length(ids)) stop("fastq.A contains no reads.")
    end.A <- if (atac) pos.cbc[2] else max(pos.cbc[2], pos.umi[2])
    if (min(Biostrings::width(ShortRead::sread(r))) < end.A) {
        stop("One or more reads in fastq.A are too short. Expected at least ", end.A, " bases.")
    }
    cells <- as.character(XVector::subseq(ShortRead::sread(r), pos.cbc[1], pos.cbc[2]))
    if (!atac) umi <- as.character(XVector::subseq(ShortRead::sread(r), pos.umi[1], pos.umi[2]))
    # Retain only the compact IDs and extracted fields while reading the mate.
    rm(r)
    gc(verbose = FALSE)

    cat("Reading sample tags from", path.B, "\n")
    r <- ShortRead::readFastq(path.B)
    check_fastq_pairs(ids, ShortRead::id(r))
    end.B <- if (atac) max(pos.sbc[2], pos.umi[2]) else pos.sbc[2]
    if (min(Biostrings::width(ShortRead::sread(r))) < end.B) {
        stop("One or more reads in fastq.B are too short. Expected at least ", end.B, " bases.")
    }
    if (atac) umi <- as.character(XVector::subseq(ShortRead::sread(r), pos.umi[1], pos.umi[2]))
    tags <- as.character(XVector::subseq(ShortRead::sread(r), pos.sbc[1], pos.sbc[2]))
    rm(r, ids)
    read_table <- data.frame(Cell = cells, Sample = tags, UMI = umi, stringsAsFactors = FALSE)
    cat("Finished parsing", nrow(read_table), "read pairs\n")
    if (!is.null(filter.cells)) {
        read_table <- read_table[read_table$Cell %in% filter.cells, , drop = FALSE]
    }
    cat("Finished in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "minutes\n")
    read_table
}

resolve_fastq <- function(path, field, dir, name, read) {
    if (length(path) != 1L) stop(field, " must specify a single file.")
    if (is.na(path)) {
        if (missing(dir) || missing(name) || !is.character(dir) || length(dir) != 1L ||
            !dir.exists(dir) || !is.character(name) || length(name) != 1L || is.na(name)) {
            stop("Supply dir and name or provide ", field, " explicitly.")
        }
        files <- list.files(dir, pattern = "\\.fastq(\\.gz)?$")
        files <- files[startsWith(files, name)]
        # Look for the mate marker after the literal prefix, without matching R10 as R1.
        files <- files[grepl(paste0(read, "[^0-9]"), substring(files, nchar(name) + 1L))]
        if (!length(files)) stop(read, " FASTQ not found for prefix '", name, "'.")
        if (length(files) > 1L) stop("Found multiple ", read, " FASTQs. Specify ", field, ".")
        path <- file.path(dir, files)
    }
    if (!is.character(path) || !file.exists(path) || dir.exists(path)) {
        stop(field, " must be a path to an existing FASTQ file.")
    }
    path
}

check_fastq_pairs <- function(a, b) {
    if (length(a) != length(b)) {
        stop("FASTQ files have different read counts (", length(a), " and ", length(b), ").")
    }
    # Convert IDs to character in bounded batches for large libraries.
    normalize_id <- function(x) {
        # Strip the optional mate suffix and FASTQ comment in one pass.
        sub("/[123]([[:space:]].*)?$|[[:space:]].*", "", as.character(x),
            perl = TRUE, useBytes = TRUE)
    }
    batch <- 100000L
    for (start in seq.int(1L, length(a), by = batch)) {
        idx <- seq.int(start, min(length(a), start + batch - 1L))
        x <- normalize_id(a[idx])
        y <- normalize_id(b[idx])
        mismatch <- which(!nzchar(x) | x != y)
        if (length(mismatch)) {
            stop("FASTQ read IDs do not match or are empty at pair ", idx[mismatch[1L]], ".")
        }
    }
    invisible(NULL)
}

#' Count distinct UMIs per cell and sample tag
#'
#' Exact sequence matches take precedence. For other sequences, deMULTIplex2
#' retains a read only if exactly one reference is at the specified Hamming
#' distance. It deduplicates UMIs after correcting tags, separately for each
#' cell and tag. Mapping statistics are reported before cell filtering.
#'
#' @param read_table A data frame with Cell, Sample and UMI columns as returned by [readTags()].
#' @param tag.ref Character vector of unique reference sequences, named by sample.
#'   Unnamed references are assigned names Tag1, Tag2 and so on.
#' @param filter.cells Optional character vector of unique cell barcodes defining
#'   the output rows and their order. Missing cells receive zero counts.
#' @param string.dist.method The supported distance method is "hamming".
#' @param max.dist Use 0 for exact matches only. A positive integer specifies
#'   the exact mismatch distance for correction (default 1). For compatibility
#'   with earlier releases, 2 checks distance 2 only after exact matching, not
#'   distances 1 and 2.
#' @return A sparse count matrix with one row per cell and one column per tag.
#' @examples
#' data("multiseq_oligos")
#' reads <- data.frame(Cell = c("cell1", "cell1", "cell2"),
#'                     Sample = unname(multiseq_oligos[c(1, 1, 2)]),
#'                     UMI = c("ACGT", "ACGT", "TTAA"))
#' alignTags(reads, multiseq_oligos[1:2])
#' @importFrom data.table data.table .N
#' @importFrom Matrix sparseMatrix
#' @export
alignTags <- function(read_table,
                      tag.ref,
                      filter.cells = NULL,
                      string.dist.method = "hamming",
                      max.dist = 1) {
    t0 <- Sys.time()
    string.dist.method <- match.arg(string.dist.method)
    if (!is.data.frame(read_table) || !all(c("Cell", "Sample", "UMI") %in% names(read_table))) {
        stop("read_table must be a data frame with Cell, Sample and UMI columns.")
    }
    if (!is.numeric(max.dist) || length(max.dist) != 1L || !is.finite(max.dist) ||
        max.dist < 0 || max.dist != floor(max.dist)) {
        stop("max.dist must be a nonnegative integer.")
    }
    if (!is.character(tag.ref) || !length(tag.ref) || anyNA(tag.ref) ||
        any(!nzchar(tag.ref)) || anyDuplicated(tag.ref)) {
        stop("tag.ref must contain unique, nonempty reference sequences.")
    }
    if (is.null(names(tag.ref))) {
        message("No tag.ref names supplied. Using Tag1 through Tag", length(tag.ref), ".")
        names(tag.ref) <- paste0("Tag", seq_along(tag.ref))
    } else if (anyNA(names(tag.ref)) || any(!nzchar(names(tag.ref))) || anyDuplicated(names(tag.ref))) {
        stop("tag.ref names must be unique and nonempty.")
    }
    cell <- as.character(read_table$Cell)
    if (is.null(filter.cells)) {
        cells <- unique(cell)
        cells <- cells[!is.na(cells) & nzchar(cells) & cells != strrep("G", 16)]
    } else {
        if (!is.character(filter.cells) || anyNA(filter.cells) ||
            any(!nzchar(filter.cells)) || anyDuplicated(filter.cells)) {
            stop("filter.cells must contain unique, nonempty cell barcodes.")
        }
        cells <- filter.cells
    }

    tags <- as.character(read_table$Sample)
    unique_tags <- unique(tags)
    tag_index <- match(unique_tags, tag.ref)
    read_index <- match(tags, unique_tags)
    unmatched <- which(is.na(tag_index) & !is.na(unique_tags))
    corrected <- 0L
    if (max.dist > 0 && length(unmatched)) {
        # Limit each distance matrix to about one million comparisons. A match
        # requires exactly one hit at max.dist, even if a closer tag exists.
        batch <- max(1L, 1000000L %/% length(tag.ref))
        for (start in seq.int(1L, length(unmatched), by = batch)) {
            idx <- unmatched[seq.int(start, min(start + batch - 1L, length(unmatched)))]
            hits <- stringdist::stringdistmatrix(unique_tags[idx], tag.ref,
                                                method = string.dist.method) == max.dist
            candidate <- max.col(hits, ties.method = "first")
            candidate[rowSums(hits) != 1L] <- NA_integer_
            tag_index[idx] <- candidate
        }
        counts <- tabulate(read_index, nbins = length(unique_tags))
        corrected <- sum(counts[unmatched[!is.na(tag_index[unmatched])]])
    }
    sample_index <- tag_index[read_index]
    mappable <- sum(!is.na(sample_index))
    dt <- data.table(Cell = cell, Sample = sample_index, UMI = as.character(read_table$UMI))
    dt <- dt[stats::complete.cases(dt)]
    cnt_dup <- unique(dt)
    cnt_umi <- cnt_dup[, list(Freq = .N), by = c("Cell", "Sample")]
    i <- match(cnt_umi$Cell, cells)
    keep <- !is.na(i)
    tag_mtx <- sparseMatrix(i = i[keep], j = cnt_umi$Sample[keep], x = cnt_umi$Freq[keep],
                            dims = c(length(cells), length(tag.ref)),
                            dimnames = list(cells, names(tag.ref)))

    # A percentage with no denominator is unavailable, including saturation.
    percent <- function(n, total) if (total) round(100 * n / total, 1) else NA_real_
    report <- function(n, total, label) {
        cat("   ", percent(n, total), "% (", format(n, big.mark = ",", scientific = FALSE),
            ") of ", label, "\n", sep = "")
    }
    cat("Finished in", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "seconds\n")
    cat("Statistics:\n")
    report(mappable, nrow(read_table), "tag reads mapped to reference tags")
    if (max.dist > 0) {
        report(corrected, nrow(read_table), paste("tag reads mapped with error-correction by",
                                                  string.dist.method, "distance =", max.dist))
    } else {
        cat("No tag error correction performed (max.dist = 0)\n")
    }
    report(nrow(cnt_dup), nrow(dt), "mappable tag reads are unique")
    if (!is.null(filter.cells)) {
        report(sum(cnt_umi$Freq[keep]), nrow(cnt_dup),
               "deduplicated, mapped tag reads associated with provided cell barcodes")
    }
    cat("   Sequencing Saturation: ", 100 - percent(nrow(cnt_dup), nrow(dt)), "%\n", sep = "")
    tag_mtx
}

#' Reverse complement cell barcodes
#'
#' Find the first run of barcode bases (A, C, G, T or N) in each identifier
#' and return its reverse complement.
#'
#' @param cells Character vector of cell identifiers.
#' @param cbLength Positive integer barcode length (default 16).
#' @param keepFormat Keep the prefix and suffix surrounding each barcode.
#' @return A character vector of reverse-complemented barcodes.
#' @examples
#' revComplement(c("ATCG-1", "Sample#ATCG"), cbLength = 4, keepFormat = TRUE)
#' @export
revComplement <- function(cells,
                          cbLength = 16,
                          keepFormat = FALSE) {
    if (!is.numeric(cbLength) || length(cbLength) != 1L || !is.finite(cbLength) ||
        cbLength < 1 || cbLength != floor(cbLength)) {
        stop("cbLength must be a positive integer.")
    }
    pattern <- paste0("[ACGTN]{", cbLength, "}")
    barcodes <- stringr::str_extract(cells, pattern)
    if (anyNA(barcodes)) stop("Each cell identifier must contain a barcode of length ", cbLength, ".")
    res <- as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(barcodes)))
    if (keepFormat) res <- stringr::str_replace(cells, pattern, res)
    res
}
