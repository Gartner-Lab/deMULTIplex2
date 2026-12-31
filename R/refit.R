resolve_cos_cutoffs <- function(x, tags) {
    if (!length(x) || !is.null(dim(x))) {
        stop("Provide init.cos.cut as a number or a vector of cutoffs.")
    }
    check_cutoff(x, "init.cos.cut", length(x))
    keys <- names(x)
    if (is.null(keys)) {
        if (!length(x) %in% c(1L, length(tags))) {
            stop("Unnamed init.cos.cut must have length one or one value per tag.")
        }
        return(stats::setNames(rep_len(x, length(tags)), tags))
    }
    if (anyNA(keys) || any(!nzchar(trimws(keys))) || anyDuplicated(keys)) {
        stop("Named init.cos.cut values must have unique, nonempty tag names.")
    }
    unknown <- setdiff(keys, tags)
    if (length(unknown)) stop("Unknown tag in init.cos.cut: ", paste(unknown, collapse = ", "))
    cutoffs <- stats::setNames(rep(0.5, length(tags)), tags)
    cutoffs[keys] <- x
    cutoffs
}

#' Refit one sample tag with a different initialization cutoff
#'
#' Reuse the original counts, cosine values, fitting options and random state
#' for one tag. Only the selected tag goes through EM. Other tags keep their
#' original fits even if the new fit uses a different number of random draws.
#' A new full run can therefore differ for later tags.
#'
#' @param result A complete result from [demultiplexTags()] with saved fitting
#'   settings. For results from older versions, rerun the full analysis once.
#' @param tag One exact sample tag name, as in `colnames(result$prob_mtx)`.
#' @param init.cos.cut New cosine cutoff for this tag, between 0 and 1.
#'   Cells strictly above this cutoff start in the positive group. This
#'   controls initialization only. The final probability threshold is unchanged.
#' @param plot.path Optional directory for a new assignment PDF. By default
#'   no file is written. Requires a result with UMAP.
#' @param plot.name Prefix for the new PDF.
#' @param plot.diagnostics Include the per-tag diagnostic pages in the new PDF.
#' @return An updated result with the same fields as `result`. The original
#'   object is unchanged. The function stops if no fit is available for the
#'   new cutoff. The released fallback to the last successful iteration applies.
#'   Cell calls and residual caps are recomputed across all tags. If the
#'   residual input changes, residual UMAP and its optional input matrix
#'   are refreshed. Raw-count UMAP is reused. Existing files are untouched.
#' @examples
#' data(stoeckius_pbmc)
#' res <- demultiplexTags(stoeckius_pbmc[1:384, ], plot.umap = "none")
#' trial <- refitTag(res, "HTO_B", init.cos.cut = 0.35)
#' table(before = res$final_assign, after = trial$final_assign)
#' attr(trial, "fit_settings")$init.cos.cut
#' @export
refitTag <- function(result, tag, init.cos.cut, plot.path = NULL,
                     plot.name = "refit", plot.diagnostics = FALSE) {
    settings <- attr(result, "fit_settings", exact = TRUE)
    rng <- attr(result, "tag_rng", exact = TRUE)
    if (is.null(settings) || is.null(rng)) {
        stop("Missing saved fit settings. Run demultiplexTags() once with this version ",
             "and use the complete result.")
    }
    tags <- colnames(result$prob_mtx)
    if (!is.character(tag) || length(tag) != 1L || is.na(tag) || !tag %in% tags) {
        stop("Specify one known tag from colnames(result$prob_mtx).")
    }
    check_cutoff(init.cos.cut, "init.cos.cut")
    if (!is.null(names(init.cos.cut)) && !identical(names(init.cos.cut), unname(tag))) {
        stop("The init.cos.cut name must match the selected tag.")
    }
    if (plot.diagnostics && is.null(plot.path)) stop("Provide plot.path for diagnostic plots.")
    if (!is.null(plot.path) && (settings$plot.umap == "none" ||
                              length(plot.path) != 1L || !dir.exists(plot.path))) {
        stop("A new PDF requires an existing plot.path directory and a result with UMAP.")
    }
    df_list <- result$df_list
    coef_list <- result$coefs
    prob_mtx <- result$prob_mtx
    ids <- rownames(prob_mtx)
    if (is.null(ids)) ids <- as.character(seq_len(nrow(prob_mtx)))
    if (!identical(tags, names(settings$init.cos.cut)) ||
        !identical(tags, names(rng)) || !identical(tags, names(df_list)) ||
        !identical(tags, names(coef_list)) ||
        !all(vapply(df_list, function(d) identical(rownames(d), ids), logical(1)))) {
        stop("Cell or tag order is inconsistent. Use the complete demultiplexTags() result.")
    }
    settings$init.cos.cut[[tag]] <- init.cos.cut
    df <- df_list[[tag]][c("bc.umi", "cos.umi", "tt.umi")]
    rows <- fit_rows(df$tt.umi, settings$min.quantile.fit, settings$max.quantile.fit)
    # Replaying the full state is necessary because earlier tags may have
    # consumed subsampling and residual draws after the initial set.seed().
    withr::local_preserve_seed()
    assign(".Random.seed", rng[[tag]], envir = .GlobalEnv)
    message("Refitting ", tag, " with init.cos.cut = ", init.cos.cut)
    fit <- fit_one_tag(df, tag, settings, rows)
    if (is.na(fit$fit0[["theta"]])) {
        stop("No successful fit for ", tag, " at this cutoff. Original result unchanged.")
    }
    df_list[[tag]] <- fit$df
    coef_list[[tag]] <- fit$fit0
    prob_mtx[, tag] <- fit$df$post1
    updated <- assemble_calls(prob_mtx, coef_list, df_list, settings)
    attr(updated, "tag_rng") <- rng
    attr(updated, "umap_rng") <- attr(result, "umap_rng", exact = TRUE)
    updated$umap <- result$umap
    if (settings$plot.umap == "residual" && !identical(result$res_mtx, updated$res_mtx)) {
        assign(".Random.seed", attr(result, "umap_rng"), envir = .GlobalEnv)
        updated$umap <- embed_tags(updated$res_mtx, settings$umap.nn)
    }
    if ("umap_input" %in% names(result)) {
        updated$umap_input <- if (settings$plot.umap == "umi") result$umap_input else updated$res_mtx
    }
    if (!is.null(plot.path)) write_assignment_plots(updated, plot.path, plot.name, plot.diagnostics)
    updated
}
