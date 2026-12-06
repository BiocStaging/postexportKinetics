# Assisted-by: Claude Code (Anthropic)
# =============================================================================
# SummarizedExperiment output: per-event results in rowData()
#
# fit_postexport_model() and test_postexport_conversion() accept a layout-A
# SummarizedExperiment and return it with the results added to rowData();
# add_postexport_results() does the same for results computed from a
# postexport_data object.
# =============================================================================

.SE_RESULT_COLUMNS <- c("status", "sigma_c", "IR", "T_obs", "at_boundary",
                        "p_value", "q_value")

#' Add post-export results to the rowData of a SummarizedExperiment
#'
#' Stores per-event fit or test results in `rowData(se)`, matched by event
#' identifier (the rownames of `se`), so that results stay together with the
#' event annotation (gene, coordinates in `rowRanges()`, ...).
#'
#' @section Columns added:
#' `status`, `sigma_c`, `IR`, `T_obs`, `at_boundary` and, for tests,
#' `p_value` and `q_value` (when the results have been adjusted with
#' [adjust_postexport_pvalues()]); then the full-model estimates of every
#' kinetic parameter, named `est_<parameter>` (for example `est_tau`,
#' and `est_delta_n` with `postexport_control(nuclear_decay = TRUE)`).
#' Events of `se` without a result get `NA`. Existing columns with the same
#' names are replaced, with a warning. The complete result object is stored
#' in `metadata(se)$postexport`.
#'
#' @param se A `SummarizedExperiment` whose rownames are the event
#'   identifiers.
#' @param x A `postexport_fit`, `postexport_test`, `postexport_fit_set` or
#'   `postexport_test_set`.
#'
#' @return `se` with the results in `rowData(se)` and `x` in
#'   `metadata(se)$postexport`.
#'
#' @seealso [fit_postexport_model()], [test_postexport_conversion()],
#'   [postexport_data_from_se()]
#'
#' @examples
#' data(postexport_example)
#' x <- postexport_data(postexport_example, time_unit = "min")
#' fits <- fit_postexport_model(x, t_star = 332,
#'                              BPPARAM = BiocParallel::SerialParam())
#' se <- SummarizedExperiment::SummarizedExperiment(
#'     rowData = S4Vectors::DataFrame(gene = paste0("g", 1:8),
#'                                    row.names = unique(x$event)))
#' se <- add_postexport_results(se, fits)
#' SummarizedExperiment::rowData(se)
#'
#' @importFrom SummarizedExperiment rowData rowData<-
#' @importFrom S4Vectors metadata metadata<-
#' @export
add_postexport_results <- function(se, x) {
    if (!inherits(se, "SummarizedExperiment")) {
        stop("'se' must be a SummarizedExperiment.", call. = FALSE)
    }
    ok <- c("postexport_fit", "postexport_fit_set", "postexport_test_set")
    if (!inherits(x, ok)) {
        stop("'x' must be a result of fit_postexport_model() or ",
             "test_postexport_conversion().", call. = FALSE)
    }
    if (is.null(rownames(se))) {
        stop("'se' must have rownames (the event identifiers).",
             call. = FALSE)
    }
    tab <- as.data.frame(x)
    results <- if (inherits(x, "postexport_fit")) list(x) else x$results
    est <- do.call(rbind, lapply(results, function(r) r$estimates$coef_full))
    colnames(est) <- paste0("est_", colnames(est))
    tab <- cbind(tab[, intersect(.SE_RESULT_COLUMNS, names(tab)),
                     drop = FALSE], est)
    rownames(tab) <- vapply(results, `[[`, "", "event")
    unknown <- setdiff(rownames(tab), rownames(se))
    if (length(unknown)) {
        stop(sprintf("Event(s) not found in rownames(se): %s.",
                     toString(utils::head(unknown, 5L))), call. = FALSE)
    }
    rd <- rowData(se)
    clash <- intersect(names(tab), colnames(rd))
    if (length(clash)) {
        warning("Replacing rowData column(s): ", toString(clash), ".",
                call. = FALSE)
    }
    idx <- match(rownames(se), rownames(tab))
    for (nm in names(tab)) rd[[nm]] <- tab[[nm]][idx]
    rowData(se) <- rd
    metadata(se)$postexport <- x
    se
}

# SummarizedExperiment input of fit_postexport_model() and
# test_postexport_conversion(): convert, run on the selected events, and
# return the input object with the results in rowData().
.run_on_se <- function(se, events, run, adjust, ...) {
    if (!is.null(events)) {
        absent <- setdiff(events, rownames(se))
        if (length(absent)) {
            stop(sprintf("Event(s) not found in rownames(se): %s.",
                         toString(utils::head(absent, 5L))), call. = FALSE)
        }
    }
    data <- postexport_data_from_se(se, ...)
    res <- run(data)
    if (adjust) res <- adjust_postexport_pvalues(res)
    add_postexport_results(se, res)
}
