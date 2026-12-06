# Assisted-by: Claude Code (Anthropic)
# =============================================================================
# Correction of the nuclear contamination of the cytoplasmic fraction
# (0.99.1). Upstream data preparation: it changes the input data, never the
# model or the test.
# =============================================================================

#' Correct the cytoplasmic states for nuclear contamination
#'
#' Subtracts from the cytoplasmic states the nuclear RNA carried over into
#' the cytoplasmic fraction during fractionation:
#' \deqn{C \leftarrow C - \kappa_t N,\qquad C_s \leftarrow C_s - \kappa_t N_s,}
#' with the nuclear states of the same destructive sample and a
#' contamination ratio \eqn{\kappa_t} for each sampling time.
#'
#' @section Estimating kappa:
#' \eqn{\kappa_t} is the cytoplasm-to-nucleus ratio, at time \eqn{t}, of an
#' RNA that is strictly nuclear, measured in the same units as the four
#' states (same normalisation of the nuclear and cytoplasmic libraries).
#' Chromatin-bound lncRNAs such as *Kcnq1ot1* are a common choice. The
#' estimate depends on the marker: nuclear-speckle RNAs such as *Malat1* can
#' give much larger ratios, and retained introns that are detained in nuclear
#' speckles may be contaminated more than a chromatin marker suggests.
#' Contamination often increases after a transcriptional shutoff, hence one
#' value per time point. A correction is only as good as its marker:
#' comparing results with and without the correction, and with different
#' markers, is a useful sensitivity analysis.
#'
#' @section Why it matters:
#' The model treats `C` and `C_s` as cytoplasmic RNA. Unprocessed nuclear RNA
#' in the cytoplasmic fraction follows the nuclear kinetics and can be
#' absorbed into `sigma_c`; in simulations with an uncorrected contamination
#' ratio of about 0.07 the type I error of the test roughly doubled.
#'
#' @param x A `postexport_data` object, or a `SummarizedExperiment` in
#'   layout A (see [postexport_data_from_se()]).
#' @param kappa Numeric vector of non-negative contamination ratios, named by
#'   sampling time (for example `c("0" = 0.006, "30" = 0.007)`), with one
#'   value for every time in `x`; or a single number used at every time.
#' @param truncate Logical; set corrected values below zero to zero
#'   (default `TRUE`). With `FALSE` negative values are kept and the data
#'   validation reports them.
#' @param time Name of the `colData` column holding the sampling time
#'   (`SummarizedExperiment` input only).
#'
#' @return An object of the same class as `x` with corrected `C` and `C_s`.
#'   For `postexport_data`, the data are validated again; the correction is
#'   recorded in the attribute `"contamination_correction"` (respectively
#'   `metadata()$contamination_correction`).
#'
#' @seealso [postexport_data()], [postexport_data_from_se()]
#'
#' @examples
#' data(mesc_gse256335)
#' kappa <- S4Vectors::metadata(mesc_gse256335)$kappa_kcnq1ot1
#' kappa
#' corrected <- correct_nuclear_contamination(mesc_gse256335, kappa)
#' SummarizedExperiment::assay(corrected, "C")[1:2, 1:3]
#' SummarizedExperiment::assay(mesc_gse256335, "C")[1:2, 1:3]
#'
#' @importFrom SummarizedExperiment assay<-
#' @export
correct_nuclear_contamination <- function(x, kappa, truncate = TRUE,
                                          time = "time") {
    if (!is.logical(truncate) || length(truncate) != 1L || is.na(truncate)) {
        stop("'truncate' must be TRUE or FALSE.", call. = FALSE)
    }
    if (!is.numeric(kappa) || !length(kappa) || anyNA(kappa) ||
        any(!is.finite(kappa)) || any(kappa < 0)) {
        stop("'kappa' must contain finite non-negative numbers.",
             call. = FALSE)
    }
    if (length(kappa) > 1L &&
        (is.null(names(kappa)) || anyDuplicated(names(kappa)) ||
         !all(grepl("^[-+]?[0-9.]+([eE][-+]?[0-9]+)?$", names(kappa))))) {
        stop("Several 'kappa' values must be named by sampling time.",
             call. = FALSE)
    }
    kappa_at <- function(t) {
        if (length(kappa) == 1L && is.null(names(kappa))) {
            return(rep(unname(kappa), length(t)))
        }
        k <- kappa[match(t, as.numeric(names(kappa)))]
        if (anyNA(k)) {
            stop(sprintf("No 'kappa' value for time(s): %s.",
                         toString(sort(unique(t[is.na(k)])))), call. = FALSE)
        }
        unname(k)
    }
    fix <- function(v) if (truncate) pmax(v, 0) else v
    record <- list(kappa = kappa, truncate = truncate)
    if (inherits(x, "SummarizedExperiment")) {
        if (!all(c("N", "N_s", "C", "C_s") %in% assayNames(x))) {
            stop("'x' must have the assays N, N_s, C and C_s.", call. = FALSE)
        }
        if (!time %in% colnames(colData(x))) {
            stop(sprintf("colData(x) column not found: %s.", time),
                 call. = FALSE)
        }
        k <- kappa_at(as.numeric(colData(x)[[time]]))
        K <- matrix(k, nrow(x), ncol(x), byrow = TRUE)
        C <- as.matrix(assay(x, "C"))
        C_s <- as.matrix(assay(x, "C_s"))
        assay(x, "C") <- fix(C - K * as.matrix(assay(x, "N")))
        assay(x, "C_s") <- fix(C_s - K * as.matrix(assay(x, "N_s")))
        metadata(x)$contamination_correction <- record
        return(x)
    }
    if (!inherits(x, "postexport_data")) {
        stop("'x' must be a postexport_data object or a ",
             "SummarizedExperiment.", call. = FALSE)
    }
    w <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
    w <- w[, c(.ID_COLS, KINETIC_VARS)]
    k <- kappa_at(w$time)
    w$C <- fix(w$C - k * w$N)
    w$C_s <- fix(w$C_s - k * w$N_s)
    out <- postexport_data(w, time_unit = attr(x, "time_unit"))
    attr(out, "contamination_correction") <- record
    out
}
