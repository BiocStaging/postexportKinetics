# Assisted-by: Claude Code (Anthropic)

#' postexportKinetics: kinetic model comparison for post-export RNA conversion
#'
#' Compartment-resolved four-state RNA kinetics (`N`, `N_s`, `C`, `C_s`) and a
#' constrained nested-model comparison of a null model with `sigma_c = 0`
#' against a full model with `sigma_c >= 0`, calibrated by a replicate-level
#' generative bootstrap.
#'
#' @section Interpretation:
#' `sigma_c` is a phenomenological post-export conversion rate (from `C` to
#' `C_s`) within the kinetic model. A positive estimate or a small bootstrap
#' p-value indicates kinetic evidence consistent with an additional
#' post-export conversion component within the model. It does not identify a
#' unique molecular mechanism and is not, by itself, evidence of cytoplasmic
#' splicing. The test statistic is a difference of whitened non-negative
#' least-squares residual sums of squares; it is not a likelihood-ratio test.
#'
#' @section Provenance:
#' The numerical core was ported from the frozen manuscript implementation
#' (tag `manuscript-revision-v1.0`, commit
#' `65c3b7368fb7686bfde3dab857f98c393bb534c5`) of the article (Faretra et
#' al., *Bioinformatics* 2026, \doi{10.1093/bioinformatics/btag833}) and is
#' regression-tested against fixtures generated from that tag. The optional
#' nuclear-decay extension (`nuclear_decay = TRUE`) is regression-tested
#' against the reference implementation of the follow-up analysis.
#'
#' @section Main functions:
#' \itemize{
#'   \item [postexport_data()] and [validate_postexport_data()]: validated
#'     input data;
#'   \item [correct_nuclear_contamination()]: subtraction of the nuclear
#'     contamination of the cytoplasmic fraction;
#'   \item [add_postexport_results()]: results in the `rowData()` of a
#'     `SummarizedExperiment`;
#'   \item [postexport_data_from_se()]: input from an already state-resolved
#'     `SummarizedExperiment` (layout A: events by destructive samples, four
#'     state assays);
#'   \item [postexport_control()]: numerical and inferential settings
#'     (frozen defaults);
#'   \item [fit_postexport_model()]: full and `sigma_c = 0` null fits
#'     without bootstrap;
#'   \item [test_postexport_conversion()]: bootstrap test of the null
#'     `sigma_c = 0` against `sigma_c > 0`;
#'   \item [simulate_postexport_kinetics()]: simulation with the frozen
#'     manuscript simulator (onset, common intervention time, replicates,
#'     assay noise);
#'   \item [check_operational_domain()]: diagnostic comparison of a design
#'     with the manuscript benchmark (not a calibration guarantee);
#'   \item [adjust_postexport_pvalues()]: explicit multiple-testing
#'     adjustment (Benjamini-Hochberg by default) over a user-defined family;
#'   \item [rank_postexport_candidates()]: exploratory prioritisation of
#'     tested events (not inferential);
#'   \item `plot()` methods for fits, tests, sets, simulations and domain
#'     checks; `as.data.frame()` methods for fit and test results.
#' }
#'
#' @section Getting started:
#' See the vignette, `vignette("postexportKinetics")`, the synthetic
#' example data [postexport_example] and the real example [mesc_gse256335].
#'
#' @section Release status:
#' The released version is 0.1.0, the first public GitHub release. Version
#' 0.99.x is the Bioconductor submission development line; the package is
#' not yet a Bioconductor release, and the interface may still evolve.
#' Several events are processed in parallel with \pkg{BiocParallel}; rMATS
#' conversion and comparator methods are not available.
#'
#' @importFrom MASS mvrnorm rnegbin
#' @importFrom nnls nnls
#' @importFrom deSolve ode
#' @keywords internal
"_PACKAGE"
