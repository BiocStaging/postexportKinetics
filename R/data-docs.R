# Assisted-by: Claude Code (Anthropic)

#' Small synthetic example dataset
#'
#' Simulated compartment-resolved time courses for eight events, in the
#' canonical wide format accepted by [postexport_data()]. The data are
#' synthetic: they were generated with [simulate_postexport_kinetics()] (the
#' ported manuscript simulator and assay-noise model). They contain no real
#' measurements and are intended for examples, the vignette and smoke tests.
#'
#' @section Design:
#' One design of the manuscript's corrected factorial benchmark: complete
#' transcriptional shutoff (`"SHUTOFF"`) at the common intervention time
#' `t_star = 332` min; sampling at `t_star - 10`, `t_star`, `t_star + 10`,
#' `+ 20` and `+ 30` min (5 time points); 5 destructive replicates per time
#' point; replicate-level rate variability `param_cv = 0.05`; RNA-seq assay
#' noise at level `"very_low"`; integration grid `origin = 0`,
#' `grid_step = 1`, `horizon = 1000`, `y0 = 0`. The design was selected from
#' the benchmark table before any data were generated. Among the
#' benchmark's SHUTOFF designs with at most 10 time points and 5 replicates
#' whose Type-I error interval contains 0.05, it had the highest power at
#' `alpha = 0.05`: about 0.24, with Type-I error 0.042. Most simulated
#' alternative events are therefore not expected to reach significance. The
#' example shows realistic uncertainty and does not guarantee detection.
#'
#' @section Events and parameters:
#' Events `alt_1` to `alt_4` were simulated with `sigma_c > 0` and events
#' `null_1` to `null_4` with `sigma_c = 0`. For each event, the kinetic
#' parameters were drawn once from the manuscript benchmark ranges, and a
#' transcriptional onset was drawn as a uniform integer in `[-100, 100]` min.
#' The script's seed, 20260925, was fixed a priori. Neither the design nor
#' the data were chosen by searching over seeds.
#' The true values are in [postexport_example_truth]. The draws reproduce the
#' benchmark's parameter distributions, not its per-gene random streams.
#' Generation code (distributed with the package):
#' `system.file("scripts", "generate_postexport_example.R",
#' package = "postexportKinetics")`.
#'
#' The same observations in long format are installed as
#' `system.file("extdata", "postexport_example_long.csv",
#' package = "postexportKinetics")`.
#'
#' @format A data frame with 200 rows (8 events x 5 time points x 5
#'   replicates) and 7 columns:
#' \describe{
#'   \item{event}{event identifier (character).}
#'   \item{time}{sampling time in minutes.}
#'   \item{replicate}{replicate label within a time point (integer).
#'     Replicates are independent destructive samples and are not paired
#'     across time points.}
#'   \item{N, N_s, C, C_s}{simulated abundances of nuclear unprocessed,
#'     nuclear processed, cytoplasmic unprocessed and cytoplasmic processed
#'     RNA (RNA-seq noise model, arbitrary scale).}
#' }
#'
#' @source Simulated with [simulate_postexport_kinetics()]; see
#'   `inst/scripts/generate_postexport_example.R`.
#'
#' @seealso [postexport_example_truth], [postexport_data()]
#'
#' @examples
#' data(postexport_example)
#' head(postexport_example)
#' x <- postexport_data(postexport_example, time_unit = "min")
#' x
"postexport_example"


#' Simulation truth for the example dataset
#'
#' The parameters used to simulate each event of [postexport_example].
#'
#' @format A data frame with 8 rows and 13 columns:
#' \describe{
#'   \item{event}{event identifier, matching [postexport_example].}
#'   \item{truth}{`"alternative"` (`sigma_c > 0`) or `"null"`
#'     (`sigma_c = 0`).}
#'   \item{R, tau, tau_s, sigma_c, sigma_n, alpha, alpha_s}{kinetic
#'     parameters, with rates per minute. Replicates vary these rates by
#'     `param_cv = 0.05`, except `R`.}
#'   \item{onset_time}{transcriptional onset (min).}
#'   \item{t_star}{common intervention time (min).}
#'   \item{simulation_seed}{seed set with [set.seed()] before
#'     [simulate_postexport_kinetics()].}
#' }
#'
#' @source Simulated with [simulate_postexport_kinetics()]; see
#'   `inst/scripts/generate_postexport_example.R`.
#'
#' @seealso [postexport_example]
#'
#' @examples
#' data(postexport_example_truth)
#' postexport_example_truth[, c("event", "truth", "sigma_c")]
"postexport_example_truth"

#' Real example: retained-intron events in mouse embryonic stem cells
#'
#' Compartment-resolved time courses of 58 retained-intron events in mouse
#' embryonic stem cells after transcriptional shutoff with flavopiridol
#' (GEO GSE256335; Steinbrecht et al. 2024, *Mol Syst Biol*), as a layout-A
#' `SummarizedExperiment` ready for [fit_postexport_model()] and
#' [test_postexport_conversion()].
#'
#' @section Design:
#' Flavopiridol at time 0 (`t_star = 0`); nuclear and cytosolic fractions at
#' 0, 30, 60, 120 and 240 min, 3 destructive replicates per time point.
#'
#' @section Values:
#' Normalised rMATS junction counts of the retained intron, as analysed in
#' the article (library-size normalisation): inclusion counts give the
#' unprocessed states (`N`, `C`), skipping counts the processed states
#' (`N_s`, `C_s`).
#'
#' @section Events:
#' Rows are events, named `gene:chr:strand:upstreamES:upstreamEE:
#' downstreamES:downstreamEE` (rMATS coordinates). `rowData()` holds
#' `symbol`, `gene_id`, `chr`, `strand`, `intron_start` and `intron_end`
#' (1-based, inclusive), `role`, and the article's `p_article`, `q_article`
#' and `sigma_c_article` for the candidates.
#' \describe{
#'   \item{`role = "candidate"`}{the 28 events at FDR < 0.10 in the article.
#'     They were selected from about 2,000 tested events, so p-values
#'     recomputed on this subset are not a genome-wide analysis.}
#'   \item{`role = "control"`}{30 matched negative-control events (two per
#'     candidate gene of an experimental validation panel), with p > 0.5 in
#'     every analysis variant.}
#' }
#'
#' @section Metadata:
#' `metadata()` gives `time_unit`, `t_star`, the intervention, the
#' normalisation and `kappa_kcnq1ot1`: the cytosol-to-nucleus ratio of the
#' chromatin-bound lncRNA *Kcnq1ot1* at each time, an estimate of the nuclear
#' contamination of the cytosolic fraction for
#' [correct_nuclear_contamination()].
#'
#' @format A `SummarizedExperiment` with 58 rows (events), 15 columns
#'   (samples), assays `N`, `N_s`, `C` and `C_s`, and `colData` columns
#'   `time` (min) and `replicate`.
#'
#' @source Generation script: `system.file("scripts",
#'   "make_mesc_gse256335.R", package = "postexportKinetics")`.
#'   Faretra L, Napolitano F, Pancione M, Cerulo L (2026). Kinetic model
#'   comparison identifies RNA trajectories consistent with postexport
#'   processing. *Bioinformatics* 42(12):btag833.
#'   \doi{10.1093/bioinformatics/btag833}.
#'
#' @examples
#' data(mesc_gse256335)
#' mesc_gse256335
#' table(SummarizedExperiment::rowData(mesc_gse256335)$role)
"mesc_gse256335"
