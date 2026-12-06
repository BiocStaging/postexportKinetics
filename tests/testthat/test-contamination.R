# Assisted-by: Claude Code (Anthropic)
# Real example data and the nuclear-contamination correction.

data(mesc_gse256335, package = "postexportKinetics", envir = environment())
se <- mesc_gse256335

test_that("the mESC dataset matches the article's events", {
    expect_identical(dim(se), c(58L, 15L))
    rd <- SummarizedExperiment::rowData(se)
    expect_identical(sum(rd$role == "candidate"), 28L)
    fx <- readRDS(testthat::test_path("fixtures", "fx_real_mesc.rds"))
    for (cs in fx$cases) {
        d <- cs$input$data
        d <- d[order(d$time, d$replicate), ]
        for (s in KINETIC_VARS) {
            expect_identical(unname(SummarizedExperiment::assay(se, s)[
                cs$input$event, ]), d[[s]])
        }
    }
})

test_that("the correction subtracts kappa_t times the nuclear states", {
    kappa <- S4Vectors::metadata(se)$kappa_kcnq1ot1
    out <- correct_nuclear_contamination(se, kappa, truncate = FALSE)
    k <- kappa[as.character(se$time)]
    a <- function(o, s) SummarizedExperiment::assay(o, s)
    expect_equal(a(out, "C"), a(se, "C") - sweep(a(se, "N"), 2, k, `*`))
    expect_equal(a(out, "C_s"), a(se, "C_s") - sweep(a(se, "N_s"), 2, k, `*`))
    expect_identical(a(out, "N"), a(se, "N"))
    tr <- correct_nuclear_contamination(se, kappa)
    expect_true(all(a(tr, "C") >= 0))
    expect_identical(S4Vectors::metadata(tr)$contamination_correction$kappa,
                     kappa)
})

test_that("postexport_data and SummarizedExperiment corrections agree", {
    kappa <- S4Vectors::metadata(se)$kappa_kcnq1ot1
    x <- postexport_data_from_se(se, time_unit = "min")
    via_x <- correct_nuclear_contamination(x, kappa)
    via_se <- postexport_data_from_se(
        correct_nuclear_contamination(se, kappa), time_unit = "min")
    expect_equal(as.data.frame(unclass(via_x))[, c(.ID_COLS, KINETIC_VARS)],
                 as.data.frame(unclass(via_se))[, c(.ID_COLS, KINETIC_VARS)])
    expect_identical(correct_nuclear_contamination(x, 0)$C, x$C)
})

test_that("kappa is validated", {
    expect_error(correct_nuclear_contamination(se, -1), "non-negative")
    expect_error(correct_nuclear_contamination(se, c(0.1, 0.2)), "named")
    expect_error(correct_nuclear_contamination(se, c(`0` = 0.1, `30` = 0.1)),
                 "No 'kappa' value")
    expect_error(correct_nuclear_contamination(data.frame(), 0.1),
                 "postexport_data")
})
