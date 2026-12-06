# Assisted-by: Claude Code (Anthropic)
# Nuclear-decay extension (delta_n): regression against the reference
# implementation nested_test3.r (fixture fx_delta_n, built by
# tools/frozen/make_fixtures_delta_n.R), plus structural checks.

fx <- readRDS(testthat::test_path("fixtures", "fx_delta_n.rds"))

as_input <- function(d) {
  d$event <- "e"
  postexport_data(d, time_unit = "min")
}

test_that("delta_n is the eighth parameter and sigma_c stays column 4", {
  expect_identical(.param_names(), PARAM_NAMES)
  expect_identical(.param_names("delta_n"), c(PARAM_NAMES, "delta_n"))
  expect_identical(.param_names("delta_n")[4L], "sigma_c")
})

test_that("observed fits match nested_test3 for the 28 mESC events", {
  ctl <- postexport_control(nuclear_decay = TRUE)
  for (key in names(fx$observed)) {
    f <- suppressWarnings(fit_postexport_model(as_input(fx$data[[key]]), t_star = 0,
                              control = ctl))
    exp <- fx$observed[[key]]
    expect_identical(f$status, "ok")
    expect_equal(f$estimates$coef_full, exp$coef_full, tolerance = 1e-8,
                 label = key)
    expect_equal(c(f$fit$RSS_null, f$fit$RSS_full, f$fit$T_obs),
                 c(exp$RSS0, exp$RSS1, exp$T), tolerance = 1e-8, label = key)
  }
})

test_that("bootstrap tests match nested_test3 on the reference platform", {
  same <- identical(fx$provenance$La_library, La_library()) &&
    identical(fx$provenance$BLAS, unname(extSoftVersion()["BLAS"])) &&
    identical(fx$provenance$machine, unname(Sys.info()["machine"])) &&
    identical(fx$provenance$packages[["MASS"]],
              as.character(utils::packageVersion("MASS")))
  skip_if_not(same, "bootstrap draws are platform dependent (LAPACK/BLAS)")
  for (key in names(fx$bootstrap)) {
    b <- fx$bootstrap[[key]]
    set.seed(b$seed)
    r <- suppressWarnings(test_postexport_conversion(
      as_input(fx$data[[key]]), t_star = 0,
      control = postexport_control(B = b$B, nuclear_decay = TRUE)))
    expect_identical(r$inference$p_value, b$result$p.value, label = key)
    expect_identical(r$inference$T_boot, b$result$T.boot, label = key)
    expect_identical(r$estimates$coef_full, b$result$coef_full, label = key)
  }
})

test_that("without nuclear decay the model is the manuscript model", {
  key <- names(fx$observed)[2L]
  x <- as_input(fx$data[[key]])
  base <- suppressWarnings(fit_postexport_model(x, t_star = 0))
  ext <- suppressWarnings(fit_postexport_model(
    x, t_star = 0, control = postexport_control(nuclear_decay = TRUE)))
  expect_length(base$estimates$coef_full, 7L)
  expect_length(ext$estimates$coef_full, 8L)
  expect_identical(ext$estimates$coef_null[["sigma_c"]], 0)
  # nested models: adding delta_n cannot increase the full-model RSS
  expect_lte(ext$fit$RSS_full, base$fit$RSS_full * (1 + 1e-8))
  expect_true(all(c("delta_n") %in% summary(ext)$coefficients$parameter))
})

test_that("the ODE and the kinetic matrix include delta_n", {
  th <- c(R = 10, tau = 0.1, tau_s = 0.05, sigma_c = 0.01, sigma_n = 0.2,
          alpha = 0.03, alpha_s = 0.02, delta_n = 0.07)
  K <- kinetic_matrix(th)
  expect_equal(K[1, 1], -(0.2 + 0.1 + 0.07))
  K0 <- kinetic_matrix(th[PARAM_NAMES])
  expect_equal(K0[1, 1], -(0.2 + 0.1))
  y <- c(N = 5, N_s = 1, C = 2, C_s = 3)
  d <- rna_kinetics(0, y, as.list(th))[[1]]
  expect_equal(d, as.numeric(K %*% y) + c(10, 0, 0, 0))
})
