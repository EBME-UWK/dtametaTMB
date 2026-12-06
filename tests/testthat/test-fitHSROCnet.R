# tests/testthat/test-fitHSROCnet.R

# -----------------------------------------------------------------------------
# Load package datasets and prepare standardised test data
# -----------------------------------------------------------------------------

skip_on_cran()

.hsrocnet_dataset_env <- new.env(parent = emptyenv())
utils::data("HPV", package = "dtametaTMB", envir = .hsrocnet_dataset_env)
utils::data("anticcp", package = "dtametaTMB", envir = .hsrocnet_dataset_env)

# Keep the reference test first, matching the NMA vignette output.
.hsrocnet_hpv_raw <- .hsrocnet_dataset_env$HPV
.hsrocnet_hpv <- data.frame(
  study = .hsrocnet_hpv_raw$StudyID,
  test = factor(.hsrocnet_hpv_raw$Test, levels = c("HC2", "CC", "LBC")),
  TP = .hsrocnet_hpv_raw$TP,
  FP = .hsrocnet_hpv_raw$FP,
  FN = .hsrocnet_hpv_raw$FN,
  TN = .hsrocnet_hpv_raw$TN
)

.hsrocnet_anticcp_raw <- .hsrocnet_dataset_env$anticcp
.hsrocnet_anticcp <- data.frame(
  study = .hsrocnet_anticcp_raw$study,
  test = factor(.hsrocnet_anticcp_raw$generation,
                levels = c("CCP1", "CCP2")),
  TP = .hsrocnet_anticcp_raw$TP,
  FP = .hsrocnet_anticcp_raw$FP,
  FN = .hsrocnet_anticcp_raw$FN,
  TN = .hsrocnet_anticcp_raw$TN
)

# fitHSROCnet() uses substitute() to capture column names.
.fit_hsrocnet_test <- function(dat, ...) {
  fitHSROCnet(
    data = dat,
    TP = TP,
    FP = FP,
    FN = FN,
    TN = TN,
    study = study,
    test = test,
    ...
  )
}

.fit_rutter_subgroup_test <- function(dat, ...) {
  fitRutterGatsonisSubgroup(
    data = dat,
    TP = TP,
    FP = FP,
    FN = FN,
    TN = TN,
    study = study,
    subgroup = test,
    ...
  )
}

# Cache fits used in more than one test.
.hsrocnet_fit_cache <- new.env(parent = emptyenv())
.get_hsrocnet_fit <- function(key, dat = .hsrocnet_hpv, ...) {
  if (!exists(key, envir = .hsrocnet_fit_cache, inherits = FALSE)) {
    assign(key, .fit_hsrocnet_test(dat, ...),
           envir = .hsrocnet_fit_cache)
  }
  get(key, envir = .hsrocnet_fit_cache, inherits = FALSE)
}

# Run graphics tests on a temporary PDF device, including headless systems.
.run_hsrocnet_pdf <- function(expr) {
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit({
    grDevices::dev.off()
    unlink(file)
  }, add = TRUE)
  force(expr)
}

# -----------------------------------------------------------------------------
# Bundled datasets
# -----------------------------------------------------------------------------

test_that("bundled HPV and anticcp datasets have the expected structures", {
  skip_on_cran()

  expect_equal(nrow(.hsrocnet_hpv), 36L)
  expect_equal(length(unique(.hsrocnet_hpv$study)), 17L)
  expect_equal(levels(.hsrocnet_hpv$test), c("HC2", "CC", "LBC"))
  expect_true(all(table(.hsrocnet_hpv$study) >= 2L))
  expect_equal(sum(duplicated(.hsrocnet_hpv[c("study", "test")])), 0L)

  expect_equal(nrow(.hsrocnet_anticcp), 37L)
  expect_equal(length(unique(.hsrocnet_anticcp$study)), 37L)
  expect_equal(levels(.hsrocnet_anticcp$test), c("CCP1", "CCP2"))
  expect_true(all(table(.hsrocnet_anticcp$study) == 1L))
})

# -----------------------------------------------------------------------------
# Input validation
# -----------------------------------------------------------------------------

test_that("fitHSROCnet requires a data frame", {
  skip_on_cran()
  expect_error(
    fitHSROCnet(
      data = as.list(.hsrocnet_hpv),
      TP = TP, FP = FP, FN = FN, TN = TN,
      study = study, test = test
    ),
    "'data' must be a data.frame"
  )
})

test_that("fitHSROCnet requires at least two diagnostic tests", {
  skip_on_cran()
  one_test <- .hsrocnet_hpv[.hsrocnet_hpv$test == "HC2", , drop = FALSE]
  expect_error(
    .fit_hsrocnet_test(one_test),
    "requires at least two diagnostic tests"
  )
})

test_that("fitHSROCnet rejects duplicate study-test combinations", {
  skip_on_cran()
  duplicated_arm <- rbind(
    .hsrocnet_hpv,
    .hsrocnet_hpv[1L, , drop = FALSE]
  )
  expect_error(
    .fit_hsrocnet_test(duplicated_arm),
    "Each study-test combination must occur only once"
  )
})

test_that("fitHSROCnet validates diagnostic accuracy counts", {
  skip_on_cran()
  bad_data <- .hsrocnet_hpv
  bad_data$TP[1L] <- -1L
  expect_error(.fit_hsrocnet_test(bad_data))
})

test_that("fitHSROCnet validates confidence levels", {
  skip_on_cran()
  expect_error(.fit_hsrocnet_test(.hsrocnet_hpv, conflevel = 0))
  expect_error(.fit_hsrocnet_test(.hsrocnet_hpv, conflevel = 1))
  expect_error(.fit_hsrocnet_test(.hsrocnet_hpv,
                                  conflevel = c(0.90, 0.95)))
})

test_that("fitHSROCnet validates specificity values", {
  skip_on_cran()
  expect_error(.fit_hsrocnet_test(.hsrocnet_hpv, spec = 0))
  expect_error(.fit_hsrocnet_test(.hsrocnet_hpv, spec = 1))
  expect_error(.fit_hsrocnet_test(.hsrocnet_hpv,
                                  spec = c(0.8, NA_real_)))
})

test_that("fitHSROCnet validates constraints", {
  skip_on_cran()
  expect_error(.fit_hsrocnet_test(.hsrocnet_hpv,
                                  constrain = "unknown"),
               "Unknown constraint")
  expect_error(.fit_hsrocnet_test(.hsrocnet_hpv,
                                  constrain = 1),
               "must be a character vector or NULL")
})

# -----------------------------------------------------------------------------
# Main multi-arm HPV model: structure and regression benchmarks
# -----------------------------------------------------------------------------

test_that("fitHSROCnet fits the HPV network and returns the expected structure", {
  skip_on_cran()
  fit <- .get_hsrocnet_fit("hpv_default")

  expect_s3_class(fit, "HSROCnet")
  expect_s3_class(fit, "DTAmodel")
  expect_equal(fit$tests, c("HC2", "CC", "LBC"))
  expect_equal(nrow(fit$data), 36L)
  expect_equal(nlevels(fit$data$study), 17L)
  expect_equal(as.integer(fit$fit$convergence), 0L)
  expect_true(isTRUE(fit$sdreport$pdHess))
  expect_lt(max(abs(fit$sdreport$gradient.fixed)), 1e-3)

  required_components <- c(
    "data", "fit", "sdreport", "sdreport2", "sensspec",
    "Reitsma_recovered", "constrain", "tests"
  )
  expect_true(all(required_components %in% names(fit)))

  expected_parameter_rows <- c(
    paste0("Lambda_", fit$tests),
    paste0("Theta_", fit$tests),
    paste0("beta_", fit$tests),
    "sigma2_alpha", "sigma2_theta",
    "tau2_alpha", "tau2_theta",
    paste0("xi_", fit$tests[-1L]),
    paste0("gamma_", fit$tests[-1L]),
    paste0("delta_", fit$tests[-1L])
  )
  expect_true(all(expected_parameter_rows %in% rownames(fit$sdreport2)))
  expect_true(all(is.finite(fit$sdreport2[, "Estimate"])))
  expect_true(all(is.finite(fit$sdreport2[, "Std. Error"])))
})

test_that("fitHSROCnet reproduces the HPV vignette benchmarks", {
  skip_on_cran()
  fit <- .get_hsrocnet_fit("hpv_default")
  cf <- stats::coef(fit)

  # Manuscript/NMA-vignette values for the common-shape HPV fit.
  expected <- c(
    "Lambda_HC2" = 4.8289,
    "Lambda_CC"  = 4.2341,
    "Lambda_LBC" = 4.0758,
    "Theta_HC2"  = -0.1993,
    "Theta_CC"   = -1.6822,
    "Theta_LBC"  = -0.8692,
    "beta_HC2"   = -0.4147,
    "beta_CC"    = -0.4147,
    "beta_LBC"   = -0.4147
  )

  expect_true(all(names(expected) %in% names(cf)))
  expect_equal(unname(cf[names(expected)]), unname(expected),
               tolerance = 5e-3)
  expect_equal(as.numeric(stats::logLik(fit)), -354.107,
               tolerance = 5e-3)
  expect_equal(attr(stats::logLik(fit), "df"), 11L)
  expect_equal(attr(stats::logLik(fit), "nobs"), 36L)
})

test_that("fitHSROCnet returns coherent curve evaluations", {
  skip_on_cran()
  requested_spec <- c(0.80, 0.90)
  fit <- .get_hsrocnet_fit(
    "hpv_two_specificities",
    spec = requested_spec
  )

  expect_true(is.data.frame(fit$sensspec))
  expect_equal(nrow(fit$sensspec),
               length(fit$tests) * length(requested_spec))
  expect_true(all(c(
    "subgroup", "spec", "conflevel", "logitsens", "Std_Error",
    "CI_Lower", "CI_Upper", "Sens", "SensCI_Lower", "SensCI_Upper"
  ) %in% names(fit$sensspec)))
  expect_equal(sort(unique(fit$sensspec$spec)), requested_spec)
  expect_true(all(fit$sensspec$Sens > 0 & fit$sensspec$Sens < 1))
  expect_true(all(fit$sensspec$SensCI_Lower <= fit$sensspec$Sens))
  expect_true(all(fit$sensspec$Sens <= fit$sensspec$SensCI_Upper))
  expect_true(all(fit$sensspec$SensCI_Lower >= 0))
  expect_true(all(fit$sensspec$SensCI_Upper <= 1))

  for (test_name in fit$tests) {
    Lambda <- fit$sdreport2[paste0("Lambda_", test_name), "Estimate"]
    beta <- fit$sdreport2[paste0("beta_", test_name), "Estimate"]
    rows <- fit$sensspec$subgroup == test_name
    expected_logit_sens <-
      Lambda * exp(-beta / 2) -
      exp(-beta) * stats::qlogis(fit$sensspec$spec[rows])

    expect_equal(fit$sensspec$logitsens[rows], expected_logit_sens,
                 tolerance = 1e-7)
    expect_equal(fit$sensspec$Sens[rows],
                 stats::plogis(expected_logit_sens),
                 tolerance = 1e-7)
  }
})

test_that("fitHSROCnet uses the median observed specificity by default", {
  skip_on_cran()
  fit <- .get_hsrocnet_fit("hpv_default")
  expected_spec <- stats::median(fit$data$spec, na.rm = TRUE)
  expect_equal(unique(fit$sensspec$spec), expected_spec,
               tolerance = 1e-12)
})

test_that("fitHSROCnet returns coherent recovered Reitsma quantities", {
  skip_on_cran()
  fit <- .get_hsrocnet_fit("hpv_default")
  recovered <- fit$Reitsma_recovered

  expect_true(is.data.frame(recovered) || is.matrix(recovered))
  expect_equal(rownames(recovered), fit$tests)

  sigma2_alpha <- fit$sdreport2["sigma2_alpha", "Estimate"]
  sigma2_theta <- fit$sdreport2["sigma2_theta", "Estimate"]

  for (test_name in fit$tests) {
    Lambda <- fit$sdreport2[paste0("Lambda_", test_name), "Estimate"]
    Theta <- fit$sdreport2[paste0("Theta_", test_name), "Estimate"]
    beta <- fit$sdreport2[paste0("beta_", test_name), "Estimate"]

    expected <- getREIT(
      Lambda, Theta, beta,
      sigma2_alpha, sigma2_theta
    )

    expect_equal(
      unname(as.numeric(recovered[test_name, ])),
      unname(as.numeric(expected)),
      tolerance = 1e-8
    )
  }
})

test_that("fitHSROCnet reports internally consistent contrasts", {
  skip_on_cran()
  fit <- .get_hsrocnet_fit("hpv_default")
  b <- fit$sdreport2
  est <- function(parameter) unname(b[parameter, "Estimate"])
  reference <- fit$tests[1L]

  for (test_name in fit$tests[-1L]) {
    expect_equal(
      est(paste0("xi_", test_name)),
      est(paste0("Lambda_", test_name)) -
        est(paste0("Lambda_", reference)),
      tolerance = 1e-7
    )
    expect_equal(
      est(paste0("gamma_", test_name)),
      est(paste0("Theta_", test_name)) -
        est(paste0("Theta_", reference)),
      tolerance = 1e-7
    )
    expect_equal(
      est(paste0("delta_", test_name)),
      est(paste0("beta_", test_name)) -
        est(paste0("beta_", reference)),
      tolerance = 1e-7
    )
  }
})

# -----------------------------------------------------------------------------
# S3 methods and reference-test invariance
# -----------------------------------------------------------------------------

test_that("HSROCnet coefficients, covariance and likelihood methods are consistent", {
  skip_on_cran()
  fit <- .get_hsrocnet_fit("hpv_default")
  cf <- stats::coef(fit)
  vc <- stats::vcov(fit)
  ll <- stats::logLik(fit)
  sm <- summary(fit)

  expect_equal(unname(cf), unname(fit$sdreport2[, "Estimate"]),
               tolerance = 1e-10)
  expect_true(is.matrix(vc))
  expect_equal(nrow(vc), length(cf))
  expect_equal(ncol(vc), length(cf))
  expect_equal(rownames(vc), names(cf))
  expect_equal(colnames(vc), names(cf))
  expect_equal(vc, t(vc), tolerance = 1e-7)

  expect_s3_class(ll, "logLik")
  expect_equal(as.numeric(ll), -fit$fit$objective, tolerance = 1e-10)
  expect_equal(attr(ll, "df"), length(fit$fit$par))
  expect_equal(attr(ll, "nobs"), nrow(fit$data))
  expect_true(is.finite(stats::AIC(fit)))
  expect_true(is.finite(stats::BIC(fit)))

  expect_true(all(c("summary.HSROCnet", "summary.DTAmodel") %in% class(sm)))
  expect_named(sm,
               c("estimates", "sensspec", "Reitsma_recovered", "tests"))
  expect_equal(sm$tests, fit$tests)
  expect_equal(sm$sensspec, fit$sensspec)
  expect_equal(sm$Reitsma_recovered, fit$Reitsma_recovered)

  expect_output(print(fit), "HSROC NMA Model")
  expect_no_error(print(sm))
})

test_that("changing the reference test leaves absolute HSROC parameters unchanged", {
  skip_on_cran()
  fit_hc2_reference <- .get_hsrocnet_fit("hpv_default")

  dat_cc_reference <- .hsrocnet_hpv
  dat_cc_reference$test <- factor(
    dat_cc_reference$test,
    levels = c("CC", "HC2", "LBC")
  )
  fit_cc_reference <- .get_hsrocnet_fit(
    "hpv_cc_reference",
    dat = dat_cc_reference
  )

  cf_hc2 <- stats::coef(fit_hc2_reference)
  cf_cc <- stats::coef(fit_cc_reference)
  absolute_names <- c(
    paste0("Lambda_", c("HC2", "CC", "LBC")),
    paste0("Theta_", c("HC2", "CC", "LBC")),
    paste0("beta_", c("HC2", "CC", "LBC"))
  )

  expect_equal(unname(cf_hc2[absolute_names]),
               unname(cf_cc[absolute_names]),
               tolerance = 5e-4)
  expect_equal(as.numeric(stats::logLik(fit_hc2_reference)),
               as.numeric(stats::logLik(fit_cc_reference)),
               tolerance = 5e-4)
  expect_equal(fit_cc_reference$tests, c("CC", "HC2", "LBC"))
})

# -----------------------------------------------------------------------------
# Constraint handling
# -----------------------------------------------------------------------------

test_that("HSROCnet common-shape and shape-zero constraints are applied", {
  skip_on_cran()
  fit_common <- .get_hsrocnet_fit("hpv_default")
  common_shape_names <- paste0("beta_", fit_common$tests)
  expect_equal(
    unname(stats::coef(fit_common)[common_shape_names]),
    rep(unname(stats::coef(fit_common)[common_shape_names[1L]]),
        length(common_shape_names)),
    tolerance = 1e-10
  )

  fit_shape0 <- .get_hsrocnet_fit(
    "hpv_shape_zero",
    constrain = "shape_zero"
  )
  expect_equal(
    unname(stats::coef(fit_shape0)[paste0("beta_", fit_shape0$tests)]),
    rep(0, length(fit_shape0$tests)),
    tolerance = 1e-12
  )
})

test_that("HSROCnet study-level and arm-level variance constraints are applied", {
  skip_on_cran()

  fit_sigma_alpha0 <- .get_hsrocnet_fit(
    "hpv_sigma2_alpha_zero",
    constrain = c("shape", "sigma2_alpha")
  )
  expect_lt(abs(unname(stats::coef(fit_sigma_alpha0)["sigma2_alpha"])),
            1e-24)

  fit_sigma_theta0 <- .get_hsrocnet_fit(
    "hpv_sigma2_theta_zero",
    constrain = c("shape", "sigma2_theta")
  )
  expect_lt(abs(unname(stats::coef(fit_sigma_theta0)["sigma2_theta"])),
            1e-24)

  fit_tau_alpha0 <- .get_hsrocnet_fit(
    "hpv_tau2_alpha_zero",
    constrain = c("shape", "tau2_alpha")
  )
  expect_lt(abs(unname(stats::coef(fit_tau_alpha0)["tau2_alpha"])),
            1e-24)

  fit_tau_theta0 <- .get_hsrocnet_fit(
    "hpv_tau2_theta_zero",
    constrain = c("shape", "tau2_theta")
  )
  expect_lt(abs(unname(stats::coef(fit_tau_theta0)["tau2_theta"])),
            1e-24)
})

test_that("HSROCnet accuracy and threshold constraints are applied", {
  skip_on_cran()

  fit_equal_accuracy <- .get_hsrocnet_fit(
    "hpv_equal_accuracy",
    constrain = c("shape", "accuracy")
  )
  fit_equal_threshold <- .get_hsrocnet_fit(
    "hpv_equal_threshold",
    constrain = c("shape", "threshold")
  )
  fit_equal_both <- .get_hsrocnet_fit(
    "hpv_equal_accuracy_threshold",
    constrain = c("shape", "accuracy", "threshold")
  )

  check_equal_parameters <- function(fit, parameter_names) {
    cf <- stats::coef(fit)
    expect_equal(
      unname(cf[parameter_names]),
      rep(unname(cf[parameter_names[1L]]), length(parameter_names)),
      tolerance = 1e-8
    )
  }

  check_equal_parameters(
    fit_equal_accuracy,
    paste0("Lambda_", fit_equal_accuracy$tests)
  )
  check_equal_parameters(
    fit_equal_threshold,
    paste0("Theta_", fit_equal_threshold$tests)
  )
  check_equal_parameters(
    fit_equal_both,
    paste0("Lambda_", fit_equal_both$tests)
  )
  check_equal_parameters(
    fit_equal_both,
    paste0("Theta_", fit_equal_both$tests)
  )
})

test_that("HSROCnet test-specific-shape model has no worse likelihood", {
  skip_on_cran()
  fit_common <- .get_hsrocnet_fit("hpv_default")
  fit_test_specific <- .get_hsrocnet_fit(
    "hpv_test_specific_shapes",
    constrain = NULL
  )

  expect_gte(
    as.numeric(stats::logLik(fit_test_specific)),
    as.numeric(stats::logLik(fit_common)) - 1e-6
  )
  expect_equal(
    attr(stats::logLik(fit_test_specific), "df") -
      attr(stats::logLik(fit_common), "df"),
    length(fit_common$tests) - 1L
  )

  comparison <- stats::anova(fit_common, fit_test_specific)
  expect_s3_class(comparison, "anova")
  expect_equal(nrow(comparison), 2L)
  expect_equal(comparison$Df.diff[2L], length(fit_common$tests) - 1L)
  expect_true(is.finite(comparison$Chisq[2L]))
})

test_that("shape_zero overrides the common-shape mapping", {
  skip_on_cran()
  fit <- .get_hsrocnet_fit(
    "hpv_shape_and_shape_zero",
    constrain = c("shape", "shape_zero")
  )
  expect_equal(
    unname(stats::coef(fit)[paste0("beta_", fit$tests)]),
    rep(0, length(fit$tests)),
    tolerance = 1e-12
  )
})


# -------------------------------------------------------------------------
# Model-reduction identity using anticcp
# -------------------------------------------------------------------------

test_that(paste(
  "fitHSROCnet reduces to the common-variance Rutter Gatsonis subgroup model",
  "for one test per study when both tau variances are fixed to zero"
), {
  skip_on_cran()
  fit_hsroc_reduced <- .fit_hsrocnet_test(
    .hsrocnet_anticcp,
    constrain = c("shape","tau2_alpha", "tau2_theta")
  )
  
  fit_rutter_subgroup <- .fit_rutter_subgroup_test(
    .hsrocnet_anticcp,
    constrain="shape"
  )
  
  test_levels <- levels(.hsrocnet_anticcp$test)
  mean_names <- c(
    paste0("Lambda_", test_levels),
    paste0("Theta_", test_levels),
    paste0("beta_",test_levels),
    "sigma2_alpha",
    "sigma2_theta"
  )
  
  expect_equal(
    unname(stats::coef(fit_hsroc_reduced)[mean_names]),
    unname(stats::coef(fit_rutter_subgroup)[mean_names]),
    tolerance = 2e-3
  )
  
  expect_lt(abs(unname(stats::coef(fit_hsroc_reduced)["tau2_alpha"])), 1e-24)
  expect_lt(abs(unname(stats::coef(fit_hsroc_reduced)["tau2_theta"])), 1e-24)
  
  expect_equal(
    as.numeric(stats::logLik(fit_hsroc_reduced)),
    as.numeric(stats::logLik(fit_rutter_subgroup)),
    tolerance = 5e-3
  )
})

# -----------------------------------------------------------------------------
# Graphical methods
# -----------------------------------------------------------------------------

test_that("HSROCnet summary ROC and forest plots run on the HPV network", {
  skip_on_cran()
  fit <- .get_hsrocnet_fit("hpv_default")

  expect_no_error(.run_hsrocnet_pdf(
    plot(
      fit,
      size = "sampsize_revman",
      studyCI = TRUE,
      studylabels = TRUE,
      legend = FALSE
    )
  ))

  forest_object <- NULL
  expect_no_error(
    forest_object <- .run_hsrocnet_pdf(forest(fit, order = "test"))
  )
  expect_false(is.null(forest_object))

  expect_error(plot(fit, conflevel = 1),
               "conflevel must be a single number")
  expect_error(forest(fit, conflevel = 1),
               "conflevel must be a single number")
})
