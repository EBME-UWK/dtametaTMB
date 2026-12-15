# Tests for fitHoyerRP()
# Uses the diabetes diagnostic accuracy dataset

testthat::test_that("Hoyer RP model fits diabetes data", {
  
  testthat::skip_on_cran()
  
  data("diabetes", package = "dtametaTMB")
  
  fit <- fitHoyerRP(
    data = diabetes,
    TP = TP, FP = FP, FN = FN, TN = TN,
    study = study,
    threshold = threshold,
    smallest = 2,
    largest = 10,
    n_internal0 = 1,
    n_internal1 = 1
  )
  
  # Object structure
  testthat::expect_s3_class(fit, "HoyerRPAFT")
  testthat::expect_s3_class(fit, "HoyerAFT")
  testthat::expect_s3_class(fit, "DTAmodel")
  
  # Optimization
  testthat::expect_equal(fit$fit$convergence, 0)
  testthat::expect_true(is.finite(fit$fit$objective))
  
  # 4 distributional + 2 spline + 3 covariance parameters
  testthat::expect_length(fit$fit$par, 9L)
  
  # Parameter estimates
  testthat::expect_true(
    all(is.finite(fit$sdreport2[, "Estimate"]))
  )
  
  testthat::expect_true(
    all(c(
      "alpha0", "alpha1",
      "delta0", "delta1",
      "gamma0", "gamma1",
      "beta0", "beta1",
      "lambda0", "lambda1",
      "su0", "su1", "rho", "covu0u1"
    ) %in% rownames(fit$sdreport2))
  )
  
  # Knot structure
  testthat::expect_length(fit$knots$knots0, 3L)
  testthat::expect_length(fit$knots$knots1, 3L)
  
  testthat::expect_true(
    all(diff(fit$knots$knots0) > 0)
  )
  
  testthat::expect_true(
    all(diff(fit$knots$knots1) > 0)
  )
  
  # Monotonicity diagnostics
  testthat::expect_true(is.list(fit$monotone))
  
  testthat::expect_true(
    all(c("mon0", "mon1") %in% names(fit$monotone))
  )
  
  testthat::expect_true(
    is.finite(fit$monotone$mon0$minimum_derivative)
  )
  
  testthat::expect_true(
    is.finite(fit$monotone$mon1$minimum_derivative)
  )
  
  # Sensitivity and specificity
  testthat::expect_true(
    all(fit$sensspec$Sens >= 0 &
          fit$sensspec$Sens <= 1)
  )
  
  testthat::expect_true(
    all(fit$sensspec$Spec >= 0 &
          fit$sensspec$Spec <= 1)
  )
  
  # Likelihood
  testthat::expect_true(is.finite(as.numeric(logLik(fit))))
  testthat::expect_true(is.finite(AIC(fit)))
  testthat::expect_true(is.finite(BIC(fit)))
  
  testthat::expect_equal(
    attr(logLik(fit), "df"),
    length(fit$fit$par)
  )
})


testthat::test_that("Hoyer RP supports different knot counts", {
  
  testthat::skip_on_cran()
  
  data("diabetes", package = "dtametaTMB")
  
  cases <- list(
    c(0L, 0L),
    c(1L, 0L),
    c(0L, 1L),
    c(1L, 2L)
  )
  
  for (nk in cases) {
    
    fit <- suppressWarnings(
      fitHoyerRP(
        data = diabetes,
        TP = TP, FP = FP, FN = FN, TN = TN,
        study = study,
        threshold = threshold,
        smallest = 2,
        largest = 10,
        n_internal0 = nk[1],
        n_internal1 = nk[2]
      )
    )
    
    # Knot counts include two boundary knots
    testthat::expect_length(
      fit$knots$knots0,
      nk[1] + 2L
    )
    
    testthat::expect_length(
      fit$knots$knots1,
      nk[2] + 2L
    )
    
    # Number of spline coefficients
    testthat::expect_equal(
      sum(rownames(fit$sdreport2) == "gamma0"),
      nk[1]
    )
    
    testthat::expect_equal(
      sum(rownames(fit$sdreport2) == "gamma1"),
      nk[2]
    )
    
    # 4 distributional + 3 covariance + spline parameters
    testthat::expect_length(
      fit$fit$par,
      7L + sum(nk)
    )
    
    testthat::expect_true(
      is.finite(fit$fit$objective)
    )
  }
})


testthat::test_that("Hoyer RP accepts explicit spline knots", {
  
  testthat::skip_on_cran()
  
  data("diabetes", package = "dtametaTMB")
  
  # Generate knots using the package helper
  knots0 <- dtametaTMB:::make_knots(
    unique(diabetes$threshold),
    n_internal = 1
  )
  
  knots1 <- dtametaTMB:::make_knots(
    unique(diabetes$threshold),
    n_internal = 2
  )
  
  fit <- suppressWarnings(
    fitHoyerRP(
      data = diabetes,
      TP = TP, FP = FP, FN = FN, TN = TN,
      study = study,
      threshold = threshold,
      smallest = 2,
      largest = 10,
      knots0 = knots0,
      knots1 = knots1
    )
  )
  
  testthat::expect_equal(
    fit$knots$knots0,
    knots0
  )
  
  testthat::expect_equal(
    fit$knots$knots1,
    knots1
  )
  
  testthat::expect_length(fit$fit$par, 10L)
  
  testthat::expect_true(
    is.finite(fit$fit$objective)
  )
})


testthat::test_that("Hoyer RP evaluation thresholds work", {
  
  testthat::skip_on_cran()
  
  data("diabetes", package = "dtametaTMB")
  
  eval_threshold <- c(5, 5.5, 6, 6.5, 7, 7.5)
  
  fit <- fitHoyerRP(
    data = diabetes,
    TP = TP, FP = FP, FN = FN, TN = TN,
    study = study,
    threshold = threshold,
    smallest = 2,
    largest = 10,
    eval_threshold = eval_threshold
  )
  
  testthat::expect_equal(
    fit$sensspec$threshold,
    eval_threshold
  )
  
  testthat::expect_equal(
    nrow(fit$sensspec),
    length(eval_threshold)
  )
  
  testthat::expect_true(
    all(fit$sensspec$Sens >= 0 &
          fit$sensspec$Sens <= 1)
  )
  
  testthat::expect_true(
    all(fit$sensspec$Spec >= 0 &
          fit$sensspec$Spec <= 1)
  )
  
  # Confidence intervals, when estimable
  ci <- as.matrix(fit$sensspec[, c(
    "SensCI_Lower", "SensCI_Upper",
    "SpecCI_Lower", "SpecCI_Upper"
  )])
  
  if (all(is.finite(ci))) {
    
    testthat::expect_true(
      all(fit$sensspec$SensCI_Lower <= fit$sensspec$Sens &
            fit$sensspec$Sens <= fit$sensspec$SensCI_Upper)
    )
    
    testthat::expect_true(
      all(fit$sensspec$SpecCI_Lower <= fit$sensspec$Spec &
            fit$sensspec$Spec <= fit$sensspec$SpecCI_Upper)
    )
  }
})


testthat::test_that("Hoyer RP R and TMB predictions agree", {
  
  testthat::skip_on_cran()
  
  data("diabetes", package = "dtametaTMB")
  
  eval_threshold <- c(5, 5.5, 6, 6.5, 7, 7.5)
  
  fit <- fitHoyerRP(
    data = diabetes,
    TP = TP, FP = FP, FN = FN, TN = TN,
    study = study,
    threshold = threshold,
    smallest = 2,
    largest = 10,
    eval_threshold = eval_threshold,
    n_internal0 = 1,
    n_internal1 = 1
  )
  
  ss <- fit$sdreport2
  
  # Extract fitted parameters
  alpha0 <- ss["alpha0", "Estimate"]
  delta0 <- ss["delta0", "Estimate"]
  gamma0 <- ss[rownames(ss) == "gamma0", "Estimate"]
  
  alpha1 <- ss["alpha1", "Estimate"]
  delta1 <- ss["delta1", "Estimate"]
  gamma1 <- ss[rownames(ss) == "gamma1", "Estimate"]
  
  # Independent R calculations
  S0 <- plogis(-dtametaTMB:::rp_logitF(
    eval_threshold,
    alpha0, delta0, gamma0,
    fit$knots$knots0
  ))
  
  S1 <- plogis(-dtametaTMB:::rp_logitF(
    eval_threshold,
    alpha1, delta1, gamma1,
    fit$knots$knots1
  ))
  
  # Greater test direction:
  # Sensitivity = S1
  # Specificity = 1 - S0
  
  testthat::expect_equal(
    unname(fit$sensspec$Sens),
    unname(S1),
    tolerance = 1e-6
  )
  
  testthat::expect_equal(
    unname(fit$sensspec$Spec),
    unname(1 - S0),
    tolerance = 1e-6
  )
})


testthat::test_that("Hoyer RP validates arguments", {
  
  testthat::skip_on_cran()
  
  data("diabetes", package = "dtametaTMB")
  
  args <- list(
    data = diabetes,
    TP = quote(TP),
    FP = quote(FP),
    FN = quote(FN),
    TN = quote(TN),
    study = quote(study),
    threshold = quote(threshold),
    smallest = 2,
    largest = 10
  )
  
  # Invalid evaluation threshold
  testthat::expect_error(
    do.call(
      fitHoyerRP,
      c(args, list(eval_threshold = -1))
    ),
    "eval_threshold"
  )
  
  # Invalid confidence level
  testthat::expect_error(
    do.call(
      fitHoyerRP,
      c(args, list(conflevel = 1.5))
    ),
    "conflevel"
  )
  
  # Invalid monotonicity penalty
  testthat::expect_error(
    do.call(
      fitHoyerRP,
      c(args, list(mono_pen = -1))
    ),
    "mono_pen"
  )
  
  # Invalid knot count
  testthat::expect_error(
    do.call(
      fitHoyerRP,
      c(args, list(n_internal0 = -1))
    ),
    "n_internal"
  )
  
  testthat::expect_error(
    do.call(
      fitHoyerRP,
      c(args, list(n_internal1 = 1.5))
    ),
    "n_internal"
  )
  
  # Invalid distribution bounds
  args_bad <- args
  args_bad$smallest <- 12
  
  testthat::expect_error(
    do.call(fitHoyerRP, args_bad)
  )
})


# Tests for fitHoyerRPSubgroup()
# Uses the prostate diagnostic accuracy dataset

testthat::test_that("Hoyer RP subgroup model fits prostate data", {
  
  testthat::skip_on_cran()
  
  data("prostate", package = "dtametaTMB")
  
  prostate2 <- subset(prostate, consistent == 1)
  prostate2$study2 <- paste0(prostate2$study, "_", prostate2$test)
  
  fit <- fitHoyerRPSubgroup(
    data = prostate2,
    TP = TP, FP = FP, FN = FN, TN = TN,
    study = study2,
    subgroup = test,
    threshold = threshold,
    smallest = list("4K" = 0.1, "PCA3" = 0.1, "PHI" = 0.1),
    largest = list("4K" = 25, "PCA3" = 85, "PHI" = 85),
    n_internal0 = list("4K" = 1, "PCA3" = 1, "PHI" = 1),
    n_internal1 = list("4K" = 1, "PCA3" = 1, "PHI" = 1),
    variances = "common"
  )
  
  # Object structure
  testthat::expect_s3_class(fit, "HoyerRPSubgroupAFT")
  testthat::expect_s3_class(fit, "HoyerAFT")
  testthat::expect_s3_class(fit, "DTAmodel")
  
  testthat::expect_equal(
    fit$subgroups,
    c("4K", "PCA3", "PHI")
  )
  
  testthat::expect_equal(fit$variances, "common")
  
  # Optimization
  testthat::expect_equal(fit$fit$convergence, 0)
  testthat::expect_true(is.finite(fit$fit$objective))
  
  # 4 parameters per subgroup + 6 spline coefficients
  # + 3 common covariance parameters
  testthat::expect_length(fit$fit$par, 21L)
  
  # Parameter estimates
  testthat::expect_true(
    all(is.finite(fit$sdreport2[, "Estimate"]))
  )
  
  # Spline coefficients
  for (p in c("gamma0", "gamma1")) {
    testthat::expect_true(
      all(paste0(p, "_", fit$subgroups) %in%
            rownames(fit$sdreport2))
    )
  }
  
  # Knot structure
  testthat::expect_equal(
    unname(lengths(fit$knots$knots0)),
    rep(3L, 3)
  )
  
  testthat::expect_equal(
    unname(lengths(fit$knots$knots1)),
    rep(3L, 3)
  )
  
  # Monotonicity diagnostics
  testthat::expect_equal(nrow(fit$monotone), 3L)
  
  testthat::expect_true(
    all(c("monotone0", "monotone1",
          "min_derivative0", "min_derivative1") %in%
          names(fit$monotone))
  )
  
  # Sensitivity and specificity
  testthat::expect_equal(
    sort(unique(fit$sensspec$subgroup)),
    c("4K", "PCA3", "PHI")
  )
  
  testthat::expect_true(
    all(fit$sensspec$Sens >= 0 &
          fit$sensspec$Sens <= 1)
  )
  
  testthat::expect_true(
    all(fit$sensspec$Spec >= 0 &
          fit$sensspec$Spec <= 1)
  )
  
  # Likelihood
  testthat::expect_true(is.finite(as.numeric(logLik(fit))))
  testthat::expect_true(is.finite(AIC(fit)))
  testthat::expect_true(is.finite(BIC(fit)))
  
  testthat::expect_equal(
    attr(logLik(fit), "df"),
    length(fit$fit$par)
  )
})


testthat::test_that("Hoyer RP subgroup covariance structures work", {
  
  testthat::skip_on_cran()
  
  data("prostate", package = "dtametaTMB")
  
  prostate2 <- subset(prostate, consistent == 1)
  prostate2$study2 <- paste0(prostate2$study, "_", prostate2$test)
  
  args <- list(
    data = prostate2,
    TP = quote(TP),
    FP = quote(FP),
    FN = quote(FN),
    TN = quote(TN),
    study = quote(study2),
    subgroup = quote(test),
    threshold = quote(threshold),
    smallest = list("4K" = 0.1, "PCA3" = 0.1, "PHI" = 0.1),
    largest = list("4K" = 25, "PCA3" = 85, "PHI" = 85),
    n_internal0 = list("4K" = 1, "PCA3" = 1, "PHI" = 1),
    n_internal1 = list("4K" = 1, "PCA3" = 1, "PHI" = 1)
  )
  
  fit_common <- do.call(
    fitHoyerRPSubgroup,
    c(args, list(variances = "common"))
  )
  
  fit_unequal <- suppressWarnings(
    do.call(
      fitHoyerRPSubgroup,
      c(args, list(variances = "unequal"))
    )
  )
  
  testthat::expect_equal(fit_common$variances, "common")
  testthat::expect_equal(fit_unequal$variances, "unequal")
  
  testthat::expect_true(is.finite(fit_common$fit$objective))
  testthat::expect_true(is.finite(fit_unequal$fit$objective))
  
  # Unequal covariance structure adds six parameters
  testthat::expect_equal(
    length(fit_unequal$fit$par) -
      length(fit_common$fit$par),
    6L
  )
  
  testthat::expect_length(fit_common$fit$par, 21L)
  testthat::expect_length(fit_unequal$fit$par, 27L)
  
  # Common covariance parameters must be identical
  for (p in c("su0", "su1", "rho")) {
    
    est <- fit_common$sdreport2[
      paste0(p, "_", fit_common$subgroups),
      "Estimate"
    ]
    
    testthat::expect_equal(
      as.numeric(est),
      rep(as.numeric(est[1]), 3),
      tolerance = 1e-8
    )
  }
  
  # Unequal covariance parameters are reported separately
  for (p in c("su0", "su1", "rho")) {
    
    testthat::expect_true(
      all(paste0(p, "_", fit_unequal$subgroups) %in%
            rownames(fit_unequal$sdreport2))
    )
  }
})


testthat::test_that("Hoyer RP subgroup supports different knot counts", {
  
  testthat::skip_on_cran()
  
  data("prostate", package = "dtametaTMB")
  
  prostate2 <- subset(prostate, consistent == 1)
  prostate2$study2 <- paste0(prostate2$study, "_", prostate2$test)
  
  nk0 <- list("4K" = 0, "PCA3" = 1, "PHI" = 1)
  nk1 <- list("4K" = 1, "PCA3" = 0, "PHI" = 2)
  
  fit <- suppressWarnings(
    fitHoyerRPSubgroup(
      data = prostate2,
      TP = TP, FP = FP, FN = FN, TN = TN,
      study = study2,
      subgroup = test,
      threshold = threshold,
      smallest = list("4K" = 0.1, "PCA3" = 0.1, "PHI" = 0.1),
      largest = list("4K" = 25, "PCA3" = 85, "PHI" = 85),
      n_internal0 = nk0,
      n_internal1 = nk1
    )
  )
  
  # Knot counts include two boundary knots
  testthat::expect_equal(
    unname(lengths(fit$knots$knots0)),
    c(2L, 3L, 3L)
  )
  
  testthat::expect_equal(
    unname(lengths(fit$knots$knots1)),
    c(3L, 2L, 4L)
  )
  
  # Number of spline coefficients
  testthat::expect_equal(
    sum(grepl("^gamma0_", rownames(fit$sdreport2))),
    2L
  )
  
  testthat::expect_equal(
    sum(grepl("^gamma1_", rownames(fit$sdreport2))),
    3L
  )
  
  # 12 distributional + 5 spline + 3 covariance parameters
  testthat::expect_length(fit$fit$par, 20L)
  
  testthat::expect_true(is.finite(fit$fit$objective))
  testthat::expect_equal(nrow(fit$monotone), 3L)
})


testthat::test_that("Hoyer RP subgroup evaluation thresholds work", {
  
  testthat::skip_on_cran()
  
  data("prostate", package = "dtametaTMB")
  
  prostate2 <- subset(prostate, consistent == 1)
  prostate2$study2 <- paste0(prostate2$study, "_", prostate2$test)
  
  eval_threshold <- list(
    "4K" = c(5, 10, 15),
    "PCA3" = c(25, 35),
    "PHI" = c(25, 35, 45, 55)
  )
  
  fit <- fitHoyerRPSubgroup(
    data = prostate2,
    TP = TP, FP = FP, FN = FN, TN = TN,
    study = study2,
    subgroup = test,
    threshold = threshold,
    smallest = list("4K" = 0.1, "PCA3" = 0.1, "PHI" = 0.1),
    largest = list("4K" = 25, "PCA3" = 85, "PHI" = 85),
    eval_threshold = eval_threshold
  )
  
  testthat::expect_equal(nrow(fit$sensspec), 9L)
  
  for (g in names(eval_threshold)) {
    
    ss <- subset(fit$sensspec, subgroup == g)
    
    testthat::expect_equal(
      ss$threshold,
      eval_threshold[[g]]
    )
    
    testthat::expect_true(
      all(ss$Sens >= 0 & ss$Sens <= 1)
    )
    
    testthat::expect_true(
      all(ss$Spec >= 0 & ss$Spec <= 1)
    )
  }
})


testthat::test_that("Hoyer RP subgroup validates arguments", {
  
  testthat::skip_on_cran()
  
  data("prostate", package = "dtametaTMB")
  
  prostate2 <- subset(prostate, consistent == 1)
  prostate2$study2 <- paste0(prostate2$study, "_", prostate2$test)
  
  args <- list(
    data = prostate2,
    TP = quote(TP),
    FP = quote(FP),
    FN = quote(FN),
    TN = quote(TN),
    study = quote(study2),
    subgroup = quote(test),
    threshold = quote(threshold),
    smallest = list("4K" = 0.1, "PCA3" = 0.1, "PHI" = 0.1),
    largest = list("4K" = 25, "PCA3" = 85, "PHI" = 85)
  )
  
  testthat::expect_error(
    do.call(
      fitHoyerRPSubgroup,
      c(args, list(variances = "invalid"))
    ),
    "arg"
  )
  
  args_bad <- args
  args_bad$smallest <- list("4K" = 0.1, "PCA3" = 0.1)
  
  testthat::expect_error(
    do.call(fitHoyerRPSubgroup, args_bad),
    "smallest"
  )
  
  args_bad <- args
  args_bad$eval_threshold <- list(
    "4K" = 100,
    "PCA3" = 35,
    "PHI" = 40
  )
  
  testthat::expect_error(
    do.call(fitHoyerRPSubgroup, args_bad),
    "eval_threshold"
  )
})

# Tests for fitHoyerRPNMA()
# Uses the prostate diagnostic accuracy dataset

testthat::test_that("Hoyer RP NMA fits prostate data", {
  
  testthat::skip_on_cran()
  
  data("prostate", package = "dtametaTMB")
  prostate2 <- subset(prostate, consistent == 1)
  
  fit <- fitHoyerRPNMA(
    data = prostate2,
    TP = TP, FP = FP, FN = FN, TN = TN,
    study = study,
    test = test,
    threshold = threshold,
    smallest = list("4K" = 0.1, "PCA3" = 0.1, "PHI" = 0.1),
    largest = list("4K" = 25, "PCA3" = 85, "PHI" = 85),
    n_internal0 = list("4K" = 1, "PCA3" = 1, "PHI" = 1),
    n_internal1 = list("4K" = 1, "PCA3" = 1, "PHI" = 1)
  )
  
  # Object structure
  testthat::expect_s3_class(fit, "HoyerRPNMAAFT")
  testthat::expect_s3_class(fit, "HoyerAFT")
  testthat::expect_s3_class(fit, "DTAmodel")
  
  testthat::expect_equal(
    fit$tests,
    c("4K", "PCA3", "PHI")
  )
  
  testthat::expect_null(fit$constrain)
  testthat::expect_null(fit$tau_constrain)
  
  # Optimization
  testthat::expect_equal(fit$fit$convergence, 0)
  testthat::expect_true(is.finite(fit$fit$objective))
  
  # 12 distributional + 6 spline + 3 study-level
  # + 2 common arm-level parameters
  testthat::expect_length(fit$fit$par, 23L)
  
  # Parameter estimates
  testthat::expect_true(
    all(is.finite(fit$sdreport2[, "Estimate"]))
  )
  
  # Study-level covariance parameters
  testthat::expect_true(
    all(c("su0", "su1", "rho", "covu0u1") %in%
          rownames(fit$sdreport2))
  )
  
  # Arm-level parameters
  for (p in c("tau0", "tau1")) {
    testthat::expect_true(
      all(paste0(p, "_", fit$tests) %in%
            rownames(fit$sdreport2))
    )
  }
  
  # Spline coefficients
  for (p in c("gamma0", "gamma1")) {
    testthat::expect_true(
      all(paste0(p, "_", fit$tests) %in%
            rownames(fit$sdreport2))
    )
  }
  
  # Knot structure
  testthat::expect_equal(
    unname(lengths(fit$knots$knots0)),
    rep(3L, 3)
  )
  
  testthat::expect_equal(
    unname(lengths(fit$knots$knots1)),
    rep(3L, 3)
  )
  
  # Monotonicity diagnostics
  testthat::expect_equal(nrow(fit$monotone), 3L)
  
  # Sensitivity and specificity
  testthat::expect_equal(
    sort(unique(fit$sensspec$test)),
    c("4K", "PCA3", "PHI")
  )
  
  testthat::expect_true(
    all(fit$sensspec$Sens >= 0 &
          fit$sensspec$Sens <= 1)
  )
  
  testthat::expect_true(
    all(fit$sensspec$Spec >= 0 &
          fit$sensspec$Spec <= 1)
  )
  
  # Likelihood
  testthat::expect_true(is.finite(as.numeric(logLik(fit))))
  testthat::expect_true(is.finite(AIC(fit)))
  testthat::expect_true(is.finite(BIC(fit)))
  
  testthat::expect_equal(
    attr(logLik(fit), "df"),
    length(fit$fit$par)
  )
  
  # Number of study-test arms
  testthat::expect_equal(
    nrow(unique(fit$data[c("study", "test")])),
    38L
  )
})


testthat::test_that("Hoyer RP NMA arm-level variance structures work", {
  
  testthat::skip_on_cran()
  
  data("prostate", package = "dtametaTMB")
  prostate2 <- subset(prostate, consistent == 1)
  
  args <- list(
    data = prostate2,
    TP = quote(TP),
    FP = quote(FP),
    FN = quote(FN),
    TN = quote(TN),
    study = quote(study),
    test = quote(test),
    threshold = quote(threshold),
    smallest = list("4K" = 0.1, "PCA3" = 0.1, "PHI" = 0.1),
    largest = list("4K" = 25, "PCA3" = 85, "PHI" = 85)
  )
  
  fit_common <- do.call(
    fitHoyerRPNMA,
    c(args, list(tau_variances = "common"))
  )
  
  fit_unequal <- suppressWarnings(
    do.call(
      fitHoyerRPNMA,
      c(args, list(tau_variances = "unequal"))
    )
  )
  
  testthat::expect_true(
    is.finite(fit_common$fit$objective)
  )
  
  testthat::expect_true(
    is.finite(fit_unequal$fit$objective)
  )
  
  # Common model: 23 parameters
  testthat::expect_length(fit_common$fit$par, 23L)
  
  # Unequal model: 27 parameters
  testthat::expect_length(fit_unequal$fit$par, 27L)
  
  testthat::expect_equal(
    length(fit_unequal$fit$par) -
      length(fit_common$fit$par),
    4L
  )
  
  # Common tau estimates must be identical
  for (p in c("tau0", "tau1")) {
    
    est <- fit_common$sdreport2[
      paste0(p, "_", fit_common$tests),
      "Estimate"
    ]
    
    testthat::expect_equal(
      as.numeric(est),
      rep(as.numeric(est[1]), 3),
      tolerance = 1e-8
    )
  }
  
  # Unequal tau estimates reported separately
  for (p in c("tau0", "tau1")) {
    
    testthat::expect_true(
      all(paste0(p, "_", fit_unequal$tests) %in%
            rownames(fit_unequal$sdreport2))
    )
  }
})


testthat::test_that("Hoyer RP NMA study-level covariance constraints work", {
  
  testthat::skip_on_cran()
  
  data("prostate", package = "dtametaTMB")
  prostate2 <- subset(prostate, consistent == 1)
  
  args <- list(
    data = prostate2,
    TP = quote(TP),
    FP = quote(FP),
    FN = quote(FN),
    TN = quote(TN),
    study = quote(study),
    test = quote(test),
    threshold = quote(threshold),
    smallest = list("4K" = 0.1, "PCA3" = 0.1, "PHI" = 0.1),
    largest = list("4K" = 25, "PCA3" = 85, "PHI" = 85)
  )
  
  constraints <- c("rho", "su0", "su1", "all")
  
  expected_df <- c(
    rho = 22L,
    su0 = 21L,
    su1 = 21L,
    all = 20L
  )
  
  for (cc in constraints) {
    
    fit <- suppressWarnings(
      do.call(
        fitHoyerRPNMA,
        c(args, list(constrain = cc))
      )
    )
    
    testthat::expect_equal(fit$constrain, cc)
    
    testthat::expect_length(
      fit$fit$par,
      expected_df[[cc]]
    )
    
    testthat::expect_true(
      is.finite(fit$fit$objective)
    )
    
    est <- fit$sdreport2[, "Estimate"]
    
    # All constraints imply zero study-level correlation
    testthat::expect_equal(
      unname(est["rho"]),
      0,
      tolerance = 1e-10
    )
    
    testthat::expect_equal(
      unname(est["covu0u1"]),
      0,
      tolerance = 1e-10
    )
    
    if (cc %in% c("su0", "all")) {
      testthat::expect_lt(
        unname(est["su0"]),
        1e-10
      )
    }
    
    if (cc %in% c("su1", "all")) {
      testthat::expect_lt(
        unname(est["su1"]),
        1e-10
      )
    }
  }
})


testthat::test_that("Hoyer RP NMA tau constraints work", {
  
  testthat::skip_on_cran()
  
  data("prostate", package = "dtametaTMB")
  prostate2 <- subset(prostate, consistent == 1)
  
  args <- list(
    data = prostate2,
    TP = quote(TP),
    FP = quote(FP),
    FN = quote(FN),
    TN = quote(TN),
    study = quote(study),
    test = quote(test),
    threshold = quote(threshold),
    smallest = list("4K" = 0.1, "PCA3" = 0.1, "PHI" = 0.1),
    largest = list("4K" = 25, "PCA3" = 85, "PHI" = 85)
  )
  
  cases <- list(
    tau0 = "tau0",
    tau1 = "tau1",
    both = c("tau0", "tau1")
  )
  
  expected_df <- c(
    tau0 = 22L,
    tau1 = 22L,
    both = 21L
  )
  
  for (cc in names(cases)) {
    
    fit <- suppressWarnings(
      do.call(
        fitHoyerRPNMA,
        c(args, list(
          tau_constrain = cases[[cc]],
          tau_variances = "common"
        ))
      )
    )
    
    testthat::expect_equal(
      fit$tau_constrain,
      cases[[cc]]
    )
    
    testthat::expect_length(
      fit$fit$par,
      expected_df[[cc]]
    )
    
    testthat::expect_true(
      is.finite(fit$fit$objective)
    )
    
    for (p in cases[[cc]]) {
      
      est <- fit$sdreport2[
        paste0(p, "_", fit$tests),
        "Estimate"
      ]
      
      testthat::expect_true(
        all(est < 1e-10)
      )
    }
  }
})


testthat::test_that("Hoyer RP NMA supports different knot counts", {
  
  testthat::skip_on_cran()
  
  data("prostate", package = "dtametaTMB")
  prostate2 <- subset(prostate, consistent == 1)
  
  nk0 <- list("4K" = 0, "PCA3" = 1, "PHI" = 1)
  nk1 <- list("4K" = 1, "PCA3" = 0, "PHI" = 2)
  
  fit <- suppressWarnings(
    fitHoyerRPNMA(
      data = prostate2,
      TP = TP, FP = FP, FN = FN, TN = TN,
      study = study,
      test = test,
      threshold = threshold,
      smallest = list("4K" = 0.1, "PCA3" = 0.1, "PHI" = 0.1),
      largest = list("4K" = 25, "PCA3" = 85, "PHI" = 85),
      n_internal0 = nk0,
      n_internal1 = nk1
    )
  )
  
  testthat::expect_equal(
    unname(lengths(fit$knots$knots0)),
    c(2L, 3L, 3L)
  )
  
  testthat::expect_equal(
    unname(lengths(fit$knots$knots1)),
    c(3L, 2L, 4L)
  )
  
  testthat::expect_equal(
    sum(grepl("^gamma0_", rownames(fit$sdreport2))),
    2L
  )
  
  testthat::expect_equal(
    sum(grepl("^gamma1_", rownames(fit$sdreport2))),
    3L
  )
  
  # 12 distributional + 5 spline + 5 covariance parameters
  testthat::expect_length(fit$fit$par, 22L)
  
  testthat::expect_true(is.finite(fit$fit$objective))
  testthat::expect_equal(nrow(fit$monotone), 3L)
})


testthat::test_that("Hoyer RP NMA evaluation thresholds work", {
  
  testthat::skip_on_cran()
  
  data("prostate", package = "dtametaTMB")
  prostate2 <- subset(prostate, consistent == 1)
  
  eval_threshold <- list(
    "4K" = c(5, 10, 15),
    "PCA3" = c(25, 35),
    "PHI" = c(25, 35, 45, 55)
  )
  
  fit <- fitHoyerRPNMA(
    data = prostate2,
    TP = TP, FP = FP, FN = FN, TN = TN,
    study = study,
    test = test,
    threshold = threshold,
    smallest = list("4K" = 0.1, "PCA3" = 0.1, "PHI" = 0.1),
    largest = list("4K" = 25, "PCA3" = 85, "PHI" = 85),
    eval_threshold = eval_threshold
  )
  
  testthat::expect_equal(nrow(fit$sensspec), 9L)
  
  for (g in names(eval_threshold)) {
    
    ss <- subset(fit$sensspec, test == g)
    
    testthat::expect_equal(
      ss$threshold,
      eval_threshold[[g]]
    )
    
    testthat::expect_true(
      all(ss$Sens >= 0 & ss$Sens <= 1)
    )
    
    testthat::expect_true(
      all(ss$Spec >= 0 & ss$Spec <= 1)
    )
  }
})


testthat::test_that("Hoyer RP NMA validates arguments", {
  
  testthat::skip_on_cran()
  
  data("prostate", package = "dtametaTMB")
  prostate2 <- subset(prostate, consistent == 1)
  
  args <- list(
    data = prostate2,
    TP = quote(TP),
    FP = quote(FP),
    FN = quote(FN),
    TN = quote(TN),
    study = quote(study),
    test = quote(test),
    threshold = quote(threshold),
    smallest = list("4K" = 0.1, "PCA3" = 0.1, "PHI" = 0.1),
    largest = list("4K" = 25, "PCA3" = 85, "PHI" = 85)
  )
  
  testthat::expect_error(
    do.call(
      fitHoyerRPNMA,
      c(args, list(tau_variances = "invalid"))
    ),
    "arg"
  )
  
  testthat::expect_error(
    do.call(
      fitHoyerRPNMA,
      c(args, list(constrain = "invalid"))
    ),
    "constrain"
  )
  
  testthat::expect_error(
    do.call(
      fitHoyerRPNMA,
      c(args, list(tau_constrain = "invalid"))
    ),
    "arm-level variance"
  )
  
  args_bad <- args
  args_bad$smallest <- list("4K" = 0.1, "PCA3" = 0.1)
  
  testthat::expect_error(
    do.call(fitHoyerRPNMA, args_bad),
    "smallest"
  )
  
  args_bad <- args
  args_bad$eval_threshold <- list(
    "4K" = 100,
    "PCA3" = 35,
    "PHI" = 40
  )
  
  testthat::expect_error(
    do.call(fitHoyerRPNMA, args_bad),
    "eval_threshold"
  )
})