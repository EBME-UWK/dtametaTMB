testthat::test_that("Hoyer subgroup model fits prostate data", {
  
  testthat::skip_on_cran()
  
  data("prostate", package = "dtametaTMB")
  
  prostate2 <- subset(prostate, consistent == 1)
  prostate2$study2 <- paste0(prostate2$study, "_", prostate2$test)
  
  smallest <- list("4K" = 0.1, "PCA3" = 0.1, "PHI" = 0.1)
  largest <- list("4K" = 25, "PCA3" = 85, "PHI" = 85)
  
  fit <- fitHoyerSubgroup(
    data = prostate2,
    TP = TP, FP = FP, FN = FN, TN = TN,
    study = study2,
    subgroup = test,
    threshold = threshold,
    smallest = smallest,
    largest = largest,
    dist = "loglogistic",
    variances = "common"
  )
  
  # Object structure
  testthat::expect_s3_class(fit, "HoyerSubgroupAFT")
  testthat::expect_s3_class(fit, "HoyerAFT")
  testthat::expect_s3_class(fit, "DTAmodel")
  
  testthat::expect_equal(
    fit$subgroups,
    c("4K", "PCA3", "PHI")
  )
  
  testthat::expect_equal(fit$variances, "common")
  testthat::expect_null(fit$roc_constrain)
  testthat::expect_equal(fit$distcode, 3)
  
  # Optimization
  testthat::expect_equal(fit$fit$convergence, 0)
  testthat::expect_true(is.finite(fit$fit$objective))
  
  # Parameter estimates
  testthat::expect_true(
    all(is.finite(fit$sdreport2[, "Estimate"]))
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


testthat::test_that("Hoyer subgroup covariance constraints work", {
  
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
  
  # Common covariance matrix
  fit_common <- do.call(
    fitHoyerSubgroup,
    c(args, list(variances = "common"))
  )
  
  # Unequal covariance matrices
  fit_unequal <- do.call(
    fitHoyerSubgroup,
    c(args, list(variances = "unequal"))
  )
  
  testthat::expect_equal(fit_common$fit$convergence, 0)
  testthat::expect_equal(fit_unequal$fit$convergence, 0)
  
  testthat::expect_equal(fit_common$variances, "common")
  testthat::expect_equal(fit_unequal$variances, "unequal")
  
  # Unequal model has six additional covariance parameters
  # (three per subgroup versus three shared parameters)
  testthat::expect_equal(
    length(fit_unequal$fit$par) -
      length(fit_common$fit$par),
    6L
  )
  
  # Common covariance estimates must be identical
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
  
  # The less constrained model should not have a worse
  # maximized likelihood, allowing numerical tolerance
  testthat::expect_lte(
    fit_unequal$fit$objective,
    fit_common$fit$objective + 0.1
  )
})


testthat::test_that("Hoyer subgroup ROC constraints work", {
  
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
    variances = "common"
  )
  
  fit_free <- do.call(
    fitHoyerSubgroup,
    c(args, list(roc_constrain = NULL))
  )
  
  fit_roc <- do.call(
    fitHoyerSubgroup,
    c(args, list(roc_constrain = "roc"))
  )
  
  fit_all <- do.call(
    fitHoyerSubgroup,
    c(args, list(roc_constrain = "all"))
  )
  
  # Optimization
  testthat::expect_equal(fit_free$fit$convergence, 0)
  testthat::expect_equal(fit_roc$fit$convergence, 0)
  testthat::expect_equal(fit_all$fit$convergence, 0)
  
  # Stored constraints
  testthat::expect_null(fit_free$roc_constrain)
  testthat::expect_equal(fit_roc$roc_constrain, "roc")
  testthat::expect_equal(fit_all$roc_constrain, "all")
  
  # Parameter counts
  # "roc" removes 2 parameters per additional subgroup
  testthat::expect_equal(
    length(fit_free$fit$par) -
      length(fit_roc$fit$par),
    4L
  )
  
  # "all" removes 4 parameters per additional subgroup
  testthat::expect_equal(
    length(fit_free$fit$par) -
      length(fit_all$fit$par),
    8L
  )
  
  # Common ROC parameters
  for (p in c("log_ratio", "delta")) {
    
    est <- fit_roc$sdreport2[
      paste0(p, "_", fit_roc$subgroups),
      "Estimate"
    ]
    
    testthat::expect_equal(
      as.numeric(est),
      rep(as.numeric(est[1]), 3),
      tolerance = 1e-8
    )
  }
  
  # All distributional parameters common
  for (p in c("beta0", "beta1", "lambda0", "lambda1")) {
    
    est <- fit_all$sdreport2[
      paste0(p, "_", fit_all$subgroups),
      "Estimate"
    ]
    
    testthat::expect_equal(
      as.numeric(est),
      rep(as.numeric(est[1]), 3),
      tolerance = 1e-8
    )
  }
})


testthat::test_that("Hoyer subgroup evaluation thresholds work", {
  
  testthat::skip_on_cran()
  
  data("prostate", package = "dtametaTMB")
  
  prostate2 <- subset(prostate, consistent == 1)
  prostate2$study2 <- paste0(prostate2$study, "_", prostate2$test)
  
  eval_threshold <- list(
    "4K" = c(5, 10, 15),
    "PCA3" = c(25, 35),
    "PHI" = c(25, 35, 45, 55)
  )
  
  fit <- fitHoyerSubgroup(
    data = prostate2,
    TP = TP, FP = FP, FN = FN, TN = TN,
    study = study2,
    subgroup = test,
    threshold = threshold,
    smallest = list("4K" = 0.1, "PCA3" = 0.1, "PHI" = 0.1),
    largest = list("4K" = 25, "PCA3" = 85, "PHI" = 85),
    eval_threshold = eval_threshold
  )
  
  # Correct number of evaluation thresholds
  testthat::expect_equal(nrow(fit$sensspec), 9L)
  
  for (g in names(eval_threshold)) {
    
    ss <- subset(fit$sensspec, subgroup == g)
    
    testthat::expect_equal(
      ss$threshold,
      eval_threshold[[g]]
    )
    
    # Confidence intervals
    testthat::expect_true(
      all(ss$SensCI_Lower <= ss$Sens &
            ss$Sens <= ss$SensCI_Upper)
    )
    
    testthat::expect_true(
      all(ss$SpecCI_Lower <= ss$Spec &
            ss$Spec <= ss$SpecCI_Upper)
    )
  }
})


testthat::test_that("Hoyer subgroup validates arguments", {
  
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
  
  # Invalid covariance structure
  testthat::expect_error(
    do.call(
      fitHoyerSubgroup,
      c(args, list(variances = "invalid"))
    ),
    "arg"
  )
  
  # Invalid ROC constraint
  testthat::expect_error(
    do.call(
      fitHoyerSubgroup,
      c(args, list(roc_constrain = "invalid"))
    ),
    "roc_constrain"
  )
  
  # Missing subgroup bound
  args_bad <- args
  args_bad$smallest <- list("4K" = 0.1, "PCA3" = 0.1)
  
  testthat::expect_error(
    do.call(fitHoyerSubgroup, args_bad),
    "smallest"
  )
  
  # Invalid evaluation threshold
  args_bad <- args
  args_bad$eval_threshold <- list(
    "4K" = 100,
    "PCA3" = 35,
    "PHI" = 40
  )
  
  testthat::expect_error(
    do.call(fitHoyerSubgroup, args_bad),
    "eval_threshold"
  )
})


testthat::test_that("Hoyer NMA fits prostate data", {
  
  testthat::skip_on_cran()
  
  data("prostate", package = "dtametaTMB")
  prostate2 <- subset(prostate, consistent == 1)
  
  fit <- fitHoyerNMA(
    data = prostate2,
    TP = TP, FP = FP, FN = FN, TN = TN,
    study = study,
    test = test,
    threshold = threshold,
    smallest = list("4K" = 0.1, "PCA3" = 0.1, "PHI" = 0.1),
    largest = list("4K" = 25, "PCA3" = 85, "PHI" = 85),
    dist = "loglogistic"
  )
  
  # Object structure
  testthat::expect_s3_class(fit, "HoyerNMAAFT")
  testthat::expect_s3_class(fit, "HoyerAFT")
  testthat::expect_s3_class(fit, "DTAmodel")
  
  testthat::expect_equal(
    fit$tests,
    c("4K", "PCA3", "PHI")
  )
  
  testthat::expect_equal(fit$distcode, 3)
  testthat::expect_null(fit$constrain)
  testthat::expect_null(fit$roc_constrain)
  testthat::expect_null(fit$tau_constrain)
  
  # Optimization
  testthat::expect_equal(fit$fit$convergence, 0)
  testthat::expect_true(is.finite(fit$fit$objective))
  
  # Expected parameter count: 4K + 3 + 2 = 17
  testthat::expect_length(fit$fit$par, 17L)
  
  # Parameter estimates
  testthat::expect_true(
    all(is.finite(fit$sdreport2[, "Estimate"]))
  )
  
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


testthat::test_that("Hoyer NMA arm-level variance structures work", {
  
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
    fitHoyerNMA,
    c(args, list(tau_variances = "common"))
  )
  
  fit_unequal <- do.call(
    fitHoyerNMA,
    c(args, list(tau_variances = "unequal"))
  )
  
  testthat::expect_true(
    is.finite(fit_common$fit$objective)
  )
  
  testthat::expect_true(
    is.finite(fit_unequal$fit$objective)
  )
  
  # Common model: 17 parameters
  testthat::expect_length(fit_common$fit$par, 17L)
  
  # Unequal model: 4K + 3 + 2K = 21 parameters
  testthat::expect_length(fit_unequal$fit$par, 21L)
  
  # Four additional parameters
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
  
  # Unequal tau estimates must be reported separately
  for (p in c("tau0", "tau1")) {
    
    testthat::expect_true(
      all(
        paste0(p, "_", fit_unequal$tests) %in%
          rownames(fit_unequal$sdreport2)
      )
    )
  }
  
  # All standard deviations must be positive
  tau_rows <- grep(
    "^tau[01]_",
    rownames(fit_unequal$sdreport2)
  )
  
  testthat::expect_true(
    all(fit_unequal$sdreport2[tau_rows, "Estimate"] > 0)
  )
})


testthat::test_that("Hoyer NMA ROC constraints work", {
  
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
  
  fit_free <- do.call(
    fitHoyerNMA,
    c(args, list(roc_constrain = NULL))
  )
  
  fit_roc <- do.call(
    fitHoyerNMA,
    c(args, list(roc_constrain = "roc"))
  )
  
  fit_all <- do.call(
    fitHoyerNMA,
    c(args, list(roc_constrain = "all"))
  )
  
  # Stored constraints
  testthat::expect_null(fit_free$roc_constrain)
  testthat::expect_equal(fit_roc$roc_constrain, "roc")
  testthat::expect_equal(fit_all$roc_constrain, "all")
  
  # Parameter counts
  testthat::expect_length(fit_free$fit$par, 17L)
  testthat::expect_length(fit_roc$fit$par, 13L)
  testthat::expect_length(fit_all$fit$par, 9L)
  
  # Common ROC parameters
  for (p in c("log_ratio", "delta")) {
    
    est <- fit_roc$sdreport2[
      paste0(p, "_", fit_roc$tests),
      "Estimate"
    ]
    
    testthat::expect_equal(
      as.numeric(est),
      rep(as.numeric(est[1]), 3),
      tolerance = 1e-8
    )
  }
  
  # All distributional parameters common
  for (p in c("beta0", "beta1", "lambda0", "lambda1")) {
    
    est <- fit_all$sdreport2[
      paste0(p, "_", fit_all$tests),
      "Estimate"
    ]
    
    testthat::expect_equal(
      as.numeric(est),
      rep(as.numeric(est[1]), 3),
      tolerance = 1e-8
    )
  }
})


testthat::test_that("Hoyer NMA study-level covariance constraints work", {
  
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
    rho = 16L,
    su0 = 15L,
    su1 = 15L,
    all = 14L
  )
  
  for (cc in constraints) {
    
    fit <- do.call(
      fitHoyerNMA,
      c(args, list(constrain = cc))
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


testthat::test_that("Hoyer NMA tau constraints work", {
  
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
    tau0 = 16L,
    tau1 = 16L,
    both = 15L
  )
  
  for (cc in names(cases)) {
    
    fit <- do.call(
      fitHoyerNMA,
      c(args, list(
        tau_constrain = cases[[cc]],
        tau_variances = "common"
      ))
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


testthat::test_that("Hoyer NMA evaluation thresholds work", {
  
  testthat::skip_on_cran()
  
  data("prostate", package = "dtametaTMB")
  prostate2 <- subset(prostate, consistent == 1)
  
  eval_threshold <- list(
    "4K" = c(5, 10, 15),
    "PCA3" = c(25, 35),
    "PHI" = c(25, 35, 45, 55)
  )
  
  fit <- fitHoyerNMA(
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
    
    # Confidence intervals, when estimable
    if (all(is.finite(
      as.matrix(ss[, c(
        "SensCI_Lower", "SensCI_Upper",
        "SpecCI_Lower", "SpecCI_Upper"
      )])
    ))) {
      
      testthat::expect_true(
        all(ss$SensCI_Lower <= ss$Sens &
              ss$Sens <= ss$SensCI_Upper)
      )
      
      testthat::expect_true(
        all(ss$SpecCI_Lower <= ss$Spec &
              ss$Spec <= ss$SpecCI_Upper)
      )
    }
  }
})


testthat::test_that("Hoyer NMA validates arguments", {
  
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
  
  # Invalid tau variance structure
  testthat::expect_error(
    do.call(
      fitHoyerNMA,
      c(args, list(tau_variances = "invalid"))
    ),
    "arg"
  )
  
  # Invalid ROC constraint
  testthat::expect_error(
    do.call(
      fitHoyerNMA,
      c(args, list(roc_constrain = "invalid"))
    ),
    "roc_constrain"
  )
  
  # Invalid study-level covariance constraint
  testthat::expect_error(
    do.call(
      fitHoyerNMA,
      c(args, list(constrain = "invalid"))
    ),
    "constrain"
  )
  
  # Invalid arm-level variance constraint
  testthat::expect_error(
    do.call(
      fitHoyerNMA,
      c(args, list(tau_constrain = "invalid"))
    ),
    "arm-level variance"
  )
  
  # Missing test bound
  args_bad <- args
  args_bad$smallest <- list(
    "4K" = 0.1,
    "PCA3" = 0.1
  )
  
  testthat::expect_error(
    do.call(fitHoyerNMA, args_bad),
    "smallest"
  )
  
  # Invalid evaluation threshold
  args_bad <- args
  args_bad$eval_threshold <- list(
    "4K" = 100,
    "PCA3" = 35,
    "PHI" = 40
  )
  
  testthat::expect_error(
    do.call(fitHoyerNMA, args_bad),
    "eval_threshold"
  )
})



