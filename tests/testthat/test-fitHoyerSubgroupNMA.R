skip_on_cran()

.hoyer_env <- new.env(parent = emptyenv())
utils::data("prostate", package = "dtametaTMB", envir = .hoyer_env)
.hoyer_raw <- .hoyer_env$prostate
.hoyer_data <- subset(.hoyer_raw, consistent == 1)
.hoyer_data$threshold <- as.numeric(as.character(.hoyer_data$threshold))
.hoyer_data$study2 <- paste(.hoyer_data$study, .hoyer_data$test, sep = "_")
.hoyer_data$test <- factor(.hoyer_data$test, levels = c("4K", "PCA3", "PHI"))
.hoyer_levels <- levels(.hoyer_data$test)
.hoyer_small <- list("4K" = 0.1, "PCA3" = 0.1, "PHI" = 0.1)
.hoyer_large <- list("4K" = 25, "PCA3" = 85, "PHI" = 85)
.hoyer_eval <- list("4K" = c(7.5, 10), "PCA3" = 35, "PHI" = c(30, 35))

.fit_hoyer_sub <- function(dat = .hoyer_data, ...) {
  fitHoyerSubgroup(data = dat, TP = TP, FP = FP, FN = FN, TN = TN,
                   study = study2, subgroup = test, threshold = threshold,
                   smallest = .hoyer_small, largest = .hoyer_large, ...)
}
.fit_hoyer_nma <- function(dat = .hoyer_data, ...) {
  fitHoyerNMA(data = dat, TP = TP, FP = FP, FN = FN, TN = TN,
              study = study, test = test, threshold = threshold,
              smallest = .hoyer_small, largest = .hoyer_large, ...)
}
.hoyer_cache <- new.env(parent = emptyenv())
.get_hoyer <- function(key, model = c("sub", "nma"), ...) {
  if (!exists(key, envir = .hoyer_cache, inherits = FALSE)) {
    model <- match.arg(model)
    value <- if (model == "sub") .fit_hoyer_sub(...) else .fit_hoyer_nma(...)
    assign(key, value, envir = .hoyer_cache)
  }
  get(key, envir = .hoyer_cache, inherits = FALSE)
}
.hoyer_est <- function(fit, prefix) {
  unname(fit$sdreport2[paste0(prefix, "_", .hoyer_levels), "Estimate"])
}
.hoyer_pdf <- function(expr) {
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit({ grDevices::dev.off(); unlink(file) }, add = TRUE)
  force(expr)
}

# Data integrity ----------------------------------------------------------
test_that("prostate subset has consistent cumulative counts and a connected network", {
  skip_on_cran()
  expect_true(nrow(.hoyer_data) > 50L)
  expect_equal(length(unique(.hoyer_data$test)), 3L)
  expect_true(all(is.finite(.hoyer_data$threshold) & .hoyer_data$threshold > 0))
  expect_false(anyDuplicated(.hoyer_data[c("study", "test", "threshold")]) > 0)
  d <- transform(.hoyer_data, D = TP + FN, H = FP + TN)
  counts <- aggregate(cbind(D, H) ~ study2, d, function(x) length(unique(x)))
  expect_true(all(counts$D == 1L & counts$H == 1L))
  expect_true(any(tapply(as.character(d$test), d$study,
                         function(x) length(unique(x))) > 1L))
})

# Input validation --------------------------------------------------------
test_that("Hoyer wrappers validate evaluation lists and bounds", {
  skip_on_cran()
  expect_error(.fit_hoyer_sub(eval_threshold = list("4K" = 10)),
               "named list matching")
  expect_error(.fit_hoyer_nma(eval_threshold = list("4K" = 10)),
               "named list matching")
  bad_eval <- .hoyer_eval
  bad_eval$PHI <- -1
  expect_error(.fit_hoyer_sub(eval_threshold = bad_eval), "positive finite")
  expect_error(.fit_hoyer_nma(eval_threshold = bad_eval), "positive finite")
  bad_eval$PHI <- 100
  expect_error(.fit_hoyer_sub(eval_threshold = bad_eval), "outside the bounds")
  expect_error(.fit_hoyer_nma(eval_threshold = bad_eval), "outside the bounds")
})

test_that("Hoyer models reject invalid fixed-effect constraints", {
  skip_on_cran()
  expect_error(.fit_hoyer_sub(constrain = "invalid"), "constrain")
  expect_error(.fit_hoyer_nma(constrain = "invalid"), "constrain")
  expect_error(.fit_hoyer_nma(tau_constrain = "invalid"), "Unknown arm-level")
})

test_that("Hoyer preprocessing rejects inconsistent denominators", {
  skip_on_cran()
  bad <- .hoyer_data
  # Choose an arm with at least two thresholds.
  id <- which(duplicated(bad$study2))[1L]
  bad$FN[id] <- bad$FN[id] + 1L
  expect_error(.fit_hoyer_sub(bad), "Inconsistent diseased counts")
  expect_error(.fit_hoyer_nma(bad), "Inconsistent diseased counts")
})

# Unrestricted models -----------------------------------------------------
test_that("Hoyer subgroup common and unequal fits return coherent objects", {
  skip_on_cran()
  common <- .get_hoyer("sub_common", "sub", variances = "common")
  unequal <- .get_hoyer("sub_unequal", "sub", variances = "unequal")
  for (fit in list(common, unequal)) {
    expect_s3_class(fit, "HoyerSubgroupAFT")
    expect_s3_class(fit, "DTAmodel")
    expect_equal(fit$subgroups, .hoyer_levels)
    expect_equal(fit$fit$convergence, 0L)
    expect_true(isTRUE(fit$sdreport$pdHess))
    expect_true(all(is.finite(fit$sdreport2[, "Estimate"])))
    expect_true(all(c("data", "restructured", "fit", "sdreport",
                      "sdreport2", "sensspec", "subgroups", "constrain", "variances") %in% names(fit)))
  }
  expect_equal(attr(logLik(common), "df"), 15L)
  expect_equal(attr(logLik(unequal), "df"), 21L)
  expect_gte(as.numeric(logLik(unequal)), as.numeric(logLik(common)) - 0.1)
  expect_equal(.hoyer_est(common, "su0"), rep(.hoyer_est(common, "su0")[1], 3), tolerance = 1e-8)
  expect_equal(.hoyer_est(common, "rho"), rep(.hoyer_est(common, "rho")[1], 3), tolerance = 1e-8)
})

test_that("Hoyer NMA unrestricted fit has correct hierarchy and parameter count", {
  skip_on_cran()
  fit <- .get_hoyer("nma_none", "nma")
  expect_s3_class(fit, "HoyerNMAAFT")
  expect_s3_class(fit, "DTAmodel")
  expect_equal(fit$tests, .hoyer_levels)
  expect_equal(fit$fit$convergence, 0L)
  expect_true(isTRUE(fit$sdreport$pdHess))
  expect_equal(attr(logLik(fit), "df"), 17L)
  expect_equal(attr(logLik(fit), "nobs"),
               nrow(unique(fit$data[c("study", "test")])))
  expect_true(all(c("su0", "su1", "rho", "tau0", "tau1", "covu0u1") %in%
                    rownames(fit$sdreport2)))
  b <- fit$sdreport2
  expect_equal(unname(b["covu0u1", "Estimate"]),
               unname(prod(b[c("su0", "su1", "rho"), "Estimate"])), tolerance = 1e-6)
})

test_that("Hoyer evaluation thresholds and confidence intervals are coherent", {
  skip_on_cran()
  for (fit in list(.get_hoyer("sub_eval", "sub", eval_threshold = .hoyer_eval),
                   .get_hoyer("nma_eval", "nma", eval_threshold = .hoyer_eval))) {
    ss <- fit$sensspec
    expect_equal(nrow(ss), sum(lengths(.hoyer_eval)))
    expect_true(all(c("threshold", "Sens", "Spec", "SensCI_Lower",
                      "SensCI_Upper", "SpecCI_Lower", "SpecCI_Upper") %in% names(ss)))
    for (v in c("Sens", "Spec")) {
      expect_true(all(is.finite(ss[[v]]) & ss[[v]] >= 0 & ss[[v]] <= 1))
      expect_true(all(ss[[paste0(v, "CI_Lower")]] <= ss[[v]]))
      expect_true(all(ss[[v]] <= ss[[paste0(v, "CI_Upper")]]))
    }
  }
})

# ROC mapping -------------------------------------------------------------
test_that("ROC parameter reports reconstruct the original distributional parameters", {
  skip_on_cran()
  for (fit in list(.get_hoyer("sub_common", "sub"),
                   .get_hoyer("nma_none", "nma"))) {
    expect_equal(.hoyer_est(fit, "log_ratio"),
                 log(.hoyer_est(fit, "lambda0") / .hoyer_est(fit, "lambda1")),
                 tolerance = 1e-7)
    expect_equal(.hoyer_est(fit, "delta"),
                 (.hoyer_est(fit, "beta1") - .hoyer_est(fit, "beta0")) /
                   .hoyer_est(fit, "lambda1"), tolerance = 1e-7)
  }
})

test_that("subgroup ROC and all constraints map the intended parameters", {
  skip_on_cran()
  roc <- .get_hoyer("sub_roc", "sub", constrain = "roc")
  all <- .get_hoyer("sub_all", "sub", constrain = "all")
  expect_equal(attr(logLik(roc), "df"), 11L)
  expect_equal(attr(logLik(all), "df"), 7L)
  for (p in c("log_ratio", "delta")) {
    expect_equal(.hoyer_est(roc, p), rep(.hoyer_est(roc, p)[1], 3), tolerance = 1e-8)
  }
  for (p in c("beta0", "beta1", "lambda0", "lambda1")) {
    expect_equal(.hoyer_est(all, p), rep(.hoyer_est(all, p)[1], 3), tolerance = 1e-8)
  }
  expect_gte(as.numeric(logLik(.get_hoyer("sub_common", "sub"))),
             as.numeric(logLik(roc)) - 0.1)
  expect_gte(as.numeric(logLik(roc)), as.numeric(logLik(all)) - 0.1)
})

test_that("NMA ROC and all constraints map the intended parameters", {
  skip_on_cran()
  roc <- .get_hoyer("nma_roc", "nma", constrain = "roc")
  all <- .get_hoyer("nma_all", "nma", constrain = "all")
  expect_equal(attr(logLik(roc), "df"), 13L)
  expect_equal(attr(logLik(all), "df"), 9L)
  for (p in c("log_ratio", "delta")) {
    expect_equal(.hoyer_est(roc, p), rep(.hoyer_est(roc, p)[1], 3), tolerance = 1e-8)
  }
  for (p in c("beta0", "beta1", "lambda0", "lambda1")) {
    expect_equal(.hoyer_est(all, p), rep(.hoyer_est(all, p)[1], 3), tolerance = 1e-8)
  }
  expect_gte(as.numeric(logLik(.get_hoyer("nma_none", "nma"))),
             as.numeric(logLik(roc)) - 0.1)
  expect_gte(as.numeric(logLik(roc)), as.numeric(logLik(all)) - 0.1)
  comparison <- stats::anova(roc, .get_hoyer("nma_none", "nma"))
  expect_s3_class(comparison, "anova")
  expect_equal(comparison$Df.diff[2L], 4L)
  expect_true(is.finite(comparison$Chisq[2L]))
})

# tau_constrain -----------------------------------------------------------
test_that("NMA tau constraints remove the expected fixed parameter counts", {
  skip_on_cran()
  for (entry in list(list(c("tau0"), 16L), list(c("tau1"), 16L),
                     list(c("tau0", "tau1"), 15L))) {
    fit <- .get_hoyer(paste0("nma_tau_", paste(entry[[1]], collapse = "_")),
                      "nma", tau_constrain = entry[[1]])
    expect_equal(attr(logLik(fit), "df"), entry[[2]])
    expect_equal(sort(fit$tau_constrain), sort(entry[[1]]))
    for (p in entry[[1]]) {
      expect_lt(abs(fit$sdreport2[p, "Estimate"]), 1e-12)
    }
  }
})

# S3 and plotting ---------------------------------------------------------
test_that("Hoyer S3 summaries and likelihoods are consistent", {
  skip_on_cran()
  for (fit in list(.get_hoyer("sub_common", "sub"),
                   .get_hoyer("nma_none", "nma"))) {
    ll <- stats::logLik(fit)
    expect_s3_class(ll, "logLik")
    expect_equal(as.numeric(ll), -fit$fit$objective, tolerance = 1e-8)
    expect_equal(attr(ll, "df"), length(fit$fit$par))
    expect_true(is.finite(stats::AIC(fit)))
    expect_true(is.finite(stats::BIC(fit)))
    expect_equal(summary(fit)$sensspec, fit$sensspec)
    expect_no_error(print(fit))
    expect_no_error(print(summary(fit)))
  }
})

test_that("Hoyer subgroup and network graphics render", {
  skip_on_cran()
  for (fit in list(.get_hoyer("sub_common", "sub"),
                   .get_hoyer("nma_none", "nma"))) {
    expect_no_error(.hoyer_pdf(plot(fit, legend = FALSE)))
    expect_error(plot(fit, conflevel = 1), "conflevel")
    expect_error(forest(fit, conflevel = 1), "conflevel")
  }
})