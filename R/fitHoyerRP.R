#' Fit a Threshold-Based Bivariate Royston-Parmar Model (Hoyer)
#'
#' Fits a flexible bivariate Royston-Parmar proportional-odds model
#' for diagnostic test accuracy (DTA) meta-analysis using
#' interval-censored likelihoods and Template Model Builder (TMB).
#'
#' @description
#' This high-level wrapper performs the complete model-fitting workflow:
#' \enumerate{
#' \item Restructuring cumulative threshold-based data into intervals.
#' \item Estimation of initial parameter values from a log-logistic model.
#' \item Estimation of the Royston-Parmar model using TMB.
#' }
#'
#' The model extends the threshold-based bivariate time-to-event
#' framework of Hoyer et al. (2018) by representing the logit-CDF
#' using restricted cubic splines.
#'
#' Study-specific heterogeneity is represented by correlated Gaussian
#' random intercepts on the logit-CDF scale.
#'
#' @param data A data.frame containing study-level diagnostic accuracy data.
#' @param TP True positives (column name).
#' @param FP False positives (column name).
#' @param FN False negatives (column name).
#' @param TN True negatives (column name).
#' @param study Study identifier (column name).
#'
#' @param threshold Observed diagnostic threshold (column name).
#' Thresholds must be positive. Multiple thresholds within each
#' study must represent cumulative diagnostic accuracy counts.
#'
#' @param smallest Positive lower bound used when restructuring
#' threshold-based data. Must be smaller than the minimum observed threshold.
#'
#' @param largest Positive upper bound used when restructuring
#' threshold-based data. Must exceed the maximum observed threshold.
#'
#' @param testdirection Direction of the diagnostic test.
#' Use \code{"greater"} when larger test values indicate disease
#' and \code{"less"} when smaller test values indicate disease.
#' Defaults to \code{"greater"}.
#'
#' @param eval_threshold Optional positive numeric value or vector
#' specifying thresholds at which sensitivity and specificity are
#' estimated. If \code{NULL}, the median observed threshold is used.
#'
#' @param conflevel Confidence level for confidence intervals of
#' sensitivity and specificity. Defaults to \code{0.95}.
#'
#' @param n_internal0 Number of interior spline knots for the
#' non-diseased distribution. Defaults to \code{1}.
#' Supported values are integers from 0 to 5.
#'
#' @param n_internal1 Number of interior spline knots for the
#' diseased distribution. Defaults to \code{1}.
#' Supported values are integers from 0 to 5.
#'
#' @param knots0 Optional numeric vector of spline knots for the
#' non-diseased distribution, specified on the log-threshold scale.
#' Must contain strictly increasing values, including boundary knots.
#' If \code{NULL}, knots are generated automatically.
#'
#' @param knots1 Optional numeric vector of spline knots for the
#' diseased distribution, specified on the log-threshold scale.
#' Must contain strictly increasing values, including boundary knots.
#' If \code{NULL}, knots are generated automatically.
#'
#' @param mono_pen Non-negative penalty strength used to discourage
#' violations of monotonicity in the fitted cumulative distribution
#' functions. Defaults to \code{100}.
#' Setting \code{mono_pen = 0} disables the penalty.
#' The penalty does not guarantee global monotonicity.
#'
#' @param verbose Logical. Whether TMB optimization output should
#' be printed. Defaults to \code{FALSE}.
#' 
#' @param control A list of control parameters passed to
#' \code{\link[stats]{nlminb}}. Defaults to \code{list()},
#' which uses the optimizer's default settings.
#'
#' @return
#' An object of class \code{"HoyerRPAFT"}, inheriting from
#' \code{"HoyerAFT"} and \code{"DTAmodel"}, containing:
#' \describe{
#' \item{data}{Processed original diagnostic accuracy data.}
#' \item{restructured}{Interval-formatted data used for estimation.}
#' \item{fit}{Optimization results from \code{nlminb}.}
#' \item{sdreport}{TMB standard-error and reporting object.}
#' \item{sdreport2}{Reported parameter estimates and standard errors.}
#' \item{sensspec}{Estimated sensitivities and specificities with
#' confidence intervals at the evaluation thresholds.}
#' \item{knots}{Spline knot vectors for the non-diseased and diseased
#' distributions.}
#' \item{monotone}{Global monotonicity diagnostics for both fitted
#' distributions.}
#' }
#'
#' @details
#' The model specifies the cumulative distribution function as
#'
#' \deqn{
#' \operatorname{logit}\{F_j(t \mid u_{ij})\}
#' =
#' \alpha_j + \delta_j \log(t)
#' + \sum_m \gamma_{jm} B_{jm}(\log t)
#' + u_{ij},
#' }
#'
#' where \eqn{j = 0,1} denotes the non-diseased and diseased
#' distributions, respectively.
#'
#' The functions \eqn{B_{jm}} are restricted cubic spline basis
#' functions, and \eqn{\delta_j > 0}.
#'
#' The study-specific random intercepts follow a bivariate
#' normal distribution with an estimated covariance matrix.
#'
#' When all spline coefficients are zero, the model reduces
#' to the bivariate log-logistic model.
#'
#' A quadratic penalty discourages negative derivatives of the
#' logit-CDF at a grid of points between the boundary knots.
#' Global monotonicity is additionally assessed after estimation.
#'
#' The resulting summary ROC curve represents a typical study
#' with random effects set to zero.
#'
#' @references
#' Hoyer, A., Hirt, S., Kuss, O. (2018).
#' Meta-analysis of full ROC curves using bivariate time-to-event
#' models for interval-censored data.
#' \emph{Research Synthesis Methods}, 9(1), 62-72.
#' \doi{10.1002/jrsm.1273}
#'
#' Royston, P., Parmar, M. K. B. (2002).
#' Flexible parametric proportional-hazards and proportional-odds
#' models for censored survival data, with application to prognostic
#' modelling and estimation of treatment effects.
#' \emph{Statistics in Medicine}, 21(15), 2175-2197.
#' \doi{10.1002/sim.1203}
#'
#' @examples
#' \donttest{
#' data("diabetes")
#'
#' fit <- fitHoyerRP(
#'   data = diabetes,
#'   TP = TP, FP = FP, FN = FN, TN = TN,
#'   study = study,
#'   threshold = threshold,
#'   testdirection = "greater",
#'   n_internal0 = 1,
#'   n_internal1 = 1,
#'   smallest = 2,
#'   largest = 10
#' )
#'
#' summary(fit)
#' }
#'
#' @note Requires the compiled TMB model \code{"HoyerRP"}.
#'
#' @export

fitHoyerRP <- function(data,
                       TP, FP, FN, TN,
                       study,
                       threshold,
                       smallest,
                       largest,
                       testdirection=c("greater","less"),
                       eval_threshold=NULL,
                       conflevel=0.95,
                       n_internal0 = 1,
                       n_internal1 = 1,
                       knots0 = NULL,
                       knots1 = NULL,
                       mono_pen = 100,
                       verbose=FALSE,
                       control=list()){
  
  TP_col <- deparse(substitute(TP))
  FP_col <- deparse(substitute(FP))
  FN_col <- deparse(substitute(FN))
  TN_col <- deparse(substitute(TN))
  threshold_col <- deparse(substitute(threshold))
  study_col <- deparse(substitute(study))
  
  dat <- data.frame(
    study = data[[study_col]],
    TP = data[[TP_col]],
    TN = data[[TN_col]],
    FP = data[[FP_col]],
    FN = data[[FN_col]],
    threshold = data[[threshold_col]]
  )
  
  # Step 1: Restructure data
  res <- restructure_data(
    data = dat,
    TP = TP,
    FP = FP,
    FN = FN,
    TN = TN,
    study = study,
    threshold = threshold,
    testdirection = testdirection,
    smallest = smallest,
    largest = largest
  )
  
  # Step 2: Initial parameters
  init <- initHoyerAFT(res$restructured, dist = "loglogistic")
  
  # Step 3: Fit model
  fit  <- fitHoyerRPAFT(res, 
                        init, 
                        eval_threshold=eval_threshold, 
                        conflevel=conflevel, 
                        n_internal0=n_internal0,
                        n_internal1=n_internal1,
                        knots0 = knots0,
                        knots1 = knots1,
                        mono_pen = mono_pen,
                        verbose=verbose,
                        control=control)
  return(fit)
}





#' Fit a Threshold-Based Bivariate Royston-Parmar Model (HoyerRPAFT)
#'
#' Fits a threshold-based bivariate Royston-Parmar proportional-odds
#' model using interval-censored diagnostic accuracy data.
#'
#' @description
#' This lower-level fitting function accepts restructured
#' threshold-based data and initial parameter estimates.
#'
#' The model is estimated using Template Model Builder (TMB),
#' with correlated study-specific Gaussian random intercepts
#' on the logit-CDF scale.
#'
#' @param data A list produced by \code{\link{restructure_data}},
#' containing:
#' \describe{
#' \item{original}{Processed original diagnostic accuracy data.}
#' \item{restructured}{Interval-formatted data.}
#' }
#'
#' @param init A data frame of initial parameter values produced
#' by \code{\link{initHoyerAFT}} using the log-logistic distribution.
#'
#' @param conflevel Confidence level for sensitivity and specificity
#' confidence intervals. Defaults to \code{0.95}.
#'
#' @param eval_threshold Optional positive numeric value or vector
#' specifying the evaluation thresholds.
#' If \code{NULL}, the median observed threshold is used.
#'
#' @param n_internal0 Number of interior spline knots for the
#' non-diseased distribution. Defaults to \code{1}.
#'
#' @param n_internal1 Number of interior spline knots for the
#' diseased distribution. Defaults to \code{1}.
#'
#' @param knots0 Optional spline knot vector for the non-diseased
#' distribution, specified on the log-threshold scale.
#'
#' @param knots1 Optional spline knot vector for the diseased
#' distribution, specified on the log-threshold scale.
#'
#' @param mono_pen Non-negative monotonicity penalty strength.
#' Defaults to \code{100}. Use \code{0} to disable the penalty.
#'
#' @param verbose Logical. Whether TMB optimization output
#' should be printed. Defaults to \code{FALSE}.
#' 
#' @param control A list of control parameters passed to
#' \code{\link[stats]{nlminb}}. Defaults to \code{list()},
#' which uses the optimizer's default settings.
#'
#' @return
#' An object of class \code{"HoyerRPAFT"} containing:
#' \describe{
#' \item{data}{Processed original data.}
#' \item{restructured}{Interval-formatted data.}
#' \item{fit}{Optimization results from \code{nlminb}.}
#' \item{sdreport}{TMB reporting object.}
#' \item{sdreport2}{Reported parameter estimates and standard errors.}
#' \item{sensspec}{Sensitivity and specificity estimates with
#' confidence intervals.}
#' \item{knots}{Spline knot vectors for both distributions.}
#' \item{monotone}{Global monotonicity diagnostics.}
#' }
#'
#' @details
#' The model uses restricted cubic splines on the logit-CDF scale
#' and correlated Gaussian random intercepts.
#'
#' The initial log-logistic location, scale, and random-effects
#' parameters are transformed to the direct logit-CDF
#' parameterization before optimization.
#'
#' The marginal likelihood is approximated using TMB's
#' Laplace approximation and optimized using \code{nlminb}.
#'
#' Standard errors are calculated using \code{TMB::sdreport}.
#'
#' @seealso \code{\link{fitHoyerRP}}
#'
#' @importFrom TMB MakeADFun sdreport
#' @importFrom stats nlminb median
#'
#' @note Requires the compiled TMB model \code{"HoyerRP"}.
#' @export
fitHoyerRPAFT <- function(data,
                          init,
                          conflevel=0.95,
                          eval_threshold=NULL,
                          n_internal0=1,
                          n_internal1=1,
                          knots0=NULL,
                          knots1=NULL,
                          mono_pen=100,
                          verbose=FALSE,
                          control=list()){
  
  # Extract components
  datao   <- data$original
  testdir <- unique(datao$testdirection)
  if (length(testdir) != 1) stop("testdirection must be unique")
  datar   <- data$restructured
  
  # Validate init
  required <- c("beta0_init", "lambda0_init",
                "beta1_init", "lambda1_init",
                "su0_init", "su1_init",
                "coru0u1_init", "distcode")
  
  if (!is.data.frame(init) || any(!required %in% names(init))) {
    stop("'init' must be a valid output from initHoyerAFT().")
  }
  
  if (!all(is.null(eval_threshold))) {
    
    if (!is.numeric(eval_threshold)) {
      stop("'eval_threshold' must be numeric.")
    }
    
    if (any(!is.finite(eval_threshold))) {
      stop("'eval_threshold' must contain only finite values.")
    }
    
    if (any(eval_threshold <= 0)) {
      stop("'eval_threshold' values must be positive.")
    }
  }
  
  if (!is.numeric(conflevel) || length(conflevel) != 1L ||
      conflevel <= 0 || conflevel >= 1) {
    stop("conflevel must be a single number in (0, 1).")
  }
  
  if (!is.numeric(mono_pen) ||
      length(mono_pen) != 1L ||
      !is.finite(mono_pen) ||
      mono_pen < 0) {
    stop("'mono_pen' must be a single non-negative finite number.")
  }
  
  if(is.null(knots0)){
    knots0 <- make_knots(unique(datar$threshold), n_internal = n_internal0)
  }
  
  if(is.null(knots1)){
    knots1 <- make_knots(unique(datar$threshold), n_internal = n_internal1)
  }
  
  # Prepare TMB data
  dat2 <- list(
    lowerB    = datar$lowerB,
    upperB    = datar$upperB,
    events0   = datar$events0,
    events1   = datar$events1,
    ctype     = as.integer(datar$ctype),
    threshold = if (is.null(eval_threshold)) stats::median(datao$threshold) else eval_threshold,
    study     = as.integer(factor(datar$study)) - 1,
    nstudy    = length(unique(datar$study)),
    knots0    = knots0,
    knots1    = knots1,
    mono_pen  = mono_pen
  )
  
  # Parameters
  parameters <- list(
    alpha0     = -init$beta0_init / init$lambda0_init,
    log_delta0 = -log(init$lambda0_init),
    alpha1     = -init$beta1_init / init$lambda1_init,
    log_delta1 = -log(init$lambda1_init),
    gamma0     = rep(0, length(knots0) - 2),
    gamma1     = rep(0, length(knots1) - 2),
    log_su0    = log(init$su0_init / init$lambda0_init),
    log_su1    = log(init$su1_init / init$lambda1_init),
    rho_trans  = atanh(init$coru0u1_init),
    u0 = rep(0, dat2$nstudy),
    u1 = rep(0, dat2$nstudy)
  )
  
  dat2$model <- "HoyerRP"
  
  # TMB objective
  obj <- TMB::MakeADFun(data=dat2,
                        parameters=parameters,
                        random = c("u0", "u1"),
                        silent = !verbose,
                        DLL = "dtametaTMB_TMBExports")
  # Optimization
  fit <- stats::nlminb(start=obj$par,
                       objective=obj$fn,
                       gradient=obj$gr,
                       control=control)
  
  fit <- stats::nlminb(start=fit$par,
                       objective=obj$fn,
                       gradient=obj$gr,
                       control=control)
  
  # Convergence warning.
  if (fit$convergence != 0) {
    warning(
      "TMB optimization did not converge. ",
      "Estimates may be unreliable. ",
      "Consider checking starting values, model specification, or data quality."
    )
  }
  
  # Reports
  rep  <- TMB::sdreport(obj)
  if(!rep$pdHess){
    warning(
      "The Hessian matrix is not positive definite. ",
      "Parameter estimates and standard errors may be unreliable. ",
      "Consider checking model specification, data quality, or potential identifiability issues."
    )
  }
  rep2 <- summary(rep, select = "report")
  
  # Get sensitivities and specificities at the thresholds
  sesp <- getHoyerSESP(rep2, 
                       dat2$threshold, 
                       testdir=testdir, 
                       conflevel=conflevel)
  
  mon0 <- check_monotonicity(delta=rep2["delta0","Estimate"],
                             gamma=rep2[rownames(rep2)=="gamma0","Estimate"],
                             knots=knots0)
  
  mon1 <- check_monotonicity(delta=rep2["delta1","Estimate"],
                             gamma=rep2[rownames(rep2)=="gamma1","Estimate"],
                             knots=knots1)
  # Result object
  res <- list(
    data         = datao,
    restructured = datar,
    fit          = fit,
    sdreport     = rep,
    sdreport2    = rep2,
    sensspec     = sesp,
    knots        = list(knots0=knots0,knots1=knots1),
    monotone     = list(mon0=mon0,mon1=mon1)
  )
  
  # Assign class
  class(res) <- c("HoyerRPAFT","HoyerAFT","DTAmodel")
  
  return(res)
}



#' @keywords internal
#' @noRd
#' @importFrom stats quantile
make_knots <- function(x, n_internal = 1) {
  if (!is.numeric(n_internal) || length(n_internal) != 1L ||
      !is.finite(n_internal) || n_internal < 0 ||
      n_internal != floor(n_internal)) {
    stop("'n_internal' must be a non-negative integer.")
  }
  x <- log(x[is.finite(x) & x > 0])
  nk <- n_internal + 2L
  if (n_internal == 0L) { return(range(x)) }
  outer <- if (nk == 3L) 0.10 else if (nk <= 6L) 0.05 else 0.025
  probs <- seq(outer, 1 - outer, length.out = nk)
  knots <- as.numeric(stats::quantile(x, probs = probs))
  if (any(diff(knots) <= 0)) {
    stop("Knots are not strictly increasing. Check for tied values.")
  }
  knots
}

#' @keywords internal
#' @noRd
#' @importFrom utils tail

check_monotonicity <- function(delta, gamma, knots) {
  stopifnot(length(knots) == length(gamma) + 2L,
            length(knots) >= 2L,
            all(is.finite(knots)),
            all(diff(knots) > 0),
            is.finite(delta),
            delta > 0,
            all(is.finite(gamma)))
  kmin <- knots[1]
  kmax <- utils::tail(knots, 1)
  kref <- knots[length(knots) - 1L]
  rng <- kmax - kmin
  
  # First derivative of logit-CDF
  D <- function(z) {
    out <- rep(delta, length(z))
    for (m in seq_along(gamma)) {
      k <- knots[m]
      r <- (kmax - k) / (kmax - kref)
      out <- out + 3 * gamma[m] / rng**2 * ( pmax(z - k, 0)^2 - r * pmax(z - kref, 0)**2 + (r - 1) * pmax(z - kmax, 0)**2 )
    }
    
    out
  }
  
  # Second derivative of logit-CDF
  Dprime <- function(z) {
    out <- rep(0, length(z))
    for (m in seq_along(gamma)) {
      k <- knots[m]
      r <- (kmax - k) / (kmax - kref)
      out <- out + 6 * gamma[m] / rng**2 * ( pmax(z - k, 0) - r * pmax(z - kref, 0) + (r - 1) * pmax(z - kmax, 0))
    }
    out
  }
  
  # Candidate extrema
  candidates <- knots
  
  # Find stationary points between knots
  for (j in seq_len(length(knots) - 1L)) {
    a <- knots[j]
    b <- knots[j + 1L]
    da <- Dprime(a)
    db <- Dprime(b)
    if (is.finite(da) &&
        is.finite(db) &&
        abs(db - da) > 1e-12) {
      root <- a - da * (b - a) / (db - da)
      if (root > a && root < b) {
        candidates <- c(candidates, root)
      }
    }
  }
  candidates <- sort(unique(candidates))
  values <- D(candidates)
  i_min <- which.min(values)
  list(monotone = all(values >= 0),
       strictly_monotone = all(values > 0),
       minimum_derivative = values[i_min],
       location_log_threshold = candidates[i_min],
       location_threshold = exp(candidates[i_min]),
       lower_tail_slope = D(kmin),
       upper_tail_slope = D(kmax),
       candidates = data.frame(log_threshold = candidates,
                               derivative = values))
}



#' Print Method for Hoyer Royston-Parmar Objects
#'
#' Displays a concise summary of a fitted Hoyer Royston-Parmar AFT model, including
#' distribution, number of studies, convergence status, and likelihood-based fit statistics.
#'
#' @param x An object of class \code{"HoyerRPAFT"}.
#' @param ... Further arguments (unused).
#' @return
#' Invisibly returns the input object.
#' @seealso \code{\link{summary.HoyerRPAFT}}
#' @method print HoyerRPAFT
#' @export
print.HoyerRPAFT <- function(x, ...) {
  
  cat("\n", "Hoyer Royston-Parmar Model", "\n", sep = "")
  cat(strrep("-", nchar("Hoyer Royston-Parmar Model")), "\n\n", sep = "")
  
  n_study   <- length(unique(x$restructured$study))
  converged <- x$fit$convergence == 0
  pdHess    <- x$sdreport$pdHess
  ll        <- logLik(x)
  mono      <- x$monotone$mon0$monotone & x$monotone$mon1$monotone
  
  cat("Number of studies :", n_study, "\n")
  cat("Optimizer         :", if (converged) "Converged" else "Not converged", "\n")
  cat("Hessian           :", if (pdHess) "Positive definite" else "Not positive definite", "\n")
  cat("Max |grad|        :", max(abs(x$sdreport$gradient.fixed)), "\n")
  cat("-2 log likelihood :", round(-2 * as.numeric(ll), 3),"( df =", attr(ll, "df"), ")\n")  
  cat("AIC               :", round(AIC(x), 3), "\n")
  cat("BIC               :", round(BIC(x), 3), "\n")
  cat("\n")
  cat("Distribution      :", "Royston-Parmar ( logit-CDF )", "\n")
  cat("Interior knots    :", length(x$knots$knots0) - 2L ," / ", length(x$knots$knots1) - 2L, "\n")
  cat("Monotonicity      :", if (mono) "Satisfied" else "Not satisfied", "\n")
  cat("Test direction    :", unique(x$data$testdirection), "\n")
  
  cat("\nUse summary() for parameter estimates.\n")
  
  invisible(x)
}

#' Summary Method for Hoyer Royston-Parmar Objects
#'
#' Extracts and returns the summary information stored in a fitted
#' \code{HoyerRPAFT} model object.
#'
#' This method is part of the standard S3 \code{summary()} generic and
#' provides access to summary statistics computed from the fitted model,
#' as stored in the \code{sdreport2} and \code{sensspec} component of the object.
#'
#' @param object An object of class \code{"HoyerRPAFT"}, typically the result
#'   of a call to \code{\link{fitHoyerRPAFT}}.
#' @param ... Additional arguments (currently unused).
#'
#' @return A list of class \code{"summary.HoyerRPAFT"} with two data frames containing summary statistics derived
#'   from the fitted model.
#' \itemize{
#'   \item \code{sdreport2}: Parameter estimates with standard errors as returned from TMB reported parameters.
#'   \item \code{sensspec}: Estimated sensitivity and specificity with confidence intervals at the specified thresholds.
#' }
#'
#' @seealso \code{\link{fitHoyerRP}} \code{\link{fitHoyerRPAFT}}
#'
#' @export
summary.HoyerRPAFT <- function(object, ...) {
  ret <- list(sdreport2=object$sdreport2,
              sensspec=object$sensspec)
  class(ret) <- c("summary.HoyerRPAFT","summary.HoyerAFT","summary.DTAmodel")
  return(ret)
}






#' Plot Results from a Hoyer Royston-Parmar Model
#'
#' Produces a hierarchical summary receiver operating characteristic
#' (HSROC) plot from a fitted bivariate Royston-Parmar proportional-odds model. 
#' The plot shows
#' study-level sensitivity and specificity estimates together with the
#' meta-analytic HSROC curve derived from the fitted model.
#'
#' @param x An object of class \code{"HoyerRPAFT"} as returned by
#'   \code{\link{fitHoyerRPAFT}}. Must contain:
#'   \describe{
#'     \item{data}{Original processed data including sensitivity
#'       (\code{sens}) and false positive rate (\code{fpr})}
#'     \item{sdreport2}{Summary of model parameters}
#'     \item{knots}{Knots for diseased and non-diseased participants}
#'   }
#' @param symbol Character string specifying the symbol used for study-level
#'   estimates. One of \code{"rectangle"}, \code{"ellipse"},
#'   \code{"diamond"}, \code{"triangle"}, \code{"cross"}, \code{"plus"},
#'   or \code{"star"}. The default is \code{"rectangle"}.
#' @param scale Numeric scaling factor controlling study-symbol dimensions.
#' The default is \code{0.02}. Values below or above the default decrease
#' or increase all symbol dimensions proportionally. Relative adjustments can be 
#' specified directly, for example, \code{scale = 0.02 * 0.3} produces marker 
#' dimensions equal to 30 percent of the default.
#' @param size Character string controlling display of study-level point estimates:
#'  \describe{
#'    \item{"equal"}{All studies shown with equal size.}
#'    \item{"sampsize"}{
#'     Horizontal and vertical symbol dimensions are proportional to the
#'     relative numbers of non-diseased and diseased participants,
#'     respectively.}
#'    \item{"se"}{
#'       Horizontal and vertical symbol dimensions are proportional to
#'       normalized approximate inverse standard errors of observed logit
#'       specificity and logit sensitivity, respectively.}
#'    \item{"sampsize_revman"}{
#'       RevMan-style sample-size scaling. Horizontal and vertical symbol
#'       dimensions are based on the square roots of the numbers of
#'       non-diseased and diseased participants, respectively. A common
#'       analysis-specific scaling constant is chosen so that the average
#'       larger dimension measure across studies equals nine before adding
#'       the fixed baseline dimension.}
#'    \item{"se_revman"}{
#'       RevMan-style inverse-standard-error scaling. Horizontal and
#'       vertical symbol dimensions are based on approximate inverse standard
#'       errors of observed logit specificity and logit sensitivity,
#'       respectively. A common analysis-specific scaling constant is chosen
#'       so that the average larger dimension measure across studies equals
#'       nine before adding the fixed baseline dimension.}
#'  } 
#'  
#' @param HSROC if \code{TRUE}, the HSROC curve is added to the plot.
#'   Default is \code{TRUE}.
#' @param thresholdrange A numeric vector of length 2 giving the range of
#'   threshold over which sensitivities and specificities are predicted.
#'   If \code{NULL} (default), then the minimum and maximum thresholds
#'   from the data are used.
#'   
#' @param main Character string giving the main title of the plot.
#'   Defaults to \code{"Diagnostic Test Accuracy Meta-Analysis"}.
#'   
#' @param studyCI Whether study-level confidence
#'   intervals should be displayed for the observed sensitivity and
#'   specificity estimates. Defaults to \code{FALSE}.
#' @param conflevel Confidence level for the study-level confidence 
#'   intervals. Default is \code{0.95}.
#'
#' @param studylabels Whether study identifiers should
#'   be displayed next to the study-level estimates. Defaults to
#'   \code{FALSE}.
#'   
#' @param legend Whether a legend should be displayed. Default is \code{TRUE}.
#'   
#' @param ... Additional graphical arguments (currently unused).
#'
#' @details
#' The plot includes:
#' \itemize{
#'   \item Study-specific sensitivity and false positive rate estimates
#'   \item Symbols representing study observations, with dimensions determined by the selected graphical sizing method.
#'   \item Lines connecting thresholds within studies
#'   \item A meta-analytic HSROC curve based on the fitted Royston-Parmar AFT model
#' }
#'
#' The HSROC curve is constructed using the estimated model parameters
#' from the Royston-Parmar logit-CDF model.
#'
#' The plot is constructed on the ROC scale with sensitivity on the y-axis
#' and specificity on the x-axis (displayed as 1 - false positive rate on a reversed axis).
#' @return
#' No return value. Called for its side effect of producing a plot.
#'
#' @seealso \code{\link{fitHoyerRPAFT}} \code{\link{fitHoyerRP}}
#' @importFrom graphics abline axis legend lines par points title
#' @importFrom stats plogis pnorm
#' @method plot HoyerRPAFT
#' @export
plot.HoyerRPAFT <- function(x,
                            symbol=c("rectangle","ellipse","diamond","triangle","cross","plus","star"),
                            scale=0.02, 
                            size=c("equal","sampsize","se","sampsize_revman","se_revman"),
                            HSROC=TRUE,
                            thresholdrange=NULL,
                            main="Diagnostic Test Accuracy Meta-Analysis",
                            studyCI=FALSE,
                            conflevel=0.95,
                            studylabels=FALSE,
                            legend=TRUE,
                            ...) {
  if (!is.numeric(conflevel) || length(conflevel) != 1L ||
      conflevel <= 0 || conflevel >= 1) {
    stop("conflevel must be a single number in (0, 1).")
  }
  size    <- match.arg(size)
  symbol  <- match.arg(symbol)
  HH      <- x$data
  testdir <- unique(x$data$testdirection)
  if (length(testdir) != 1) stop("testdirection must be unique")
  oldpar <- par(no.readonly=TRUE)
  on.exit(par(oldpar))
  par(pty = "s")
  ### Plot coordinate system
  pct <- getWEIGHTS(HH,size)
  plot_SESPGRID(main=main)
  # Plot study level estimates 
  warn_unestimable_sroc_points(data=x$data)
  xspec <- x$data$spec
  xsens <- x$data$sens
  pctsp <- pct$sp
  pctse <- pct$se
  xstud <- x$data$study
  xdata <- x$data
  symb <- plotStudyLevelEstimates(xsens=xsens,xspec=xspec,xstud=xstud,xdata=xdata,
                                  symbol=symbol,pctse=pctse,pctsp=pctsp,
                                  scale=scale,col="darkgray",
                                  conflevel=conflevel,studyCI=studyCI,
                                  studylabels=studylabels,LCA=FALSE)
  # Add lines
  studies <- unique(HH$study)
  for(i in seq_along(studies)) {
    # subset one study
    d <- HH[HH$study == studies[i], ]
    # order by threshold (or by FPR if you prefer)
    d <- d[order(d$threshold), ]
    # add connecting line
    lines(d$fpr, d$sens,
          col = "darkgray",
          lty = c(3,3),
          lwd = 1)
  }
  ### Plot meta-analytical summary ROC curve
  if(is.null(thresholdrange)){
    minth   <- min(HH$threshold)
    maxth   <- max(HH$threshold)
  } else {
    minth   <- thresholdrange[1]
    maxth   <- thresholdrange[2]
  }
  alpha0  <- x$sdreport2["alpha0","Estimate"]
  alpha1  <- x$sdreport2["alpha1","Estimate"]
  delta0  <- x$sdreport2["delta0","Estimate"]
  delta1  <- x$sdreport2["delta1","Estimate"]
  gamma0  <- x$sdreport2[rownames(x$sdreport2)=="gamma0","Estimate"]
  gamma1  <- x$sdreport2[rownames(x$sdreport2)=="gamma1","Estimate"]
  xx      <- exp(seq(log(minth),
                     log(maxth),
                     length.out = 1000))
  if(testdir=="greater"){
    roc_points <- data.frame(fpr =stats::plogis(-rp_logitF(xx, alpha0, delta0, gamma0, x$knots$knots0)),
                             sens=stats::plogis(-rp_logitF(xx, alpha1, delta1, gamma1, x$knots$knots1)))}
  if(testdir=="less"){
    roc_points <- data.frame(fpr =1-stats::plogis(-rp_logitF(xx, alpha0, delta0, gamma0, x$knots$knots0)),
                             sens=1-stats::plogis(-rp_logitF(xx, alpha1, delta1, gamma1, x$knots$knots1)))}
  ##########
  if(isTRUE(HSROC)){
    points(roc_points, type="l", lwd=2,ann=FALSE)###
    # Add the legend
    if(isTRUE(legend)){
      graphics::legend("bottomright",
                       bty ="n",
                       legend = c(NA,"HSROC curve","Study estimates"),
                       pch = c(NA,NA,symb),
                       lty = c(NA,1,NA),
                       lwd = c(NA,2,NA),
                       col = c(NA,"black","darkgray"))
    }
  }
  invisible(NULL)
}



#' @keywords internal
#' @noRd
rp_logitF <- function(t, alpha, delta, gamma, knots, u = 0) {
  z <- log(t)
  out <- alpha + delta * z + u
  kmin <- knots[1]
  kmax <- knots[length(knots)]
  kref <- knots[length(knots) - 1]
  rng <- kmax - kmin
  for (m in seq_along(gamma)) {
    k <- knots[m]
    r <- (kmax - k) / (kmax - kref)
    v <- pmax(z - k, 0)**3 - r * pmax(z - kref, 0)**3 + (r - 1) * pmax(z - kmax, 0)**3
    out <- out + gamma[m] * v / rng**2
  }
  
  out
}



#' Coupled Forest Plot for Diagnostic Test Accuracy Meta-Analysis
#'
#' Provides coupled forest plots of sensitivities and specificities
#' with Clopper-Pearson confidence limits.
#' 
#' @param x Object of class \code{"HoyerRPAFT"}
#' @param conflevel Confidence level for confidence intervals. Default is 0.95.
#' @param ... Additional graphical arguments (not currently in use)
#'
#' @method forest HoyerRPAFT
#' @importFrom forestploter forest edit_plot
#' @importFrom grid unit
#' @importFrom stats qbeta
#' @return
#' Invisibly returns a \code{forestploter} object. Users may further modify the plot
#' using \code{forestploter} functions before printing or exporting.
#' @export
forest.HoyerRPAFT <- function(x,conflevel=0.95,...){
  forest.HoyerAFT(x=x,conflevel=conflevel,...)
}
