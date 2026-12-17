#' Fit Threshold-Based Bivariate Time-to-Event Model (HoyerAFT)
#'
#' Fits a bivariate accelerated failure time (AFT) model for diagnostic
#' test accuracy (DTA) data using interval-censored likelihoods as
#' described in Hoyer et al. (2018). The model is estimated using
#' Template Model Builder (TMB) with study-specific random effects.
#' 
#' The model reports logit-survival quantities, which correspond to sensitivity 
#' and false positive rate for \code{testdirection = "greater"}, and to false 
#' negative rate and specificity for \code{testdirection = "less"}.
#'
#' @param data A list as produced by \code{\link{restructure_data}}, containing:
#'   \describe{
#'     \item{restructured}{Interval-formatted data}
#'     \item{original}{Processed original data with derived quantities}
#'   }
#'
#' @param init A data frame of initial parameter values as produced by
#'   \code{\link{initHoyerAFT}}.
#'
#' @param conflevel Confidence level for confidence intervals for sensitivities
#'   and specificities at the chosen thresholds. Defaults to \code{0.95}.
#'
#' @param eval_threshold Optional numeric value or vector specifying the 
#'   prediction grid threshold(s) at which sensitivity and specificity 
#'   should be evaluated. If \code{NULL} (default), the median threshold from 
#'   the original data is used.
#'   
#' @param verbose Whether TMB optimization output should be printed (default: FALSE).
#' 
#' @param control A list of control parameters passed to
#' \code{\link[stats]{nlminb}}. Defaults to \code{list()},
#' which uses the optimizer's default settings.
#'
#' @return An object of class \code{"HoyerAFT"} containing:
#' \describe{
#'   \item{data}{Processed original data}
#'   \item{restructured}{Interval-formatted data}
#'   \item{fit}{Optimization output from \code{nlminb}}
#'   \item{sdreport}{TMB report object from \code{sdreport}}
#'   \item{sdreport2}{Summary of reported parameters}
#'   \item{distcode}{Distribution code used in the model}
#'   \item{sensspec}{Sensitivities and specificities at the chosen thresholds}
#' }
#'
#' @examples
#' data("diabetes")
#' res <- restructure_data(
#'   data = diabetes,
#'   TP = TP,
#'   FP = FP,
#'   FN = FN,
#'   TN = TN,
#'   threshold = threshold,
#'   study = study,
#'   smallest = 2,
#'   largest = 10
#' )
#' init <- initHoyerAFT(res$restructured)
#' fit <- fitHoyerAFT(res, init)
#' summary(fit)
#' 
#'
#' @details
#' Model fitting is performed using \code{nlminb}, and uncertainty
#' estimates are obtained via \code{TMB::sdreport}. Parameter
#' transformations include log-scale parameters and Fisher's Z-transform
#' for correlations.
#' 
#' @references
#' Hoyer, A., Hirt, S., Kuss, O. (2018).
#' Meta-analysis of full ROC curves using bivariate time-to-event models for interval-censored data.
#' \emph{Research Synthesis Methods}, 9(1), 62-72.
#' \doi{10.1002/jrsm.1273}
#'
#' @importFrom TMB MakeADFun sdreport
#' @importFrom stats nlminb median qnorm
#'
#' @note Requires a compiled TMB model named \code{"Hoyer"}.
#' @export
fitHoyerAFT <- function(data, init, conflevel=0.95, eval_threshold = NULL, verbose=FALSE, control=list()) {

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
    dist      = init$distcode
  )

  # Parameters
  parameters <- list(
    beta0       = init$beta0_init,
    log_lambda0 = log(init$lambda0_init),
    beta1       = init$beta1_init,
    log_lambda1 = log(init$lambda1_init),
    log_su0     = log(init$su0_init),
    log_su1     = log(init$su1_init),
    rho_trans   = atanh(init$coru0u1_init),
    u0 = rep(0, dat2$nstudy),
    u1 = rep(0, dat2$nstudy)
  )
  
  dat2$model <- "Hoyer"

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
  # Result object
  res <- list(
    data         = datao,
    restructured = datar,
    fit          = fit,
    sdreport     = rep,
    sdreport2    = rep2,
    distcode     = dat2$dist,
    sensspec     = sesp
  )

  # Assign class
  class(res) <- c("HoyerAFT","DTAmodel")

  return(res)
}