#' Fit Threshold-Based Bivariate Time-to-Event Model (Hoyer)
#'
#' Fits the threshold-based bivariate accelerated failure time (AFT)
#' model for diagnostic test accuracy (DTA) meta-analysis as described
#' by Hoyer et al. (2018). The model is estimated using
#' interval-censored likelihoods via Template Model Builder (TMB).
#'
#' @description
#' This is a high-level wrapper that performs the full workflow for
#' fitting the Hoyer AFT model:
#' \enumerate{
#'   \item Restructuring of threshold-based data into interval format
#'   \item Estimation of initial parameter values
#'   \item Model fitting via likelihood maximization
#' }
#'
#' The input data must contain cumulative counts for true positives,
#' false positives, false negatives, and true negatives at multiple
#' thresholds within each study.
#'
#' @param data A data.frame containing study-level data.
#' @param TP True positives (column name).
#' @param FP False positives (column name).
#' @param FN False negatives (column name).
#' @param TN True negatives (column name).
#' @param study Study identifier (column name).
#'
#' @param threshold The observed threshold value (column name).
#'   Must be positive and strictly increasing within each study.
#'
#' @param smallest Positive lower bound used to define the
#'   leftmost interval. Must be smaller than minimum \code{threshold}.
#'
#' @param largest Positive upper bound used to define the
#'   rightmost interval. Must be greater than maximum \code{threshold}.
#'   
#' @param eval_threshold Optional numeric value or vector specifying the 
#'   prediction grid threshold(s) at which sensitivity and specificity 
#'   should be evaluated. If \code{NULL} (default), the median threshold from 
#'   the original data is used.
#'
#' @param dist Character string specifying the parametric distribution
#'   for the AFT model. One of \code{"weibull"}, \code{"lognormal"}, or
#'   \code{"loglogistic"} (default).
#' 
#' @param testdirection Direction of the test. Enter \code{"greater"} 
#'   when larger test values indicate disease. 
#'   Conversely, enter \code{"less"} when lower test values indicate
#'   disease (e.g. anaemia-type tests). 
#'   Defaults to \code{"greater"}.
#'
#' @param conflevel Confidence level for confidence intervals for sensitivities
#'   and specificities at the chosen thresholds. Defaults to \code{0.95}.
#' 
#' @param verbose Whether TMB optimization output should be printed (default: FALSE).
#' 
#' @param control A list of control parameters passed to
#' \code{\link[stats]{nlminb}}. Defaults to \code{list()},
#' which uses the optimizer's default settings.
#'
#' @param ... Additional arguments (unused).
#'
#' @return
#' An object of class \code{"HoyerAFT"} as returned by
#' \code{\link{fitHoyerAFT}}, containing:
#' \describe{
#'   \item{data}{Processed original data}
#'   \item{restructured}{Interval-formatted data}
#'   \item{fit}{Optimization output}
#'   \item{sdreport}{TMB report object}
#'   \item{sdreport2}{Summary of reported parameters}
#'   \item{sensspec}{Sensitivity and specificity estimates}
#' }
#'
#' @details
#' The function internally calls:
#' \itemize{
#'   \item \code{\link{restructure_data}} to convert cumulative counts into
#'         interval-censored data
#'   \item \code{\link{initHoyerAFT}} to estimate starting values
#'   \item \code{\link{fitHoyerAFT}} to fit the model
#' }
#'
#' Missing values in the input data are removed prior to analysis.
#' A message is issued listing the affected studies.
#'
#' @references
#' Hoyer, A., Hirt, S., Kuss, O. (2018).
#' Meta-analysis of full ROC curves using bivariate time-to-event models for interval-censored data.
#' \emph{Research Synthesis Methods}, 9(1), 62-72.
#' \doi{10.1002/jrsm.1273}
#'
#' @examples
#' data("diabetes")
#' fit <- fitHoyer(
#'   data = diabetes,
#'   TP = TP,
#'   FP = FP,
#'   FN = FN,
#'   TN = TN,
#'   study = study,
#'   threshold = threshold,
#'   testdirection = "greater",
#'   smallest = 2,
#'   largest = 10
#' )
#' summary(fit)
#' 
#' @note Requires a compiled TMB model named \code{"Hoyer"}.
#' @export
fitHoyer <- function(data,
                     TP, FP, FN, TN,
                     study,
                     threshold,
                     smallest,
                     largest,
                     testdirection=c("greater","less"),
                     eval_threshold=NULL,
                     conflevel=0.95,
                     dist = "loglogistic",
                     verbose=FALSE,
                     control=list(),
                     ...) {
  
  # Basic argument checks
  if (missing(threshold)) {
    stop("'threshold' must be provided.")
  }
  if (missing(smallest) || missing(largest)) {
    stop("'smallest' and 'largest' must be provided.")
  }
  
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
  init <- initHoyerAFT(res$restructured, dist = dist)
  
  # Step 3: Fit model
  fit <- fitHoyerAFT(res, init, eval_threshold=eval_threshold, conflevel=conflevel, verbose=verbose, control=control)
  
  return(fit)
}
