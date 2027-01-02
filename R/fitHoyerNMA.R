#' Fit Threshold-Based Bivariate Time-to-Event Network Meta-Analysis (Hoyer)
#'
#' Fits a network extension of the threshold-based bivariate
#' accelerated failure time (AFT) model for diagnostic test
#' accuracy (DTA) meta-analysis described by Hoyer et al. (2018).
#' The model is estimated using interval-censored likelihoods
#' via Template Model Builder (TMB).
#'
#' @description
#' This is a high-level wrapper that performs the full workflow
#' for fitting the Hoyer network meta-analysis model:
#' \enumerate{
#' \item Restructuring threshold-based data separately for each test
#' \item Estimation of test-specific initial parameter values
#' \item Combining the interval-censored datasets
#' \item Construction of study-level and study-test-arm identifiers
#' \item Model fitting via likelihood maximization
#' }
#'
#' The model estimates test-specific location and scale parameters
#' for diseased and non-diseased participants.
#'
#' Between-study heterogeneity is decomposed into correlated
#' shared study-level random effects and independent
#' study-test-arm random effects.
#'
#' @param data A data.frame containing diagnostic test accuracy
#' data at multiple thresholds.
#'
#' @param TP True positives (column name).
#' @param FP False positives (column name).
#' @param FN False negatives (column name).
#' @param TN True negatives (column name).
#'
#' @param study Study identifier (column name).
#' Studies evaluating multiple tests must retain the same
#' study identifier across their test arms.
#'
#' @param test Diagnostic test identifier (column name).
#'
#' @param threshold Observed threshold value (column name).
#' Thresholds must be positive and unique within each
#' study-test combination.
#'
#' @param smallest Named list containing one positive numeric
#' lower bound for each test. Each value must be smaller
#' than the minimum observed threshold for that test.
#' List names must match the test levels.
#'
#' @param largest Named list containing one positive numeric
#' upper bound for each test. Each value must be greater
#' than the maximum observed threshold for that test.
#' List names must match the test levels.
#'
#' @param testdirection Direction of the diagnostic test.
#' Enter \code{"greater"} when larger test values indicate
#' disease. Enter \code{"less"} when smaller test values
#' indicate disease. Defaults to \code{"greater"}.
#' The direction must be common across tests.
#'
#' @param eval_threshold Optional named list specifying
#' thresholds at which sensitivity and specificity should
#' be evaluated for each test.
#' Each list element may contain one or several positive
#' numeric values.
#' List names must match the test levels.
#' If \code{NULL} (default), the median observed threshold
#' is used separately for each test.
#'
#' @param conflevel Confidence level for confidence intervals
#' for sensitivity and specificity at the selected thresholds.
#' Defaults to \code{0.95}.
#'
#' @param dist Character string specifying the parametric
#' distribution for the AFT model. One of \code{"weibull"},
#' \code{"lognormal"}, or \code{"loglogistic"} (default).
#' 
#' @param constrain Optional character string specifying constraints
#' on the shared study-level covariance structure:
#' \describe{
#' \item{\code{NULL}}{All covariance parameters are estimated. Default.}
#' \item{"rho"}{The study-level correlation is fixed at zero.}
#' \item{"su0"}{The non-diseased study-level standard deviation
#' is constrained to approximately zero, with zero correlation.}
#' \item{"su1"}{The diseased study-level standard deviation
#' is constrained to approximately zero, with zero correlation.}
#' \item{"all"}{Both study-level standard deviations are constrained
#' to approximately zero, with zero correlation.}
#' }
#' 
#' @param roc_constrain Optional character string specifying
#' constraints on the test-specific fixed-effect
#' distributional parameters:
#' \describe{
#' \item{\code{NULL}}{
#' No constraints on the test-specific fixed-effect
#' parameters. Default.
#' }
#' \item{"roc"}{
#' Constrains the ROC parameters
#' \eqn{\log(\lambda_{0g}/\lambda_{1g})} and
#' \eqn{(\beta_{1g}-\beta_{0g})/\lambda_{1g}}
#' to be common across tests, resulting in
#' identical fixed-effect ROC curves.
#' }
#' \item{"all"}{
#' Constrains all test-specific location and
#' distributional scale parameters to be common.
#' }
#' }
#'
#' @param tau_variances Character string specifying the arm-level
#' variance structure:
#' \describe{
#' \item{"common"}{Common arm-level standard deviations
#' \eqn{\tau_0} and \eqn{\tau_1} across tests. Default.}
#' \item{"unequal"}{Separate arm-level standard deviations
#' \eqn{\tau_{0k}} and \eqn{\tau_{1k}} for each test.}
#' } 
#' 
#' @param tau_constrain Optional character vector specifying arm-level
#'   variance components to be fixed at zero.
#'
#'   Allowed values are:
#'   \describe{
#'     \item{\code{NULL}}{
#'       Both arm-level variance components, \eqn{\tau_{0k}^2} and
#'       \eqn{\tau_{1k}^2}, are estimated. This is the default.
#'     }
#'     \item{\code{"tau0"}}{
#'       The arm-level variances \eqn{\tau_{0k}^2}, are fixed at zero.
#'     }
#'     \item{\code{"tau1"}}{
#'       The arm-level variances \eqn{\tau_{1k}^2}, are fixed at zero.
#'     }
#'   }
#'
#'   Both arm-level variance components may be fixed at zero by specifying
#'   \code{tau_constrain = c("tau0", "tau1")}. In that case, all
#'   residual heterogeneity among study-test arms is removed, while the
#'   shared study-level variance-covariance structure remains.
#'
#' @param verbose Whether TMB optimization output should
#' be printed. Defaults to \code{FALSE}.
#' 
#' @param control A list of control parameters passed to
#' \code{\link[stats]{nlminb}}. Defaults to \code{list()},
#' which uses the optimizer's default settings.
#'
#' @param ... Additional arguments (currently unused).
#'
#' @details
#'
#' The Hoyer network model extends the bivariate
#' interval-censored AFT model by allowing the distributional
#' parameters to vary between diagnostic tests while
#' accounting for dependence between tests evaluated
#' within the same study.
#'
#' For study \eqn{i} and diagnostic test \eqn{k},
#' the location parameters are
#'
#' \deqn{
#' \eta_{0ik} = \beta_{0k} + u_{0i} + \delta_{0ik}
#' }
#'
#' and
#'
#' \deqn{
#' \eta_{1ik} = \beta_{1k} + u_{1i} + \delta_{1ik},
#' }
#'
#' where \eqn{\beta_{0k}} and \eqn{\beta_{1k}} are
#' test-specific location parameters for non-diseased
#' and diseased participants, respectively.
#'
#' The shared study-level random effects follow
#' a bivariate normal distribution:
#'
#' \deqn{
#' (u_{0i},u_{1i})^\top \sim N_2(0,\Sigma).
#' }
#'
#' The covariance matrix is
#'
#' \deqn{
#' \Sigma =
#' \begin{pmatrix}
#' \sigma_0^2 & \rho\sigma_0\sigma_1 \\
#' \rho\sigma_0\sigma_1 & \sigma_1^2
#' \end{pmatrix}.
#' }
#'
#' The study-test-arm random effects are assumed independent:
#'
#' \deqn{
#' \delta_{0ik} \sim N(0,\tau_{0k}^2)
#' }
#'
#' and
#'
#' \deqn{
#' \delta_{1ik} \sim N(0,\tau_{1k}^2).
#' }
#'
#' Arm-level random effects are independent of the shared
#' study-level random effects.
#'
#' The total marginal location variances are
#'
#' \deqn{
#' \sigma_0^2 + \tau_{0k}^2
#' }
#'
#' and
#'
#' \deqn{
#' \sigma_1^2 + \tau_{1k}^2.
#' }
#'
#' The study-level variance parameters are shared across tests. 
#' Arm-level standard deviations are common across tests when \code{tau_variances = "common"} (the default) 
#' and are estimated separately by test when \code{tau_variances = "unequal"}.
#' Test-specific location and distributional scale parameters 
#' are unrestricted by default. They can be constrained to produce identical 
#' fixed-effect ROC curves \code{(roc_constrain = "roc")} or 
#' identical underlying distributions \code{(roc_constrain = "all")}.
#' 
#' @examples
#' \dontrun{
#' data("prostate")
#' prostate2 <- prostate[prostate$consistent==1,]
#' fit <- fitHoyerNMA(data = prostate2,
#'                    TP=TP,FP=FP,FN=FN,TN=TN,
#'                    study=study,
#'                    test=test,
#'                    threshold=threshold,
#'                    smallest = list("4K" = 0.1,"PCA3" = 0.1,"PHI" = 0.1),
#'                    largest = list("4K" = 25,"PCA3" = 85,"PHI" = 85))
#'
#' fit
#' summary(fit)
#' }
#'
#' @return
#' An object of class \code{"HoyerNMAAFT"},
#' inheriting from \code{"HoyerAFT"} and
#' \code{"DTAmodel"}, containing:
#' \describe{
#' \item{data}{Processed original data including test identifiers}
#' \item{restructured}{Combined interval-formatted data}
#' \item{fit}{Optimization output from \code{nlminb}}
#' \item{sdreport}{TMB report object}
#' \item{sdreport2}{Summary of reported parameters}
#' \item{distcode}{Distribution code used in the model}
#' \item{sensspec}{Test-specific sensitivity and
#' specificity estimates at the selected thresholds}
#' \item{tests}{Diagnostic test labels}
#' \item{constrain}{Selected study-level covariance constraint.}
#' \item{roc_constrain}{Selected constraint on the
#' test-specific fixed-effect parameters.}
#' \item{tau_constrain}{Arm-level variance components fixed at zero}
#' }
#'
#' @references
#' Hoyer, A., Hirt, S., Kuss, O. (2018).
#' Meta-analysis of full ROC curves using bivariate
#' time-to-event models for interval-censored data.
#' \emph{Research Synthesis Methods}, 9(1), 62-72.
#' \doi{10.1002/jrsm.1273}
#' 
#' Nyaga, V. N., Aerts, M., & Arbyn, M. (2018).
#' ANOVA model for network meta-analysis of diagnostic test accuracy data.
#' \emph{Statistical Methods in Medical Research}, 27(6), 1766--1784.
#' \doi{10.1177/0962280216669182}
#'
#' @seealso
#' \code{\link{fitHoyer}},
#' \code{\link{fitHoyerAFT}},
#' \code{\link{fitHoyerSubgroup}},
#' \code{\link{fitHoyerNMAAFT}}
#'
#' @export

fitHoyerNMA <- function(data,
                        TP,FP,FN,TN,
                        study,
                        test,
                        threshold,
                        smallest,
                        largest,
                        testdirection=c("greater","less"),
                        eval_threshold=NULL,
                        conflevel=0.95,
                        dist="loglogistic",
                        constrain=NULL,
                        roc_constrain=NULL,
                        tau_variances=c("common","unequal"),
                        tau_constrain=NULL,
                        verbose=FALSE,
                        control=list(),
                        ...){
  
  TP_col <- deparse(substitute(TP))
  FP_col <- deparse(substitute(FP))
  FN_col <- deparse(substitute(FN))
  TN_col <- deparse(substitute(TN))
  threshold_col <- deparse(substitute(threshold))
  test_col  <- deparse(substitute(test))
  study_col <- deparse(substitute(study))
  
  dat <- data.frame(
    study = data[[study_col]],
    TP = data[[TP_col]],
    TN = data[[TN_col]],
    FP = data[[FP_col]],
    FN = data[[FN_col]],
    threshold = data[[threshold_col]],
    test = data[[test_col]]
  )
  
  dat$test  <- droplevels(factor(dat$test))
  dat$study <- droplevels(factor(dat$study))
  ntest     <- nlevels(dat$test)
  nstudy    <- nlevels(dat$study)
  
  test       <- levels(dat$test)
  res        <- vector("list", length(test))
  names(res) <- test
  
  
  if (is.null(eval_threshold)) { 
    eval_threshold <- lapply(test, function(g) { median(dat$threshold[dat$test == g], na.rm = TRUE)})
    names(eval_threshold) <- test
  }
  ### check  
  args <- list(smallest = smallest,
               largest = largest,
               eval_threshold = eval_threshold)
  
  for (arg in names(args)) {
    x <- args[[arg]]
    if (!is.list(x) || is.null(names(x)) || anyDuplicated(names(x)) || !setequal(names(x), test)) {
      stop(sprintf("'%s' must be a named list matching test levels.", arg))}
    
    if (any(!vapply(x, function(z) { is.numeric(z) && length(z) >= 1L && all(is.finite(z)) && all(z > 0)}, logical(1)))) {
      stop(sprintf("'%s' must contain positive finite numeric values.", arg ))}
  }
  
  # Reorder lists to match test levels
  smallest <- smallest[test]
  largest <- largest[test]
  eval_threshold <- eval_threshold[test]
  # Smallest and largest must be scalar per test
  if (any(lengths(smallest) != 1L) || any(lengths(largest) != 1L)) {
    stop("'smallest' and 'largest' must contain one value per test.")
  }
  
  # Check bounds
  for (g in test) {
    if (smallest[[g]] >= largest[[g]]) {
      stop(sprintf("'smallest' must be smaller than 'largest' in test '%s'.",g))
    }
    if (any(eval_threshold[[g]] < smallest[[g]] |
            eval_threshold[[g]] > largest[[g]])) {
      stop(sprintf("'eval_threshold' is outside the bounds in test '%s'.",g))}
  }
  
  ##
  for ( j in seq_along(test)) {
    g          <- test[j]
    datg       <- dat[dat$test==g,]
    datg$study <- droplevels(datg$study)
    res[[j]]   <- restructure_data(data = datg,
                                   TP = TP,
                                   FP = FP,
                                   FN = FN,
                                   TN = TN,
                                   study = study,
                                   threshold = threshold,
                                   testdirection = testdirection,
                                   smallest = smallest[[g]],
                                   largest = largest[[g]])
  }
  
  init  <- lapply(res,function(x) { initHoyerAFT( restructured = x$restructured, dist = dist ) } )
  init2 <- do.call(rbind,init)
  rownames(init2) <- test
  
  restructured  <- lapply(seq_along(res), function(j) {x <- res[[j]]$restructured; x$test <- test[j]; x} )
  restructured2 <- do.call(rbind, restructured)
  
  original  <- lapply(seq_along(res), function(j) { x <- res[[j]]$original; x$test <- test[j]; x })
  original2 <- do.call(rbind,original)
  
  res2 <- list(restructured=restructured2,
               original=original2)
  
  fit <- fitHoyerNMAAFT(res2,init2,
                        eval_threshold=eval_threshold,
                        conflevel=conflevel,
                        constrain=constrain,
                        roc_constrain=roc_constrain,
                        tau_variances=tau_variances,
                        tau_constrain=tau_constrain,
                        verbose=verbose,
                        control=control)
  
  return(fit)
}



#' Fit Threshold-Based Bivariate Time-to-Event NMA Model (HoyerAFT)
#'
#' Fits a bivariate accelerated failure time (AFT) network
#' meta-analysis model for diagnostic test accuracy (DTA)
#' using interval-censored likelihoods and Template Model
#' Builder (TMB).
#'
#' The model estimates test-specific location and scale
#' parameters with correlated shared study-level random
#' effects and independent study-test-arm random effects.
#'
#' The model reports logit-survival quantities, which
#' correspond to sensitivity and false-positive rate for
#' \code{testdirection = "greater"}, and to false-negative
#' rate and specificity for \code{testdirection = "less"}.
#'
#' @param data A list containing:
#' \describe{
#' \item{restructured}{
#' Combined interval-formatted data with study and
#' diagnostic test identifiers.
#' }
#' \item{original}{
#' Processed original data containing study and test
#' identifiers and derived diagnostic accuracy measures.
#' }
#' }
#'
#' The list is typically constructed internally by
#' \code{\link{fitHoyerNMA}}.
#'
#' @param init A data frame of test-specific initial
#' parameter values obtained by applying
#' \code{\link{initHoyerAFT}} separately to each test.
#'
#' The data frame must contain one row per test
#' and the columns:
#' \itemize{
#' \item \code{beta0_init}
#' \item \code{lambda0_init}
#' \item \code{beta1_init}
#' \item \code{lambda1_init}
#' \item \code{su0_init}
#' \item \code{su1_init}
#' \item \code{coru0u1_init}
#' \item \code{distcode}
#' }
#'
#' Row names must correspond to the diagnostic test labels.
#'
#' @param conflevel Confidence level for confidence
#' intervals for sensitivity and specificity at the
#' selected thresholds. Defaults to \code{0.95}.
#'
#' @param eval_threshold Named list containing one or more
#' positive numeric evaluation thresholds for each test.
#' List names must match the test labels in \code{init}.
#'
#' @param constrain Optional character string specifying constraints
#' on the shared study-level covariance structure:
#' \describe{
#' \item{\code{NULL}}{All covariance parameters are estimated. Default.}
#' \item{"rho"}{The study-level correlation is fixed at zero.}
#' \item{"su0"}{The non-diseased study-level standard deviation
#' is constrained to approximately zero, with zero correlation.}
#' \item{"su1"}{The diseased study-level standard deviation
#' is constrained to approximately zero, with zero correlation.}
#' \item{"all"}{Both study-level standard deviations are constrained
#' to approximately zero, with zero correlation.}
#' }
#'
#' @param roc_constrain Optional character string specifying
#' constraints on the test-specific fixed-effect
#' distributional parameters:
#' \describe{
#' \item{\code{NULL}}{
#' No constraints on the test-specific fixed-effect
#' parameters. Default.
#' }
#' \item{"roc"}{
#' Constrains the ROC parameters
#' \eqn{\log(\lambda_{0k}/\lambda_{1k})} and
#' \eqn{(\beta_{1k}-\beta_{0k})/\lambda_{1k}}
#' to be common across tests, resulting in
#' identical fixed-effect ROC curves.
#' }
#' \item{"all"}{
#' Constrains all test-specific location and
#' distributional scale parameters to be common.
#' }
#' }
#'
#' @param tau_variances Character string specifying the arm-level
#' variance structure:
#' \describe{
#' \item{"common"}{Common arm-level standard deviations
#' \eqn{\tau_0} and \eqn{\tau_1} across tests. Default.}
#' \item{"unequal"}{Separate arm-level standard deviations
#' \eqn{\tau_{0k}} and \eqn{\tau_{1k}} for each test.}
#' }
#' 
#' @param tau_constrain Optional character vector specifying arm-level
#'   variance components to be fixed at zero.
#'
#'   Allowed values are:
#'   \describe{
#'     \item{\code{NULL}}{
#'       Both arm-level variance components, \eqn{\tau_0^2} and
#'       \eqn{\tau_1^2}, are estimated. This is the default.
#'     }
#'     \item{\code{"tau0"}}{
#'       The arm-level variance \eqn{\tau_0^2}, is fixed at zero.
#'     }
#'     \item{\code{"tau1"}}{
#'       The arm-level variance \eqn{\tau_1^2}, is fixed at zero.
#'     }
#'   }
#'
#'   Both arm-level variance components may be fixed at zero by specifying
#'   \code{tau_constrain = c("tau0", "tau1")}. In that case, all
#'   residual heterogeneity among study-test arms is removed, while the
#'   shared study-level variance-covariance structure remains.
#'
#' @param verbose Whether TMB optimization output
#' should be printed. Defaults to \code{FALSE}.
#' 
#' @param control A list of control parameters passed to
#' \code{\link[stats]{nlminb}}. Defaults to \code{list()},
#' which uses the optimizer's default settings.
#'
#' @details
#'
#' The function constructs a joint interval-censored
#' likelihood for multiple diagnostic tests evaluated
#' across studies.
#'
#' The location parameters are
#'
#' \deqn{
#' \eta_{0ik} = \beta_{0k} + u_{0i} + \delta_{0ik}
#' }
#'
#' and
#'
#' \deqn{
#' \eta_{1ik} = \beta_{1k} + u_{1i} + \delta_{1ik}.
#' }
#'
#' The shared study-level random effects follow a
#' bivariate normal distribution with covariance matrix
#' \eqn{\Sigma}.
#'
#' The independent arm-level random effects have
#' standard deviations \eqn{\tau_{0k}} and \eqn{\tau_{1k}}.
#'
#' The resulting model estimates:
#' \itemize{
#' \item Test-specific location parameters
#' \item Test-specific distributional scale parameters
#' \item Two shared study-level standard deviations
#' \item One shared study-level correlation
#' \item Test-specific arm-level standard deviations
#' }
#'
#' Study-level and arm-level random effects are integrated
#' out using the Laplace approximation implemented in TMB.
#'
#' Model fitting is performed using \code{nlminb}.
#' Standard errors are obtained using
#' \code{TMB::sdreport}.
#'
#' Positive scale parameters and random-effect standard
#' deviations are estimated on the logarithmic scale.
#' The study-level correlation is estimated using a
#' transformed hyperbolic tangent parameterization.
#'
#' Evaluation thresholds are flattened into a single
#' vector with corresponding test indices, allowing
#' different numbers of evaluation thresholds across tests.
#'
#' @return
#' An object of class \code{"HoyerNMAAFT"},
#' inheriting from \code{"HoyerAFT"} and
#' \code{"DTAmodel"}, containing:
#' \describe{
#' \item{data}{Processed original data}
#' \item{restructured}{Combined interval-formatted data}
#' \item{fit}{Optimization output from \code{nlminb}}
#' \item{sdreport}{TMB report object from \code{sdreport}}
#' \item{sdreport2}{Summary of reported parameters}
#' \item{distcode}{Distribution code used in the model}
#' \item{sensspec}{Test-specific sensitivity and
#' specificity estimates at the selected thresholds}
#' \item{tests}{Diagnostic test labels}
#' \item{constrain}{Selected study-level covariance constraint.}
#' \item{roc_constrain}{Selected constraint on the
#' test-specific fixed-effect parameters}
#' \item{tau_constrain}{Arm-level variance components fixed at
#'   zero}
#'   }
#'
#' @references
#' Hoyer, A., Hirt, S., Kuss, O. (2018).
#' Meta-analysis of full ROC curves using bivariate
#' time-to-event models for interval-censored data.
#' \emph{Research Synthesis Methods}, 9(1), 62-72.
#' \doi{10.1002/jrsm.1273}
#' 
#' Nyaga, V. N., Aerts, M., & Arbyn, M. (2018).
#' ANOVA model for network meta-analysis of diagnostic test accuracy data.
#' \emph{Statistical Methods in Medical Research}, 27(6), 1766--1784.
#' \doi{10.1177/0962280216669182}
#'
#' @seealso
#' \code{\link{fitHoyerNMA}},
#' \code{\link{fitHoyerAFT}},
#' \code{\link{initHoyerAFT}},
#' \code{\link{restructure_data}}
#'
#' @importFrom TMB MakeADFun sdreport
#' @importFrom stats nlminb
#'
#' @export
fitHoyerNMAAFT <- function(data, 
                           init, 
                           conflevel=0.95, 
                           eval_threshold, 
                           constrain=NULL,
                           roc_constrain=NULL,
                           tau_variances=c("common","unequal"),
                           tau_constrain=NULL,
                           verbose=FALSE,
                           control=list()) {
  
  tau_variances <- match.arg(tau_variances)
  allowed_roc_constraints <- c("roc", "all")
    if (!is.null(roc_constrain)) {
    if (!is.character(roc_constrain) ||
        length(roc_constrain) != 1L ||
        is.na(roc_constrain) ||
        !roc_constrain %in% allowed_roc_constraints) {
      stop(
        "'roc_constrain' must be one of: ",
        paste(shQuote(allowed_roc_constraints), collapse = ", "),
        " or NULL."
      )
    }
  }
  allowed_tau_constraints <- c(
    "tau0",
    "tau1"
  )
  if (length(tau_constrain) == 0L) {
    tau_constrain <- NULL
  }
  if (!is.null(tau_constrain)) {
    if (!is.character(tau_constrain)) {
      stop("'tau_constrain' must be a character vector or NULL."
      )
    }
    
    tau_constrain <- unique(tau_constrain)
    
    invalid_tau_constraints <- setdiff(
      tau_constrain,
      allowed_tau_constraints
    )
    
    if (length(invalid_tau_constraints) > 0L) {
      stop(
        "Unknown arm-level variance constraint(s): ",
        paste(invalid_tau_constraints, collapse = ", "),
        ". Allowed values are 'tau1' and 'tau0'."
      )
    }
  }
  ##
  allowed_constraints <- c(
    "rho",
    "su0",
    "su1",
    "all"
  )
  
  if (!is.null(constrain)) {
    if (!is.character(constrain) ||
        length(constrain) != 1L ||
        is.na(constrain) ||
        !constrain %in% allowed_constraints) {
      stop(
        "'constrain' must be one of: ",
        paste(shQuote(allowed_constraints), collapse = ", "),
        " or NULL."
      )
    }
  }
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
  
  if (!is.list(eval_threshold)) {
    stop("'eval_threshold' must be a named list.")
  }
  
  if (!is.numeric(conflevel) || length(conflevel) != 1L ||
      conflevel <= 0 || conflevel >= 1) {
    stop("conflevel must be a single number in (0, 1).")
  }
  
  test       <- rownames(init)
  ntest      <- length(test)
  eval_threshold <- eval_threshold[test]
  
  threshold_tmb      <- unlist(eval_threshold,use.names=FALSE)
  threshold_test_tmb <- rep(seq_along(test)-1,lengths(eval_threshold))
  
  study_factor <- factor(datar$study)
  test_factor  <- factor(datar$test,levels = test)
  if (anyNA(test_factor)) {stop("Test labels do not match initialization.")}
  study_arm <- factor(paste0(study_factor,"//",test_factor))
  narm      <- nlevels(study_arm)
  arm_test  <- test_factor[match(levels(study_arm), as.character(study_arm))]
  
  # Prepare TMB data
  dat2 <- list(
    lowerB    = datar$lowerB,
    upperB    = datar$upperB,
    events0   = datar$events0,
    events1   = datar$events1,
    threshold = threshold_tmb,
    threshold_test = threshold_test_tmb,
    ctype     = as.integer(datar$ctype),
    study     = as.integer(factor(datar$study)) - 1,
    test      = as.integer(test_factor) - 1,
    arm       = as.integer(study_arm) - 1,
    arm_test  = as.integer(arm_test) - 1,
    nstudy    = length(unique(datar$study)),
    ntest     = ntest,
    narm      = narm,
    dist      = init$distcode[1]
  )
  
  init_ratio   <- log(init$lambda0_init/init$lambda1_init)
  init_delta   <- (init$beta1_init - init$beta0_init) / init$lambda1_init
  log_su0_init <- mean(log(init$su0_init))
  log_su1_init <- mean(log(init$su1_init))
  sigma_fraction <- 0.7
  
  # Parameters
  parameters <- list(
    beta0       = init$beta0_init,
    log_lambda1 = log(init$lambda1_init),
    log_ratio   = init_ratio,
    delta       = init_delta,
    log_su0     = log_su0_init+0.5*log(sigma_fraction),
    log_su1     = log_su1_init+0.5*log(sigma_fraction),
    rho_trans   = mean(atanh(init$coru0u1_init)),
    log_tau0    = rep(log_su0_init+0.5*log(1-sigma_fraction),ntest),
    log_tau1    = rep(log_su1_init+0.5*log(1-sigma_fraction),ntest),
    u0 = rep(0, dat2$nstudy),
    u1 = rep(0, dat2$nstudy),
    delta0 = rep(0, dat2$narm),
    delta1 = rep(0, dat2$narm)
  )
  
  map <- list()
  if(!is.null(roc_constrain)){
    if (roc_constrain == "roc") {
      map$log_ratio <- factor(rep(1, ntest))
      map$delta     <- factor(rep(1, ntest))
    }
    if (roc_constrain == "all"){
      map$beta0       <- factor(rep(1, ntest))
      map$log_lambda1 <- factor(rep(1, ntest))
      map$log_ratio   <- factor(rep(1, ntest))
      map$delta       <- factor(rep(1, ntest))
    }
  }
  
  if (tau_variances == "common") {
    map$log_tau0 <- factor(rep(1, ntest))
    map$log_tau1 <- factor(rep(1, ntest))
  }
  
  if (!is.null(tau_constrain)) {
    if ("tau0" %in% tau_constrain) {
      parameters$log_tau0 <- rep(log(.Machine$double.eps),ntest)
      map$log_tau0        <- factor(rep(NA,ntest))
    }
    if ("tau1" %in% tau_constrain) {
      parameters$log_tau1 <- rep(log(.Machine$double.eps),ntest)
      map$log_tau1        <- factor(rep(NA,ntest))
    }
  }
  
  if (!is.null(constrain)) {
    if (constrain == "rho") {
      parameters$rho_trans <- 0
      map$rho_trans <- factor(NA)
    }
    if (constrain == "su0") {
      parameters$log_su0   <- log(.Machine$double.eps)
      parameters$rho_trans <- 0
      map$log_su0   <- factor(NA)
      map$rho_trans <- factor(NA)
    }
    if (constrain == "su1") {
      parameters$log_su1   <- log(.Machine$double.eps)
      parameters$rho_trans <- 0
      map$log_su1 <- factor(NA)
      map$rho_trans <- factor(NA)
    }
    if (constrain == "all") {
      parameters$log_su0   <- log(.Machine$double.eps)
      parameters$log_su1   <- log(.Machine$double.eps)
      parameters$rho_trans <- 0
      map$log_su0   <- factor(NA)
      map$log_su1   <- factor(NA)
      map$rho_trans <- factor(NA)
    }
  }
  
  dat2$model <- "HoyerNMA"
  
  # TMB objective
  obj <- TMB::MakeADFun(data=dat2,
                        parameters=parameters,
                        random = c("u0", "u1", "delta0", "delta1"),
                        map = map,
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
  rep1 <- summary(rep, select = "report")
  rep2 <- rename_hoyernma_rows(rep1,test)
  
  # Get sensitivities and specificities at the thresholds
  sesp <- getHoyerSESP(rep2, 
                       dat2$threshold, 
                       testdir=testdir, 
                       conflevel=conflevel)
  sesp$test <- rep(test,lengths(eval_threshold))
  sesp <- sesp[,c("test","threshold","conflevel",
                  "Sens","SensCI_Lower","SensCI_Upper",
                  "Spec","SpecCI_Lower","SpecCI_Upper")]
  # Result object
  res <- list(
    data         = datao,
    restructured = datar,
    fit          = fit,
    sdreport     = rep,
    sdreport2    = rep2,
    distcode     = dat2$dist,
    sensspec     = sesp,
    tests        = test,
    constrain    = constrain,
    roc_constrain= roc_constrain,
    tau_constrain= tau_constrain
  )
  
  # Assign class
  class(res) <- c("HoyerNMAAFT","HoyerAFT","DTAmodel")
  
  return(res)
}


#' @keywords internal
#' @noRd
rename_hoyernma_rows <- function(ss, lsub) {
  rn <- rownames(ss)
  params <- c("beta0", "beta1","lambda0", "lambda1","log_ratio","delta","tau0","tau1")
  for (p in params) {
    i <- which(rn == p)
    rn[i] <- paste0(p, "_", lsub)
  }
  rownames(ss) <- rn
  ss
}

#' @rdname logLik.dtametaTMB
#' @export
logLik.HoyerNMAAFT <- function(object, ...) {
  structure(
    -object$fit$objective,
    class = "logLik",
    df = length(object$fit$par),
    nobs = nrow(unique(object$data[c("study", "test")]))
  )
}

#' Print Method for Hoyer NMA Objects
#'
#' Displays a concise summary of a fitted Hoyer NMA AFT model, including
#' distribution, number of studies, convergence status, and likelihood-based fit statistics.
#'
#' @param x An object of class \code{"HoyerNMAAFT"}.
#' @param ... Further arguments (unused).
#' @return
#' Invisibly returns the input object.
#' @seealso \code{\link{summary.HoyerNMAAFT}}
#' @method print HoyerNMAAFT
#' @export
print.HoyerNMAAFT <- function(x, ...) {
  
  cat("\n", "Hoyer NMA Model", "\n", sep = "")
  cat(strrep("-", nchar("Hoyer NMA Model")), "\n\n", sep = "")
  
  dist_name <- switch(as.character(x$distcode),
                      "1" = "Weibull",
                      "2" = "Lognormal",
                      "3" = "Loglogistic",
                      "Unknown")
  
  n_study   <- length(unique(x$restructured$study))
  n_test    <- length(unique(x$restructured$test))
  n_arm     <- nrow(unique(x$restructured[,c("study","test")]))
  converged <- x$fit$convergence == 0
  pdHess    <- x$sdreport$pdHess
  ll        <- logLik(x)
  
  cat("Number of studies :", n_study, "\n")
  cat("Number of tests   :", n_test, "\n")
  cat("Number of arms    :", n_arm, "\n")
  cat("Optimizer         :", if (converged) "Converged" else "Not converged", "\n")
  cat("Hessian           :", if (pdHess) "Positive definite" else "Not positive definite", "\n")
  cat("Max |grad|        :", max(abs(x$sdreport$gradient.fixed)), "\n")
  cat("-2 log likelihood :", round(-2 * as.numeric(ll), 3),"( df =", attr(ll, "df"), ")\n")  
  cat("AIC               :", round(AIC(x), 3), "\n")
  cat("BIC               :", round(BIC(x), 3), "\n")
  cat("\n")
  cat("Distribution      :", dist_name, "\n")
  cat("Test direction    :", unique(x$data$testdirection), "\n")
  
  cat("\nUse summary() for parameter estimates.\n")
  
  invisible(x)
}


#' Summary Method for Hoyer NMA Objects
#'
#' Extracts and returns the summary information stored in a fitted
#' \code{HoyerNMAAFT} model object.
#'
#' This method is part of the standard S3 \code{summary()} generic and
#' provides access to summary statistics computed from the fitted model,
#' as stored in the \code{sdreport2} and \code{sensspec} component of the object.
#'
#' @param object An object of class \code{"HoyerNMAAFT"}, typically the result
#'   of a call to \code{\link{fitHoyerNMAAFT}}.
#' @param ... Additional arguments (currently unused).
#'
#' @return A list of class \code{"summary.HoyerNMAAFT"} with two data frames containing summary statistics derived
#'   from the fitted model.
#' \itemize{
#'   \item \code{sdreport2}: Parameter estimates with standard errors as returned from TMB reported parameters.
#'   \item \code{sensspec}: Estimated sensitivity and specificity with confidence intervals at the specified thresholds.
#'   \item \code{tests}: Test names.
#' }
#'
#' @seealso \code{\link{fitHoyerNMA}} \code{\link{fitHoyerNMAAFT}}
#'
#' @export
summary.HoyerNMAAFT <- function(object, ...) {
  ret <- list(sdreport2=object$sdreport2,
              sensspec=object$sensspec,
              tests=object$tests)
  class(ret) <- c("summary.HoyerNMAAFT","summary.HoyerAFT","summary.DTAmodel")
  return(ret)
}



#' Plot Results from a Hoyer NMA Model
#'
#' Produces summary ROC plots for objects of class
#' \code{"HoyerNMAAFT"} obtained from
#' \code{\link{fitHoyerNMA}}. The plot displays
#' study-level estimates of sensitivity and specificity,
#' stratified by test, together with test-specific
#' summary ROC curves derived from the fitted accelerated
#' failure time (AFT) model.
#'
#' @param x An object of class \code{"HoyerNMAAFT"},
#' as returned by \code{\link{fitHoyerNMA}}.
#'
#' @param symbol Character vector specifying the symbols
#' used for study-level estimates of the tests.
#' One can choose \code{"rectangle"}, \code{"ellipse"},
#' \code{"diamond"}, \code{"triangle"}, \code{"cross"},
#' \code{"plus"}, or \code{"star"}.
#' If \code{NULL}, symbols are generated automatically.
#'
#' @param scale Numeric scaling factor controlling
#' study-symbol dimensions. The default is \code{0.02}.
#' Values below or above the default decrease or increase
#' all symbol dimensions proportionally. Relative adjustments
#' can be specified directly, for example,
#' \code{scale = 0.02 * 0.3} produces marker dimensions
#' equal to 30 percent of the default.
#'
#' @param size Character string controlling display of
#' study-level point estimates:
#' \describe{
#' \item{"equal"}{
#' All study estimates are shown with equal size. Default.
#' }
#' \item{"sampsize"}{
#' Horizontal and vertical symbol dimensions are proportional
#' to the relative numbers of non-diseased and diseased
#' participants, respectively.
#' }
#' \item{"se"}{
#' Horizontal and vertical symbol dimensions are proportional
#' to normalized approximate inverse standard errors of
#' observed logit specificity and logit sensitivity,
#' respectively.
#' }
#' \item{"sampsize_revman"}{
#' RevMan-style sample-size scaling. Horizontal and vertical
#' symbol dimensions are based on the square roots of the
#' numbers of non-diseased and diseased participants,
#' respectively. A common analysis-specific scaling constant
#' is chosen so that the average larger dimension measure
#' across studies equals nine before adding the fixed
#' baseline dimension.
#' }
#' \item{"se_revman"}{
#' RevMan-style inverse-standard-error scaling. Horizontal
#' and vertical symbol dimensions are based on approximate
#' inverse standard errors of observed logit specificity
#' and logit sensitivity, respectively. A common
#' analysis-specific scaling constant is chosen so that
#' the average larger dimension measure across studies
#' equals nine before adding the fixed baseline dimension.
#' }
#' }
#'
#' @param HSROC If \code{TRUE}, test-specific summary
#' ROC curves are added to the plot. Default is \code{TRUE}.
#'
#' @param thresholdrange Threshold ranges over which the
#' test-specific summary ROC curves are plotted.
#' Can be specified as:
#' \describe{
#' \item{\code{NULL}}{
#' The minimum and maximum observed thresholds are used
#' separately for each test. Default.
#' }
#' \item{Numeric vector}{
#' A numeric vector of length two specifying a common
#' threshold range for all tests.
#' }
#' \item{Named list}{
#' A named list containing a numeric vector of length two
#' for each test. The names must match the test
#' levels. This allows different threshold ranges for
#' different diagnostic tests.
#' }
#' }
#' All threshold ranges must contain two increasing,
#' positive, finite values.
#'
#' @param col Vector of colours used for test-specific
#' summary ROC curves and study-level point estimates.
#' If \code{NULL}, colours are generated automatically.
#'
#' @param main Character string giving the main title
#' of the plot. Defaults to
#' \code{"Diagnostic Test Accuracy Network Meta-Analysis"}.
#'
#' @param studyCI Whether study-level confidence intervals
#' should be displayed for the observed sensitivity and
#' specificity estimates. Defaults to \code{FALSE}.
#'
#' @param conflevel Confidence level for the study-level
#' confidence intervals. Default is \code{0.95}.
#'
#' @param studylabels Whether study identifiers should
#' be displayed next to the study-level estimates.
#' Defaults to \code{FALSE}.
#'
#' @param legend Whether the explanatory legend should
#' be displayed. Default is \code{TRUE}.
#'
#' @param nudge_legend Numeric horizontal offset for the
#' test legend. More negative values move the legend
#' further right, outside the plotting area. Values closer
#' to zero move it closer to the panel.
#' Default is \code{-0.4}.
#'
#' @param ... Additional graphical arguments
#' (currently unused).
#'
#' @details
#'
#' The plot is constructed on the ROC scale with sensitivity
#' on the y-axis and specificity on the x-axis, displayed
#' in decreasing order from 1 to 0.
#'
#' Study-specific estimates are displayed using
#' test-specific symbols and colours.
#'
#' The following elements are shown:
#' \itemize{
#' \item Study-level sensitivity and specificity estimates
#' stratified by test.
#' \item Symbols representing observed operating points,
#' with dimensions determined by the selected sizing method.
#' \item Dashed lines connecting observed operating points
#' across thresholds within each study.
#' \item Test-specific summary ROC curves derived
#' from the fitted AFT model.
#' \item A legend identifying the tests.
#' }
#'
#' The summary ROC curves are constructed from the
#' test-specific location and scale parameters
#' of the fitted model.
#'
#' Three parametric distributions are supported:
#' \itemize{
#' \item Weibull
#' \item Lognormal
#' \item Loglogistic
#' }
#'
#' For tests where larger values indicate disease
#' (\code{testdirection = "greater"}), sensitivity and
#' false-positive rate are calculated from the fitted
#' survival functions.
#'
#' For tests where smaller values indicate disease
#' (\code{testdirection = "less"}), the corresponding
#' cumulative distribution functions are used.
#'
#' The summary ROC curves represent the test-specific
#' fitted distributions evaluated at zero random effects.
#' They do not incorporate prediction intervals arising
#' from between-study heterogeneity.
#'
#' The argument \code{thresholdrange} controls the range
#' used to draw the ROC curves. It is independent of
#' \code{eval_threshold} in \code{\link{fitHoyerNMA}},
#' which specifies thresholds for reporting sensitivity
#' and specificity estimates with confidence intervals.
#'
#' @return
#' No return value. Called for its side effect of
#' producing a plot.
#'
#' @seealso
#' \code{\link{fitHoyerNMA}},
#' \code{\link{fitHoyer}}
#'
#' @method plot HoyerNMAAFT
#' @importFrom graphics legend lines par
#' @importFrom grDevices adjustcolor
#' @importFrom stats plogis pnorm
#' @export
plot.HoyerNMAAFT <- function(x,
                             symbol=NULL,
                             scale=0.02, 
                             size=c("equal","sampsize","se","sampsize_revman","se_revman"),
                             HSROC=TRUE,
                             thresholdrange=NULL,
                             col=NULL,
                             main="Diagnostic Test Accuracy Network Meta-Analysis",
                             studyCI=FALSE,
                             conflevel=0.95,
                             studylabels=FALSE,
                             legend=TRUE,
                             nudge_legend = -0.4,
                             ...) {
  if (!is.numeric(conflevel) || length(conflevel) != 1L ||
      conflevel <= 0 || conflevel >= 1) {
    stop("conflevel must be a single number in (0, 1).")
  }
  size <- match.arg(size)
  HH   <- x$data
  testdir <- unique(HH$testdirection)
  if (length(testdir) != 1L) stop("testdirection must be unique")
  test  <- x$tests
  ntest <- length(test)
  if (!is.null(thresholdrange)) {
    if (is.list(thresholdrange)) {
      if (is.null(names(thresholdrange)) || anyDuplicated(names(thresholdrange)) || !setequal(names(thresholdrange), test)) {
        stop("'thresholdrange' must be a named list ","matching the test levels.")
      }
      thresholdrange <- thresholdrange[test]
      valid <- vapply(thresholdrange, function(z) { is.numeric(z) &&
          length(z) == 2L &&
          all(is.finite(z)) &&
          all(z > 0) &&
          z[1] < z[2]},
          logical(1))
      if (!all(valid)) {
        stop("Each test threshold range must contain ","two increasing positive finite values.")
      }
    } else {
      if (!is.numeric(thresholdrange) ||
          length(thresholdrange) != 2L ||
          any(!is.finite(thresholdrange)) ||
          any(thresholdrange <= 0) ||
          thresholdrange[1] >= thresholdrange[2]) {
        stop("'thresholdrange' must contain ", "two increasing positive finite values.")}
    }
  }
  aes  <- validateSubgroupAesthetics(col = col, symbol = symbol, nsub = ntest)
  col  <- aes$col
  col2 <- aes$col2
  symbols2 <- aes$symbols2
  symb <- integer(ntest)
  ###
  oldpar <- par(no.readonly = TRUE)
  on.exit(par(oldpar))
  par(mar = c(5, 4, 4, 10),pty = "s")
  plot_SESPGRID(main = main)
  warn_unestimable_sroc_points(HH)
  pct <- getWEIGHTS(xdata = HH,size = size)
  # Plot study level estimates 
  for (i in seq_along(test)) {
    sg <- as.character(HH$test) == test[i]
    xspec <- HH$spec[sg]
    xsens <- HH$sens[sg]
    pctsp <- pct$sp[sg]
    pctse <- pct$se[sg]
    xstud <- HH$study[sg]
    xdata <- HH[sg, , drop = FALSE]
    symb[i] <- plotStudyLevelEstimates(xsens = xsens,
                                       xspec = xspec,
                                       xstud = xstud,
                                       xdata = xdata,
                                       symbol = symbols2[i],
                                       pctse = pctse,
                                       pctsp = pctsp,
                                       scale = scale,
                                       col = col2[i],
                                       conflevel = conflevel,
                                       studyCI = studyCI,
                                       studylabels = studylabels,
                                       LCA = FALSE)}
  # Add lines
  for (i in seq_along(test)) {
    sg <- as.character(HH$test) == test[i]
    studies <- unique(HH$study[sg])
    for (st in studies) {
      d <- HH[sg & HH$study == st,,drop = FALSE]
      d <- d[order(d$threshold),,drop = FALSE]
      graphics::lines(d$fpr,d$sens,col = grDevices::adjustcolor(col[i],alpha.f = 0.5),lty = 3,lwd = 1)
    }
  }
  ### Plot meta-analytical summary ROC curve
  if (isTRUE(HSROC)) {
    for (i in seq_along(test)) {
      g <- test[i]
      beta0   <- x$sdreport2[paste0("beta0_", g), "Estimate"]
      beta1   <- x$sdreport2[paste0("beta1_", g), "Estimate"]
      lambda0 <- x$sdreport2[paste0("lambda0_", g), "Estimate"]
      lambda1 <- x$sdreport2[paste0("lambda1_", g), "Estimate"]
      # Threshold range for test
      if (is.null(thresholdrange)) {
        th <- HH$threshold[as.character(HH$test) == g]
        minth <- min(th, na.rm = TRUE)
        maxth <- max(th, na.rm = TRUE)
      } else if (is.list(thresholdrange)) {
        minth <- thresholdrange[[g]][1]
        maxth <- thresholdrange[[g]][2]
      } else {
        minth <- thresholdrange[1]
        maxth <- thresholdrange[2]
      }
      xx <- exp(seq(log(minth),log(maxth),length.out = 1000))
      # Survival probabilities
      if (x$distcode == 1) {
        S0 <- exp(-(xx * exp(-beta0))**(1 / lambda0))
        S1 <- exp(-(xx * exp(-beta1))**(1 / lambda1))
      } 
      if (x$distcode == 2) {
        S0 <- 1 - stats::pnorm((log(xx) - beta0) / lambda0)
        S1 <- 1 - stats::pnorm((log(xx) - beta1) / lambda1)
      } 
      if (x$distcode == 3) {
        S0 <- stats::plogis((beta0 - log(xx)) / lambda0)
        S1 <- stats::plogis((beta1 - log(xx)) / lambda1)
      } 
      # Test direction
      if (testdir == "greater") {
        roc_points <- data.frame(fpr = S0,sens = S1)
      }
      if (testdir == "less") {
        roc_points <- data.frame(fpr = 1 - S0, sens = 1 - S1)
      }
      graphics::lines(roc_points$fpr,roc_points$sens,col = col[i],lwd = 2)
    }
  }
  ##########
  if(isTRUE(HSROC)){
    # Add the legend
    if(isTRUE(legend)){
      graphics::legend("bottomright",
                       bty ="n",
                       legend = c(NA,"HSROC curve","Study estimates"),
                       pch = c(NA,NA,symb[1]),
                       lty = c(NA,1,NA),
                       lwd = c(NA,2,NA),
                       col = c(NA,"black","darkgray"))
    }
  }
  graphics::legend("right",
                   inset = c(nudge_legend, 0),
                   legend = test,
                   col    = col,
                   pch = symb,
                   xpd = TRUE,
                   cex = 1.2,
                   bty = "n")
  invisible(NULL)
}


#' Coupled Forest Plot for Diagnostic Test Accuracy Meta-Analysis
#'
#' Provides coupled forest plots of sensitivities and specificities
#' with Clopper-Pearson confidence limits.
#' 
#' @param x Object of class \code{"HoyerNMAAFT"}
#' @param conflevel Confidence level for confidence intervals. Default is 0.95.
#' @param test_label Column name for the tests. Defaults to \code{"Test"}.
#' @param ... Additional graphical arguments (not currently in use)
#'
#' @method forest HoyerNMAAFT
#' @importFrom forestploter forest edit_plot
#' @importFrom grid unit
#' @importFrom stats qbeta
#' @return
#' Invisibly returns a \code{forestploter} object. Users may further modify the plot
#' using \code{forestploter} functions before printing or exporting.
#' @export
forest.HoyerNMAAFT <- function(x,conflevel=0.95, test_label="Test",...) {
  if (!is.numeric(conflevel) || length(conflevel) != 1L ||
      conflevel <= 0 || conflevel >= 1) {
    stop("conflevel must be a single number in (0, 1).")
  }
  ss <- getForestSensSpec(xdata=x$data,conflevel=conflevel)
  
  XP <- ss$XP
  XP <- XP[base::order(as.character(XP$study),XP$test,XP$threshold), ]
  dt <- XP[, c("study","test","threshold", "TP","FP","FN","TN","senslabel", "speclabel")]
  dt$study <- as.character(dt$study)
  dt$study[duplicated(dt$study)] <- " "
  
  dt$" "    <- " "
  dt$fsens  <- paste(rep(" ",18),collapse=" ")
  dt$a      <- " "
  dt$fspec  <- paste(rep(" ",18),collapse=" ")  
  cc <- colnames(dt) 
  colnames(dt) <- c("Study",test_label,"Threshold",cc[4:7],
                    ss$senslab,ss$speclab," ",ss$senslab," ",ss$speclab)
  
  getForestPlot(dt=dt,XP=XP,r=2)
}
