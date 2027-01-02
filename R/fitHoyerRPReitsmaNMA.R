#' Fit Hybrid Hoyer Royston-Parmar and Reitsma Network Meta-Analysis
#'
#' Fits a hybrid bivariate diagnostic test accuracy (DTA)
#' network meta-analysis model combining threshold-based
#' Royston-Parmar models for continuous/ordinal diagnostic
#' tests with Reitsma-type models for binary diagnostic tests.
#'
#' @description
#' This is a high-level wrapper that performs the full workflow
#' for fitting the Hoyer Royston-Parmar network meta-analysis model:
#' \enumerate{
#' \item Restructuring threshold-based data separately for each test
#' \item Estimation of test-specific initial parameter values
#' \item Combining the interval-censored and binary diagnostic accuracy data
#' \item Construction of study-level and study-test-arm identifiers
#' \item Model fitting via likelihood maximization
#' }
#'
#' Continuous and ordinal tests are modelled using flexible Royston-Parmar
#' logit-CDF models with restricted cubic splines, whereas binary tests
#' are modelled using threshold-independent bivariate logistic models.
#'
#' Between-study heterogeneity is decomposed into correlated
#' shared study-level random effects and independent
#' study-test-arm random effects.
#'
#' @param data A data frame containing diagnostic test accuracy
#' data at multiple thresholds and binary diagnostic tests.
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
#' @param testtype Diagnostic test type (column name).
#' Must contain \code{"continuous"} or \code{"binary"}.
#' Ordinal tests are specified as \code{"continuous"}, using
#' their ordered category thresholds.
#' Each diagnostic test must have exactly one type.
#'
#' @param threshold Observed threshold value (column name).
#' Thresholds must be positive and unique within each
#' study-test combination.
#'
#' @param smallest Named list containing one positive numeric
#' lower bound for each continuous/ordinal test. Each value must be smaller
#' than the minimum observed threshold for that test.
#' List names must match the test levels.
#'
#' @param largest Named list containing one positive numeric
#' upper bound for each continuous/ordinal test. Each value must be greater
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
#' be evaluated for each continuous/ordinal test.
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
#' @param n_internal0 Optional named list specifying the number of
#' interior spline knots for the non-diseased distribution for each
#' test If \code{NULL}, one interior knot is used per test
#' Values must be non-negative integers.
#'
#' @param n_internal1 Optional named list specifying the number of
#' interior spline knots for the diseased distribution for each
#' test. If \code{NULL}, one interior knot is used per test.
#' Values must be non-negative integers.
#'
#' @param knots0 Optional named list of numeric spline knot vectors
#' for the non-diseased distributions, specified on the log-threshold
#' scale. Each vector must contain strictly increasing values,
#' including boundary knots. If \code{NULL}, knots are generated
#' automatically for each test.
#'
#' @param knots1 Optional named list of numeric spline knot vectors
#' for the diseased distributions, specified on the log-threshold
#' scale. Each vector must contain strictly increasing values,
#' including boundary knots. If \code{NULL}, knots are generated
#' automatically for each test.
#'
#' @param mono_pen Non-negative penalty strength used to discourage
#' violations of monotonicity in the fitted cumulative distribution
#' functions. Defaults to \code{100}.
#' Setting \code{mono_pen = 0} disables the penalty.
#' The penalty does not guarantee global monotonicity.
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
#' @param verbose Whether TMB optimization output should
#' be printed. Defaults to \code{FALSE}.
#' 
#' @param control A list of control parameters passed to
#' \code{\link[stats]{nlminb}}. Defaults to \code{list()},
#' which uses the default settings.
#'
#' @param ... Additional arguments (currently unused).
#'
#' @details
#'
#' The hybrid NMA model combines threshold-dependent
#' Royston-Parmar likelihoods for continuous/ordinal
#' diagnostic tests with threshold-independent bivariate
#' logistic likelihoods for binary diagnostic tests.
#'
#' \strong{Continuous/ordinal tests}
#'
#' For study \eqn{i} and diagnostic test \eqn{k},
#' the logit-CDF models are
#'
#' \deqn{
#' \operatorname{logit}F_{0ik}(t)
#' =
#' \alpha_{0k} + \delta_{0k}\log(t)
#' + \sum_m \gamma_{0km}B_{0km}(\log t)
#' + u_{0i} + v_{0ik}
#' }
#'
#' and
#'
#' \deqn{
#' \operatorname{logit}F_{1ik}(t)
#' =
#' \alpha_{1k} + \delta_{1k}\log(t)
#' + \sum_m \gamma_{1km}B_{1km}(\log t)
#' + u_{1i} + v_{1ik}.
#' }
#'
#' \strong{Binary tests}
#'
#' For binary diagnostic tests, the threshold-dependent
#' terms are omitted:
#'
#' \deqn{
#' \operatorname{logit}F_{0ik}
#' =
#' \alpha_{0k} + u_{0i} + v_{0ik}
#' }
#'
#' and
#'
#' \deqn{
#' \operatorname{logit}F_{1ik}
#' =
#' \alpha_{1k} + u_{1i} + v_{1ik}.
#' }
#'
#' The binary component is equivalent to a
#' Reitsma-type bivariate logistic-normal model,
#' expressed using the Hoyer logit-CDF convention.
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
#' v_{0ik} \sim N(0,\tau_{0k}^2)
#' }
#'
#' and
#'
#' \deqn{
#' v_{1ik} \sim N(0,\tau_{1k}^2).
#' }
#'
#' Arm-level random effects are independent of the shared
#' study-level random effects.
#'
#' The total marginal random-intercept variances are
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
#' The study-level covariance parameters are shared across tests.
#' Arm-level standard deviations may be common across tests or
#' estimated separately using \code{tau_variances}.
#' 
#' @examples
#' \dontrun{
#' data("prostate")
#' prostate2 <- prostate[prostate$consistent==1,]
#' fit <- fitHoyerRPReitsmaNMA(data = prostate2,
#'                             TP=TP,FP=FP,FN=FN,TN=TN,
#'                             study=study,
#'                             test=test,
#'                             testtype = testtype,
#'                             threshold = threshold,
#'                             smallest = list("4K" = 0.1,"PCA3" = 0.1,"PHI" = 0.1),
#'                             largest = list("4K" = 25,"PCA3" = 85,"PHI" = 85),
#'                             n_internal0 = list("4K" = 1, "PCA3" = 1, "PHI" = 1),
#'                             n_internal1 = list("4K" = 1, "PCA3" = 1, "PHI" = 1))
#'
#' fit
#' summary(fit)
#' }
#'
#' @return
#' An object of class \code{"HoyerRPReitsmaNMAAFT"},
#' inheriting from \code{"HoyerAFT"} and
#' \code{"DTAmodel"}, containing:
#' \describe{
#' \item{data}{Processed original data including test identifiers}
#' \item{restructured}{Combined interval-formatted data}
#' \item{fit}{Optimization output from \code{nlminb}}
#' \item{sdreport}{TMB report object}
#' \item{sdreport2}{Summary of reported parameters}
#' \item{sensspec}{Test-specific sensitivity and
#' specificity estimates at the selected thresholds}
#' \item{tests}{Diagnostic test labels}
#' \item{knots}{Test-specific spline knot vectors for both distributions.}
#' \item{monotone}{Global monotonicity diagnostics for each test.}
#' \item{constrain}{Selected study-level covariance constraint.}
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
#' Royston, P., Parmar, M. K. B. (2002).
#' Flexible parametric proportional-hazards and proportional-odds
#' models for censored survival data, with application to prognostic
#' modelling and estimation of treatment effects.
#' \emph{Statistics in Medicine}, 21(15), 2175-2197.
#' \doi{10.1002/sim.1203}
#'
#' Reitsma, J. B., et al. (2005). 
#' Bivariate analysis of sensitivity and specificity produces informative summary measures in diagnostic reviews.
#' \emph{Journal of Clinical Epidemiology}, 58(10), 982–990.
#' \doi{10.1016/j.jclinepi.2005.02.022}
#' 
#' Nyaga, V. N., Aerts, M., & Arbyn, M. (2018).
#' ANOVA model for network meta-analysis of diagnostic test accuracy data.
#' \emph{Statistical Methods in Medical Research}, 27(6), 1766--1784.
#' \doi{10.1177/0962280216669182}
#' 
#' Derezea, E., Rogers, G., Welton, N. J., & Jones, H. E. (2026).
#' Meta-analysis of networks of diagnostic tests with binary
#' and continuous results.
#' \emph{arXiv preprint}, arXiv:2604.19996.
#' \doi{10.48550/arXiv.2604.19996}
#'
#' @seealso
#' \code{\link{fitHoyerRP}},
#' \code{\link{fitHoyerRPReitsmaNMAAFT}},
#' \code{\link{fitHoyerRPNMA}}
#'
#' @export

fitHoyerRPReitsmaNMA <- function(data,
                                 TP,FP,FN,TN,
                                 study,
                                 test,
                                 testtype,
                                 threshold,
                                 smallest,
                                 largest,
                                 testdirection=c("greater","less"),
                                 eval_threshold=NULL,
                                 conflevel=0.95,
                                 n_internal0=NULL,
                                 n_internal1=NULL,
                                 knots0=NULL,
                                 knots1=NULL,
                                 mono_pen=100,
                                 constrain=NULL,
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
  test_col      <- deparse(substitute(test))
  testtype_col  <- deparse(substitute(testtype))
  study_col     <- deparse(substitute(study))
  
  dat <- data.frame(
    study = data[[study_col]],
    TP = data[[TP_col]],
    TN = data[[TN_col]],
    FP = data[[FP_col]],
    FN = data[[FN_col]],
    threshold = data[[threshold_col]],
    test = data[[test_col]],
    testtype = data[[testtype_col]]
  )
  
  # Check testtype
  if (!is.character(dat$testtype) && !is.factor(dat$testtype)) {
    stop("'testtype' must be character or factor.")
  }
  
  if (anyNA(dat$testtype) || any(!dat$testtype %in% c("continuous", "binary"))) {
    stop("'testtype' must contain only 'continuous' or 'binary', without missing values.")
  }
  if (any(tapply(dat$testtype, dat$test, function(x) length(unique(x)) != 1L))) {
    stop("Each test must have exactly one testtype.")
  }
  
  dat$threshold[dat$testtype == "binary"] <- 1
  
  dat$test  <- droplevels(factor(dat$test))
  dat$study <- droplevels(factor(dat$study))
  ntest     <- nlevels(dat$test)
  nstudy    <- nlevels(dat$study)
  
  test       <- levels(dat$test)
  res        <- vector("list", length(test))
  names(res) <- test
  
  # Identify binary and continuous tests
  test_types       <- stats::setNames(as.character(dat$testtype[match(test, dat$test)]),test)
  binary_tests     <- test[test_types == "binary"]
  continuous_tests <- test[test_types == "continuous"]
  
  # Assign artificial bounds to binary tests
  for (g in binary_tests) { smallest[[g]] <- 0.5; largest[[g]] <- 2 }
  
  # Continuous tests still require user-specified bounds
  if (!all(continuous_tests %in% names(smallest)) || !all(continuous_tests %in% names(largest))) {
    stop("'smallest' and 'largest' must be specified ","for all continuous tests.")
  }
  if (is.null(eval_threshold)) { 
    eval_threshold <- lapply(test, function(g) { median(dat$threshold[dat$test == g], na.rm = TRUE)})
    names(eval_threshold) <- test
  }
  # Automatically assign evaluation thresholds for binary tests
  for (g in binary_tests) { eval_threshold[[g]] <- 1 } 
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
    if (any(eval_threshold[[g]] < smallest[[g]] | eval_threshold[[g]] > largest[[g]])) {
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
  
  init  <- lapply(res,function(x) { initHoyerAFT( restructured = x$restructured, dist = "loglogistic" ) } )
  init2 <- do.call(rbind,init)
  rownames(init2) <- test
  
  restructured  <- lapply(seq_along(res), function(j) {
                          x <- res[[j]]$restructured
                          x$test <- test[j]
                          x$testtype <- as.character(dat$testtype[match(test[j], dat$test)])
                          x})
  restructured2 <- do.call(rbind, restructured)
  
  original  <- lapply(seq_along(res), function(j) { 
                      x <- res[[j]]$original 
                      x$test <- test[j] 
                      x$testtype <- as.character(dat$testtype[match(test[j], dat$test)])
                      x })
  original2 <- do.call(rbind,original)
  
  res2 <- list(restructured=restructured2,
               original=original2)
  
  fit <- fitHoyerRPReitsmaNMAAFT(res2,init2,
                                 eval_threshold=eval_threshold,
                                 conflevel=conflevel,
                                 n_internal0=n_internal0,
                                 n_internal1=n_internal1,
                                 knots0=knots0,
                                 knots1=knots1,
                                 mono_pen=mono_pen,
                                 constrain=constrain,
                                 tau_variances=tau_variances,
                                 tau_constrain=tau_constrain,
                                 verbose=verbose,
                                 control=control)
  
  return(fit)
}



#' Fit Hybrid Hoyer Royston-Parmar and Reitsma Network Meta-Analysis (HoyerRPReitsmaNMAAFT)
#'
#' Fits a hybrid bivariate diagnostic test accuracy (DTA)
#' network meta-analysis model combining Royston-Parmar
#' proportional-odds models for continuous/ordinal tests
#' with Reitsma-type models for binary diagnostic tests.
#'
#'
#' Both components share correlated study-level random effects
#' and independent study-test-arm random effects.
#' The model is estimated using Template Model Builder (TMB).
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
#' \code{\link{fitHoyerRPReitsmaNMA}}.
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
#' @param n_internal0 Optional named list specifying the number of
#' interior spline knots for the non-diseased distribution for each
#' test. If \code{NULL}, one interior knot is used per test.
#' Values must be non-negative integers.
#'
#' @param n_internal1 Optional named list specifying the number of
#' interior spline knots for the diseased distribution for each
#' test. If \code{NULL}, one interior knot is used per test.
#' Values must be non-negative integers.
#'
#' @param knots0 Optional named list of numeric spline knot vectors
#' for the non-diseased distributions, specified on the log-threshold
#' scale. Each vector must contain strictly increasing values,
#' including boundary knots. If \code{NULL}, knots are generated
#' automatically for each test.
#'
#' @param knots1 Optional named list of numeric spline knot vectors
#' for the diseased distributions, specified on the log-threshold
#' scale. Each vector must contain strictly increasing values,
#' including boundary knots. If \code{NULL}, knots are generated
#' automatically for each test.
#'
#' @param mono_pen Non-negative penalty strength used to discourage
#' violations of monotonicity in the fitted cumulative distribution
#' functions. Defaults to \code{100}.
#' Setting \code{mono_pen = 0} disables the penalty.
#' The penalty does not guarantee global monotonicity.
#' The penalty applies only to continuous/ordinal tests.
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
#' For study \eqn{i} and diagnostic test \eqn{k},
#' the logit-CDF models are
#'
#' \deqn{
#' \operatorname{logit}F_{0ik}(t)
#' =
#' \alpha_{0k} + \delta_{0k}\log(t)
#' + \sum_m \gamma_{0km}B_{0km}(\log t)
#' + u_{0i} + v_{0ik}
#' }
#'
#' and
#'
#' \deqn{
#' \operatorname{logit}F_{1ik}(t)
#' =
#' \alpha_{1k} + \delta_{1k}\log(t)
#' + \sum_m \gamma_{1km}B_{1km}(\log t)
#' + u_{1i} + v_{1ik}.
#' }
#' 
#' For binary tests, the \eqn{\delta} and \eqn{\gamma} terms are set to zero.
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
#' \item Test-specific logit-CDF intercepts
#' \item Test-specific slopes and spline coefficients for continuous/ordinal tests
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
#' Positive slope parameters for continuous/ordinal tests and random-effect standard
#' deviations are estimated on the logarithmic scale.
#' The study-level correlation is estimated using a
#' transformed hyperbolic tangent parameterization.
#'
#' Evaluation thresholds are flattened into a single
#' vector with corresponding test indices, allowing
#' different numbers of evaluation thresholds across tests.
#'
#' @return
#' An object of class \code{"HoyerRPReitsmaNMAAFT"},
#' inheriting from \code{"HoyerAFT"} and
#' \code{"DTAmodel"}, containing:
#' \describe{
#' \item{data}{Processed original data}
#' \item{restructured}{Combined interval-formatted data}
#' \item{fit}{Optimization output from \code{nlminb}}
#' \item{sdreport}{TMB report object from \code{sdreport}}
#' \item{sdreport2}{Summary of reported parameters}
#' \item{sensspec}{Test-specific sensitivity and
#' specificity estimates at the selected thresholds}
#' \item{tests}{Diagnostic test labels}
#' \item{knots}{Test-specific spline knot vectors for both distributions.}
#' \item{monotone}{Global monotonicity diagnostics for each test.}
#' \item{constrain}{Selected study-level covariance constraint.}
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
#' Royston, P., Parmar, M. K. B. (2002).
#' Flexible parametric proportional-hazards and proportional-odds
#' models for censored survival data, with application to prognostic
#' modelling and estimation of treatment effects.
#' \emph{Statistics in Medicine}, 21(15), 2175-2197.
#' \doi{10.1002/sim.1203}
#'
#' Reitsma, J. B., et al. (2005). 
#' Bivariate analysis of sensitivity and specificity produces informative summary measures in diagnostic reviews.
#' \emph{Journal of Clinical Epidemiology}, 58(10), 982–990.
#' \doi{10.1016/j.jclinepi.2005.02.022}
#' 
#' Nyaga, V. N., Aerts, M., & Arbyn, M. (2018).
#' ANOVA model for network meta-analysis of diagnostic test accuracy data.
#' \emph{Statistical Methods in Medical Research}, 27(6), 1766--1784.
#' \doi{10.1177/0962280216669182}
#' 
#' Derezea, E., Rogers, G., Welton, N. J., & Jones, H. E. (2026).
#' Meta-analysis of networks of diagnostic tests with binary
#' and continuous results.
#' \emph{arXiv preprint}, arXiv:2604.19996.
#' \doi{10.48550/arXiv.2604.19996}
#'
#' @seealso
#' \code{\link{fitHoyerRPNMA}},
#' \code{\link{fitHoyerRPAFT}},
#' \code{\link{initHoyerAFT}},
#' \code{\link{restructure_data}}
#'
#' @importFrom TMB MakeADFun sdreport
#' @importFrom stats nlminb setNames
#'
#' @export
fitHoyerRPReitsmaNMAAFT <- function(data, 
                                    init, 
                                    conflevel=0.95, 
                                    eval_threshold,
                                    n_internal0=NULL,
                                    n_internal1=NULL,
                                    knots0=NULL,
                                    knots1=NULL,
                                    mono_pen=100,
                                    constrain=NULL,
                                    tau_constrain=NULL,
                                    tau_variances=c("common","unequal"),
                                    verbose=FALSE,
                                    control=list()) {
  tau_variances <- match.arg(tau_variances)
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
  
  test           <- rownames(init)
  ntest          <- length(test)
  eval_threshold <- eval_threshold[test]
  
  threshold_tmb      <- unlist(eval_threshold,use.names=FALSE)
  threshold_test_tmb <- rep(seq_along(test)-1,lengths(eval_threshold))
  
  study_factor <- factor(datar$study)
  test_factor  <- factor(datar$test,levels = test)
  if (anyNA(test_factor)) {stop("Test labels do not match initialization.")}
  study_arm <- factor(paste0(study_factor,"//",test_factor))
  narm      <- nlevels(study_arm)
  arm_test  <- test_factor[match(levels(study_arm), as.character(study_arm))]
  
  # Prepare test_type
  test_types <- unique(datao[,c("test","testtype")])
  stopifnot(!anyDuplicated(test_types$test))
  test_type  <- stats::setNames(ifelse(test_types$testtype=="binary",1L,0L),
                                       test_types$test)
  test_type <- test_type[test]
  
  # Prepare knots
  if (is.null(n_internal0)) { n_internal0 <- as.list(stats::setNames(rep(1L, ntest), test))}
  if (is.null(n_internal1)) { n_internal1 <- as.list(stats::setNames(rep(1L, ntest), test))}
  # Binary tests have no interior knots
  for (g in test[test_type == 1L]) { n_internal0[[g]] <- 0L; n_internal1[[g]] <- 0L }
  if (is.null(knots0)) { knots0 <- lapply(test, function(g) { if (test_type[[g]] == 1L) { log(c(0.5, 2)) } 
                                                              else {make_knots(unique(datao$threshold[datao$test == g]),n_internal = n_internal0[[g]])}})
    names(knots0) <- test
  }
  
  if (is.null(knots1)) { knots1 <- lapply(test, function(g) { if (test_type[[g]] == 1L) { log(c(0.5, 2)) } 
                                                              else {make_knots(unique(datao$threshold[datao$test == g]),n_internal = n_internal1[[g]])}})
    names(knots1) <- test
  }
  
  # Reorder knots
  knots0 <- knots0[test]
  knots1 <- knots1[test]
  # Binary tests must have exactly two boundary knots
  for (g in test[test_type == 1L]) { if (length(knots0[[g]]) != 2L || length(knots1[[g]]) != 2L) { stop("Binary tests must have exactly two boundary knots.")}}
  kn0 <- unlist(knots0, use.names = FALSE)
  kn1 <- unlist(knots1, use.names = FALSE)
  knots0_offset <- as.integer(c(0, cumsum(lengths(knots0))))
  knots1_offset <- as.integer(c(0, cumsum(lengths(knots1))))
  M0 <- lengths(knots0) - 2L
  M1 <- lengths(knots1) - 2L
  gamma0_offset <- as.integer(c(0, cumsum(M0)))
  gamma1_offset <- as.integer(c(0, cumsum(M1)))
  gamma0 <- rep(0, sum(M0))
  gamma1 <- rep(0, sum(M1))
  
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
    test_type = as.integer(test_type),
    arm       = as.integer(study_arm) - 1,
    arm_test  = as.integer(arm_test) - 1,
    nstudy    = length(unique(datar$study)),
    ntest     = ntest,
    narm      = narm,
    knots0    = kn0,
    knots1    = kn1,
    knots0_offset = knots0_offset,
    knots1_offset = knots1_offset,
    gamma0_offset = gamma0_offset,
    gamma1_offset = gamma1_offset,
    mono_pen  = mono_pen
  )
  
  log_su0_init <- mean(log(init$su0_init))
  log_su1_init <- mean(log(init$su1_init))
  sigma_fraction <- 0.7
  
  # Parameters
  parameters <- list(
    alpha0     = -init$beta0_init / init$lambda0_init,
    log_delta0 = -log(init$lambda0_init),
    alpha1     = -init$beta1_init / init$lambda1_init,
    log_delta1 = -log(init$lambda1_init),
    gamma0     = gamma0,
    gamma1     = gamma1,
    log_su0    = log_su0_init+0.5*log(sigma_fraction),
    log_su1    = log_su1_init+0.5*log(sigma_fraction),
    rho_trans  = mean(atanh(init$coru0u1_init)),
    u0 = rep(0, dat2$nstudy),
    u1 = rep(0, dat2$nstudy),
    log_tau0   = rep(log_su0_init+0.5*log(1-sigma_fraction),ntest),
    log_tau1   = rep(log_su1_init+0.5*log(1-sigma_fraction),ntest),
    v0 = rep(0, dat2$narm),
    v1 = rep(0, dat2$narm)
  )
  
  map <- list()
  
  binary <- test_type == 1L
  parameters$log_delta0[binary] <- 0
  parameters$log_delta1[binary] <- 0
  map$log_delta0 <- factor(replace(seq_len(ntest), binary, NA))
  map$log_delta1 <- factor(replace(seq_len(ntest), binary, NA))
  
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
  
  dat2$model <- "HoyerRPReitsmaNMA"
  
  # TMB objective
  obj <- TMB::MakeADFun(data=dat2,
                        parameters=parameters,
                        random = c("u0", "u1", "v0", "v1"),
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
  rep2 <- rename_hoyerrpnma_rows(rep1,test,gamma0_offset,gamma1_offset)
  
  # Get sensitivities and specificities at the thresholds
  sesp <- getHoyerSESP(rep2, 
                       dat2$threshold, 
                       testdir=testdir, 
                       conflevel=conflevel)
  sesp$test <- rep(test,lengths(eval_threshold))
  sesp$threshold[sesp$test %in% test[test_type == 1L]] <- NA
  sesp <- sesp[,c("test","threshold","conflevel",
                  "Sens","SensCI_Lower","SensCI_Upper",
                  "Spec","SpecCI_Lower","SpecCI_Upper")]
  
  monotone <- check_monotonicity_subgroup(rep2,test,knots0,knots1)
  names(monotone)[1] <- "test"
  datao$threshold[datao$testtype=="binary"] <- NA
  # Result object
  res <- list(
    data         = datao,
    restructured = datar,
    fit          = fit,
    sdreport     = rep,
    sdreport2    = rep2,
    sensspec     = sesp,
    tests        = test,
    knots        = list(knots0=knots0,
                        knots1=knots1),
    monotone     = monotone,
    constrain    = constrain,
    tau_constrain=tau_constrain
  )
  
  # Assign class
  class(res) <- c("HoyerRPReitsmaNMAAFT","HoyerAFT","DTAmodel")
  
  return(res)
}

#' @rdname logLik.dtametaTMB
#' @export
logLik.HoyerRPReitsmaNMAAFT <- function(object, ...) {
  structure(
    -object$fit$objective,
    class = "logLik",
    df = length(object$fit$par),
    nobs = nrow(unique(object$data[c("study", "test")]))
  )
}

#' Print Method for Hybrid Hoyer Royston-Parmar and Reitsma NMA Objects
#'
#' Displays a concise summary of a fitted Hoyer Royston-Parmar Reitsma
#' network meta-analysis model, including
#' distribution, number of studies, convergence status, and likelihood-based fit statistics.
#'
#' @param x An object of class \code{"HoyerRPReitsmaNMAAFT"}.
#' @param ... Further arguments (unused).
#' @return
#' Invisibly returns the input object.
#' @seealso \code{\link{summary.HoyerRPReitsmaNMAAFT}}
#' @method print HoyerRPReitsmaNMAAFT
#' @export
print.HoyerRPReitsmaNMAAFT <- function(x, ...) {
  
  cat("\n", "Hoyer Royston-Parmar Reitsma NMA Model", "\n", sep = "")
  cat(strrep("-", nchar("Hoyer Royston-Parmar Reitsma NMA Model")), "\n\n", sep = "")
  
  n_study   <- length(unique(x$restructured$study))
  n_test    <- length(unique(x$restructured$test))
  n_arm     <- nrow(unique(x$restructured[,c("study","test")]))
  converged <- x$fit$convergence == 0
  pdHess    <- x$sdreport$pdHess
  ll        <- logLik(x)
  mono       <- all(x$monotone$monotone0 & x$monotone$monotone1)
  # Test-specific numbers of interior knots
  nk0 <- lengths(x$knots$knots0) - 2L
  nk1 <- lengths(x$knots$knots1) - 2L
  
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
  cat("Distribution      : Royston-Parmar / Reitsma ( logit-CDF )\n")
  cat("Interior knots    :", paste(nk0, collapse = "-"), "/", paste(nk1, collapse = "-"), "\n")
  cat("Monotonicity      :", if (mono) "Satisfied" else "Not satisfied", "\n")
  cat("Test direction    :", unique(x$data$testdirection), "\n")
  
  cat("\nUse summary() for parameter estimates.\n")
  
  invisible(x)
}


#' Summary Method for Hoyer Royston-Parmar Reitsma NMA Objects
#'
#' Extracts and returns the summary information stored in a fitted
#' \code{HoyerRPReitsmaNMAAFT} model object.
#'
#' This method is part of the standard S3 \code{summary()} generic and
#' provides access to summary statistics computed from the fitted model,
#' as stored in the \code{sdreport2} and \code{sensspec} component of the object.
#'
#' @param object An object of class \code{"HoyerRPReitsmaNMAAFT"}, typically the result
#'   of a call to \code{\link{fitHoyerRPReitsmaNMAAFT}}.
#' @param ... Additional arguments (currently unused).
#'
#' @return A list of class \code{"summary.HoyerRPReitsmaNMAAFT"} with two data frames containing summary statistics derived
#'   from the fitted model.
#' \itemize{
#'   \item \code{sdreport2}: Parameter estimates with standard errors as returned from TMB reported parameters.
#'   \item \code{sensspec}: Estimated sensitivity and specificity with confidence intervals at the specified thresholds.
#'   \item \code{tests}: Test names.
#' }
#'
#' @seealso \code{\link{fitHoyerRPReitsmaNMA}} \code{\link{fitHoyerRPReitsmaNMAAFT}}
#'
#' @export
summary.HoyerRPReitsmaNMAAFT <- function(object, ...) {
  ret <- list(sdreport2=object$sdreport2,
              sensspec=object$sensspec,
              tests=object$tests)
  class(ret) <- c("summary.HoyerRPReitsmaNMAAFT","summary.HoyerAFT","summary.DTAmodel")
  return(ret)
}



#' Plot Results from a Hybrid Hoyer Royston-Parmar and Reitsma NMA Model
#'
#' Produces summary ROC plots for objects of class
#' \code{"HoyerRPReitsmaNMAAFT"} obtained from
#' \code{\link{fitHoyerRPReitsmaNMA}}. The plot displays
#' study-level estimates of sensitivity and specificity,
#' stratified by test, together with test-specific
#' summary ROC curves for continuous/ordinal tests and Reitsma-type
#' summary operating points for binary tests.
#' 
#' @param x An object of class \code{"HoyerRPReitsmaNMAAFT"},
#' as returned by \code{\link{fitHoyerRPReitsmaNMA}}.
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
#' ROC curves for continuous/ordinal tests and summary sensitivty and specificity
#' operating points for binary tests are added to the plot. Default is \code{TRUE}.
#'
#' @param thresholdrange Threshold ranges over which the
#' test-specific summary ROC curves for continuous/ordinal tests are plotted.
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
#' summary ROC curves, summary operating points, and study-level point estimates.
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
#' across thresholds within each study for continuous/ordinal tests.
#' \item Test-specific summary ROC curves derived
#' from the fitted Hoyer Royston-Parmar model for continuous/ordinal tests.
#' \item Summary sensitivity and specificity operating points for binary tests.
#' \item A legend identifying the tests.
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
#' \code{eval_threshold} in \code{\link{fitHoyerRPReitsmaNMA}},
#' which specifies thresholds for reporting sensitivity
#' and specificity estimates with confidence intervals.
#'
#' @return
#' No return value. Called for its side effect of
#' producing a plot.
#'
#' @seealso
#' \code{\link{fitHoyerRPReitsmaNMA}},
#' \code{\link{fitHoyerRPReitsmaNMAAFT}}
#'
#' @method plot HoyerRPReitsmaNMAAFT
#' @importFrom graphics legend lines par
#' @importFrom grDevices adjustcolor
#' @importFrom stats plogis pnorm
#' @export
plot.HoyerRPReitsmaNMAAFT <- function(x,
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
  # Identify binary tests
  test_types <- unique(x$data[, c("test", "testtype")])
  testtype <- stats::setNames(as.character(test_types$testtype),as.character(test_types$test))
  testtype <- testtype[test]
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
    if(testtype[test[i]]=="binary") next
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
      # Binary tests: plot Reitsma summary operating point
      if (testtype[g] == "binary") {
        sens <- x$sensspec[x$sensspec$test==g,]$Sens
        fpr  <- 1-x$sensspec[x$sensspec$test==g,]$Spec
        graphics::points(x = fpr, y = sens, pch = 15, col = col[i], cex = 2)
        next
      }
      # Test-specific Royston-Parmar parameters
      alpha0 <- x$sdreport2[paste0("alpha0_", g), "Estimate"]
      alpha1 <- x$sdreport2[paste0("alpha1_", g), "Estimate"]
      delta0 <- x$sdreport2[paste0("delta0_", g), "Estimate"]
      delta1 <- x$sdreport2[paste0("delta1_", g), "Estimate"]
      # All spline coefficients belonging to this test
      gamma0 <- x$sdreport2[rownames(x$sdreport2) == paste0("gamma0_", g),"Estimate"]
      gamma1 <- x$sdreport2[rownames(x$sdreport2) == paste0("gamma1_", g),"Estimate"]
      # Test-specific knot vectors
      knots0 <- x$knots$knots0[[g]]
      knots1 <- x$knots$knots1[[g]]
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
      # Royston-Parmar survival probabilities (u = 0)
      S0 <- stats::plogis(-rp_logitF(xx, alpha0, delta0, gamma0, knots0))
      S1 <- stats::plogis(-rp_logitF(xx, alpha1, delta1, gamma1, knots1))
      # Test direction
      if (testdir == "greater") { roc_points <- data.frame(fpr = S0,sens = S1)}
      if (testdir == "less") { roc_points <- data.frame(fpr = 1 - S0,sens = 1 - S1)}
      
      # Draw test-specific SROC curve
      graphics::lines(roc_points$fpr,roc_points$sens,col = col[i],lwd = 2)
    }
  }
  ##########
  if(isTRUE(HSROC)){
    # Add the legend
    if(isTRUE(legend)){
      graphics::legend("bottomright",
                       bty ="n",
                       legend = c(NA,"Summary Estimate","HSROC curve","Study estimates"),
                       pch = c(NA,15,NA,symb[1]),
                       lty = c(NA,NA,1,NA),
                       lwd = c(NA,NA,2,NA),
                       col = c(NA,"black","black","darkgray"))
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
#' @param x Object of class \code{"HoyerRPReitsmaNMAAFT"}
#' @param conflevel Confidence level for confidence intervals. Default is 0.95.
#' @param test_label Column name for the tests. Defaults to \code{"Test"}.
#' @param ... Additional graphical arguments (not currently in use)
#'
#' @method forest HoyerRPReitsmaNMAAFT
#' @importFrom forestploter forest edit_plot
#' @importFrom grid unit
#' @importFrom stats qbeta
#' @return
#' Invisibly returns a \code{forestploter} object. Users may further modify the plot
#' using \code{forestploter} functions before printing or exporting.
#' @export
forest.HoyerRPReitsmaNMAAFT <- function(x,conflevel=0.95, test_label="Test",...) {
  forest.HoyerNMAAFT(x=x,conflevel=conflevel,test_label=test_label,...)
}
