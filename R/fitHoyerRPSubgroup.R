#' Fit a Threshold-Based Bivariate Royston-Parmar Subgroup Model (Hoyer)
#'
#' Fits a bivariate Royston-Parmar proportional-odds subgroup model
#' for diagnostic test accuracy (DTA) meta-analysis using
#' interval-censored likelihoods and Template Model Builder (TMB).
#'
#' @description
#' This high-level wrapper performs the complete model-fitting workflow:
#' \enumerate{
#' \item Restructuring cumulative threshold-based data into intervals.
#' \item Estimation of initial parameter values from a log-logistic model.
#' \item Estimation of the Royston-Parmar subgroup model using TMB.
#' }
#'
#' The model extends the threshold-based bivariate time-to-event
#' framework of Hoyer et al. (2018) by representing the logit-CDF
#' using restricted cubic splines.
#'
#' Study-specific heterogeneity is represented by correlated Gaussian
#' random intercepts on the logit-CDF scale.
#'
#' The model allows subgroup-specific distributional parameters,
#' spline coefficients, and knot locations, including different
#' numbers of interior knots across subgroups.
#'
#' @param data A data.frame containing study-level diagnostic accuracy data.
#' @param TP True positives (column name).
#' @param FP False positives (column name).
#' @param FN False negatives (column name).
#' @param TN True negatives (column name).
#' @param study Study identifier (column name).
#' @param subgroup Subgroup identifier (column name).
#' Each study must belong to exactly one subgroup.
#'
#' @param threshold Observed diagnostic threshold (column name).
#' Thresholds must be positive. Multiple thresholds within each
#' study must represent cumulative diagnostic accuracy counts.
#'
#' @param smallest Named list of positive lower bounds used when
#' restructuring threshold-based data. Each value must be smaller
#' than the minimum observed threshold in the corresponding subgroup.
#' The list names must match the subgroup levels.
#'
#' @param largest Named list of positive upper bounds used when
#' restructuring threshold-based data. Each value must exceed
#' the maximum observed threshold in the corresponding subgroup.
#' The list names must match the subgroup levels.
#'
#' @param testdirection Direction of the diagnostic test.
#' Use \code{"greater"} when larger test values indicate disease
#' and \code{"less"} when smaller test values indicate disease.
#' Defaults to \code{"greater"}.
#'
#' @param eval_threshold Optional named list of positive numeric values
#' or vectors specifying thresholds at which sensitivity and specificity
#' are estimated for each subgroup. If \code{NULL}, the median observed
#' threshold is used separately for each subgroup.
#'
#' @param conflevel Confidence level for confidence intervals of
#' sensitivity and specificity. Defaults to \code{0.95}.
#'
#' @param n_internal0 Optional named list specifying the number of
#' interior spline knots for the non-diseased distribution in each
#' subgroup. If \code{NULL}, one interior knot is used per subgroup.
#' Values must be non-negative integers.
#'
#' @param n_internal1 Optional named list specifying the number of
#' interior spline knots for the diseased distribution in each
#' subgroup. If \code{NULL}, one interior knot is used per subgroup.
#' Values must be non-negative integers.
#'
#' @param knots0 Optional named list of numeric spline knot vectors
#' for the non-diseased distributions, specified on the log-threshold
#' scale. Each vector must contain strictly increasing values,
#' including boundary knots. If \code{NULL}, knots are generated
#' automatically for each subgroup.
#'
#' @param knots1 Optional named list of numeric spline knot vectors
#' for the diseased distributions, specified on the log-threshold
#' scale. Each vector must contain strictly increasing values,
#' including boundary knots. If \code{NULL}, knots are generated
#' automatically for each subgroup.
#'
#' @param mono_pen Non-negative penalty strength used to discourage
#' violations of monotonicity in the fitted cumulative distribution
#' functions. Defaults to \code{100}.
#' Setting \code{mono_pen = 0} disables the penalty.
#' The penalty does not guarantee global monotonicity.
#'
#' @param variances Character string specifying whether the
#' random-effects covariance parameters are common across subgroups
#' (\code{"common"}, default) or estimated separately for each
#' subgroup (\code{"unequal"}).
#'
#' @param verbose Logical. Whether TMB optimization output should
#' be printed. Defaults to \code{FALSE}.
#' 
#' @param control A list of control parameters passed to
#' \code{\link[stats]{nlminb}}. Defaults to \code{list()},
#' which uses the optimizer's default settings.
#'
#' @param ... Additional arguments (currently unused).
#'
#' @return
#' An object of class \code{"HoyerRPSubgroupAFT"}, inheriting from
#' \code{"HoyerAFT"} and \code{"DTAmodel"}, containing:
#' \describe{
#' \item{data}{Processed original diagnostic accuracy data.}
#' \item{restructured}{Interval-formatted data used for estimation.}
#' \item{fit}{Optimization results from \code{nlminb}.}
#' \item{sdreport}{TMB standard-error and reporting object.}
#' \item{sdreport2}{Reported parameter estimates and standard errors.}
#' \item{sensspec}{Estimated sensitivities and specificities with
#' confidence intervals at the evaluation thresholds.}
#' \item{subgroups}{Subgroup names.}
#' \item{variances}{Random-effects variance specification.}
#' \item{knots}{Subgroup-specific spline knot vectors for the
#' non-diseased and diseased distributions.}
#' \item{monotone}{Global monotonicity diagnostics for both fitted
#' distributions within each subgroup.}
#' }
#'
#' @details
#' The model specifies the cumulative distribution function as
#'
#' \deqn{
#' \operatorname{logit}\{F_{jg}(t \mid u_{ijg})\}
#' =
#' \alpha_{jg} + \delta_{jg} \log(t)
#' + \sum_m \gamma_{jgm} B_{jgm}(\log t)
#' + u_{ijg},
#' }
#'
#' where \eqn{j = 0,1} denotes the non-diseased and diseased
#' distributions, respectively, and \eqn{g} denotes the subgroup.
#'
#' The functions \eqn{B_{jgm}} are restricted cubic spline basis
#' functions, and \eqn{\delta_{jg} > 0}.
#'
#' The study-specific random intercepts follow a bivariate
#' normal distribution with an estimated covariance matrix.
#'
#' The random-effects covariance parameters may be shared
#' across subgroups or estimated separately for each subgroup.
#'
#' When all spline coefficients are zero, the model reduces
#' to a bivariate log-logistic model with correlated Gaussian
#' random intercepts on the logit-CDF scale.
#'
#' A quadratic penalty discourages negative derivatives of the
#' logit-CDF at a grid of points between the boundary knots.
#' Global monotonicity is additionally assessed after estimation
#' for each subgroup and disease-status distribution.
#'
#' The resulting subgroup-specific summary ROC curves represent
#' typical studies with random effects set to zero.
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
#' \dontrun{
#' data("prostate")
#' prostate2 <- prostate[prostate$consistent==1,]
#' prostate2$study2 <- paste0(prostate2$study,"_",prostate2$test)
#' fit <- fitHoyerRPSubgroup(data = prostate2,
#'                           TP=TP,FP=FP,FN=FN,TN=TN,
#'                           study=study2,
#'                           subgroup=test,
#'                           threshold=threshold,
#'                           smallest = list("4K" = 0.1,"PCA3" = 0.1,"PHI" = 0.1),
#'                           largest = list("4K" = 25,"PCA3" = 85,"PHI" = 85),
#'                           n_internal0 = list("4K" = 1, "PCA3" = 1, "PHI" = 1),
#'                           n_internal1 = list("4K" = 1, "PCA3" = 1, "PHI" = 1))
#'
#' fit
#' summary(fit)
#' }
#'
#' @seealso
#' \code{\link{fitHoyerRP}},
#' \code{\link{fitHoyerRPSubgroupAFT}}
#'
#' @note Requires the compiled TMB model \code{"HoyerRPSubgroup"}.
#' @export

fitHoyerRPSubgroup <- function(data,
                               TP,FP,FN,TN,
                               study,
                               subgroup,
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
                               variances=c("common","unequal"),
                               verbose=FALSE,
                               control=list(),
                               ...){
  
  variances <- match.arg(variances)
  
  TP_col <- deparse(substitute(TP))
  FP_col <- deparse(substitute(FP))
  FN_col <- deparse(substitute(FN))
  TN_col <- deparse(substitute(TN))
  threshold_col <- deparse(substitute(threshold))
  subgroup_col  <- deparse(substitute(subgroup))
  study_col <- deparse(substitute(study))
  
  dat <- data.frame(
    study = data[[study_col]],
    TP = data[[TP_col]],
    TN = data[[TN_col]],
    FP = data[[FP_col]],
    FN = data[[FN_col]],
    threshold = data[[threshold_col]],
    subgroup = data[[subgroup_col]]
  )
  
  dat$subgroup <- droplevels(factor(dat$subgroup))
  dat$study    <- droplevels(factor(dat$study))
  nsubgroup    <- nlevels(dat$subgroup)
  nstudy       <- nlevels(dat$study)
  
  groups       <- levels(dat$subgroup)
  res          <- vector("list", length(groups))
  names(res)   <- groups
  
  if (is.null(eval_threshold)) { 
    eval_threshold <- lapply(groups, function(g) { median(dat$threshold[dat$subgroup == g], na.rm = TRUE)})
    names(eval_threshold) <- groups
  }
  ### check  
  args <- list(smallest = smallest,
               largest = largest,
               eval_threshold = eval_threshold)
  
  for (arg in names(args)) {
    x <- args[[arg]]
    if (!is.list(x) || is.null(names(x)) || anyDuplicated(names(x)) || !setequal(names(x), groups)) {
      stop(sprintf("'%s' must be a named list matching subgroup levels.", arg))}
    
    if (any(!vapply(x, function(z) { is.numeric(z) && length(z) >= 1L && all(is.finite(z)) && all(z > 0)}, logical(1)))) {
      stop(sprintf("'%s' must contain positive finite numeric values.", arg ))}
  }
  
  # Reorder lists to match subgroup levels
  smallest <- smallest[groups]
  largest <- largest[groups]
  eval_threshold <- eval_threshold[groups]
  # Smallest and largest must be scalar per subgroup
  if (any(lengths(smallest) != 1L) || any(lengths(largest) != 1L)) {
    stop("'smallest' and 'largest' must contain one value per subgroup.")
  }
  
  # Check bounds
  for (g in groups) {
    if (smallest[[g]] >= largest[[g]]) {
      stop(sprintf("'smallest' must be smaller than 'largest' in subgroup '%s'.",g))
    }
    if (any(eval_threshold[[g]] < smallest[[g]] |
            eval_threshold[[g]] > largest[[g]])) {
      stop(sprintf("'eval_threshold' is outside the bounds in subgroup '%s'.",g))}
  }
  
  ##
  for ( j in seq_along(groups)) {
    g          <- groups[j]
    datg       <- dat[dat$subgroup==g,]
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
  rownames(init2) <- groups
  
  restructured  <- lapply(seq_along(res), function(j) {x <- res[[j]]$restructured; x$subgroup <- groups[j]; x} )
  restructured2 <- do.call(rbind, restructured)
  
  original  <- lapply(seq_along(res), function(j) { x <- res[[j]]$original; x$subgroup <- groups[j]; x })
  original2 <- do.call(rbind,original)
  
  res2 <- list(restructured=restructured2,
               original=original2)
  
  fit <- fitHoyerRPSubgroupAFT(res2,init2,
                               eval_threshold=eval_threshold,
                               conflevel=conflevel,
                               n_internal0=n_internal0,
                               n_internal1=n_internal1,
                               knots0=knots0,
                               knots1=knots1,
                               mono_pen=mono_pen,
                               variances=variances,
                               verbose=verbose,
                               control=control)
  
  return(fit)
}



#' Fit a Threshold-Based Bivariate Royston-Parmar Subgroup Model (HoyerRPSubgroupAFT)
#'
#' Fits a threshold-based bivariate Royston-Parmar proportional-odds
#' subgroup model using interval-censored diagnostic accuracy data.
#'
#' @description
#' This lower-level fitting function accepts restructured
#' threshold-based data and initial parameter estimates.
#'
#' The model is estimated using Template Model Builder (TMB),
#' with correlated study-specific Gaussian random intercepts
#' on the logit-CDF scale.
#'
#' The model allows subgroup-specific distributional parameters,
#' spline coefficients, and knot locations, including different
#' numbers of interior knots across subgroups.
#'
#' @param data A list produced by subgroup-specific calls to
#' \code{\link{restructure_data}}, containing:
#' \describe{
#' \item{original}{Processed original diagnostic accuracy data,
#' including subgroup identifiers.}
#' \item{restructured}{Interval-formatted data,
#' including subgroup identifiers.}
#' }
#'
#' @param init A data frame of subgroup-specific initial parameter
#' values produced by \code{\link{initHoyerAFT}} using the
#' log-logistic distribution. Row names must identify the subgroups.
#'
#' @param conflevel Confidence level for sensitivity and specificity
#' confidence intervals. Defaults to \code{0.95}.
#'
#' @param eval_threshold Named list of positive numeric values or
#' vectors specifying the evaluation thresholds for each subgroup.
#'
#' @param n_internal0 Optional named list specifying the number of
#' interior spline knots for the non-diseased distribution in each
#' subgroup. If \code{NULL}, one interior knot is used per subgroup.
#'
#' @param n_internal1 Optional named list specifying the number of
#' interior spline knots for the diseased distribution in each
#' subgroup. If \code{NULL}, one interior knot is used per subgroup.
#'
#' @param knots0 Optional named list of spline knot vectors for the
#' non-diseased distributions, specified on the log-threshold scale.
#' If \code{NULL}, knots are generated automatically for each subgroup.
#'
#' @param knots1 Optional named list of spline knot vectors for the
#' diseased distributions, specified on the log-threshold scale.
#' If \code{NULL}, knots are generated automatically for each subgroup.
#'
#' @param mono_pen Non-negative monotonicity penalty strength.
#' Defaults to \code{100}. Use \code{0} to disable the penalty.
#'
#' @param variances Character string specifying whether the
#' random-effects covariance parameters are common across subgroups
#' (\code{"common"}, default) or estimated separately for each
#' subgroup (\code{"unequal"}).
#'
#' @param verbose Logical. Whether TMB optimization output
#' should be printed. Defaults to \code{FALSE}.
#' 
#' @param control A list of control parameters passed to
#' \code{\link[stats]{nlminb}}. Defaults to \code{list()},
#' which uses the optimizer's default settings.
#'
#' @return
#' An object of class \code{"HoyerRPSubgroupAFT"} containing:
#' \describe{
#' \item{data}{Processed original data.}
#' \item{restructured}{Interval-formatted data.}
#' \item{fit}{Optimization results from \code{nlminb}.}
#' \item{sdreport}{TMB reporting object.}
#' \item{sdreport2}{Reported parameter estimates and standard errors.}
#' \item{sensspec}{Sensitivity and specificity estimates with
#' confidence intervals.}
#' \item{subgroups}{Subgroup names.}
#' \item{variances}{Random-effects variance specification.}
#' \item{knots}{Subgroup-specific spline knot vectors for both distributions.}
#' \item{monotone}{Global monotonicity diagnostics for each subgroup.}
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
#' Subgroup-specific spline knot vectors and coefficients are
#' represented using flattened vectors and offset indices,
#' allowing different numbers of interior knots across subgroups.
#'
#' The random-effects covariance parameters may be shared
#' across subgroups or estimated separately for each subgroup.
#'
#' The marginal likelihood is approximated using TMB's
#' Laplace approximation and optimized using \code{nlminb}.
#'
#' Standard errors are calculated using \code{TMB::sdreport}.
#'
#' Global monotonicity of the fitted cumulative distribution
#' functions is assessed separately for each subgroup.
#'
#' @seealso
#' \code{\link{fitHoyerRPSubgroup}},
#' \code{\link{fitHoyerRPAFT}}
#'
#' @importFrom TMB MakeADFun sdreport
#' @importFrom stats nlminb median setNames
#'
#' @note Requires the compiled TMB model \code{"HoyerRPSubgroup"}.
#'
#' @export

fitHoyerRPSubgroupAFT <- function(data, 
                                  init, 
                                  conflevel=0.95, 
                                  eval_threshold, 
                                  n_internal1 = NULL,
                                  n_internal0 = NULL,
                                  knots0 = NULL,
                                  knots1 = NULL,
                                  mono_pen = 100,
                                  variances = c("common","unequal"),
                                  verbose=FALSE,
                                  control=list()) {
  
  variances <- match.arg(variances)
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
  
  groups         <- rownames(init)
  nsubgroup      <- length(groups)
  eval_threshold <- eval_threshold[groups]
  
  threshold_tmb          <- unlist(eval_threshold,use.names=FALSE)
  threshold_subgroup_tmb <- rep(seq_along(groups)-1,lengths(eval_threshold))
  
  study_factor    <- factor(datar$study)
  subgroup_factor <- factor(groups)
  subgroup_factor <- factor(datar$subgroup,levels = groups)
  if (anyNA(subgroup_factor)) {stop("Subgroup labels do not match initialization.")}
  
  study_groups    <- unique(data.frame(study = study_factor,
                                       subgroup = subgroup_factor))
  if (anyDuplicated(study_groups$study)) { stop("Each study must belong to exactly one subgroup.") }
  study_groups    <- study_groups[match(levels(study_factor),as.character(study_groups$study)),,drop = FALSE]
  if (anyNA(study_groups$study)) { stop("Could not match all studies to subgroups.") }
  study_subgroup  <- as.integer(study_groups$subgroup) - 1
  
  # Prepare knots
  if (is.null(n_internal0)) { n_internal0 <- as.list(stats::setNames(rep(1L, nsubgroup), groups)) }
  if (is.null(n_internal1)) { n_internal1 <- as.list(stats::setNames(rep(1L, nsubgroup), groups)) }
  if(is.null(knots0)){
    knots0        <- lapply(groups, function(g) {make_knots(unique(datao$threshold[datao$subgroup == g]),n_internal = n_internal0[[g]])})
    names(knots0) <- groups
  }
  if(is.null(knots1)){
    knots1        <- lapply(groups, function(g) {make_knots(unique(datao$threshold[datao$subgroup == g]),n_internal = n_internal1[[g]])})
    names(knots1) <- groups
  }
  knots0        <- knots0[groups]
  knots1        <- knots1[groups]
  kn0           <- unlist(knots0, use.names = FALSE)
  kn1           <- unlist(knots1, use.names = FALSE)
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
    lowerB  = datar$lowerB,
    upperB  = datar$upperB,
    events0 = datar$events0,
    events1 = datar$events1,
    ctype   = as.integer(datar$ctype),
    study   = as.integer(factor(datar$study)) - 1,
    subgroup = as.integer(subgroup_factor) - 1,
    study_subgroup = study_subgroup,
    nstudy  =  length(unique(datar$study)),
    nsubgroup = nsubgroup,
    threshold = unlist(eval_threshold),
    threshold_subgroup = threshold_subgroup_tmb,
    knots0 = kn0,
    knots1 = kn1,
    knots0_offset = knots0_offset,
    knots1_offset = knots1_offset,
    gamma0_offset = gamma0_offset,
    gamma1_offset = gamma1_offset,
    mono_pen = mono_pen
  )
  
  parameters <- list(
    alpha0     = -init$beta0_init / init$lambda0_init,
    log_delta0 = -log(init$lambda0_init),
    alpha1     = -init$beta1_init / init$lambda1_init,
    log_delta1 = -log(init$lambda1_init),
    gamma0     = gamma0,
    gamma1     = gamma1,
    log_su0    = log(init$su0_init / init$lambda0_init),
    log_su1    = log(init$su1_init / init$lambda1_init),
    rho_trans  = atanh(init$coru0u1_init),
    u0 = rep(0, dat2$nstudy),
    u1 = rep(0, dat2$nstudy)
  )
  
  map <- list()
  if(variances=="common"){
    map$log_su0 = factor(rep(1, nsubgroup))
    map$log_su1 = factor(rep(1, nsubgroup))
    map$rho_trans = factor(rep(1, nsubgroup))
  }
  
  dat2$model <- "HoyerRPSubgroup"
  
  # TMB objective
  obj <- TMB::MakeADFun(data=dat2,
                        parameters=parameters,
                        random = c("u0", "u1"),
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
  rep2 <- rename_hoyerrpsub_rows(rep1,groups,gamma0_offset,gamma1_offset)
  
  # Get sensitivities and specificities at the thresholds
  sesp <- getHoyerSESP(rep2, 
                       dat2$threshold, 
                       testdir=testdir, 
                       conflevel=conflevel)
  sesp$subgroup <- rep(groups,lengths(eval_threshold))
  sesp <- sesp[,c("subgroup","threshold","conflevel",
                  "Sens","SensCI_Lower","SensCI_Upper",
                  "Spec","SpecCI_Lower","SpecCI_Upper")]
  
  monotone <- check_monotonicity_subgroup(rep2,groups,knots0,knots1)
  # Result object
  res <- list(
    data         = datao,
    restructured = datar,
    fit          = fit,
    sdreport     = rep,
    sdreport2    = rep2,
    sensspec     = sesp,
    subgroups    = groups,
    variances    = variances,
    knots        = list(knots0=knots0,
                        knots1=knots1),
    monotone     = monotone
  )
  
  # Assign class
  class(res) <- c("HoyerRPSubgroupAFT","HoyerAFT","DTAmodel")
  
  return(res)
}


#' @keywords internal
#' @noRd
rename_hoyerrpsub_rows <- function(ss,groups,gamma0_offset,gamma1_offset) {
  rn <- rownames(ss)
  G <- length(groups)
  # Parameters with one estimate per subgroup
  params <- c( "alpha0", "delta0", "alpha1", "delta1",
               "beta0", "lambda0", "beta1", "lambda1",
               "su0", "su1", "rho", "covu0u1","pen0", "pen1")
  for (p in params) {
    i <- which(rn == p)
    if (length(i) == G) { rn[i] <- paste0(p, "_", groups) }
  }
  # Flattened spline coefficients
  for (p in c("gamma0", "gamma1")) {
    offset <- if (p == "gamma0") gamma0_offset else gamma1_offset
    i <- which(rn == p)
    labels <- rep(paste0(p, "_", groups),times = diff(offset))
    if (length(i) != length(labels)) { stop("Unexpected number of coefficients for ", p, ".") }
    rn[i] <- labels
  }
  rownames(ss) <- rn
  ss
}


#' @keywords internal
#' @noRd
check_monotonicity_subgroup <- function(rep2, groups, knots0, knots1) {
  results <- lapply(groups, function(g) {
    # Nondiseased distribution
    delta0 <- rep2[paste0("delta0_", g), "Estimate"]
    gamma0 <- rep2[rownames(rep2) == paste0("gamma0_", g),"Estimate"]
    mon0   <- check_monotonicity(delta = delta0, gamma = gamma0, knots = knots0[[g]])
    # Diseased distribution
    delta1 <- rep2[paste0("delta1_", g), "Estimate"]
    gamma1 <- rep2[rownames(rep2) == paste0("gamma1_", g),"Estimate"]
    mon1 <- check_monotonicity(delta = delta1,gamma = gamma1,knots = knots1[[g]])
    
    data.frame(subgroup = g,
               monotone0 = mon0$monotone,
               monotone1 = mon1$monotone,
               min_derivative0 = mon0$minimum_derivative,
               min_derivative1 = mon1$minimum_derivative,
               lower_tail0 = unname(mon0$lower_tail_slope),
               upper_tail0 = unname(mon0$upper_tail_slope),
               lower_tail1 = unname(mon1$lower_tail_slope),
               upper_tail1 = unname(mon1$upper_tail_slope))
  })
  do.call(rbind, results)
}



#' Print Method for Hoyer Royston-Parmar Subgroup Objects
#'
#' Displays a concise summary of a fitted Hoyer Royston-Parmar
#' subgroup model, including convergence diagnostics, likelihood-based
#' fit statistics, spline complexity, and global monotonicity.
#'
#' @param x An object of class \code{"HoyerRPSubgroupAFT"}.
#' @param ... Further arguments (unused).
#'
#' @return Invisibly returns the input object.
#'
#' @seealso \code{\link{fitHoyerRPSubgroupAFT}}
#' @method print HoyerRPSubgroupAFT
#' @export
print.HoyerRPSubgroupAFT <- function(x, ...) {
  
  cat("\n", "Hoyer Royston-Parmar Subgroup Model", "\n", sep = "")
  cat(strrep("-", nchar("Hoyer Royston-Parmar Subgroup Model")),"\n\n", sep = "")
  
  n_study    <- length(unique(x$restructured$study))
  n_subgroup <- length(x$subgroups)
  converged  <- x$fit$convergence == 0
  pdHess     <- x$sdreport$pdHess
  ll         <- logLik(x)
  mono       <- all(x$monotone$monotone0 & x$monotone$monotone1)
  
  # Subgroup-specific numbers of interior knots
  nk0 <- lengths(x$knots$knots0) - 2L
  nk1 <- lengths(x$knots$knots1) - 2L
  
  cat("Number of studies   :", n_study, "\n")
  cat("Number of subgroups :", n_subgroup, "\n")
  cat("Optimizer           :", if (converged) "Converged" else "Not converged", "\n")
  cat("Hessian             :", if (pdHess) "Positive definite" else "Not positive definite", "\n")
  cat("Max |grad|          :", max(abs(x$sdreport$gradient.fixed)), "\n")
  cat("-2 log likelihood   :", round(-2 * as.numeric(ll), 3), "( df =", attr(ll, "df"), ")\n")
  cat("AIC                 :", round(AIC(x), 3), "\n")
  cat("BIC                 :", round(BIC(x), 3), "\n")
  cat("\n")
  cat("Distribution        : Royston-Parmar ( logit-CDF )\n")
  cat("Interior knots      :",  paste(nk0, collapse = "-"), "/", paste(nk1, collapse = "-"), "\n")
  cat("Monotonicity        :", if (mono) "Satisfied" else "Not satisfied", "\n")
  cat("Test direction      :", unique(x$data$testdirection), "\n")
  
  cat("\nUse summary() for parameter estimates.\n")
  
  invisible(x)
}


#' Summary Method for Hoyer Royston-Parmar Subgroup Objects
#'
#' Extracts and returns the summary information stored in a fitted
#' \code{HoyerRPSubgroupAFT} model object.
#'
#' This method is part of the standard S3 \code{summary()} generic and
#' provides access to summary statistics computed from the fitted model,
#' as stored in the \code{sdreport2} and \code{sensspec} component of the object.
#'
#' @param object An object of class \code{"HoyerRPSubgroupAFT"}, typically the result
#'   of a call to \code{\link{fitHoyerRPSubgroupAFT}}.
#' @param ... Additional arguments (currently unused).
#'
#' @return A list of class \code{"summary.HoyerRPSubgroupAFT"} with two data frames containing summary statistics derived
#'   from the fitted model.
#' \itemize{
#'   \item \code{sdreport2}: Parameter estimates with standard errors as returned from TMB reported parameters.
#'   \item \code{sensspec}: Estimated sensitivity and specificity with confidence intervals at the specified thresholds.
#'   \item \code{subgroups}: Subgroup names.
#' }
#'
#' @seealso \code{\link{fitHoyerRPSubgroup}} \code{\link{fitHoyerRPSubgroupAFT}}
#'
#' @export
summary.HoyerRPSubgroupAFT <- function(object, ...) {
  ret <- list(sdreport2=object$sdreport2,
              sensspec=object$sensspec,
              subgroups=object$subgroups)
  class(ret) <- c("summary.HoyerRPSubgroupAFT","summary.HoyerAFT","summary.DTAmodel")
  return(ret)
}


#' Plot Results from a Hoyer Royston-Parmar Subgroup Model
#'
#' Produces summary ROC plots for objects of class
#' \code{"HoyerRPSubgroupAFT"} obtained from
#' \code{\link{fitHoyerRPSubgroup}}. The plot displays
#' study-level estimates of sensitivity and specificity,
#' stratified by subgroup, together with subgroup-specific
#' summary ROC curves derived from the fitted logit-CDF 
#' model.
#'
#' @param x An object of class \code{"HoyerRPSubgroupAFT"},
#' as returned by \code{\link{fitHoyerRPSubgroup}}.
#'
#' @param symbol Character vector specifying the symbols
#' used for study-level estimates of the subgroups.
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
#' @param HSROC If \code{TRUE}, subgroup-specific summary
#' ROC curves are added to the plot. Default is \code{TRUE}.
#'
#' @param thresholdrange Threshold ranges over which the
#' subgroup-specific summary ROC curves are plotted.
#' Can be specified as:
#' \describe{
#' \item{\code{NULL}}{
#' The minimum and maximum observed thresholds are used
#' separately for each subgroup. Default.
#' }
#' \item{Numeric vector}{
#' A numeric vector of length two specifying a common
#' threshold range for all subgroups.
#' }
#' \item{Named list}{
#' A named list containing a numeric vector of length two
#' for each subgroup. The names must match the subgroup
#' levels. This allows different threshold ranges for
#' different diagnostic tests.
#' }
#' }
#' All threshold ranges must contain two increasing,
#' positive, finite values.
#'
#' @param col Vector of colours used for subgroup-specific
#' summary ROC curves and study-level point estimates.
#' If \code{NULL}, colours are generated automatically.
#'
#' @param main Character string giving the main title
#' of the plot. Defaults to
#' \code{"Diagnostic Test Accuracy Meta-Analysis"}.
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
#' subgroup legend. More negative values move the legend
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
#' subgroup-specific symbols and colours.
#'
#' The following elements are shown:
#' \itemize{
#' \item Study-level sensitivity and specificity estimates
#' stratified by subgroup.
#' \item Symbols representing observed operating points,
#' with dimensions determined by the selected sizing method.
#' \item Dashed lines connecting observed operating points
#' across thresholds within each study.
#' \item Subgroup-specific summary ROC curves derived
#' from the fitted AFT model.
#' \item A legend identifying the subgroups.
#' }
#'
#' The summary ROC curves are constructed from the
#' subgroup-specific location and scale parameters
#' of the fitted model.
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
#' The summary ROC curves represent the subgroup-specific
#' fitted distributions evaluated at zero random effects.
#' They do not incorporate prediction intervals arising
#' from between-study heterogeneity.
#'
#' The argument \code{thresholdrange} controls the range
#' used to draw the ROC curves. It is independent of
#' \code{eval_threshold} in \code{\link{fitHoyerSubgroup}},
#' which specifies thresholds for reporting sensitivity
#' and specificity estimates with confidence intervals.
#'
#' @return
#' No return value. Called for its side effect of
#' producing a plot.
#'
#' @seealso
#' \code{\link{fitHoyerRPSubgroup}},
#' \code{\link{fitHoyerRP}}
#'
#' @method plot HoyerRPSubgroupAFT
#' @importFrom graphics legend lines par
#' @importFrom grDevices adjustcolor
#' @importFrom stats plogis pnorm
#' @export
plot.HoyerRPSubgroupAFT <- function(x,
                                  symbol=NULL,
                                  scale=0.02, 
                                  size=c("equal","sampsize","se","sampsize_revman","se_revman"),
                                  HSROC=TRUE,
                                  thresholdrange=NULL,
                                  col=NULL,
                                  main="Diagnostic Test Accuracy Meta-Analysis",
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
  sub  <- x$subgroups
  nsub <- length(sub)
  if (!is.null(thresholdrange)) {
    if (is.list(thresholdrange)) {
      if (is.null(names(thresholdrange)) || anyDuplicated(names(thresholdrange)) || !setequal(names(thresholdrange), sub)) {
        stop("'thresholdrange' must be a named list ","matching the subgroup levels.")
      }
      thresholdrange <- thresholdrange[sub]
      valid <- vapply(thresholdrange, function(z) { is.numeric(z) &&
          length(z) == 2L &&
          all(is.finite(z)) &&
          all(z > 0) &&
          z[1] < z[2]},
          logical(1))
      if (!all(valid)) {
        stop("Each subgroup threshold range must contain ","two increasing positive finite values.")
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
  aes  <- validateSubgroupAesthetics(col = col, symbol = symbol, nsub = nsub)
  col  <- aes$col
  col2 <- aes$col2
  symbols2 <- aes$symbols2
  symb <- integer(nsub)
  ###
  oldpar <- par(no.readonly = TRUE)
  on.exit(par(oldpar))
  par(mar = c(5, 4, 4, 10),pty = "s")
  plot_SESPGRID(main = main)
  warn_unestimable_sroc_points(HH)
  pct <- getWEIGHTS(xdata = HH,size = size)
  # Plot study level estimates 
  for (i in seq_along(sub)) {
    sg <- as.character(HH$subgroup) == sub[i]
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
  for (i in seq_along(sub)) {
    sg <- as.character(HH$subgroup) == sub[i]
    studies <- unique(HH$study[sg])
    for (st in studies) {
      d <- HH[sg & HH$study == st,,drop = FALSE]
      d <- d[order(d$threshold),,drop = FALSE]
      graphics::lines(d$fpr,d$sens,col = grDevices::adjustcolor(col[i],alpha.f = 0.5),lty = 3,lwd = 1)
    }
  }
  ### Plot meta-analytical summary ROC curve
  ### Plot meta-analytical summary ROC curves
  if (isTRUE(HSROC)) {
    for (i in seq_along(sub)) {
      g <- sub[i]
      # Subgroup-specific Royston-Parmar parameters
      alpha0 <- x$sdreport2[paste0("alpha0_", g), "Estimate"]
      alpha1 <- x$sdreport2[paste0("alpha1_", g), "Estimate"]
      delta0 <- x$sdreport2[paste0("delta0_", g), "Estimate"]
      delta1 <- x$sdreport2[paste0("delta1_", g), "Estimate"]
      # All spline coefficients belonging to this subgroup
      gamma0 <- x$sdreport2[rownames(x$sdreport2) == paste0("gamma0_", g),"Estimate"]
      gamma1 <- x$sdreport2[rownames(x$sdreport2) == paste0("gamma1_", g),"Estimate"]
      # Subgroup-specific knot vectors
      knots0 <- x$knots$knots0[[g]]
      knots1 <- x$knots$knots1[[g]]
      # Threshold range for subgroup
      if (is.null(thresholdrange)) {
        th <- HH$threshold[as.character(HH$subgroup) == g]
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
      
      # Draw subgroup-specific SROC curve
      graphics::lines(roc_points$fpr,roc_points$sens,col = col[i],lwd = 2)}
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
                   legend = sub,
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
#' @param x Object of class \code{"HoyerRPSubgroupAFT"}
#' @param conflevel Confidence level for confidence intervals. Default is 0.95.
#' @param subgroup_label Column name for the subgroup. Defaults to \code{"Subgroup"}.
#' @param ... Additional graphical arguments (not currently in use)
#'
#' @method forest HoyerRPSubgroupAFT
#' @importFrom forestploter forest edit_plot
#' @importFrom grid unit
#' @importFrom stats qbeta
#' @return
#' Invisibly returns a \code{forestploter} object. Users may further modify the plot
#' using \code{forestploter} functions before printing or exporting.
#' @export
forest.HoyerRPSubgroupAFT <- function(x,conflevel=0.95, subgroup_label="Subgroup",...) {
  forest.HoyerSubgroupAFT(x=x,conflevel=conflevel,subgroup_label=subgroup_label,...)
}
