#' Fit Threshold-Based Bivariate Time-to-Event Subgroup Model (Hoyer)
#'
#' Fits a subgroup extension of the threshold-based bivariate
#' accelerated failure time (AFT) model for diagnostic test accuracy
#' (DTA) meta-analysis described by Hoyer et al. (2018).
#' The model is estimated using interval-censored likelihoods
#' via Template Model Builder (TMB).
#'
#' @description
#' This is a high-level wrapper that performs the full workflow
#' for fitting the Hoyer subgroup model:
#' \enumerate{
#' \item Restructuring threshold-based data separately for each subgroup
#' \item Estimation of subgroup-specific initial parameter values
#' \item Combining the interval-censored datasets
#' \item Model fitting via likelihood maximization
#' }
#'
#' The model estimates subgroup-specific location and scale
#' parameters for diseased and non-diseased participants.
#' Between-study variance-covariance matrices can be constrained
#' to be common across subgroups or estimated separately.
#'
#' @param data A data.frame containing study-level diagnostic
#' test accuracy data at multiple thresholds.
#'
#' @param TP True positives (column name).
#' @param FP False positives (column name).
#' @param FN False negatives (column name).
#' @param TN True negatives (column name).
#'
#' @param study Study identifier (column name).
#' Each study identifier must belong to exactly one subgroup.
#'
#' @param subgroup Subgroup identifier (column name).
#' Subgroups may represent different diagnostic tests or
#' other prespecified categories.
#'
#' @param threshold Observed threshold value (column name).
#' Thresholds must be positive and unique within each study.
#'
#' @param smallest Named list containing one positive numeric
#' lower bound for each subgroup. Each value must be smaller
#' than the minimum observed threshold in its subgroup.
#' List names must match the subgroup levels.
#'
#' @param largest Named list containing one positive numeric
#' upper bound for each subgroup. Each value must be greater
#' than the maximum observed threshold in its subgroup.
#' List names must match the subgroup levels.
#'
#' @param testdirection Direction of the diagnostic test.
#' Enter \code{"greater"} when larger test values indicate
#' disease. Enter \code{"less"} when smaller test values
#' indicate disease. Defaults to \code{"greater"}.
#' The direction must be common across subgroups.
#'
#' @param eval_threshold Optional named list specifying
#' the threshold values at which sensitivity and specificity
#' should be evaluated for each subgroup.
#' Each list element may contain one or several positive
#' numeric values.
#' List names must match the subgroup levels.
#' If \code{NULL} (default), the median observed threshold
#' is used separately for each subgroup.
#'
#' @param conflevel Confidence level for confidence intervals
#' for sensitivity and specificity at the selected thresholds.
#' Defaults to \code{0.95}.
#'
#' @param dist Character string specifying the parametric
#' distribution for the AFT model. One of \code{"weibull"},
#' \code{"lognormal"}, or \code{"loglogistic"} (default).
#'
#' @param roc_constrain Optional character string specifying
#' constraints on the subgroup-specific fixed-effect
#' distributional parameters:
#' \describe{
#' \item{\code{NULL}}{
#' No constraints on the subgroup-specific fixed-effect
#' parameters. Default.
#' }
#' \item{"roc"}{
#' Constrains the ROC parameters
#' \eqn{\log(\lambda_{0g}/\lambda_{1g})} and
#' \eqn{(\beta_{1g}-\beta_{0g})/\lambda_{1g}}
#' to be common across subgroups, resulting in
#' identical fixed-effect ROC curves.
#' }
#' \item{"all"}{
#' Constrains all subgroup-specific location and
#' distributional scale parameters to be common.
#' }
#' }
#' 
#' @param variances Character string specifying the
#' between-study variance-covariance structure:
#' \describe{
#' \item{"common"}{
#' A common bivariate variance-covariance matrix is
#' assumed across all subgroups. Default.
#' }
#' \item{"unequal"}{
#' Separate bivariate variance-covariance matrices
#' are estimated for each subgroup.
#' }
#' }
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
#' The Hoyer subgroup model extends the bivariate
#' interval-censored AFT model by allowing the distributional
#' parameters to vary between subgroups.
#'
#' For study \eqn{i} belonging to subgroup \eqn{g},
#' the location parameters are
#'
#' \deqn{\eta_{0i} = \beta_{0g} + u_{0i}}
#'
#' and
#'
#' \deqn{\eta_{1i} = \beta_{1g} + u_{1i},}
#'
#' where \eqn{\beta_{0g}} and \eqn{\beta_{1g}} are
#' subgroup-specific location parameters for non-diseased
#' and diseased participants, respectively.
#'
#' The study-specific random effects follow a bivariate
#' normal distribution:
#'
#' \deqn{
#' (u_{0i},u_{1i})^\top \sim N_2(0,\Sigma_g).
#' }
#'
#' Under \code{variances = "unequal"}, each subgroup
#' has its own random-effect standard deviations and
#' correlation.
#'
#' Under \code{variances = "common"}, the random-effect
#' standard deviations and correlation are constrained
#' to be equal across subgroups.
#'
#' When \code{variances = "unequal"} and \code{roc_constrain=NULL}, 
#' the likelihood
#' factorizes across subgroups, provided that each study
#' belongs to exactly one subgroup.
#' The resulting model is equivalent to fitting separate
#' Hoyer models to the subgroups, apart from numerical
#' optimization differences.
#' 
#' The distributional scale parameters are subgroup-specific
#' under \code{roc_constrain = NULL} and
#' \code{roc_constrain = "roc"}, but common across subgroups
#' under \code{roc_constrain = "all"}.
#'
#' Missing values are removed during data restructuring.
#' A message identifies the affected studies.
#' 
#' @examples
#' \dontrun{
#' data("prostate")
#' prostate2 <- prostate[prostate$consistent==1,]
#' prostate2$study2 <- paste0(prostate2$study,"_",prostate2$test)
#' fit <- fitHoyerSubgroup(data = prostate2,
#'                         TP=TP,FP=FP,FN=FN,TN=TN,
#'                         study=study2,
#'                         subgroup=test,
#'                         threshold=threshold,
#'                         smallest = list("4K" = 0.1,"PCA3" = 0.1,"PHI" = 0.1),
#'                         largest = list("4K" = 25,"PCA3" = 85,"PHI" = 85))
#'
#' fit
#' summary(fit)
#' }
#'
#' @return
#' An object of class \code{"HoyerSubgroupAFT"},
#' inheriting from \code{"HoyerAFT"} and
#' \code{"DTAmodel"}, containing:
#' \describe{
#' \item{data}{Processed original data including subgroup identifiers}
#' \item{restructured}{Combined interval-formatted data}
#' \item{fit}{Optimization output from \code{nlminb}}
#' \item{sdreport}{TMB report object}
#' \item{sdreport2}{Summary of reported parameters,
#' with subgroup-specific parameter names}
#' \item{distcode}{Distribution code used in the model}
#' \item{sensspec}{Subgroup-specific sensitivity and
#' specificity estimates at the selected thresholds}
#' \item{subgroups}{Subgroup labels}
#' \item{roc_constrain}{Selected constraint on the
#' subgroup-specific fixed-effect parameters.}
#' \item{variances}{Selected variance-covariance structure}
#' }
#'
#' @references
#' Hoyer, A., Hirt, S., Kuss, O. (2018).
#' Meta-analysis of full ROC curves using bivariate
#' time-to-event models for interval-censored data.
#' \emph{Research Synthesis Methods}, 9(1), 62-72.
#' \doi{10.1002/jrsm.1273}
#'
#' @seealso
#' \code{\link{fitHoyer}},
#' \code{\link{fitHoyerAFT}},
#' \code{\link{fitHoyerSubgroupAFT}}
#'
#' @export

fitHoyerSubgroup <- function(data,
                             TP,FP,FN,TN,
                             study,
                             subgroup,
                             threshold,
                             smallest,
                             largest,
                             testdirection=c("greater","less"),
                             eval_threshold=NULL,
                             conflevel=0.95,
                             dist="loglogistic",
                             roc_constrain=NULL,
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
  
  init  <- lapply(res,function(x) { initHoyerAFT( restructured = x$restructured, dist = dist ) } )
  init2 <- do.call(rbind,init)
  rownames(init2) <- groups
  
  restructured  <- lapply(seq_along(res), function(j) {x <- res[[j]]$restructured; x$subgroup <- groups[j]; x} )
  restructured2 <- do.call(rbind, restructured)
  
  original  <- lapply(seq_along(res), function(j) { x <- res[[j]]$original; x$subgroup <- groups[j]; x })
  original2 <- do.call(rbind,original)
  
  res2 <- list(restructured=restructured2,
               original=original2)
  
  fit <- fitHoyerSubgroupAFT(res2,init2,
                             eval_threshold=eval_threshold,
                             conflevel=conflevel,
                             roc_constrain=roc_constrain,
                             variances=variances,
                             verbose=verbose,
                             control=control)
  
  return(fit)
}



#' Fit Threshold-Based Bivariate Time-to-Event Subgroup Model (HoyerSubgroupAFT)
#'
#' Fits a subgroup-specific bivariate accelerated failure time
#' (AFT) model for diagnostic test accuracy (DTA) meta-analysis
#' using interval-censored likelihoods and Template Model
#' Builder (TMB).
#'
#' The function estimates subgroup-specific location and
#' scale parameters with correlated study-level random effects.
#' The between-study variance-covariance matrix can be
#' constrained to be common across subgroups or estimated
#' separately for each subgroup.
#'
#' The model reports logit-survival quantities, which correspond
#' to sensitivity and false-positive rate for
#' \code{testdirection = "greater"}, and to false-negative
#' rate and specificity for \code{testdirection = "less"}.
#'
#' @param data A list containing:
#' \describe{
#' \item{restructured}{
#' Combined interval-formatted data with subgroup identifiers.
#' }
#' \item{original}{
#' Processed original data containing subgroup identifiers
#' and derived diagnostic accuracy measures.
#' }
#' }
#'
#' The list is typically constructed internally by
#' \code{\link{fitHoyerSubgroup}}.
#'
#' @param init A data frame of subgroup-specific initial
#' parameter values obtained by applying
#' \code{\link{initHoyerAFT}} separately to each subgroup.
#'
#' The data frame must contain one row per subgroup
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
#' Row names must correspond to the subgroup labels.
#'
#' @param conflevel Confidence level for confidence
#' intervals for sensitivity and specificity at the
#' selected thresholds. Defaults to \code{0.95}.
#'
#' @param eval_threshold Named list containing one or more
#' positive numeric evaluation thresholds for each subgroup.
#' List names must match the subgroup labels in \code{init}.
#'
#' The evaluation thresholds are used to calculate
#' subgroup-specific sensitivity and specificity estimates
#' and their confidence intervals.
#'
#' @param roc_constrain Optional character string specifying
#' constraints on the subgroup-specific fixed-effect
#' distributional parameters:
#' \describe{
#' \item{\code{NULL}}{
#' No constraints on the subgroup-specific fixed-effect
#' parameters. Default.
#' }
#' \item{"roc"}{
#' Constrains the ROC parameters
#' \eqn{\log(\lambda_{0g}/\lambda_{1g})} and
#' \eqn{(\beta_{1g}-\beta_{0g})/\lambda_{1g}}
#' to be common across subgroups, resulting in
#' identical fixed-effect ROC curves.
#' }
#' \item{"all"}{
#' Constrains all subgroup-specific location and
#' distributional scale parameters to be common.
#' }
#' }
#' 
#' @param variances Character string specifying the
#' between-study variance-covariance structure:
#' \describe{
#' \item{"common"}{
#' A common bivariate variance-covariance matrix is
#' estimated across all subgroups. Default.
#' }
#' \item{"unequal"}{
#' Separate bivariate variance-covariance matrices
#' are estimated for each subgroup.
#' }
#' }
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
#' likelihood for all subgroups.
#'
#' Subgroup-specific location and scale parameters
#' are estimated for non-diseased and diseased participants.
#'
#' The study-level random effects are assumed to follow
#' a bivariate normal distribution:
#'
#' \deqn{
#' (u_{0i},u_{1i})^\top \sim N_2(0,\Sigma_g),
#' }
#'
#' where \eqn{g} denotes the subgroup to which study
#' \eqn{i} belongs.
#'
#' The covariance matrix is parameterized using
#' two standard deviations and one correlation:
#'
#' \deqn{
#' \Sigma_g =
#' \begin{pmatrix}
#' \sigma_{0g}^2 &
#' \rho_g\sigma_{0g}\sigma_{1g} \\
#' \rho_g\sigma_{0g}\sigma_{1g} &
#' \sigma_{1g}^2
#' \end{pmatrix}.
#' }
#'
#' Under \code{variances = "common"}, TMB parameter
#' mapping constrains the standard deviations and
#' correlations to be equal across subgroups.
#'
#' Under \code{variances = "unequal"}, all covariance
#' parameters are estimated separately.
#'
#' Under \code{roc_constrain = "all"}, the location and
#' distributional scale parameters are common across subgroups.
#'
#' @return
#' An object of class \code{"HoyerSubgroupAFT"},
#' inheriting from \code{"HoyerAFT"} and
#' \code{"DTAmodel"}, containing:
#' \describe{
#' \item{data}{Processed original data}
#' \item{restructured}{Combined interval-formatted data}
#' \item{fit}{Optimization output from \code{nlminb}}
#' \item{sdreport}{TMB report object from \code{sdreport}}
#' \item{sdreport2}{Summary of reported parameters,
#' with subgroup-specific parameter names}
#' \item{distcode}{Distribution code used in the model}
#' \item{sensspec}{Subgroup-specific sensitivity and
#' specificity estimates at the selected thresholds}
#' \item{subgroups}{Subgroup labels}
#' \item{roc_constrain}{Selected constraint on the
#' subgroup-specific fixed-effect parameters.}
#' \item{variances}{Selected variance-covariance structure}
#' }
#'
#' @references
#' Hoyer, A., Hirt, S., Kuss, O. (2018).
#' Meta-analysis of full ROC curves using bivariate
#' time-to-event models for interval-censored data.
#' \emph{Research Synthesis Methods}, 9(1), 62-72.
#' \doi{10.1002/jrsm.1273}
#'
#' @seealso
#' \code{\link{fitHoyerSubgroup}},
#' \code{\link{fitHoyerAFT}},
#' \code{\link{initHoyerAFT}},
#' \code{\link{restructure_data}}
#'
#' @importFrom TMB MakeADFun sdreport
#' @importFrom stats nlminb
#'
#' @export
fitHoyerSubgroupAFT <- function(data, 
                                init, 
                                conflevel=0.95, 
                                eval_threshold, 
                                roc_constrain = NULL,
                                variances = c("common","unequal"),
                                verbose=FALSE,
                                control=list()) {
  
  variances <- match.arg(variances)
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
  study_groups   <- study_groups[match(levels(study_factor),as.character(study_groups$study)),,drop = FALSE]
  if (anyNA(study_groups$study)) { stop("Could not match all studies to subgroups.") }
  study_subgroup <- as.integer(study_groups$subgroup) - 1
  
  # Prepare TMB data
  dat2 <- list(
    lowerB    = datar$lowerB,
    upperB    = datar$upperB,
    events0   = datar$events0,
    events1   = datar$events1,
    threshold = threshold_tmb,
    threshold_subgroup = threshold_subgroup_tmb,
    ctype     = as.integer(datar$ctype),
    study     = as.integer(factor(datar$study)) - 1,
    subgroup  = as.integer(subgroup_factor) - 1,
    study_subgroup = study_subgroup,
    nstudy    = length(unique(datar$study)),
    nsubgroup = nsubgroup,
    dist      = init$distcode[1]
  )
  
  init_ratio <- log(init$lambda0_init/init$lambda1_init)
  init_delta <- (init$beta1_init - init$beta0_init)/init$lambda1_init
  # Parameters
  parameters <- list(
    beta0       = init$beta0_init,
    log_lambda1 = log(init$lambda1_init),
    log_ratio   = init_ratio,
    delta       = init_delta,
    log_su0     = log(init$su0_init),
    log_su1     = log(init$su1_init),
    rho_trans   = atanh(init$coru0u1_init),
    u0 = rep(0, dat2$nstudy),
    u1 = rep(0, dat2$nstudy)
  )
  
  map <- list()
  if(variances=="common"){
    map$log_su0 = factor(rep(1, nsubgroup))
    map$log_su1 = factor(rep(1, nsubgroup))
    map$rho_trans = factor(rep(1, nsubgroup))
  }
  if(!is.null(roc_constrain)){
    if (roc_constrain == "roc") {
      map$log_ratio <- factor(rep(1, nsubgroup))
      map$delta     <- factor(rep(1, nsubgroup))
    }
    if (roc_constrain == "all"){
      map$beta0       <- factor(rep(1, nsubgroup))
      map$log_lambda1 <- factor(rep(1, nsubgroup))
      map$log_ratio   <- factor(rep(1, nsubgroup))
      map$delta       <- factor(rep(1, nsubgroup))
    }
  }

  dat2$model <- "HoyerSubgroup"
  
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
  rep2 <- rename_hoyersub_rows(rep1,groups)
  
  # Get sensitivities and specificities at the thresholds
  sesp <- getHoyerSESP(rep2, 
                       dat2$threshold, 
                       testdir=testdir, 
                       conflevel=conflevel)
  sesp$subgroup <- rep(groups,lengths(eval_threshold))
  sesp <- sesp[,c("subgroup","threshold","conflevel",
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
    subgroups    = groups,
    roc_constrain= roc_constrain,
    variances    = variances
  )
  
  # Assign class
  class(res) <- c("HoyerSubgroupAFT","HoyerAFT","DTAmodel")
  
  return(res)
}


#' @keywords internal
#' @noRd
rename_hoyersub_rows <- function(ss, lsub) {
  rn <- rownames(ss)
  params <- c("beta0", "beta1","lambda0", "lambda1",
              "su0","su1","rho","covu0u1",
              "log_ratio","delta")
  for (p in params) {
    i <- which(rn == p)
    rn[i] <- paste0(p, "_", lsub)
  }
  rownames(ss) <- rn
  ss
}



#' Print Method for Hoyer Subgroup Objects
#'
#' Displays a concise summary of a fitted Hoyer Subgroup AFT model, including
#' distribution, number of studies, convergence status, and likelihood-based fit statistics.
#'
#' @param x An object of class \code{"HoyerSubgroupAFT"}.
#' @param ... Further arguments (unused).
#' @return
#' Invisibly returns the input object.
#' @seealso \code{\link{summary.HoyerSubgroupAFT}}
#' @method print HoyerSubgroupAFT
#' @export
print.HoyerSubgroupAFT <- function(x, ...) {
  
  cat("\n", "Hoyer Subgroup Model", "\n", sep = "")
  cat(strrep("-", nchar("Hoyer Subgroup Model")), "\n\n", sep = "")
  
  dist_name <- switch(as.character(x$distcode),
                      "1" = "Weibull",
                      "2" = "Lognormal",
                      "3" = "Loglogistic",
                      "Unknown")
  
  n_study   <- length(unique(x$restructured$study))
  n_subgroup<- length(unique(x$restructured$subgroup))
  converged <- x$fit$convergence == 0
  pdHess    <- x$sdreport$pdHess
  ll        <- logLik(x)
  
  cat("Number of studies   :", n_study, "\n")
  cat("Number of subgroups :", n_subgroup, "\n")
  cat("Optimizer           :", if (converged) "Converged" else "Not converged", "\n")
  cat("Hessian             :", if (pdHess) "Positive definite" else "Not positive definite", "\n")
  cat("Max |grad|          :", max(abs(x$sdreport$gradient.fixed)), "\n")
  cat("-2 log likelihood   :", round(-2 * as.numeric(ll), 3),"( df =", attr(ll, "df"), ")\n")  
  cat("AIC                 :", round(AIC(x), 3), "\n")
  cat("BIC                 :", round(BIC(x), 3), "\n")
  cat("\n")
  cat("Distribution        :", dist_name, "\n")
  cat("Test direction      :", unique(x$data$testdirection), "\n")
  
  cat("\nUse summary() for parameter estimates.\n")
  
  invisible(x)
}


#' Summary Method for Hoyer Subgroup Objects
#'
#' Extracts and returns the summary information stored in a fitted
#' \code{HoyerSubgroupAFT} model object.
#'
#' This method is part of the standard S3 \code{summary()} generic and
#' provides access to summary statistics computed from the fitted model,
#' as stored in the \code{sdreport2} and \code{sensspec} component of the object.
#'
#' @param object An object of class \code{"HoyerSubgroupAFT"}, typically the result
#'   of a call to \code{\link{fitHoyerSubgroupAFT}}.
#' @param ... Additional arguments (currently unused).
#'
#' @return A list of class \code{"summary.HoyerSubgroupAFT"} with two data frames containing summary statistics derived
#'   from the fitted model.
#' \itemize{
#'   \item \code{sdreport2}: Parameter estimates with standard errors as returned from TMB reported parameters.
#'   \item \code{sensspec}: Estimated sensitivity and specificity with confidence intervals at the specified thresholds.
#'   \item \code{subgroups}: Subgroup names.
#' }
#'
#' @seealso \code{\link{fitHoyerSubgroup}} \code{\link{fitHoyerSubgroupAFT}}
#'
#' @export
summary.HoyerSubgroupAFT <- function(object, ...) {
  ret <- list(sdreport2=object$sdreport2,
              sensspec=object$sensspec,
              subgroups=object$subgroups)
  class(ret) <- c("summary.HoyerSubgroupAFT","summary.HoyerAFT","summary.DTAmodel")
  return(ret)
}



#' Plot Results from a Hoyer Subgroup Model
#'
#' Produces summary ROC plots for objects of class
#' \code{"HoyerSubgroupAFT"} obtained from
#' \code{\link{fitHoyerSubgroup}}. The plot displays
#' study-level estimates of sensitivity and specificity,
#' stratified by subgroup, together with subgroup-specific
#' summary ROC curves derived from the fitted accelerated
#' failure time (AFT) model.
#'
#' @param x An object of class \code{"HoyerSubgroupAFT"},
#' as returned by \code{\link{fitHoyerSubgroup}}.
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
#' \code{\link{fitHoyerSubgroup}},
#' \code{\link{fitHoyer}}
#'
#' @method plot HoyerSubgroupAFT
#' @importFrom graphics legend lines par
#' @importFrom grDevices adjustcolor
#' @importFrom stats plogis pnorm
#' @export
plot.HoyerSubgroupAFT <- function(x,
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
  if (isTRUE(HSROC)) {
    for (i in seq_along(sub)) {
      g <- sub[i]
      beta0   <- x$sdreport2[paste0("beta0_", g), "Estimate"]
      beta1   <- x$sdreport2[paste0("beta1_", g), "Estimate"]
      lambda0 <- x$sdreport2[paste0("lambda0_", g), "Estimate"]
      lambda1 <- x$sdreport2[paste0("lambda1_", g), "Estimate"]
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
#' @param x Object of class \code{"HoyerSubgroupAFT"}
#' @param conflevel Confidence level for confidence intervals. Default is 0.95.
#' @param subgroup_label Column name for the subgroup. Defaults to \code{"Subgroup"}.
#' @param ... Additional graphical arguments (not currently in use)
#'
#' @method forest HoyerSubgroupAFT
#' @importFrom forestploter forest edit_plot
#' @importFrom grid unit
#' @importFrom stats qbeta
#' @return
#' Invisibly returns a \code{forestploter} object. Users may further modify the plot
#' using \code{forestploter} functions before printing or exporting.
#' @export
forest.HoyerSubgroupAFT <- function(x,conflevel=0.95, subgroup_label="Subgroup",...) {
  if (!is.numeric(conflevel) || length(conflevel) != 1L ||
      conflevel <= 0 || conflevel >= 1) {
    stop("conflevel must be a single number in (0, 1).")
  }
  ss <- getForestSensSpec(xdata=x$data,conflevel=conflevel)
  
  XP <- ss$XP
  XP <- XP[base::order(as.character(XP$study),XP$subgroup,XP$threshold), ]
  dt <- XP[, c("study","subgroup","threshold", "TP","FP","FN","TN","senslabel", "speclabel")]
  dt$study <- as.character(dt$study)
  dt$study[duplicated(dt$study)] <- " "
  
  dt$" "    <- " "
  dt$fsens  <- paste(rep(" ",18),collapse=" ")
  dt$a      <- " "
  dt$fspec  <- paste(rep(" ",18),collapse=" ")  
  cc <- colnames(dt) 
  colnames(dt) <- c("Study",subgroup_label,"Threshold",cc[4:7],
                    ss$senslab,ss$speclab," ",ss$senslab," ",ss$speclab)
  
  getForestPlot(dt=dt,XP=XP,r=2)
}
