#' Fit an Arm-Based HSROC Network Meta-Analysis Model
#'
#' Fits an arm-based hierarchical summary receiver operating characteristic
#' (HSROC) model for network meta-analysis of diagnostic test accuracy.
#' The model uses a binomial-normal likelihood and is fitted by maximum
#' likelihood using a custom \code{TMB} template and the Laplace
#' approximation.
#'
#' The model permits multiple diagnostic tests to be evaluated within the
#' same study. Test arms from the same study share independent study-level
#' random effects for latent diagnostic accuracy and threshold. Additional
#' independent arm-level random effects account for residual heterogeneity
#' among study-test combinations.
#'
#' For study \eqn{i} and test \eqn{k}, define the latent accuracy and
#' threshold parameters as
#'
#' \deqn{
#' \Lambda_{ik}
#' =
#' \Lambda_k+\alpha_i+\delta_{\alpha,ik}
#' }
#'
#' and
#'
#' \deqn{
#' \Theta_{ik}
#' =
#' \Theta_k+\theta_i+\delta_{\theta,ik}.
#' }
#'
#' The corresponding logit-sensitivity and logit-specificity are
#'
#' \deqn{
#' \mathrm{logit}(Se_{ik})
#' =
#' \left(
#' \Theta_{ik}+\frac{\Lambda_{ik}}{2}
#' \right)
#' \exp\left(-\frac{\beta_k}{2}\right)
#' }
#'
#' and
#'
#' \deqn{
#' \mathrm{logit}(Sp_{ik})
#' =
#' -
#' \left(
#' \Theta_{ik}-\frac{\Lambda_{ik}}{2}
#' \right)
#' \exp\left(\frac{\beta_k}{2}\right).
#' }
#'
#' The study-level random effects are assumed independent:
#'
#' \deqn{
#' \alpha_i\sim N(0,\sigma_\alpha^2)
#' }
#'
#' and
#'
#' \deqn{
#' \theta_i\sim N(0,\sigma_\theta^2).
#' }
#'
#' The arm-level residual effects are also assumed independent:
#'
#' \deqn{
#' \delta_{\alpha,ik}\sim N(0,\tau_\alpha^2)
#' }
#'
#' and
#'
#' \deqn{
#' \delta_{\theta,ik}\sim N(0,\tau_\theta^2).
#' }
#'
#' By default, a common shape parameter is estimated across diagnostic
#' tests. Test-specific shape parameters can be estimated by setting
#' \code{constrain = NULL} or by otherwise omitting the \code{"shape"}
#' constraint.
#'
#' @param data A \code{data.frame} containing one row for each observed
#'   study-test arm. Each study-test combination must occur only once.
#' @param TP True positives (column name).
#' @param FP False positives (column name).
#' @param FN False negatives (column name).
#' @param TN True negatives (column name).
#' @param study Study identifier (column name). Multiple rows may have the
#'   same study identifier when a study evaluates more than one diagnostic
#'   test.
#' @param test Diagnostic test identifier (column name). At least two
#'   diagnostic tests are required.
#' @param constrain Optional character vector specifying model parameters
#'   to be constrained during estimation. The default is
#'   \code{"shape"}, corresponding to a common HSROC shape parameter
#'   across tests.
#'
#'   Constraints can be useful for sparse networks, models with
#'   near-boundary variance estimates, sensitivity analyses, or formal
#'   comparisons of reduced and unrestricted models.
#'
#'   Allowed values are:
#'   \describe{
#'     \item{\code{"accuracy"}}{
#'       All test-specific accuracy parameters \eqn{\Lambda_k} are
#'       constrained to be equal. The model therefore contains no
#'       test effect on latent diagnostic accuracy.
#'     }
#'     \item{\code{"threshold"}}{
#'       All test-specific threshold parameters \eqn{\Theta_k} are
#'       constrained to be equal. The model therefore contains no
#'       test effect on threshold.
#'     }
#'     \item{\code{"shape"}}{
#'       All test-specific shape parameters \eqn{\beta_k} are constrained
#'       to be equal. This fits a common-shape HSROC network model and is
#'       the default.
#'     }
#'     \item{\code{"shape_zero"}}{
#'       All shape parameters are fixed at zero. This imposes symmetric
#'       HSROC curves. This constraint overrides \code{"shape"} if both
#'       are supplied.
#'     }
#'     \item{\code{"sigma2_alpha"}}{
#'       The shared study-level accuracy variance
#'       \eqn{\sigma_\alpha^2} is fixed at zero.
#'     }
#'     \item{\code{"sigma2_theta"}}{
#'       The shared study-level threshold variance
#'       \eqn{\sigma_\theta^2} is fixed at zero.
#'     }
#'     \item{\code{"tau2_alpha"}}{
#'       The arm-level residual accuracy variance
#'       \eqn{\tau_\alpha^2} is fixed at zero.
#'     }
#'     \item{\code{"tau2_theta"}}{
#'       The arm-level residual threshold variance
#'       \eqn{\tau_\theta^2} is fixed at zero.
#'     }
#'   }
#'
#'   Multiple constraints may be supplied simultaneously. For example,
#'
#'   \code{constrain = c("shape", "tau2_theta")}
#'
#'   fits a common-shape model with no arm-level residual threshold
#'   heterogeneity. Setting \code{constrain = NULL} estimates separate
#'   accuracy, threshold, and shape parameters for every test and estimates
#'   all four variance components.
#' @param spec Optional specificity value or numeric vector of specificity
#'   values at which test-specific sensitivity is evaluated on the fitted
#'   HSROC curves. Every value must be strictly between zero and one.
#'   If \code{NULL}, the median observed specificity is used.
#' @param conflevel Confidence level for confidence intervals. The default
#'   is \code{0.95}.
#' @param verbose Whether output from the inner \code{TMB} random-effects
#'   optimization should be printed. The default is \code{FALSE}.
#'
#' @details
#' The input data must be in arm-based long format, with one row for each
#' observed combination of study and diagnostic test. Studies evaluating
#' multiple tests should therefore contribute multiple rows with the same
#' study identifier.
#'
#' Test arms from the same study share the study-level latent accuracy
#' effect \eqn{\alpha_i} and threshold effect \eqn{\theta_i}. Arm-level
#' deviations \eqn{\delta_{\alpha,ik}} and
#' \eqn{\delta_{\theta,ik}} represent residual variation among
#' study-test combinations after the shared study effects have been taken
#' into account.
#'
#' The total latent variance for a future study-test arm is
#'
#' \deqn{
#' \sigma_\alpha^2+\tau_\alpha^2
#' }
#'
#' for accuracy and
#'
#' \deqn{
#' \sigma_\theta^2+\tau_\theta^2
#' }
#'
#' for threshold. The corresponding intraclass correlations are
#'
#' \deqn{
#' ICC_\alpha
#' =
#' \frac{\sigma_\alpha^2}
#' {\sigma_\alpha^2+\tau_\alpha^2}
#' }
#'
#' and
#'
#' \deqn{
#' ICC_\theta
#' =
#' \frac{\sigma_\theta^2}
#' {\sigma_\theta^2+\tau_\theta^2}.
#' }
#'
#' These quantities describe the proportions of latent accuracy and
#' threshold variance shared by two diagnostic-test arms from the same
#' study.
#'
#' For a requested specificity \eqn{Sp}, sensitivity for test \eqn{k} is
#' evaluated on its fitted HSROC curve using
#'
#' \deqn{
#' \mathrm{logit}\{Se_k(Sp)\}
#' =
#' \Lambda_k\exp\left(-\frac{\beta_k}{2}\right)
#' -
#' \exp(-\beta_k)\mathrm{logit}(Sp).
#' }
#'
#' Wald confidence intervals are calculated on the logit-sensitivity scale
#' using delta-method standard errors and are then transformed to the
#' probability scale. These sensitivities are evaluations of the fitted
#' HSROC curves at a common specificity and should not be confused with the
#' test-specific summary operating points.
#'
#' Study-level parameters are additionally transformed to the equivalent
#' bivariate Reitsma parameterization. For each test, the recovered output
#' contains the summary logit-sensitivity and logit-specificity and their
#' implied study-level variances and covariance. These recovered quantities
#' are algebraic transformations of the fitted HSROC parameters and are
#' returned without standard errors.
#'
#' The model assumes independence of accuracy and threshold random effects
#' at both the study and arm levels. After transformation to
#' logit-sensitivity and logit-specificity coordinates, this generally
#' implies nonzero covariance between sensitivity and specificity effects.
#' Consequently, this model is not generally equivalent to a Nyaga model,
#' which assumes independent residual arm effects directly on the
#' logit-sensitivity and logit-specificity scales.
#'
#' Estimates of a study-level or arm-level variance component may occur at
#' or near zero. In that situation, Wald standard errors for the affected
#' variance component and related quantities may be unreliable, although
#' inference for test-specific fixed effects may remain usable. The
#' \code{constrain} argument permits corresponding reduced models to be
#' fitted explicitly.
#'
#' For HSROC network models, the \code{nobs} attribute of the
#' log-likelihood is the number of observed study-test arms. Each arm
#' contributes one sensitivity and one specificity binomial likelihood
#' component. Because arms from the same study are dependent, BIC should be
#' interpreted as a conventional model-comparison measure.
#'
#' @return A list of class \code{"HSROCnet"} and \code{"DTAmodel"} with
#' components:
#' \itemize{
#'   \item \code{data}: The analyzed data with derived quantities.
#'   \item \code{fit}: Optimization result returned by
#'   \code{\link[stats]{nlminb}}.
#'   \item \code{sdreport}: The \code{TMB} standard report.
#'   \item \code{sdreport2}: Summary of reported and derived model
#'   parameters with test-specific row names.
#'   \item \code{sensspec}: Test-specific sensitivities evaluated at the
#'   specificity value or values supplied through \code{spec}, with
#'   confidence intervals on the probability scale.
#'   \item \code{Reitsma_recovered}: Test-specific summary
#'   logit-sensitivity and logit-specificity parameters and the implied
#'   study-level Reitsma variance-covariance quantities, recovered
#'   algebraically from the fitted HSROC model.
#'   \item \code{constrain}: Character vector identifying the constraints
#'   applied during model fitting.
#'   \item \code{tests}: Diagnostic test levels used in the fitted model, in
#'   model-matrix order. The first level is the reference test for accuracy,
#'   threshold, and shape contrasts.
#' }
#'
#' @examples
#' \dontrun{
#' data("HPV")
#'
#' ## Common-shape HSROC network model
#' fit <- fitHSROCnet(
#'   data = HPV,
#'   TP = TP,
#'   FP = FP,
#'   FN = FN,
#'   TN = TN,
#'   study = StudyID,
#'   test = Test
#' )
#' }
#'
#' @references
#' Rutter, C. M., & Gatsonis, C. A. (2001).
#' A hierarchical regression approach to meta-analysis of diagnostic test
#' accuracy evaluations.
#' \emph{Statistics in Medicine}, 20(19), 2865--2884.
#' \doi{10.1002/sim.942}
#'
#' Harbord, R. M., Deeks, J. J., Egger, M., Whiting, P., & Sterne,
#' J. A. C. (2007).
#' A unification of models for meta-analysis of diagnostic accuracy
#' studies.
#' \emph{Biostatistics}, 8(2), 239--251.
#' \doi{10.1093/biostatistics/kxl004}
#'
#' Nyaga, V. N., Aerts, M., & Arbyn, M. (2018).
#' ANOVA model for network meta-analysis of diagnostic test accuracy data.
#' \emph{Statistical Methods in Medical Research}, 27(6), 1766--1784.
#' \doi{10.1177/0962280216669182}
#'
#' @importFrom TMB MakeADFun sdreport
#' @importFrom stats median nlminb plogis qnorm model.matrix
#' @export
fitHSROCnet <- function(data,
                        TP, FP, FN, TN,
                        study,
                        test,
                        constrain="shape",
                        spec=NULL,
                        conflevel=0.95,
                        verbose=FALSE){
  
  allowed_constraints <- c(
    "sigma2_alpha",
    "sigma2_theta",
    "accuracy",
    "threshold",
    "shape",
    "shape_zero",
    "tau2_alpha",
    "tau2_theta"
  )
  
  if (!is.null(constrain)) {
    
    if (!is.character(constrain)) {
      stop("'constrain' must be a character vector or NULL.")
    }
    
    invalid_constraints <- setdiff(
      constrain,
      allowed_constraints
    )
    
    if (length(invalid_constraints) > 0) {
      stop(
        "Unknown constraint(s): ",
        paste(invalid_constraints,
              collapse = ", ")
      )
    }
    
  }
  
  if (!is.data.frame(data)) {
    stop("'data' must be a data.frame.")
  }
  
  TP_col       <- deparse(substitute(TP))
  FP_col       <- deparse(substitute(FP))
  FN_col       <- deparse(substitute(FN))
  TN_col       <- deparse(substitute(TN))
  study_col    <- deparse(substitute(study))
  test_col <- deparse(substitute(test))
  
  X <- data.frame(study = data[[study_col]],
                  TP = data[[TP_col]],
                  TN = data[[TN_col]],
                  FP = data[[FP_col]],
                  FN = data[[FN_col]],
                  test = data[[test_col]])
  
  X <- check_data(dat = X, conflevel = conflevel)
  
  X$test  <- droplevels(factor(X$test))
  X$study <- droplevels(factor(X$study))
  ltest   <- levels(X$test)
  n_arm   <- nrow(X)
  n_study <- nlevels(X$study)
  n_test  <- length(ltest)
  if (n_test < 2L) { stop( "'fitHSROCnet()' requires at least two diagnostic tests." ) }
  if (anyDuplicated(X[c("study", "test")])) {
    stop(
      "Each study-test combination must occur only once. ",
      "Aggregate duplicate rows to one 2x2 table per study-test arm."
    )
  }
  
  XP <- getXP(X=X)
  
  # Get starting values
  init <- tryCatch(suppressWarnings(
    fitRutterGatsonisSubgroup(data=X,
                              TP=TP,
                              TN=TN,
                              FN=FN,
                              FP=FP,
                              study=study,
                              subgroup=test,
                              conflevel=conflevel,
                              constrain=NULL)$sdreport),
    error = function(e) NULL)
  ###
  Lambda_init  <- rep(NA_real_,n_test)
  Theta_init   <- rep(NA_real_,n_test)
  beta_init    <- rep(NA_real_,n_test)
  lsalpha_init <- NA_real_
  lstheta_init <- NA_real_
  ltalpha_init <- NA_real_
  lttheta_init <- NA_real_
  
  sigma_fraction <- 0.7
  Z <- stats::model.matrix(~ ltest)
  
  if(!is.null(init)){
    Lambda_init  <- as.vector(Z %*% init$par.fixed[names(init$par.fixed) == "accuracy_coef"])
    Theta_init   <- as.vector(Z %*% init$par.fixed[names(init$par.fixed) == "threshold_coef"])
    beta_init    <- as.vector(Z %*% init$par.fixed[names(init$par.fixed) == "shape_coef"])
    lsalpha_init <- init$par.fixed["log_sigma_alpha"] + 0.5*log(sigma_fraction)
    lstheta_init <- init$par.fixed["log_sigma_theta"] + 0.5*log(sigma_fraction)
    ltalpha_init <- init$par.fixed["log_sigma_alpha"] + 0.5*log(1-sigma_fraction)
    lttheta_init <- init$par.fixed["log_sigma_theta"] + 0.5*log(1-sigma_fraction)
  }
  Lambda_init[!is.finite(Lambda_init)] <- 0
  Theta_init[!is.finite(Theta_init)] <- 0
  beta_init[!is.finite(beta_init)] <- 0
  if(!is.finite(lsalpha_init)){lsalpha_init <- 0.5*log(0.5)}
  if(!is.finite(lstheta_init)){lstheta_init <- 0.5*log(0.125)}
  if(!is.finite(ltalpha_init)){ltalpha_init <- 0.5*log(0.25)}
  if(!is.finite(lttheta_init)){lttheta_init <- 0.5*log(0.0625)}
  # spec
  if (is.null(spec)) {
    sm <- stats::median(XP$spec, na.rm = TRUE)
    spec <- if (is.finite(sm)) sm else 0.8 }
  #
  parameters <- list(
    Lambda = Lambda_init,
    Theta = Theta_init,
    beta = beta_init,
    
    log_sigma_alpha = lsalpha_init,
    log_sigma_theta = lstheta_init,
    
    alpha = rep(0,n_study),
    theta = rep(0,n_study),
    
    log_tau_alpha = ltalpha_init,
    log_tau_theta = lttheta_init,
    
    delta_alpha = rep(0,n_arm),
    delta_theta = rep(0,n_arm)
  )
  
  dat2 <- list(
    TP    = X$TP,
    FP    = X$FP,
    FN    = X$FN,
    TN    = X$TN,
    study = as.numeric(X$study) - 1,
    test  = as.numeric(X$test) - 1,
    spec  = spec
  )
  
  dat2$model <- "HSROCnet"
  
  map <- list()
  if("accuracy" %in% constrain){
    map$Lambda = factor(rep(1,n_test))
  }
  if("threshold" %in% constrain){
    map$Theta = factor(rep(1,n_test))
  }
  if("shape" %in% constrain){
    map$beta = factor(rep(1,n_test))
  }
  if("shape_zero" %in% constrain) {
    parameters$beta <- rep(0,n_test)
    map$beta <- factor(rep(NA,n_test))
  }
  if("sigma2_alpha" %in% constrain) {
    parameters$log_sigma_alpha <- log(.Machine$double.eps)
    map$log_sigma_alpha <- factor(NA)
  }
  if("sigma2_theta" %in% constrain) {
    parameters$log_sigma_theta <- log(.Machine$double.eps)
    map$log_sigma_theta <- factor(NA)
  }
  if("tau2_alpha" %in% constrain) {
    parameters$log_tau_alpha <- log(.Machine$double.eps)
    map$log_tau_alpha <- factor(NA)
  }
  if("tau2_theta" %in% constrain) {
    parameters$log_tau_theta <- log(.Machine$double.eps)
    map$log_tau_theta <- factor(NA)
  }
  
  obj <- TMB::MakeADFun(data=dat2,
                        parameters=parameters,
                        map=if(length(map) == 0) NULL else map,
                        random = c("alpha", "theta", "delta_alpha", "delta_theta"),
                        silent=!verbose,
                        DLL = "dtametaTMB_TMBExports")
  
  fit  <- stats::nlminb(obj$par, 
                        obj$fn, 
                        obj$gr)
  # Convergence warning.
  if (fit$convergence != 0) {
    warning(
      "TMB optimization did not converge. ",
      "Estimates may be unreliable. ",
      "Consider checking starting values, model specification, or data quality."
    )
  }
  
  # Standard errors
  rep  <- TMB::sdreport(obj) 
  if(!rep$pdHess){
    warning(
      "The Hessian matrix is not positive definite. ",
      "Parameter estimates and standard errors may be unreliable. ",
      "Consider checking model specification, data quality, or potential identifiability issues."
    )
  }
  rep1 <- summary(rep,select="report")#p.value=TRUE)
  rep2 <- rename_hsrocnet_rows(rep1,ltest)
  
  lspec <- length(dat2$spec)
  ## Get sensitivities and specificities
  qq   <- stats::qnorm(1-(1-conflevel)/2)
  rlse <- which(rownames(rep2)=="logitsens")
  sesp <- data.frame(subgroup=rep(ltest,each=lspec),
                     spec=rep(dat2$spec,n_test),
                     conflevel=conflevel,
                     logitsens=rep2[rlse,"Estimate"],
                     Std_Error=rep2[rlse,"Std. Error"],
                     CI_Lower=NA,
                     CI_Upper=NA)
  sesp$CI_Lower     <- with(sesp,logitsens-qq*Std_Error)
  sesp$CI_Upper     <- with(sesp,logitsens+qq*Std_Error)
  sesp$Sens         <- with(sesp,stats::plogis(logitsens))
  sesp$SensCI_Lower <- with(sesp,stats::plogis(CI_Lower))
  sesp$SensCI_Upper <- with(sesp,stats::plogis(CI_Upper))
  ## Recover Reitsma parameters
  lamb <- paste0("Lambda_",ltest)
  thet <- paste0("Theta_",ltest)
  bet  <- paste0("beta_",ltest)
  Lambda <- rep2[lamb,"Estimate"]
  Theta  <- rep2[thet,"Estimate"]
  beta   <- rep2[bet,"Estimate"]
  sigma2_alpha <- rep2["sigma2_alpha","Estimate"]
  sigma2_theta <- rep2["sigma2_theta","Estimate"]
  reit <- reit2 <- c()
  for(i in seq_along(ltest)){
    reit  <- getREIT(Lambda[i], Theta[i], beta[i], sigma2_alpha, sigma2_theta)
    reit2 <- rbind(reit2,reit)
  }
  rownames(reit2) <- ltest
  ###
  res <- list(
    data         = XP,
    fit          = fit,
    sdreport     = rep,
    sdreport2    = rep2,
    sensspec     = sesp,
    Reitsma_recovered = reit2,
    constrain    = constrain,
    tests        = ltest
  )
  class(res) <- c("HSROCnet","DTAmodel")
  return(res)
}






#' @keywords internal
#' @noRd
rename_hsrocnet_rows <- function(ss, ltest) {
  rn <- rownames(ss)
  
  if (is.null(rn)) {
    rn <- rep("", nrow(ss))
  }
  
  ## Test-specific absolute parameters
  i_Lambda <- which(rn == "Lambda")
  i_Theta  <- which(rn == "Theta")
  i_beta   <- which(rn == "beta")
  
  Lambda_names <- paste0("Lambda_", ltest)
  Theta_names  <- paste0("Theta_", ltest)
  beta_names   <- paste0("beta_",ltest)
  ## Contrasts against the reference test
  i_xi    <- which(rn == "xi")
  i_gamma <- which(rn == "gamma")
  i_delta <- which(rn == "delta")
  
  xi_names    <- paste0("xi_", ltest[-1])
  gamma_names <- paste0("gamma_", ltest[-1])
  delta_names <- paste0("delta_",ltest[-1])
  
  ## 
  rn[i_Lambda] <- Lambda_names
  rn[i_Theta]  <- Theta_names
  rn[i_beta]   <- beta_names
  
  rn[i_xi]    <- xi_names
  rn[i_gamma] <- gamma_names
  rn[i_delta] <- delta_names
  
  rownames(ss) <- rn
  ss
}



#' Plot Results from an HSROC Network Model
#'
#' Produces a summary ROC plot for objects of class \code{"HSROCnet"}
#' obtained from \code{\link{fitHSROCnet}}. The plot displays study-level
#' estimates of sensitivity and specificity together with test-specific
#' HSROC curves.
#'
#' Studies evaluating more than one diagnostic test may contribute multiple
#' study-test arms. When requested, observed operating points from two tests
#' evaluated in the same study can be connected to show within-study
#' differences.
#'
#' @param x An object of class \code{"HSROCnet"}, as returned by
#'   \code{\link{fitHSROCnet}}.
#' @param symbol Character vector specifying the symbols used for study-level
#'   estimates of the tests. Available symbols are
#'   \code{"rectangle"}, \code{"ellipse"}, \code{"diamond"},
#'   \code{"triangle"}, \code{"cross"}, \code{"plus"}, and
#'   \code{"star"}. If \code{NULL}, symbols are generated automatically.
#' @param scale Numeric scaling factor controlling study-symbol dimensions.
#'   The default is \code{0.02}. Values below or above the default decrease
#'   or increase all symbol dimensions proportionally. Relative adjustments
#'   can be specified directly. For example, \code{scale = 0.02 * 0.3}
#'   produces marker dimensions equal to 30 percent of the default.
#' @param size Character string controlling the display of study-level point
#'   estimates:
#'   \describe{
#'     \item{\code{"equal"}}{
#'       All study-test arms are shown with equal symbol dimensions. This is
#'       the default.
#'     }
#'     \item{\code{"sampsize"}}{
#'       Horizontal and vertical symbol dimensions are proportional to the
#'       relative numbers of non-diseased and diseased participants,
#'       respectively.
#'     }
#'     \item{\code{"se"}}{
#'       Horizontal and vertical symbol dimensions are proportional to
#'       normalized approximate inverse standard errors of observed logit
#'       specificity and logit sensitivity, respectively.
#'     }
#'     \item{\code{"sampsize_revman"}}{
#'       RevMan-style sample-size scaling. Horizontal and vertical symbol
#'       dimensions are based on the square roots of the numbers of
#'       non-diseased and diseased participants, respectively. A common
#'       analysis-specific scaling constant is chosen so that the average
#'       larger dimension measure across study-test arms equals nine before
#'       adding the fixed baseline dimension.
#'     }
#'     \item{\code{"se_revman"}}{
#'       RevMan-style inverse-standard-error scaling. Horizontal and
#'       vertical symbol dimensions are based on approximate inverse
#'       standard errors of observed logit specificity and logit
#'       sensitivity, respectively. A common analysis-specific scaling
#'       constant is chosen so that the average larger dimension measure
#'       across study-test arms equals nine before adding the fixed baseline
#'       dimension.
#'     }
#'   }
#' @param nudge_legend Numeric horizontal offset for the test legend.
#'   More negative values move the legend farther to the right, outside the
#'   plotting panel. Values closer to zero move the legend closer to the
#'   panel. The default is \code{-0.4}.
#' @param specrange Numeric vector of length two giving the range of
#'   specificities over which each HSROC curve is plotted. Values must be
#'   strictly between zero and one and supplied in increasing order. The
#'   default is \code{c(0.7, 0.995)}.
#' @param col Vector of colours used for test-specific study-level symbols
#'   and HSROC curves. If \code{NULL}, colours are generated automatically.
#' @param main Character string giving the main title of the plot. The
#'   default is
#'   \code{"Diagnostic Test Accuracy Network Meta-Analysis"}.
#' @param HSROC Whether test-specific HSROC curves should be added to the
#'   plot. The default is \code{TRUE}.
#' @param connectstudies Whether observed operating points for two diagnostic
#'   tests evaluated within the same study should be connected. The default
#'   is \code{FALSE}. This option is primarily intended for networks
#'   containing two diagnostic tests.
#' @param studyCI Whether study-level confidence intervals should be displayed
#'   for observed sensitivity and specificity estimates. The default is
#'   \code{FALSE}.
#' @param conflevel Confidence level for study-level confidence intervals.
#'   The default is \code{0.95}.
#' @param studylabels Whether study identifiers should be displayed next to
#'   the study-level estimates. The default is \code{FALSE}.
#' @param legend Whether legends should be displayed. The default is
#'   \code{TRUE}.
#' @param ... Additional graphical arguments. These arguments are currently
#'   reserved for future extensions.
#'
#' @details
#' The plot is constructed on the ROC scale with sensitivity on the vertical
#' axis and specificity on the horizontal axis. The horizontal plotting
#' coordinate is the false-positive rate, \eqn{1-Sp}, with specificity labels
#' displayed in decreasing order.
#'
#' The plot can contain the following elements:
#' \itemize{
#'   \item observed study-level sensitivity and specificity estimates;
#'   \item test-specific HSROC curves.
#' }
#'
#' The plotted HSROC curves represent the conditional mean relationship
#' between sensitivity and specificity for each diagnostic test. They do
#' not incorporate the study-level or arm-level heterogeneity variances.
#' Those variance components describe variation around the fitted latent
#' accuracy and threshold parameters.
#'
#' @return
#' Invisibly returns \code{NULL}. The function is called for its side effect
#' of producing a plot.
#'
#' @references
#' Rutter, C. M., & Gatsonis, C. A. (2001).
#' A hierarchical regression approach to meta-analysis of diagnostic test
#' accuracy evaluations.
#' \emph{Statistics in Medicine}, 20(19), 2865--2884.
#' \doi{10.1002/sim.942}
#'
#' Harbord, R. M., Deeks, J. J., Egger, M., Whiting, P., & Sterne,
#' J. A. C. (2007).
#' A unification of models for meta-analysis of diagnostic accuracy
#' studies.
#' \emph{Biostatistics}, 8(2), 239--251.
#' \doi{10.1093/biostatistics/kxl004}
#'
#' Nyaga, V. N., Aerts, M., & Arbyn, M. (2018).
#' ANOVA model for network meta-analysis of diagnostic test accuracy data.
#' \emph{Statistical Methods in Medical Research}, 27(6), 1766--1784.
#' \doi{10.1177/0962280216669182}
#'
#' @seealso \code{\link{fitHSROCnet}}
#' @method plot HSROCnet
#' @importFrom grDevices adjustcolor rainbow
#' @export
plot.HSROCnet <- function(x, 
                          symbol=NULL,
                          scale=0.02,
                          size=c("equal","sampsize","se","sampsize_revman","se_revman"),  
                          nudge_legend=-0.4,
                          specrange=c(0.7,0.995),
                          col=NULL,
                          main="Diagnostic Test Accuracy Network Meta-Analysis",
                          HSROC=TRUE,
                          connectstudies=FALSE,
                          studyCI=FALSE,
                          conflevel=0.95,
                          studylabels=FALSE,
                          legend=TRUE,
                          ...){
  if (!is.numeric(conflevel) || length(conflevel) != 1L ||
      conflevel <= 0 || conflevel >= 1) {
    stop("conflevel must be a single number in (0, 1).")
  }
  if(connectstudies) {
    if(length(unique(x$data$test)) != 2) {
      warning("'connectstudies=TRUE' is only recommended for two-subgroup comparisons." )
    }
  }

  size   <- match.arg(size)
  test   <- x$tests
  ntest  <- length(test)
  warn_unestimable_sroc_points(x$data)
  aes  <- validateSubgroupAesthetics(col=col,symbol=symbol,nsub=ntest)
  col  <- aes$col
  col2 <- aes$col2
  symbols2 <- aes$symbols2
  symb <- vector(mode="integer",length=ntest)
  ##
  oldpar <- par(no.readonly = TRUE)
  on.exit(par(oldpar))
  par(mar = c(5, 4, 4, 10),
      pty="s")   # enlarge right margin
  plot_SESPGRID(main=main)
  # Data points
  pct <- getWEIGHTS(xdata=x$data,size=size)
  ###
  # Plot study level estimates 
  for (i in seq_along(test)){
    sg    <- x$data$test==test[i]
    xspec <- x$data$spec[sg]
    xsens <- x$data$sens[sg]
    pctsp <- pct$sp[sg]
    pctse <- pct$se[sg]
    xstud <- x$data$study[sg]
    xdata <- x$data[sg,]
    ####
    symb[i] <- plotStudyLevelEstimates(xsens=xsens,xspec=xspec,xstud=xstud,xdata=xdata,
                                       symbol=symbols2[i],pctse=pctse,pctsp=pctsp,
                                       scale=scale,col=col2[i],
                                       conflevel=conflevel,studyCI=studyCI,
                                       studylabels=studylabels,LCA=FALSE)
  }
  # Add the ROC curve
  if(isTRUE(HSROC)){
    lamb <- paste0("Lambda_",test)
    bet  <- paste0("beta_",test)
    
    Lambda <- x$sdreport2[lamb,]
    beta   <- x$sdreport2[bet,]
    for(i in seq_along(test)){
      roc_points2 <- getROCpoints(Lambda[i,"Estimate"],
                                  beta[i,"Estimate"],
                                  specrange)
      points(roc_points2, type="l", lwd=2,ann=FALSE,col=col[i])
    }
  }
  ## Connect studies
  if(isTRUE(connectstudies)){
    for(st in unique(x$data$study)){
      tmp <- x$data[x$data$study == st, ]
      tmp <- tmp[order(tmp$test), ]
      if(nrow(tmp) == 2) {
        lines(x = c(1-tmp$spec[1],1-tmp$spec[2]),
              y = c(tmp$sens[1],tmp$sens[2]),
              type="l",col = "grey70",lwd =1)
      }
    }
  }
  ###
  graphics::legend("right",
                   inset = c(nudge_legend, 0),
                   legend = test,
                   col    = col,
                   pch = symb,
                   xpd = TRUE,
                   cex = 1.2,
                   bty = "n")
  if(isTRUE(HSROC)&isTRUE(legend)){
    graphics::legend("bottomright", 
                     bty ="n",
                     legend = c(NA,
                                "HSROC curve",
                                "Study estimates"), 
                     pch = c(NA,NA,symb[1]), 
                     lty = c(NA,1,NA), 
                     lwd = c(NA,2,NA), 
                     col = c(NA,"black","darkgray"))
  }
  invisible(NULL)
}



#' @rdname logLik.dtametaTMB
#' @export
logLik.HSROCnet <- logLik.DTAmodel

#' @rdname coef.dtametaTMB
#' @export
coef.HSROCnet <- coef.DTAmodel

#' @rdname vcov.dtametaTMB
#' @export
vcov.HSROCnet <- vcov.DTAmodel


#' Print Method for HSROCnet Objects
#'
#' Displays a concise summary of a fitted HSROC arm-based diagnostic test
#' accuracy network meta-analysis model, including number of studies, convergence status
#' and likelihood-based fit statistics.
#'
#' @param x An object of class \code{"HSROCnet"}.
#' @param ... Additional arguments (unused).
#'
#' @seealso \code{\link{summary.HSROCnet}}
#' @return
#' Invisibly returns the input object.
#' @method print HSROCnet
#' @export
print.HSROCnet <- function(x, ...) {
  
  cat("\n", "HSROC NMA Model", "\n", sep = "")
  cat(strrep("-", nchar("HSROC NMA Model")), "\n\n", sep = "")
  
  n_study   <- nlevels(x$data$study)
  n_arm     <- nrow(x$data)
  n_test    <- length(x$tests)
  converged <- x$fit$convergence == 0
  pdHess    <- x$sdreport$pdHess
  ll        <- logLik(x)
  
  cat("Number of studies   :", n_study, "\n")
  cat("Number of arms      :", n_arm, "\n")
  cat("Number of tests     :", n_test, "\n")
  cat("Optimizer           :", if (converged) "Converged" else "Not converged", "\n")
  cat("Hessian             :", if (pdHess) "Positive definite" else "Not positive definite", "\n")
  cat("Max |grad|          :", max(abs(x$sdreport$gradient.fixed)), "\n")
  cat("-2 log likelihood   :", round(-2 * as.numeric(ll), 3),"( df =", attr(ll, "df"), ")\n")  
  cat("AIC                 :", round(AIC(x), 3), "\n")
  cat("BIC                 :", round(BIC(x), 3), "\n")
  cat("\nUse summary() for parameter estimates.\n")
  
  invisible(x)
}


#' Summary Method for HSROCnet Objects
#'
#' Extracts key results from an object of class \code{"HSROCnet"}, including
#' parameter estimates, sensitivity and specificity summaries.
#'
#' @param object An object of class \code{"HSROCnet"} as returned by
#'   \code{\link{fitHSROCnet}}.
#' @param ... Additional arguments (currently ignored).
#'
#' @return A list of class \code{"summary.HSROCnet"} with the following components:
#' \itemize{
#'   \item \code{estimates}: Parameter estimates with standard errors.
#'   \item \code{sensspec}: Estimated sensitivity and specificity with confidence intervals.
#'   \item \code{Reitsma_recovered}: Recovered parameters in the Reitsma parameterization.
#'   \item \code{tests}: Test names.
#' }
#'
#' @seealso \code{\link{fitHSROCnet}}
#' @method summary HSROCnet
#' @export
summary.HSROCnet <- function(object, ...) {
  ret <- list(estimates = object$sdreport2,
              sensspec = object$sensspec,
              Reitsma_recovered=object$Reitsma_recovered,
              tests = object$tests)
  class(ret) <- c("summary.HSROCnet","summary.DTAmodel")
  return(ret)
}




#' Coupled Forest Plot for Diagnostic Test Accuracy Meta-Analysis
#' 
#' Provides coupled forest plots of sensitivities and specificities
#' with Clopper-Pearson confidence limits.
#'
#' @param x Object of class \code{"HSROCnet"}
#' @param conflevel Confidence level for confidence intervals. Default is 0.95.
#' @param test_label Column name for the test. Defaults to \code{"Test"}.
#' @param order Specifies the ordering of studies
#'   in the forest plot. Can be `"study"` (default), which orders
#'   observations by study identifier and then subgroup, or
#'   `"test"`, which orders observations by test and then
#'   study identifier.
#' @param ... Additional graphical arguments (not currently in use)
#'
#' @method forest HSROCnet
#' @importFrom forestploter forest edit_plot
#' @importFrom grid unit
#' @importFrom stats qbeta
#' @return
#' Invisibly returns a \code{forestploter} object. Users may further modify the plot
#' using \code{forestploter} functions before printing or exporting.
#' @export
forest.HSROCnet <- function(x,conflevel=0.95, test_label="Test", order=c("study","test"), ...) {
  forest.Nyaga(x=x, conflevel=conflevel,test_label=test_label,order=order, ...)
} 
