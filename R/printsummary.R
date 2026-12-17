#' Print a Diagnostic Test Accuracy Model Summary
#'
#' Prints summary objects returned by
#' \code{summary()} methods for diagnostic
#' test accuracy models.
#'
#' @param x A summary object inheriting from
#'   \code{"summary.DTAmodel"}.
#' @param digits Number of significant digits used for printing.
#' @param ... Additional arguments passed to printing methods.
#'
#' @return Invisibly returns \code{x}.
#' @export

print.summary.DTAmodel <- function(x,
                                   digits = max(8L, getOption("digits") - 8L),
                                   ...) {
  
  mod <- c(
    summary.HoyerAFT = "Summary: Hoyer Model",
    summary.Reitsma = "Summary: Reitsma Model",
    summary.ReitsmaTMB = "Summary: Reitsma TMB Model",
    summary.ReitsmaLCA = "Summary: Reitsma LCA Model",
    summary.ReitsmaSubgroup = "Summary: Reitsma Subgroup Model",
    summary.ReitsmaSubgroupTMB = "Summary: Reitsma Subgroup TMB Model",
    summary.ReitsmaSubgroupLCA = "Summary: Reitsma Subgroup LCA Model",
    summary.RutterGatsonis = "Summary: Rutter & Gatsonis Model",
    summary.RutterGatsonisReg = "Summary: Rutter & Gatsonis Regression Model",
    summary.RutterGatsonisLCA = "Summary: Rutter & Gatsonis LCA Model",
    summary.RutterGatsonisSubgroup = "Summary: Rutter & Gatsonis Subgroup Model",
    summary.RutterGatsonisSubgroupLCA = "Summary: Rutter & Gatsonis Subgroup LCA Model",
    summary.Nyaga = "Summary: Nyaga NMA Model",
    summary.HSROCnet = "Summary: HSROC NMA Model",
    summary.HoyerSubgroupAFT = "Summary: Hoyer Subgroup Model",
    summary.HoyerNMAAFT = "Summary: Hoyer NMA Model",
    summary.HoyerRPAFT = "Summary: Hoyer Royston-Parmar Model",
    summary.HoyerRPSubgroupAFT = "Summary: Hoyer Royston-Parmar Subgroup Model",
    summary.HoyerRPNMAAFT = "Summary: Hoyer Royston-Parmar NMA Model",
    summary.HoyerRPReitsmaNMAAFT = "Summary: Hoyer Royston-Parmar Reitsma NMA Model"
    
  )
  
  titles <- c(
    estimates                 = "Parameter estimates",
    sdreport2                 = "Parameter estimates",
    sensspec                  = "Sensitivity / specificity",
    RutterGatsonis_recovered  = "Recovered HSROC parameters (Rutter-Gatsonis)",
    RutterGatsonis_shapes     = "Level-specific diagonalizing shapes (beta)",
    Reitsma_recovered         = "Recovered bivariate parameters (Reitsma)",
    prevref                   = "Prevalence and reference standard",
    subgroups                 = "Subgroups",
    LRDOR                     = "Diagnostic odds ratio / likelihood ratios"
  )
  
  cl     <- class(x)[1]
  header <- if (cl %in% names(mod)) mod[[cl]] else paste0("Summary: ", sub("^summary\\.", "", cl), " Model")
  
  cat("\n", header, "\n", sep = "")
  cat(strrep("-", nchar(header)), "\n", sep = "")
  
  for (nm in names(x)) {
    
    val <- x[[nm]]
    if (is.null(val)) next
    
    title <- if (nm %in% names(titles)) titles[[nm]] else getdtaSectionTitle(nm)
    
    cat("\n", title, "\n", sep = "")
    cat(strrep("-", nchar(title)), "\n", sep = "")
    
    if (is.data.frame(val) || is.matrix(val)) {
      print(getdtaRoundNumeric(val, digits), digits = digits)
    } else {
      print(val)
    }
  }
  
  cat("\n")
  invisible(x)
}

#' @keywords internal
#' @noRd
getdtaSectionTitle <- function(nm) {
  nm <- gsub("[._]+", " ", nm)
  nm <- gsub("([a-z])([A-Z])", "\\1 \\2", nm)
  nm <- trimws(nm)
  paste0(toupper(substring(nm, 1, 1)), substring(nm, 2))
}

#' @keywords internal
#' @noRd
getdtaRoundNumeric <- function(val, digits) {
  if (is.matrix(val)) {
    if (is.numeric(val)) return(signif(val, digits))
    return(val)
  }
  for (j in seq_along(val)) {
    if (is.numeric(val[[j]])) val[[j]] <- signif(val[[j]], digits)
  }
  val
}

#' @rdname print.summary.DTAmodel
#' @export
print.summary.HoyerAFT <- print.summary.DTAmodel

#' @rdname print.summary.DTAmodel
#' @export
print.summary.Reitsma <- print.summary.DTAmodel

#' @rdname print.summary.DTAmodel
#' @export
print.summary.ReitsmaTMB <- print.summary.DTAmodel

#' @rdname print.summary.DTAmodel
#' @export
print.summary.ReitsmaLCA <- print.summary.DTAmodel

#' @rdname print.summary.DTAmodel
#' @export
print.summary.ReitsmaSubgroup <- print.summary.DTAmodel

#' @rdname print.summary.DTAmodel
#' @export
print.summary.ReitsmaSubgroupTMB <- print.summary.DTAmodel

#' @rdname print.summary.DTAmodel
#' @export
print.summary.ReitsmaSubgroupLCA <- print.summary.DTAmodel

#' @rdname print.summary.DTAmodel
#' @export
print.summary.RutterGatsonis <- print.summary.DTAmodel

#' @rdname print.summary.DTAmodel
#' @export
print.summary.RutterGatsonisReg <- print.summary.DTAmodel

#' @rdname print.summary.DTAmodel
#' @export
print.summary.RutterGatsonisLCA <- print.summary.DTAmodel

#' @rdname print.summary.DTAmodel
#' @export
print.summary.RutterGatsonisSubgroup <- print.summary.DTAmodel

#' @rdname print.summary.DTAmodel
#' @export
print.summary.RutterGatsonisSubgroupLCA <- print.summary.DTAmodel

#' @rdname print.summary.DTAmodel
#' @export
print.summary.Nyaga <- print.summary.DTAmodel

#' @rdname print.summary.DTAmodel
#' @export
print.summary.HSROCnet <- print.summary.DTAmodel

#' @rdname print.summary.DTAmodel
#' @export
print.summary.HoyerNMA <- print.summary.DTAmodel

#' @rdname print.summary.DTAmodel
#' @export
print.summary.HoyerSubgroup <- print.summary.DTAmodel

#' @rdname print.summary.DTAmodel
#' @export
print.summary.HoyerRPAFT <- print.summary.DTAmodel

#' @rdname print.summary.DTAmodel
#' @export
print.summary.HoyerRPSubgroupAFT <- print.summary.DTAmodel

#' @rdname print.summary.DTAmodel
#' @export
print.summary.HoyerRPNMAAFT <- print.summary.DTAmodel

#' @rdname print.summary.DTAmodel
#' @export
print.summary.HoyerRPReitsmaNMAAFT <- print.summary.DTAmodel