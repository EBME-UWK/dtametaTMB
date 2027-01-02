#' Schuetz Dataset
#'
#' This is the schuetz dataset from Schuetz (2010) from a meta-analysis of 
#' non-invasive coronary angiography using computed tomography (CT) versus magnetic resonance imaging (MRI)
#'
#' @format A data frame with 108 rows and 7 variables:
#' \describe{
#'   \item{test}{Which test was used, CT or MRI}
#'   \item{study}{Study identifier}
#'   \item{TP}{Number of true positives}
#'   \item{FP}{Number of false positives}
#'   \item{FN}{Number of false negatives}
#'   \item{TN}{Number of true negatives}
#'   \item{indirect}{whether the comparison is indirect (=1) or direct (=0)}
#'
#' }
#' @source Schuetz, G. M., et al. (2010).
#' *Meta‐analysis: noninvasive coronary angiography using computed tomography versus magnetic resonance imaging.*
#' Annals of Internal Medicine, 152(3), 167-177.
#' \doi{10.7326/0003-4819-152-3-201002020-00008}
"schuetz"
