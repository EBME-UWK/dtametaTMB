#' Prostate Dataset
#'
#' This is a reduced dataset from Kawada (2023) from a review of liquid biomarkers to diagnose clinically significant prostate cancer.
#' This reduced dataset only contains data from three tests, i.e., "4K", "PCA3", and "PHI", where clinically significant
#' prostate cancer was defined as a Gleason Grade >= 2.
#'
#' @format A data frame with 93 rows and 10 variables:
#' \describe{
#'   \item{study}{Study identifier}
#'   \item{test}{Test/Biomarker identifier}
#'   \item{threshold}{Threshold of the biomarker}
#'   \item{TP}{Number of true positives}
#'   \item{FP}{Number of false positives}
#'   \item{FN}{Number of false negatives}
#'   \item{TN}{Number of true negatives}
#'   \item{D}{Number of diseased}
#'   \item{H}{Number of non-diseased}
#'   \item{consistent}{Whether the diseased/non-diseased counts are consistent}
#'
#' }
#' @source Kawada, T. et al. (2023).
#' *Diagnostic Accuracy of Liquid Biomarkers for Clinically Significant Prostate Cancer Detection: A Systematic Review and Diagnostic Meta-analysis of Multiple Thresholds*.
#' European Urology Oncology, 7, 649-662.
#' \doi{10.1016/j.euo.2023.10.029}
"prostate"