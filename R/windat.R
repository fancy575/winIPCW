#' Simulated Semi-Competing Risks Trial
#'
#' @description A fixed simulated trial of 800 participants (400 per arm) with death and first hospitalization. This is the two-component dataset used in the revised tutorial.
#'
#' @format A long-format data frame with columns
#' \describe{
#' \item{id}{Participant ID.}
#' \item{A}{Treatment indicator, 0 or 1.}
#' \item{Z1, Z2, Z3}{Baseline covariates.}
#' \item{event_type}{0 for common follow-up, 1 for death, 2 for hospitalization. For the three-component dataset, see \code{\link{ctw_example}}.}
#' \item{time}{Observed time in months.}
#' \item{status}{0 for follow-up rows; 1 for observed first events.}
#' }
#'
#' @details Generated with a Gumbel-Hougaard survival copula (theta=2), the primary Weibull PH parameters and censoring model in the revised manuscript, and an administrative horizon of 24 months. Nonfatal events are observed only before death and follow-up ends. The generating seed and code are in validation/generate_example.py in the source project. No real patient data are used.
#'
#' @source Simulated data. Reproducible generation script: \code{validation/generate_example.py} in the source project (seed 20261205).
#'
#' @seealso \code{\link{ctw_example}}, \code{\link{winIPCW}}
#'
#' @examples
#' head(winIPCW::windat)
#' # The dataset is also available after library(winIPCW).
#' @keywords datasets
"windat"
