#' Power for Two Survival Co-Primary Endpoints from the Moments
#'
#' Internal function that returns the power for each endpoint and for both, for
#' a given total sample size. The sample size does not have to be an integer.
#'
#' @param N Total sample size of the two groups.
#' @param moments List returned by \code{.survival_moments}.
#' @param alpha One-sided significance level.
#'
#' @return A list with \code{power1}, \code{power2} and \code{powerCoprimary}.
#'
#' @details
#' The function evaluates equation (2.4) of Sugimoto et al. (2013).
#'
#' @references
#' Sugimoto, T., Sozu, T., Hamasaki, T., & Evans, S. R. (2013). A logrank
#' test-based method for sizing clinical trials with two co-primary
#' time-to-event endpoints. \emph{Biostatistics}, 14(3), 409-421.
#'
#' @keywords internal
#' @noRd
.power2Survival_core <- function(N, moments, alpha) {

  x <- sqrt(N) * moments[["delta"]] - qnorm(1 - alpha) * moments[["sd_ratio"]]

  list(power1 = pnorm(x[1]),
       power2 = pnorm(x[2]),
       powerCoprimary = .pbivnorm_safe(x[1], x[2], moments[["gamma"]]))
}
