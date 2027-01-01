#' Effect Size Ratio Above Which the Correlation Hardly Matters
#'
#' Calculates the smallest ratio of the two standardized effect sizes for which
#' a nonnegative correlation between two co-primary continuous endpoints cannot
#' reduce the sample size, compared with a correlation of zero, by more than a
#' chosen tolerance.
#'
#' @param epsilon Tolerance for the reduction of the sample size, in (0, 1),
#'   for example 0.05 for 5%
#' @param alpha One-sided significance level (typically 0.025 or 0.05)
#' @param beta Target type II error rate (typically 0.1 or 0.2)
#'
#' @return The threshold \eqn{\kappa^*}, a number of at least 1. For every
#'   ratio \eqn{\kappa \geq \kappa^*} of the larger to the smaller standardized
#'   effect size, \code{\link{rmax2Continuous}} is at most \code{epsilon}.
#'
#' @details
#' The threshold is the inverse of \code{\link{rmax2Continuous}} in
#' \eqn{\kappa} and has the explicit form
#' \deqn{\kappa^* = \frac{z_\alpha + \Phi^{-1}[(1 - \beta) /
#' \Phi(\lambda_\epsilon - z_\alpha)]}{\lambda_\epsilon}, \quad
#' \lambda_\epsilon = \frac{z_\alpha + z_\beta}{\sqrt{1 - \epsilon}}.}
#' When \code{epsilon} is at least the maximum reduction rate at
#' \eqn{\kappa = 1}, every ratio satisfies the tolerance and the threshold is 1.
#'
#' If the ratio of a design exceeds the threshold, planning the trial with a
#' correlation of zero costs at most the fraction \code{epsilon} of the sample
#' size, whatever the true nonnegative correlation is.
#'
#' @references
#' Homma, G. A noniterative closed-form sample size formula for clinical trials
#' with two co-primary continuous endpoints. \emph{Pharmaceutical Statistics},
#' in press.
#'
#' @examples
#' # Tolerance of 5% at 80% power: about 1.37
#' kappastar2Continuous(epsilon = 0.05, alpha = 0.025, beta = 0.2)
#'
#' # Tolerance of 5% at 90% power: about 1.24
#' kappastar2Continuous(epsilon = 0.05, alpha = 0.025, beta = 0.1)
#'
#' @seealso \code{\link{rmax2Continuous}}, \code{\link{ss2Continuous}}
#'
#' @export
#' @importFrom stats pnorm qnorm
kappastar2Continuous <- function(epsilon, alpha, beta) {

  # Input validation
  if (length(epsilon) != 1 || length(alpha) != 1 || length(beta) != 1) {
    stop("All parameters must be scalar values")
  }
  if (epsilon <= 0 || epsilon >= 1) {
    stop("epsilon must be in (0, 1)")
  }
  if (alpha <= 0 || alpha >= 1) {
    stop("alpha must be in (0, 1)")
  }
  if (beta <= 0 || beta >= 1) {
    stop("beta must be in (0, 1)")
  }
  if (1 - beta <= alpha) {
    stop("the target power 1 - beta must be greater than alpha")
  }

  z_alpha <- qnorm(1 - alpha)

  # Non-centrality parameter at a correlation of zero whose square is 1 / (1 -
  # epsilon) times that of a single endpoint, and the power that the other
  # endpoint must have there
  lambda <- (z_alpha + qnorm(1 - beta)) / sqrt(1 - epsilon)
  power_s <- (1 - beta) / pnorm(lambda - z_alpha)

  max(1, (z_alpha + qnorm(power_s)) / lambda)
}
