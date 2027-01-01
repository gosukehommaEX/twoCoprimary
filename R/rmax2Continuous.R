#' Maximum Reduction Rate of the Sample Size Due to Correlation
#'
#' Calculates the largest relative reduction of the sample size, compared with
#' a correlation of zero, that a nonnegative correlation between two co-primary
#' continuous endpoints can bring.
#'
#' @param kappa Ratio of the larger to the smaller standardized effect size
#'   (kappa >= 1)
#' @param alpha One-sided significance level (typically 0.025 or 0.05)
#' @param beta Target type II error rate (typically 0.1 or 0.2)
#'
#' @return The maximum reduction rate, a number in \eqn{[0, 1)}. For example,
#'   0.05 means that no nonnegative correlation reduces the sample size by more
#'   than 5%.
#'
#' @details
#' For known variances, the sample size is proportional to \eqn{\lambda^2},
#' where \eqn{\lambda} is the non-centrality parameter of the endpoint with the
#' smaller standardized effect size at which the co-primary power attains its
#' target. As the correlation approaches one, the power approaches that of this
#' endpoint alone, and \eqn{\lambda} decreases to \eqn{z_\alpha + z_\beta}. At
#' a correlation of zero, \eqn{\lambda(0)} solves
#' \deqn{\Phi(\lambda - z_\alpha) \Phi(\kappa \lambda - z_\alpha) = 1 - \beta.}
#' The maximum reduction rate is
#' \deqn{R_{\max}(\kappa, \beta) = 1 - \frac{(z_\alpha + z_\beta)^2}
#' {\lambda(0)^2}.}
#' It is largest at \eqn{\kappa = 1} and decreases as \eqn{\kappa} increases.
#' It refers to the sample size before rounding up to an integer.
#'
#' The target power \eqn{1 - \beta} must exceed \eqn{\alpha}, because
#' \eqn{z_\alpha + z_\beta} is not positive otherwise.
#'
#' @references
#' Homma, G. A noniterative closed-form sample size formula for clinical trials
#' with two co-primary continuous endpoints. \emph{Pharmaceutical Statistics},
#' in press.
#'
#' @examples
#' # Equal standardized effect sizes: at most about 24%
#' rmax2Continuous(kappa = 1, alpha = 0.025, beta = 0.2)
#'
#' # The larger effect size is 1.5 times the smaller one: at most about 2%
#' rmax2Continuous(kappa = 1.5, alpha = 0.025, beta = 0.2)
#'
#' @seealso \code{\link{kappastar2Continuous}}, \code{\link{ss2Continuous}}
#'
#' @export
#' @importFrom stats pnorm qnorm uniroot
rmax2Continuous <- function(kappa, alpha, beta) {

  # Input validation
  if (length(kappa) != 1 || length(alpha) != 1 || length(beta) != 1) {
    stop("All parameters must be scalar values")
  }
  if (kappa < 1) {
    stop("kappa must be at least 1, the ratio of the larger to the smaller ",
         "standardized effect size")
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

  # Non-centrality parameter in the limit of a correlation of one
  lambda_1 <- z_alpha + qnorm(1 - beta)

  # Non-centrality parameter at a correlation of zero. It lies between lambda_1
  # and the solution for kappa = 1, and one is added to the upper limit so that
  # the sign changes for every kappa. When kappa is so large that the power of
  # the other endpoint is one in double precision, it equals lambda_1.
  excess <- function(lambda) {
    pnorm(lambda - z_alpha) * pnorm(kappa * lambda - z_alpha) - (1 - beta)
  }
  lambda_0 <- if (excess(lambda_1) >= 0) {
    lambda_1
  } else {
    uniroot(excess, lower = lambda_1, upper = z_alpha + qnorm(sqrt(1 - beta)) + 1,
            tol = 1e-12)[["root"]]
  }

  1 - (lambda_1 / lambda_0) ^ 2
}
