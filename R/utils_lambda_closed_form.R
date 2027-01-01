#' Closed-Form Non-Centrality Parameter for Two Continuous Endpoints
#'
#' Internal function that returns the non-centrality parameter of the weaker
#' endpoint at which the co-primary power attains its target, by the
#' noniterative formula of Homma (in press).
#'
#' @param kappa Ratio of the larger to the smaller standardized effect size,
#'   at least 1.
#' @param rho Correlation between the two endpoints, in \eqn{(-1, 1)}.
#' @param alpha One-sided significance level.
#' @param beta Target type II error rate.
#'
#' @return The non-centrality parameter \eqn{\lambda}.
#'
#' @details
#' The power at \eqn{\lambda} is
#' \eqn{P(\lambda) = \Phi_2(\lambda - z_\alpha, \kappa \lambda - z_\alpha;
#' \rho)}, with the bivariate normal distribution function approximated by
#' Plackett's identity and a 5-point Gauss-Legendre rule. The formula has two
#' steps.
#' \enumerate{
#'   \item An anchor \eqn{\lambda^{(0)} = z_\alpha +
#'     \Phi^{-1}((1 - \beta)^{\theta})}, where the weight \eqn{\theta} splits
#'     the target power between the endpoints and follows from a linear
#'     expansion of the product of the two marginal powers.
#'   \item A correction, the root of smaller absolute value of the quadratic
#'     Taylor expansion of \eqn{P(\lambda) - (1 - \beta)} at the anchor.
#' }
#'
#' @references
#' Homma, G. A noniterative closed-form sample size formula for clinical trials
#' with two co-primary continuous endpoints. \emph{Pharmaceutical Statistics},
#' in press.
#'
#' @keywords internal
#' @noRd
#' @importFrom stats dnorm pnorm qnorm
.lambda_closed_form <- function(kappa, rho, alpha, beta) {

  target_power <- 1 - beta
  z_alpha <- qnorm(1 - alpha)

  # Step 1: anchor
  p <- sqrt(target_power)
  u_p <- qnorm(p)
  theta <- 1 / 2 + (kappa - 1) * (u_p + z_alpha) * dnorm(u_p) /
    ((1 + kappa) * abs(log(target_power)) * p)
  theta <- min(1, max(0, theta))
  lambda_0 <- z_alpha + qnorm(target_power ^ theta)

  # Step 2: correction. The power at the anchor and its first two derivatives
  # with respect to lambda
  u_w <- lambda_0 - z_alpha
  u_s <- kappa * lambda_0 - z_alpha
  pl <- .plackett_gl(u_w, u_s, rho, kappa)
  C_0 <- pnorm(u_w) * pnorm(u_s) + pl$I - target_power
  P_1 <- dnorm(u_w) * pnorm(u_s) + kappa * pnorm(u_w) * dnorm(u_s) + pl$I_1
  P_2 <- -u_w * dnorm(u_w) * pnorm(u_s) -
    kappa ^ 2 * u_s * pnorm(u_w) * dnorm(u_s) +
    2 * kappa * dnorm(u_w) * dnorm(u_s) + pl$I_2

  # The root is computed in the form that stays defined when P_2 is near zero
  lambda_0 - 2 * C_0 / (P_1 + sqrt(P_1 ^ 2 - 2 * P_2 * C_0))
}
