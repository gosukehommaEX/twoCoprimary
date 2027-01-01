#' Correlation Part of the Bivariate Normal Distribution Function
#'
#' Internal function that approximates the difference between the bivariate
#' normal distribution function and the product of its marginals, together with
#' the first two derivatives that the closed-form sample size formula needs.
#'
#' @param u_w Argument of the weaker endpoint, \eqn{\lambda - z_\alpha}.
#' @param u_s Argument of the stronger endpoint,
#'   \eqn{\kappa \lambda - z_\alpha}.
#' @param rho Correlation, in \eqn{(-1, 1)}.
#' @param kappa Ratio of the larger to the smaller standardized effect size.
#'
#' @return A list with \code{I}, the approximation of
#'   \eqn{\Phi_2(u_w, u_s; \rho) - \Phi(u_w) \Phi(u_s)}, and \code{I_1} and
#'   \code{I_2}, its first and second derivatives with respect to the
#'   non-centrality parameter \eqn{\lambda} of the weaker endpoint.
#'
#' @details
#' Plackett's identity states that the derivative of the bivariate normal
#' distribution function with respect to the correlation is the bivariate normal
#' density, so the difference above is the integral of the density
#' \eqn{\phi_2(u_w, u_s; t)} over \eqn{t} from 0 to \eqn{\rho}. The integral is
#' evaluated by the 5-point Gauss-Legendre rule, whose nodes and weights have
#' explicit expressions.
#'
#' @references
#' Homma, G. A noniterative closed-form sample size formula for clinical trials
#' with two co-primary continuous endpoints. \emph{Pharmaceutical Statistics},
#' in press.
#'
#' @keywords internal
#' @noRd
.plackett_gl <- function(u_w, u_s, rho, kappa) {

  # Nodes and weights of the 5-point Gauss-Legendre rule on [-1, 1]
  x_in <- sqrt(5 - 2 * sqrt(10 / 7)) / 3
  x_out <- sqrt(5 + 2 * sqrt(10 / 7)) / 3
  x <- c(-x_out, -x_in, 0, x_in, x_out)
  w_in <- (322 + 13 * sqrt(70)) / 900
  w_out <- (322 - 13 * sqrt(70)) / 900
  w <- c(w_out, w_in, 128 / 225, w_in, w_out)

  # Nodes on [0, rho]
  half_rho <- rho / 2
  t_i <- half_rho * (x + 1)

  # Bivariate normal density at each node
  q <- 1 - t_i ^ 2
  phi_2 <- exp(-(u_w ^ 2 - 2 * t_i * u_w * u_s + u_s ^ 2) / (2 * q)) /
    (2 * pi * sqrt(q))

  # Derivatives of the exponent, where d u_w / d lambda = 1 and
  # d u_s / d lambda = kappa
  m <- (1 - kappa * t_i) * u_w + (kappa - t_i) * u_s

  list(
    I = half_rho * sum(w * phi_2),
    I_1 = -half_rho * sum(w * phi_2 * m / q),
    I_2 = half_rho * sum(w * phi_2 / q *
                           (m ^ 2 / q - (1 + kappa ^ 2 - 2 * kappa * t_i)))
  )
}
