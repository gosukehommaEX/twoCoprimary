#' Correlation Between the Cumulative Hazards Under a Copula
#'
#' Internal function that returns the correlation between the cumulative hazard
#' variates of two survival times for a given association parameter.
#'
#' @param theta Association parameter, in the parametrization of
#'   \code{.copula_joint}.
#' @param copula One of \code{"clayton"}, \code{"gumbel"} and \code{"frank"}.
#'
#' @return The correlation, a number in \eqn{[0, 1]}.
#'
#' @details
#' The correlation is the double integral of \eqn{C(u, v) / (u v)} over the unit
#' square, less one (Sugimoto et al. 2013, Supplementary Material, equation
#' A.2). It reduces to
#' \deqn{\frac{\psi_1(h) - \psi_1(h + 1 / 2)}{2 \theta^2} - 1, \quad
#' h = \frac{1}{2 \theta}}
#' for the Clayton copula, where \eqn{\psi_1} is the trigamma function, and to
#' \eqn{2 \Gamma(1 + \theta)^2 / \Gamma(1 + 2 \theta) - 1} for the Gumbel copula.
#' For the Frank copula, the integral is calculated by Gauss-Legendre
#' quadrature over one of the two triangles into which the diagonal divides the
#' square. Its panels are halved towards the diagonal and towards the origin
#' until they are shorter than the width of the ridge of the copula,
#' \eqn{1 / |\theta|}.
#'
#' @references
#' Sugimoto, T., Sozu, T., Hamasaki, T., & Evans, S. R. (2013). A logrank
#' test-based method for sizing clinical trials with two co-primary
#' time-to-event endpoints. \emph{Biostatistics}, 14(3), 409-421.
#'
#' @keywords internal
#' @noRd
.copula_rho <- function(theta, copula) {

  if (copula == "clayton") {
    # The difference of the two trigamma functions loses its digits near
    # independence, where the first two terms of the series are exact enough
    if (theta < 1e-3) {
      return(theta - theta ^ 3)
    }
    h <- 1 / (2 * theta)
    return((trigamma(h) - trigamma(h + 0.5)) / (2 * theta ^ 2) - 1)
  }

  if (copula == "gumbel") {
    return(2 * exp(2 * lgamma(1 + theta) - lgamma(1 + 2 * theta)) - 1)
  }

  # Frank copula: larger coordinate a, smaller coordinate a * (1 - b)
  m <- 16
  gl <- .gauss_legendre(m)
  n_halve <- max(2, ceiling(log2(max(1, -theta))) + 2)
  edges <- c(0, 2 ^ -(n_halve:0))
  width <- diff(edges)
  node <- as.vector(outer(gl[["x"]], width) + rep(edges[-length(edges)], each = m))
  weight <- as.vector(outer(gl[["w"]], width))

  a <- rep(node, times = length(node))
  b <- rep(node, each = length(node))
  value <- .copula_joint(a, a * (1 - b), theta, "frank") / (a * (1 - b))

  2 * sum(rep(weight, times = length(node)) * rep(weight, each = length(node)) *
            value) - 1
}
