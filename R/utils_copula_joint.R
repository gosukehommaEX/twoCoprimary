#' Joint Survival Function of the Clayton, Gumbel and Frank Copulas
#'
#' Internal function that returns the joint survival probability of two survival
#' times from their marginal survival probabilities.
#'
#' @param u Numeric vector of marginal survival probabilities of the first
#'   endpoint, in \eqn{(0, 1]}.
#' @param v Numeric vector of marginal survival probabilities of the second
#'   endpoint, of the length of \code{u}.
#' @param theta Association parameter, a single number: at least 0 for
#'   \code{"clayton"}, in \eqn{[0, 1]} for \code{"gumbel"}, at most 0 for
#'   \code{"frank"}.
#' @param copula One of \code{"clayton"}, \code{"gumbel"} and \code{"frank"}.
#'
#' @return Numeric vector of joint survival probabilities.
#'
#' @details
#' The parametrization is the one of Sugimoto et al. (2013, Supplementary
#' Material, Section A.1). The expressions there overflow or lose digits for
#' large survival times and strong dependence, so each one is rearranged around
#' the smaller of the two survival probabilities, \eqn{m = \min(u, v)}, which is
#' the limit of all three copulas under complete dependence.
#'
#' @references
#' Sugimoto, T., Sozu, T., Hamasaki, T., & Evans, S. R. (2013). A logrank
#' test-based method for sizing clinical trials with two co-primary
#' time-to-event endpoints. \emph{Biostatistics}, 14(3), 409-421.
#'
#' @keywords internal
#' @noRd
.copula_joint <- function(u, v, theta, copula) {

  # Independence, where the expressions below are 0 / 0
  if (theta == if (copula == "gumbel") 1 else 0) {
    return(u * v)
  }

  if (copula == "frank") {
    d <- -theta
    if (d < 5) {
      return(-log1p(expm1(-d * u) * expm1(-d * v) / expm1(-d)) / d)
    }
    m <- pmin(u, v)
    M <- pmax(u, v)
    return(m - log((1 + exp(-d * (M - m)) - exp(-d * M) - exp(-d * (1 - m))) /
                     -expm1(-d)) / d)
  }

  # Cumulative hazards, the larger and the smaller of the pair
  x <- pmax(-log(u), -log(v))
  y <- pmin(-log(u), -log(v))

  if (copula == "clayton") {
    return(exp(-x - log1p(-expm1(-theta * y) * exp(theta * (y - x))) / theta))
  }

  # Gumbel copula. At the time origin both cumulative hazards are zero
  ratio <- ifelse(x > 0, y / x, 0)
  exp(-x * (1 + ratio ^ (1 / theta)) ^ theta)
}
