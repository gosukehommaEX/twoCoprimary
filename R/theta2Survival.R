#' Association Parameter of a Copula for Two Survival Endpoints
#'
#' Calculates the association parameter of the Clayton, Gumbel or Frank copula
#' that gives two survival times a specified correlation between their
#' cumulative hazards.
#'
#' @param rho Correlation between the cumulative hazards of the two endpoints,
#'   in [0, 1)
#' @param copula Copula that joins the two survival functions:
#'   \code{"clayton"}, \code{"gumbel"} or \code{"frank"}
#'
#' @return The association parameter, a single number. It is at least 0 for the
#'   Clayton copula, in (0, 1] for the Gumbel copula, and at most 0 for the
#'   Frank copula. Independence corresponds to 0, 1 and 0, respectively.
#'
#' @details
#' The three copulas are parametrized as in Sugimoto et al. (2013):
#' \itemize{
#'   \item Clayton: \eqn{C(u, v) = (u^{-\theta} + v^{-\theta} - 1)^{-1 / \theta}}
#'   \item Gumbel: \eqn{C(u, v) = \exp[-\{(-\log u)^{1 / \theta} +
#'     (-\log v)^{1 / \theta}\}^{\theta}]}
#'   \item Frank: \eqn{C(u, v) = \theta^{-1} \log\{1 + (e^{\theta u} - 1)
#'     (e^{\theta v} - 1) / (e^{\theta} - 1)\}}
#' }
#' where \eqn{u} and \eqn{v} are the survival probabilities of the two
#' endpoints. Other software often uses \eqn{1 / \theta} for the Gumbel copula
#' and \eqn{-\theta} for the Frank copula.
#'
#' The correlation is the one of Hsu and Prentice (1996),
#' \deqn{\rho = corr[\Lambda_1(T_1), \Lambda_2(T_2)] =
#' \int_0^1 \int_0^1 \frac{C(u, v)}{u v} du dv - 1,}
#' where \eqn{\Lambda_j} is the cumulative hazard function of the endpoint
#' \eqn{j}. It does not depend on the two marginal distributions, and it equals
#' the correlation between the two survival times if both are exponentially
#' distributed. The function solves this equation for \eqn{\theta}.
#'
#' @references
#' Sugimoto, T., Sozu, T., Hamasaki, T., & Evans, S. R. (2013). A logrank
#' test-based method for sizing clinical trials with two co-primary
#' time-to-event endpoints. \emph{Biostatistics}, 14(3), 409-421.
#'
#' Hsu, L., & Prentice, R. L. (1996). On assessing the strength of dependency
#' between failure time variates. \emph{Biometrika}, 83(3), 491-506.
#'
#' @examples
#' # Association parameters for a correlation of 0.5
#' theta2Survival(rho = 0.5, copula = "clayton")
#' theta2Survival(rho = 0.5, copula = "gumbel")
#' theta2Survival(rho = 0.5, copula = "frank")
#'
#' @export
#' @importFrom stats uniroot
theta2Survival <- function(rho, copula) {

  # Input validation
  if (length(rho) != 1 || length(copula) != 1) {
    stop("All parameters must be scalar values")
  }
  if (!copula %in% c("clayton", "gumbel", "frank")) {
    stop("copula must be one of: clayton, gumbel, frank")
  }
  if (rho < 0 || rho >= 1) {
    stop("rho must be in [0, 1)")
  }

  # Independence
  if (rho == 0) {
    return(if (copula == "gumbel") 1 else 0)
  }

  # The correlation is monotone in the association parameter. For the Clayton
  # and Frank copulas, the distance of the correlation from one decreases at
  # least as fast as 3 / |theta|, which bounds the solution.
  upper <- if (copula == "gumbel") 1 else 4 / (1 - rho)
  sgn <- if (copula == "frank") -1 else 1
  excess <- function(x) .copula_rho(sgn * x, copula) - rho

  sgn * uniroot(excess, lower = 0, upper = upper, tol = 1e-12 * upper)[["root"]]
}
