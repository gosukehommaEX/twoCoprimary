#' Non-Centrality Parameter for Two Continuous Endpoints by Newton-Raphson
#'
#' Internal function that returns the non-centrality parameter of the weaker
#' endpoint at which the co-primary power attains its target, by the
#' Newton-Raphson algorithm of Sugimoto et al. (2012).
#'
#' @param kappa Ratio of the larger to the smaller standardized effect size,
#'   at least 1 (\eqn{\gamma_1} of Sugimoto et al.).
#' @param rho Correlation between the two endpoints, in \eqn{(-1, 1)}.
#' @param alpha One-sided significance level.
#' @param beta Target type II error rate.
#' @param max_iter Maximum number of updates.
#'
#' @return The non-centrality parameter \eqn{\lambda = C + z_\alpha}, where
#'   \eqn{C} is the constant of the formula of Sugimoto et al.
#'
#' @details
#' The constant solves \eqn{\Phi_2(\kappa C + (\kappa - 1) z_\alpha, C; \rho) =
#' 1 - \beta}. As in the R function \code{CKsolution} of the Supporting
#' Information of Sugimoto et al. (2012, Appendix A.2.1), the initial value is
#' the solution for \eqn{\kappa = 1}, the derivative is approximated by forward
#' differences with step 0.001, and the iteration stops once the power is at
#' least the target and exceeds it by less than 1e-5. The bivariate normal
#' distribution function is the one that \code{\link{power2Continuous}} uses.
#'
#' @references
#' Sugimoto, T., Sozu, T., & Hamasaki, T. (2012). A convenient formula for
#' sample size calculations in clinical trials with multiple co-primary
#' continuous endpoints. \emph{Pharmaceutical Statistics}, 11(2), 118-128.
#'
#' @keywords internal
#' @noRd
#' @importFrom stats qnorm uniroot
.lambda_newton <- function(kappa, rho, alpha, beta, max_iter = 1000) {

  target_power <- 1 - beta
  z_alpha <- qnorm(1 - alpha)
  h <- 0.001
  tol <- 1e-5

  # Initial value: the solution for kappa = 1, which lies between the
  # solutions at correlations of 1 and -1. The interval is widened a little, so
  # that the sign changes also when the correlation is close to these limits.
  excess <- function(C) .pbivnorm_safe(C, C, rho) - target_power
  C <- uniroot(excess, lower = qnorm(target_power) - 0.01,
               upper = qnorm(1 - beta / 2) + 0.01, tol = 1e-6)[["root"]]

  for (i in seq_len(max_iter)) {
    C_1 <- kappa * C + (kappa - 1) * z_alpha
    power <- .pbivnorm_safe(C_1, C, rho)
    G <- target_power - power
    if (G <= 0 && G > -tol) {
      return(C + z_alpha)
    }
    dG <- -(kappa * (.pbivnorm_safe(C_1 + h, C, rho) - power) +
              .pbivnorm_safe(C_1, C + h, rho) - power) / h
    if (dG == 0) {
      break
    }
    C <- C - G / dG
  }

  stop("the Newton-Raphson algorithm did not converge; use method = \"search\"")
}
