#' Correlation Between Two Logrank Statistics
#'
#' Internal function that returns the correlation between the logrank statistics
#' of two survival endpoints under the alternative.
#'
#' @param a1 Proportion of the participants who are in the treatment group.
#' @param hr Numeric vector of the two hazard ratios (treatment / control).
#' @param surv Numeric vector of the two survival probabilities of the control
#'   group at the end of the study.
#' @param t_accrual Accrual period.
#' @param t_followup Follow-up period after the end of accrual.
#' @param theta Numeric vector of the association parameters in the treatment
#'   and control groups.
#' @param copula One of \code{"clayton"}, \code{"gumbel"} and \code{"frank"}.
#' @param sd Numeric vector of the standard deviations of the two statistics,
#'   from \code{.logrank_marginal}.
#'
#' @return The correlation, a single number.
#'
#' @details
#' The covariance is the double integral \eqn{V_{12}} of Sugimoto et al. (2013,
#' Section 3.1). The increments of the joint survival function over the cells of
#' the grid are exact, and everything else is averaged over the four corners of
#' a cell. With 200 intervals, the error of the correlation is of the order of
#' 1e-5.
#'
#' @references
#' Sugimoto, T., Sozu, T., Hamasaki, T., & Evans, S. R. (2013). A logrank
#' test-based method for sizing clinical trials with two co-primary
#' time-to-event endpoints. \emph{Biostatistics}, 14(3), 409-421.
#'
#' @keywords internal
#' @noRd
.logrank_correlation <- function(a1, hr, surv, t_accrual, t_followup, theta,
                                 copula, sd) {

  g1 <- .logrank_grid(a1, hr[1], surv[1], t_accrual, t_followup)
  g2 <- .logrank_grid(a1, hr[2], surv[2], t_accrual, t_followup)
  m <- length(g1[["t"]])

  # Average over the four corners of a cell
  corner_mean <- function(x) {
    (x[-1, -1] + x[-m, -1] + x[-1, -m] + x[-m, -m]) / 4
  }

  # Both endpoints are censored at the same time, so the probability of being
  # uncensored for both is the one at the later of the two times, which is the
  # smaller one
  G_mid <- corner_mean(outer(g1[["G"]], g2[["G"]], pmin))

  V12 <- 0
  for (k in 1:2) {

    a_k <- c(a1, 1 - a1)[k]
    dL1 <- g1[["dL"]][, k]
    dL2 <- g2[["dL"]][, k]

    # Share of the other group among the participants at risk
    q1 <- if (k == 1) 1 - g1[["p"]] else g1[["p"]]
    q2 <- if (k == 1) 1 - g2[["p"]] else g2[["p"]]

    # Joint survival function at the corners, and its increments over a cell in
    # both directions and in one direction
    S12 <- outer(g1[["S"]][, k], g2[["S"]][, k], .copula_joint,
                 theta = theta[k], copula = copula)
    d_both <- S12[-1, -1] - S12[-m, -1] - S12[-1, -m] + S12[-m, -m]
    d_first <- ((S12[-1, -1] - S12[-m, -1]) + (S12[-1, -m] - S12[-m, -m])) / 2
    d_second <- ((S12[-1, -1] - S12[-1, -m]) + (S12[-m, -1] - S12[-m, -m])) / 2

    # Covariance of the two martingale increments in a participant of group k
    dA <- d_both + d_second * dL1 + sweep(d_first, 2, dL2, "*") +
      corner_mean(S12) * outer(dL1, dL2)

    V12 <- V12 + a_k * sum(G_mid * outer(q1, q2) * dA)
  }

  V12 / (sd[1] * sd[2])
}
