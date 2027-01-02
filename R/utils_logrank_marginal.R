#' Standardized Mean and Variance Ratio of One Logrank Statistic
#'
#' Internal function that returns the two quantities on which the power for one
#' survival endpoint depends.
#'
#' @param a1 Proportion of the participants who are in the treatment group.
#' @param hr Hazard ratio (treatment / control) of the endpoint.
#' @param surv Survival probability of the control group at the end of the study.
#' @param t_accrual Accrual period.
#' @param t_followup Follow-up period after the end of accrual.
#'
#' @return A list with \code{delta}, the mean of the logrank statistic for one
#'   participant divided by its standard deviation under the alternative, and
#'   positive in favor of the treatment, \code{sd_ratio}, the standard deviation
#'   that the test uses divided by the one under the alternative, and \code{sd},
#'   the latter itself.
#'
#' @details
#' The power for a total of \eqn{N} participants is
#' \eqn{\Phi(\sqrt{N} \delta - z_\alpha q)}, where \eqn{q} is \code{sd_ratio}
#' (Sugimoto et al. 2013, equation 2.4). The integrals are those of Section 3.1
#' of the article, written with the share of the treatment group among the
#' participants at risk.
#'
#' @references
#' Sugimoto, T., Sozu, T., Hamasaki, T., & Evans, S. R. (2013). A logrank
#' test-based method for sizing clinical trials with two co-primary
#' time-to-event endpoints. \emph{Biostatistics}, 14(3), 409-421.
#'
#' @keywords internal
#' @noRd
.logrank_marginal <- function(a1, hr, surv, t_accrual, t_followup) {

  g <- .logrank_grid(a1, hr, surv, t_accrual, t_followup)
  G_mid <- (g[["G"]][-1] + g[["G"]][-length(g[["G"]])]) / 2
  p <- g[["p"]]
  w <- G_mid * g[["at_risk"]] * p * (1 - p)
  dL1 <- g[["dL"]][, 1]
  dL2 <- g[["dL"]][, 2]

  # Mean, variance under the alternative and variance that the test uses
  mu <- sum(w * (dL1 - dL2))
  V <- sum(w * ((1 - p) * dL1 + p * dL2))
  V0 <- sum(w * (p * dL1 + (1 - p) * dL2))

  list(delta = -mu / sqrt(V), sd_ratio = sqrt(V0 / V), sd = sqrt(V))
}
