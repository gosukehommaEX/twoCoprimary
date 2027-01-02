#' Moments of the Logrank Statistics of Two Survival Endpoints
#'
#' Internal function that returns the three pairs of quantities on which the
#' power of a trial with two survival co-primary endpoints depends, apart from
#' the total sample size and the significance level.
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
#'
#' @return A list with \code{delta} and \code{sd_ratio}, numeric vectors over
#'   the two endpoints as in \code{.logrank_marginal}, and \code{gamma}, the
#'   correlation between the two statistics.
#'
#' @keywords internal
#' @noRd
.survival_moments <- function(a1, hr, surv, t_accrual, t_followup, theta,
                              copula) {

  m1 <- .logrank_marginal(a1, hr[1], surv[1], t_accrual, t_followup)
  m2 <- .logrank_marginal(a1, hr[2], surv[2], t_accrual, t_followup)
  gamma <- .logrank_correlation(a1, hr, surv, t_accrual, t_followup, theta,
                                copula, sd = c(m1[["sd"]], m2[["sd"]]))

  list(delta = c(m1[["delta"]], m2[["delta"]]),
       sd_ratio = c(m1[["sd_ratio"]], m2[["sd_ratio"]]),
       gamma = gamma)
}
