#' Time Grid for the Moments of the Logrank Statistics
#'
#' Internal function that divides the study period into intervals and evaluates,
#' on that grid, the quantities that the moments of both logrank statistics are
#' made of.
#'
#' @param a1 Proportion of the participants who are in the treatment group.
#' @param hr Hazard ratio (treatment / control) of the endpoint.
#' @param surv Survival probability of the control group at the end of the study.
#' @param t_accrual Accrual period.
#' @param t_followup Follow-up period after the end of accrual.
#' @param n_grid Number of intervals.
#'
#' @return A list with
#'   \item{t}{The \code{n_grid + 1} time points}
#'   \item{G}{The probability of being uncensored at each time point}
#'   \item{S}{The survival probabilities, one column per group}
#'   \item{dL}{The increments of the cumulative hazards over the intervals, one
#'     column per group}
#'   \item{at_risk}{The midpoint values of the proportion still under
#'     observation if nobody is censored, both groups together}
#'   \item{p}{The midpoint values of the share of the treatment group among
#'     these}
#'
#' @details
#' The survival times are exponential, accrual is uniform, and the only
#' censoring is the end of the study. The probability of being uncensored is one
#' until \code{t_followup} and then falls linearly to zero, so the end of the
#' follow-up period is always a grid point. The midpoint value of a quantity is
#' the average over the two ends of the interval, as in Sugimoto et al. (2013,
#' Section 3.1).
#'
#' @references
#' Sugimoto, T., Sozu, T., Hamasaki, T., & Evans, S. R. (2013). A logrank
#' test-based method for sizing clinical trials with two co-primary
#' time-to-event endpoints. \emph{Biostatistics}, 14(3), 409-421.
#'
#' @keywords internal
#' @noRd
.logrank_grid <- function(a1, hr, surv, t_accrual, t_followup, n_grid = 200) {

  tau <- t_accrual + t_followup

  # Intervals before and after the end of the follow-up period, at least one of
  # each unless the period has no length
  n_after <- round(n_grid * t_accrual / tau)
  n_after <- min(max(n_after, t_accrual > 0), n_grid - (t_followup > 0))
  n_before <- n_grid - n_after
  t <- c(t_followup * seq_len(n_before) / max(1, n_before),
         t_followup + t_accrual * seq_len(n_after) / max(1, n_after))
  t <- c(0, t)

  # Without an accrual period nobody is censored before the end of the study
  G <- if (t_accrual > 0) pmin(1, (tau - t) / t_accrual) else rep(1, n_grid + 1)

  # Column 1: treatment group. Column 2: control group
  L <- outer(t / tau, -log(surv) * c(hr, 1))
  S <- exp(-L)
  S_mid <- (S[-1, ] + S[-(n_grid + 1), ]) / 2
  at_risk <- a1 * S_mid[, 1] + (1 - a1) * S_mid[, 2]

  list(t = t, G = G, S = S, dL = diff(L), at_risk = at_risk,
       p = a1 * S_mid[, 1] / at_risk)
}
