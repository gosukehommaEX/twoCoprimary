#' Power Calculation for Two Co-Primary Survival Endpoints
#'
#' Calculates the power of the logrank tests for a two-arm superiority trial
#' with two co-primary survival (time-to-event) endpoints, as described in
#' Sugimoto et al. (2013).
#'
#' @param n1 Sample size for group 1 (treatment group)
#' @param n2 Sample size for group 2 (control group)
#' @param hr1 Hazard ratio (treatment / control) for the first endpoint, in (0, 1)
#' @param hr2 Hazard ratio (treatment / control) for the second endpoint, in (0, 1)
#' @param surv1 Survival probability of the control group at the end of the study
#'   (time \code{t_accrual + t_followup}) for the first endpoint, in (0, 1)
#' @param surv2 Survival probability of the control group at the end of the study
#'   (time \code{t_accrual + t_followup}) for the second endpoint, in (0, 1)
#' @param t_accrual Accrual period. Participants enter at a uniform rate during
#'   this period
#' @param t_followup Follow-up period after the end of accrual
#' @param rho1 Correlation between the cumulative hazards of the two endpoints in
#'   the treatment group, in [0, 1)
#' @param rho2 Correlation between the cumulative hazards of the two endpoints in
#'   the control group, in [0, 1)
#' @param copula Copula that joins the two survival times:
#'   \code{"clayton"} (late dependency), \code{"gumbel"} (early dependency) or
#'   \code{"frank"}. There is no default, because the sample size depends on this
#'   assumption
#' @param alpha One-sided significance level (typically 0.025 or 0.05)
#'
#' @return A data frame with the following columns:
#'   \item{n1}{Sample size for group 1}
#'   \item{n2}{Sample size for group 2}
#'   \item{hr1}{Hazard ratio for endpoint 1}
#'   \item{hr2}{Hazard ratio for endpoint 2}
#'   \item{surv1}{Survival probability of the control group for endpoint 1}
#'   \item{surv2}{Survival probability of the control group for endpoint 2}
#'   \item{t_accrual}{Accrual period}
#'   \item{t_followup}{Follow-up period}
#'   \item{rho1}{Correlation in the treatment group}
#'   \item{rho2}{Correlation in the control group}
#'   \item{copula}{Copula}
#'   \item{alpha}{One-sided significance level}
#'   \item{power1}{Power for the first endpoint alone}
#'   \item{power2}{Power for the second endpoint alone}
#'   \item{powerCoprimary}{Power for both co-primary endpoints}
#'
#' @details
#' Each endpoint is tested with the one-sided logrank test at the level
#' \code{alpha}, and the trial is successful if both tests are significant. The
#' two statistics are asymptotically bivariate normal, which gives (Sugimoto et
#' al. 2013, equation 2.4)
#' \deqn{1 - \beta = \Phi_2(\sqrt{N} \delta_1 - z_\alpha q_1,
#'   \sqrt{N} \delta_2 - z_\alpha q_2; \gamma),}
#' where \eqn{N = n_1 + n_2}, \eqn{\delta_j} is the standardized mean of the
#' statistic of the endpoint \eqn{j} for one participant, \eqn{q_j} is the
#' standard deviation that the test uses divided by the one under the
#' alternative, and \eqn{\gamma} is the correlation between the two statistics.
#' The three quantities are integrals over the study period, which the function
#' calculates with the trapezoid rule of Section 3.1 of the article on 200
#' intervals.
#'
#' \strong{Assumptions:} The survival times are exponentially distributed, and
#' the hazards are proportional. The only censoring is administrative: a
#' participant is censored at the end of the study, at the same time for both
#' endpoints. The method does not apply if the event of one endpoint ends the
#' observation of the other, as death does for the time to progression.
#'
#' \strong{Survival probability of the control group:} \code{surv1} and
#' \code{surv2} refer to the end of the study. With the median \eqn{m} of the
#' control group, the value is \eqn{0.5^{\tau / m}}, where \eqn{\tau} is
#' \code{t_accrual + t_followup}. With a survival probability \eqn{s} at a time
#' \eqn{t_0}, it is \eqn{s^{\tau / t_0}}.
#'
#' \strong{Correlation:} \code{rho1} and \code{rho2} are the correlations between
#' the cumulative hazards, which equal the correlations between the exponential
#' survival times themselves. \code{\link{theta2Survival}} converts them to the
#' association parameter of the copula.
#'
#' \strong{Indexing:} Group 1 is the treatment group and group 2 is the control
#' group, as in the other functions of this package. The article numbers them the
#' other way round, and it defines the hazard ratio as control / treatment.
#'
#' @references
#' Sugimoto, T., Sozu, T., Hamasaki, T., & Evans, S. R. (2013). A logrank
#' test-based method for sizing clinical trials with two co-primary
#' time-to-event endpoints. \emph{Biostatistics}, 14(3), 409-421.
#'
#' Hsu, L., & Prentice, R. L. (1996). On assessing the strength of dependency
#' between failure time variates. \emph{Biometrika}, 83(3), 491-506.
#'
#' @seealso \code{\link{ss2Survival}} for the sample size,
#'   \code{\link{theta2Survival}} for the association parameter of the copula
#'
#' @examples
#' # Two endpoints with late dependency
#' power2Survival(
#'   n1 = 500,
#'   n2 = 500,
#'   hr1 = 0.75,
#'   hr2 = 0.75,
#'   surv1 = 0.3,
#'   surv2 = 0.5,
#'   t_accrual = 2,
#'   t_followup = 3,
#'   rho1 = 0.5,
#'   rho2 = 0.5,
#'   copula = "clayton",
#'   alpha = 0.025
#' )
#'
#' # Unbalanced design with early dependency
#' power2Survival(
#'   n1 = 600,
#'   n2 = 300,
#'   hr1 = 0.7,
#'   hr2 = 0.75,
#'   surv1 = 0.3,
#'   surv2 = 0.3,
#'   t_accrual = 2,
#'   t_followup = 3,
#'   rho1 = 0.3,
#'   rho2 = 0.5,
#'   copula = "gumbel",
#'   alpha = 0.025
#' )
#'
#' @export
#' @importFrom stats pnorm qnorm
power2Survival <- function(n1, n2, hr1, hr2, surv1, surv2, t_accrual,
                           t_followup, rho1, rho2, copula, alpha) {

  # Input validation
  if (length(n1) != 1 || length(n2) != 1) {
    stop("n1 and n2 must be scalar values")
  }
  if (n1 <= 0 || n1 != round(n1)) {
    stop("n1 must be a positive integer")
  }
  if (n2 <= 0 || n2 != round(n2)) {
    stop("n2 must be a positive integer")
  }
  .check_survival_design(hr = list(hr1 = hr1, hr2 = hr2),
                         surv = list(surv1 = surv1, surv2 = surv2),
                         t_accrual = t_accrual, t_followup = t_followup,
                         alpha = alpha)

  # Association parameters in the treatment and control groups
  theta <- .survival_theta(rho1, rho2, copula)

  # Moments of the two logrank statistics at the allocation of this trial
  N <- n1 + n2
  moments <- .survival_moments(a1 = n1 / N, hr = c(hr1, hr2),
                               surv = c(surv1, surv2), t_accrual = t_accrual,
                               t_followup = t_followup, theta = theta,
                               copula = copula)

  # Power for each endpoint and for both (equation 2.4)
  power <- .power2Survival_core(N, moments, alpha)

  # Return results as a data frame
  result <- data.frame(
    n1, n2, hr1, hr2, surv1, surv2, t_accrual, t_followup,
    rho1, rho2, copula, alpha,
    power1 = power[["power1"]],
    power2 = power[["power2"]],
    powerCoprimary = power[["powerCoprimary"]]
  )
  class(result) <- c("twoCoprimary", "data.frame")
  return(result)
}
