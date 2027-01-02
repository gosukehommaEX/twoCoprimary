#' Sample Size Calculation for Two Co-Primary Survival Endpoints
#'
#' Calculates the required sample size for a two-arm superiority trial with two
#' co-primary survival (time-to-event) endpoints that are tested with the
#' logrank test, as described in Sugimoto et al. (2013).
#'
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
#' @param r Allocation ratio of group 1 to group 2 (group 1:group 2 = r:1, where r > 0)
#' @param alpha One-sided significance level (typically 0.025 or 0.05)
#' @param beta Target type II error rate (typically 0.1 or 0.2)
#'
#' @return A data frame with the following columns:
#'   \item{hr1}{Hazard ratio for endpoint 1}
#'   \item{hr2}{Hazard ratio for endpoint 2}
#'   \item{surv1}{Survival probability of the control group for endpoint 1}
#'   \item{surv2}{Survival probability of the control group for endpoint 2}
#'   \item{t_accrual}{Accrual period}
#'   \item{t_followup}{Follow-up period}
#'   \item{rho1}{Correlation in the treatment group}
#'   \item{rho2}{Correlation in the control group}
#'   \item{copula}{Copula}
#'   \item{r}{Allocation ratio}
#'   \item{alpha}{One-sided significance level}
#'   \item{beta}{Type II error rate}
#'   \item{n1}{Required sample size for group 1}
#'   \item{n2}{Required sample size for group 2}
#'   \item{N}{Total sample size (n1 + n2)}
#'
#' @details
#' The function uses a two-step approach:
#'
#' \strong{Step 1:} The equation for the power (Sugimoto et al. 2013, equation
#' 2.4) is solved for the total sample size, which is not an integer in general.
#' The solution, divided in the ratio \eqn{r:1} and rounded up, gives the initial
#' sample sizes. This is equation (3.2) of the article.
#'
#' \strong{Step 2:} A sequential search around the initial value finds the
#' smallest \eqn{n_2}, with \eqn{n_1 = \lceil r n_2 \rceil}, for which the power
#' reaches \eqn{1 - \beta}. The power is calculated at the allocation that
#' \eqn{n_1} and \eqn{n_2} actually have.
#'
#' The assumptions, the conversion of a median or of a survival probability at
#' another time to \code{surv1} and \code{surv2}, and the meaning of \code{rho1}
#' and \code{rho2} are described in \code{\link{power2Survival}}.
#'
#' \strong{Unequal allocation:} The power is asymptotic. In the simulations of
#' Sugimoto et al. (2013, Supplementary Material, Table D.3), the power of a
#' trial with more participants in the control group than in the treatment group
#' was lower than the target by one to two points.
#'
#' @references
#' Sugimoto, T., Sozu, T., Hamasaki, T., & Evans, S. R. (2013). A logrank
#' test-based method for sizing clinical trials with two co-primary
#' time-to-event endpoints. \emph{Biostatistics}, 14(3), 409-421.
#'
#' Hsu, L., & Prentice, R. L. (1996). On assessing the strength of dependency
#' between failure time variates. \emph{Biometrika}, 83(3), 491-506.
#'
#' @seealso \code{\link{power2Survival}} for the power,
#'   \code{\link{ss1Survival}} for a single endpoint,
#'   \code{\link{theta2Survival}} for the association parameter of the copula
#'
#' @examples
#' # Two endpoints with late dependency
#' ss2Survival(
#'   hr1 = 0.75,
#'   hr2 = 0.75,
#'   surv1 = 0.3,
#'   surv2 = 0.5,
#'   t_accrual = 2,
#'   t_followup = 3,
#'   rho1 = 0.5,
#'   rho2 = 0.5,
#'   copula = "clayton",
#'   r = 1,
#'   alpha = 0.025,
#'   beta = 0.2
#' )
#'
#' # Control medians of 12 and 24 months in a study of 36 months
#' ss2Survival(
#'   hr1 = 0.7,
#'   hr2 = 0.7,
#'   surv1 = 0.5 ^ (36 / 12),
#'   surv2 = 0.5 ^ (36 / 24),
#'   t_accrual = 12,
#'   t_followup = 24,
#'   rho1 = 0.3,
#'   rho2 = 0.3,
#'   copula = "gumbel",
#'   r = 1,
#'   alpha = 0.025,
#'   beta = 0.1
#' )
#'
#' @export
#' @importFrom stats qnorm uniroot
ss2Survival <- function(hr1, hr2, surv1, surv2, t_accrual, t_followup, rho1,
                        rho2, copula, r, alpha, beta) {

  # Input validation
  .check_survival_design(hr = list(hr1 = hr1, hr2 = hr2),
                         surv = list(surv1 = surv1, surv2 = surv2),
                         t_accrual = t_accrual, t_followup = t_followup,
                         alpha = alpha)
  if (length(r) != 1 || length(beta) != 1) {
    stop("All parameters must be scalar values")
  }
  if (r <= 0) {
    stop("r must be positive")
  }
  if (beta <= 0 || beta >= 1) {
    stop("beta must be in (0, 1)")
  }

  # Association parameters in the treatment and control groups
  theta <- .survival_theta(rho1, rho2, copula)

  # Moments of the two logrank statistics at the planned allocation
  moments_at <- function(a1) {
    .survival_moments(a1 = a1, hr = c(hr1, hr2), surv = c(surv1, surv2),
                      t_accrual = t_accrual, t_followup = t_followup,
                      theta = theta, copula = copula)
  }
  a1_planned <- r / (1 + r)
  planned <- moments_at(a1_planned)

  # Step 1: Solve the power equation for the total sample size. The solution is
  # at least as large as the larger of the two single-endpoint sizes, and at
  # most as large as the size that gives each endpoint half of the type II error
  root_N <- function(beta) {
    max(0, (qnorm(1 - beta) + qnorm(1 - alpha) * planned[["sd_ratio"]]) /
          planned[["delta"]])
  }
  excess <- function(x) {
    .power2Survival_core(x ^ 2, planned, alpha)[["powerCoprimary"]] - (1 - beta)
  }
  lower <- root_N(beta)
  upper <- root_N(beta / 2)
  N_raw <- if (excess(lower) >= 0) {
    lower ^ 2
  } else {
    uniroot(excess, lower = lower, upper = upper,
            tol = 1e-12 * upper)[["root"]] ^ 2
  }
  n2_initial <- max(1, ceiling(N_raw / (1 + r)))

  # Step 2: Sequential search to find the minimum sample size. The moments are
  # calculated again only if the rounding of n1 has changed the allocation
  result_ss <- .ss_sequential_search(
    initial_n2 = n2_initial,
    r = r,
    target_power = 1 - beta,
    power_fun = function(n1, n2) {
      a1 <- n1 / (n1 + n2)
      moments <- if (abs(a1 - a1_planned) < 1e-12) planned else moments_at(a1)
      .power2Survival_core(n1 + n2, moments, alpha)
    }
  )

  n1 <- result_ss[["n1"]]
  n2 <- result_ss[["n2"]]
  N <- result_ss[["N"]]

  # Return results as a data frame
  result <- data.frame(
    hr1, hr2, surv1, surv2, t_accrual, t_followup, rho1, rho2, copula,
    r, alpha, beta,
    n1, n2, N
  )
  class(result) <- c("twoCoprimary", "data.frame")
  return(result)
}
