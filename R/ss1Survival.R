#' Sample Size Calculation for a Single Survival Endpoint
#'
#' Calculates the required sample size for a two-arm superiority trial with a
#' single survival (time-to-event) endpoint that is tested with the logrank
#' test.
#'
#' @param hr Hazard ratio (treatment / control), in (0, 1)
#' @param surv Survival probability of the control group at the end of the study
#'   (time \code{t_accrual + t_followup}), in (0, 1)
#' @param t_accrual Accrual period. Participants enter at a uniform rate during
#'   this period
#' @param t_followup Follow-up period after the end of accrual
#' @param r Allocation ratio of group 1 to group 2 (group 1:group 2 = r:1, where r > 0)
#' @param alpha One-sided significance level (typically 0.025 or 0.05)
#' @param beta Target type II error rate (typically 0.1 or 0.2)
#'
#' @return A data frame with the following columns:
#'   \item{hr}{Hazard ratio}
#'   \item{surv}{Survival probability of the control group}
#'   \item{t_accrual}{Accrual period}
#'   \item{t_followup}{Follow-up period}
#'   \item{r}{Allocation ratio}
#'   \item{alpha}{One-sided significance level}
#'   \item{beta}{Type II error rate}
#'   \item{n1}{Required sample size for group 1}
#'   \item{n2}{Required sample size for group 2}
#'   \item{N}{Total sample size (n1 + n2)}
#'
#' @details
#' The initial total sample size follows from the power of one logrank test
#' (Sugimoto et al. 2013),
#' \deqn{N = \left(\frac{z_\alpha q + z_\beta}{\delta}\right)^2,}
#' where \eqn{\delta} is the standardized mean of the logrank statistic for one
#' participant and \eqn{q} is the standard deviation that the test uses divided
#' by the one under the alternative. As in \code{\link{ss2Survival}}, a sequential
#' search then finds the smallest \eqn{n_2}, with \eqn{n_1 = \lceil r n_2 \rceil},
#' for which the power reaches \eqn{1 - \beta}.
#'
#' The assumptions and the conversion of a median or of a survival probability at
#' another time to \code{surv} are described in \code{\link{power2Survival}}.
#'
#' @references
#' Sugimoto, T., Sozu, T., Hamasaki, T., & Evans, S. R. (2013). A logrank
#' test-based method for sizing clinical trials with two co-primary
#' time-to-event endpoints. \emph{Biostatistics}, 14(3), 409-421.
#'
#' @examples
#' # Balanced design with 1:1 allocation
#' ss1Survival(hr = 0.75, surv = 0.3, t_accrual = 2, t_followup = 3, r = 1,
#'             alpha = 0.025, beta = 0.2)
#'
#' # Unbalanced design with 2:1 allocation
#' ss1Survival(hr = 0.7, surv = 0.5, t_accrual = 2, t_followup = 3, r = 2,
#'             alpha = 0.025, beta = 0.1)
#'
#' @export
#' @importFrom stats pnorm qnorm
ss1Survival <- function(hr, surv, t_accrual, t_followup, r, alpha, beta) {

  # Input validation
  .check_survival_design(hr = list(hr = hr), surv = list(surv = surv),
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

  # Step 1: Initial sample size from the formula at the planned allocation. It
  # is zero if the target power does not exceed the size of the test
  planned <- .logrank_marginal(r / (1 + r), hr, surv, t_accrual, t_followup)
  root_N <- (qnorm(1 - alpha) * planned[["sd_ratio"]] + qnorm(1 - beta)) /
    planned[["delta"]]
  n2_initial <- max(1, ceiling(max(0, root_N) ^ 2 / (1 + r)))

  # Step 2: Sequential search to find the minimum sample size
  result_ss <- .ss_sequential_search(
    initial_n2 = n2_initial,
    r = r,
    target_power = 1 - beta,
    power_fun = function(n1, n2) {
      N <- n1 + n2
      moments <- .logrank_marginal(n1 / N, hr, surv, t_accrual, t_followup)
      x <- sqrt(N) * moments[["delta"]] -
        qnorm(1 - alpha) * moments[["sd_ratio"]]
      # The search reads the power from this element
      list(powerCoprimary = pnorm(x))
    }
  )

  n1 <- result_ss[["n1"]]
  n2 <- result_ss[["n2"]]
  N <- result_ss[["N"]]

  # Return result as a data frame
  result <- data.frame(hr, surv, t_accrual, t_followup, r, alpha, beta,
                       n1, n2, N)
  class(result) <- c("twoCoprimary", "data.frame")

  return(result)
}
