#' Unified Interface for Two Co-Primary Survival Endpoints
#'
#' This function provides a unified interface for both power calculation and
#' sample size determination for two co-primary survival (time-to-event)
#' endpoints that are tested with the logrank test. Depending on which
#' parameters are provided (sample sizes or power), the function performs the
#' appropriate calculation.
#'
#' @param n1 Sample size for group 1 (treatment group). If NULL, will be calculated.
#' @param n2 Sample size for group 2 (control group). If NULL, will be calculated.
#' @param hr1 Hazard ratio (treatment / control) for the first endpoint, in (0, 1)
#' @param hr2 Hazard ratio (treatment / control) for the second endpoint, in (0, 1)
#' @param surv1 Survival probability of the control group at the end of the study
#'   (time \code{t_accrual + t_followup}) for the first endpoint, in (0, 1)
#' @param surv2 Survival probability of the control group at the end of the study
#'   (time \code{t_accrual + t_followup}) for the second endpoint, in (0, 1)
#' @param t_accrual Accrual period
#' @param t_followup Follow-up period after the end of accrual
#' @param rho1 Correlation between the cumulative hazards of the two endpoints in
#'   group 1, in [0, 1)
#' @param rho2 Correlation between the cumulative hazards of the two endpoints in
#'   group 2, in [0, 1)
#' @param copula Copula that joins the two survival times: \code{"clayton"},
#'   \code{"gumbel"} or \code{"frank"}
#' @param power Target power (1 - beta). If NULL, will be calculated.
#' @param r Allocation ratio (n1/n2). Required when calculating sample size.
#' @param alpha One-sided significance level (typically 0.025 or 0.05)
#'
#' @return An object of class "twoCoprimary" containing either:
#'   \itemize{
#'     \item Power calculation results (when n1 and n2 are specified)
#'     \item Sample size calculation results (when power and r are specified)
#'   }
#'
#' @details
#' This function serves as a unified interface similar to \code{power.prop.test()}.
#' The function determines the operation mode based on which parameters are NULL.
#'
#' Exactly one of \{(n1, n2), (power, r)\} must be NULL.
#'
#' The assumptions and the meaning of the parameters are described in
#' \code{\link{power2Survival}}.
#'
#' @examples
#' # Calculate power given sample sizes
#' twoCoprimary2Survival(
#'   n1 = 500, n2 = 500,
#'   hr1 = 0.75, hr2 = 0.75,
#'   surv1 = 0.3, surv2 = 0.5,
#'   t_accrual = 2, t_followup = 3,
#'   rho1 = 0.5, rho2 = 0.5,
#'   copula = "clayton",
#'   alpha = 0.025
#' )
#'
#' # Calculate sample size given target power
#' twoCoprimary2Survival(
#'   hr1 = 0.75, hr2 = 0.75,
#'   surv1 = 0.3, surv2 = 0.5,
#'   t_accrual = 2, t_followup = 3,
#'   rho1 = 0.5, rho2 = 0.5,
#'   copula = "clayton",
#'   power = 0.8, r = 1,
#'   alpha = 0.025
#' )
#'
#' @export
twoCoprimary2Survival <- function(n1 = NULL, n2 = NULL,
                                  hr1, hr2, surv1, surv2,
                                  t_accrual, t_followup,
                                  rho1, rho2, copula,
                                  power = NULL, r = NULL,
                                  alpha = 0.025) {

  # Count NULL parameters
  n_null <- sum(is.null(n1), is.null(n2))
  power_null <- is.null(power)
  r_null <- is.null(r)

  # Validate parameter combinations
  if (n_null == 0 && power_null) {
    # POWER CALCULATION MODE
    result <- power2Survival(
      n1 = n1, n2 = n2,
      hr1 = hr1, hr2 = hr2,
      surv1 = surv1, surv2 = surv2,
      t_accrual = t_accrual, t_followup = t_followup,
      rho1 = rho1, rho2 = rho2, copula = copula,
      alpha = alpha
    )

  } else if (n_null == 2 && !power_null && !r_null) {
    # SAMPLE SIZE CALCULATION MODE
    beta <- 1 - power
    result <- ss2Survival(
      hr1 = hr1, hr2 = hr2,
      surv1 = surv1, surv2 = surv2,
      t_accrual = t_accrual, t_followup = t_followup,
      rho1 = rho1, rho2 = rho2, copula = copula,
      r = r, alpha = alpha, beta = beta
    )

  } else {
    # INVALID PARAMETER COMBINATION
    stop("Exactly one of {(n1, n2), (power, r)} must be NULL.\n",
         "  - For power calculation: provide n1 and n2, set power = NULL\n",
         "  - For sample size calculation: provide power and r, set n1 = n2 = NULL")
  }

  return(result)
}
