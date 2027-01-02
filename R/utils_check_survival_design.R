#' Validate the Design Arguments of the Survival Functions
#'
#' Internal function that checks the arguments that the sample size and power
#' functions for survival endpoints share.
#'
#' @param hr Named list of hazard ratios.
#' @param surv Named list of survival probabilities of the control group.
#' @param t_accrual Accrual period.
#' @param t_followup Follow-up period after the end of accrual.
#' @param alpha One-sided significance level.
#'
#' @return \code{NULL}, invisibly. The function stops with an error if an
#'   argument is invalid.
#'
#' @keywords internal
#' @noRd
.check_survival_design <- function(hr, surv, t_accrual, t_followup, alpha) {

  all_args <- c(hr, surv, list(t_accrual, t_followup, alpha))
  if (any(lengths(all_args) != 1)) {
    stop("All parameters must be scalar values", call. = FALSE)
  }
  for (name in names(hr)) {
    if (hr[[name]] <= 0 || hr[[name]] >= 1) {
      stop(name, " must be in (0, 1): treatment benefit is a hazard ratio ",
           "(treatment / control) below one", call. = FALSE)
    }
  }
  for (name in names(surv)) {
    if (surv[[name]] <= 0 || surv[[name]] >= 1) {
      stop(name, " must be in (0, 1)", call. = FALSE)
    }
  }
  if (t_accrual < 0) {
    stop("t_accrual must be non-negative", call. = FALSE)
  }
  if (t_followup < 0) {
    stop("t_followup must be non-negative", call. = FALSE)
  }
  if (t_accrual + t_followup <= 0) {
    stop("t_accrual and t_followup must not both be zero", call. = FALSE)
  }
  if (alpha <= 0 || alpha >= 1) {
    stop("alpha must be in (0, 1)", call. = FALSE)
  }

  invisible(NULL)
}
