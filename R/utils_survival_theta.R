#' Association Parameters of the Two Groups
#'
#' Internal function that checks the correlations and the copula, and returns
#' the association parameters in the treatment and control groups.
#'
#' @param rho1 Correlation between the cumulative hazards in the treatment group.
#' @param rho2 Correlation between the cumulative hazards in the control group.
#' @param copula One of \code{"clayton"}, \code{"gumbel"} and \code{"frank"}.
#'
#' @return Numeric vector of length two.
#'
#' @keywords internal
#' @noRd
.survival_theta <- function(rho1, rho2, copula) {

  if (length(rho1) != 1 || length(rho2) != 1 || length(copula) != 1) {
    stop("All parameters must be scalar values", call. = FALSE)
  }
  if (!copula %in% c("clayton", "gumbel", "frank")) {
    stop("copula must be one of: clayton, gumbel, frank", call. = FALSE)
  }
  if (rho1 < 0 || rho1 >= 1) {
    stop("rho1 must be in [0, 1)", call. = FALSE)
  }
  if (rho2 < 0 || rho2 >= 1) {
    stop("rho2 must be in [0, 1)", call. = FALSE)
  }

  c(theta2Survival(rho1, copula), theta2Survival(rho2, copula))
}
