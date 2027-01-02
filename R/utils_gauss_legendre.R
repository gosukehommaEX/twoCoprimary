#' Gauss-Legendre Nodes and Weights on the Unit Interval
#'
#' Internal function that returns the nodes and weights of the Gauss-Legendre
#' quadrature rule, moved from \eqn{[-1, 1]} to \eqn{[0, 1]}.
#'
#' @param n Number of nodes, at least 2.
#'
#' @return A list with \code{x}, the nodes, and \code{w}, the weights, which sum
#'   to one.
#'
#' @details
#' The nodes are the eigenvalues of the symmetric tridiagonal matrix of the
#' three-term recurrence of the Legendre polynomials, and the weights follow
#' from the first elements of its eigenvectors.
#'
#' @keywords internal
#' @noRd
.gauss_legendre <- function(n) {

  i <- seq_len(n - 1)
  b <- i / sqrt(4 * i ^ 2 - 1)
  J <- matrix(0, n, n)
  J[cbind(i, i + 1)] <- b
  J[cbind(i + 1, i)] <- b
  e <- eigen(J, symmetric = TRUE)

  list(x = (e[["values"]] + 1) / 2, w = e[["vectors"]][1, ] ^ 2)
}
