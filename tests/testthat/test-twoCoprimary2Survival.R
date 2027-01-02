# The unified interface must return exactly what it dispatches to.

test_that("twoCoprimary2Survival calls the power or the sample size function", {
  design <- list(hr1 = 0.7, hr2 = 0.75, surv1 = 0.3, surv2 = 0.5, t_accrual = 2,
                 t_followup = 3, rho1 = 0.5, rho2 = 0.3, copula = "gumbel")
  power <- do.call(twoCoprimary2Survival, c(list(n1 = 400, n2 = 300), design))
  expect_identical(power, do.call(power2Survival, c(
    list(n1 = 400, n2 = 300), design, alpha = 0.025)))
  size <- do.call(twoCoprimary2Survival, c(design, power = 0.9, r = 2,
                                           alpha = 0.05))
  expect_identical(size, do.call(ss2Survival, c(design, r = 2, alpha = 0.05,
                                                beta = 1 - 0.9)))
})
