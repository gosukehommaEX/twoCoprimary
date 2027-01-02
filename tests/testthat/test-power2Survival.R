# Power for two survival endpoints. The reference values come from an
# independent Python program that integrates the density of the copula with
# Gauss-Legendre quadrature, and the bivariate normal density by adaptive
# quadrature, in place of the trapezoid rule on the survival functions.

design <- list(hr1 = 0.75, hr2 = 0.75, surv1 = 0.3, surv2 = 0.5, t_accrual = 2,
               t_followup = 3, rho1 = 0.5, rho2 = 0.3, copula = "clayton",
               alpha = 0.025)
power_of <- function(n1, n2, ..., base = design) {
  do.call(power2Survival, c(list(n1 = n1, n2 = n2),
                            utils::modifyList(base, list(...))))
}

test_that("power2Survival agrees with an independent computation", {
  reference <- read.csv(text = "
n1,n2,hr1,hr2,surv1,surv2,t_accrual,t_followup,rho1,rho2,copula,alpha,power1,power2,powerCoprimary
500,500,0.75,0.75,0.3,0.5,2,3,0.5,0.5,clayton,0.025,0.9248100,0.7987223,0.7495723
600,300,0.70,0.75,0.3,0.3,2,3,0.3,0.5,gumbel,0.025,0.9580401,0.8592215,0.8367944
250,400,0.80,0.70,0.6,0.2,0,96,0.8,0.6,frank,0.0125,0.2754076,0.9405132,0.2746593
150,150,0.50,0.60,0.1,0.4,4,0,0.9,0.2,clayton,0.05,0.9934580,0.7566911,0.7533056
300,300,0.60,0.75,0.7,0.2,1,5,0.0,0.0,gumbel,0.025,0.8365179,0.8454819,0.7072607
")
  for (i in seq_len(nrow(reference))) {
    got <- do.call(power2Survival, as.list(reference[i, 1:12]))
    expect_s3_class(got, c("twoCoprimary", "data.frame"), exact = TRUE)
    expect_named(got, names(reference))
    for (column in c("power1", "power2", "powerCoprimary")) {
      expect_lt(abs(got[[column]] - reference[[column]][i]), 2e-5)
    }
  }
})

test_that("power2Survival gives the product of the powers without correlation", {
  for (copula in c("clayton", "gumbel", "frank")) {
    got <- power_of(400, 500, rho1 = 0, rho2 = 0, copula = copula)
    expect_equal(got$powerCoprimary, got$power1 * got$power2, tolerance = 1e-6)
  }
})

test_that("power2Survival treats the two endpoints alike", {
  a <- power_of(400, 300, hr2 = 0.6)
  b <- power_of(400, 300, hr1 = 0.6, surv1 = 0.5, surv2 = 0.3)
  expect_equal(c(a$power1, a$power2), c(b$power2, b$power1), tolerance = 1e-12)
  expect_equal(a$powerCoprimary, b$powerCoprimary, tolerance = 1e-10)
})

test_that("power2Survival does not depend on the unit of time", {
  years <- power_of(400, 300, copula = "gumbel")
  months <- power_of(400, 300, copula = "gumbel", t_accrual = 24,
                     t_followup = 36)
  expect_equal(years$powerCoprimary, months$powerCoprimary, tolerance = 1e-12)
})

test_that("a very short accrual period gives the power without accrual", {
  # The two cases are calculated on different grids
  none <- power_of(400, 400, t_accrual = 0, t_followup = 3)
  short <- power_of(400, 400, t_accrual = 1e-6, t_followup = 3)
  expect_lt(abs(none$powerCoprimary - short$powerCoprimary), 1e-5)
})

test_that("power2Survival increases with the correlation", {
  for (copula in c("clayton", "gumbel", "frank")) {
    power <- vapply(c(0, 0.3, 0.6, 0.9, 0.999), function(rho) {
      power_of(400, 400, surv1 = 0.5, rho1 = rho, rho2 = rho,
               copula = copula)$powerCoprimary
    }, numeric(1))
    expect_true(all(diff(power) > 0))
  }
})

test_that("power2Survival validates its arguments", {
  rejected <- function(message, ...) {
    expect_error(power_of(...), message, fixed = TRUE)
  }
  rejected("n1 and n2 must be scalar values", c(10, 20), 20)
  rejected("n1 must be a positive integer", 0, 20)
  rejected("n2 must be a positive integer", 20, 10.5)
  rejected("All parameters must be scalar values", 20, 20, hr1 = c(0.5, 0.6))
  rejected("All parameters must be scalar values", 20, 20, rho2 = c(0.5, 0.6))
  rejected("All parameters must be scalar values", 20, 20,
           copula = c("clayton", "gumbel"))
  rejected("hr1 must be in (0, 1)", 20, 20, hr1 = 1)
  rejected("hr2 must be in (0, 1)", 20, 20, hr2 = 0)
  rejected("surv1 must be in (0, 1)", 20, 20, surv1 = 0)
  rejected("surv2 must be in (0, 1)", 20, 20, surv2 = 1)
  rejected("t_accrual must be non-negative", 20, 20, t_accrual = -1)
  rejected("t_followup must be non-negative", 20, 20, t_followup = -1)
  rejected("t_accrual and t_followup must not both be zero", 20, 20,
           t_accrual = 0, t_followup = 0)
  rejected("rho1 must be in [0, 1)", 20, 20, rho1 = -0.1)
  rejected("rho2 must be in [0, 1)", 20, 20, rho2 = 1)
  rejected("copula must be one of: clayton, gumbel, frank", 20, 20,
           copula = "normal")
  rejected("alpha must be in (0, 1)", 20, 20, alpha = 1)
  # The copula has no default value
  expect_error(power2Survival(20, 20, 0.5, 0.5, 0.5, 0.5, 2, 3, 0.5, 0.5,
                              alpha = 0.025), "copula")
})
