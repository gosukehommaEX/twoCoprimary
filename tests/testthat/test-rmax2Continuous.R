# The maximum reduction rate and the threshold effect size ratio. The reference
# values were computed with mpmath at 30 digits, the threshold by inverting the
# reduction rate numerically instead of by its explicit form.

test_that("rmax2Continuous agrees with an independent computation", {
  reference <- data.frame(
    kappa = c(1, 1, 1, 1.25, 1.5, (3.1 / 12) / (1.8 / 9), 2.5),
    alpha = c(0.025, 0.025, 0.025, 0.025, 0.05, 0.025, 0.025),
    beta = c(0.3, 0.2, 0.1, 0.2, 0.1, 0.13, 0.2),
    rate = c(0.2863201397403, 0.2384589633983, 0.1857095024274,
             0.09128052058673, 0.009967745121591, 0.04618346109579,
             4.650017745275e-7)
  )
  got <- mapply(rmax2Continuous, reference$kappa, reference$alpha,
                reference$beta)
  expect_lt(max(abs(got - reference$rate)), 1e-11)
})

test_that("rmax2Continuous bounds the reduction by the sample size itself", {
  # Small effect sizes make the rounding up negligible
  for (delta2 in c(0.02, 0.025)) {
    n <- vapply(c(0, 0.5, 0.9, 0.9999), function(rho) {
      ss2Continuous(delta1 = 0.02, delta2 = delta2, sd1 = 1, sd2 = 1, rho = rho,
                    r = 1, alpha = 0.025, beta = 0.2, method = "newton")$n2
    }, numeric(1))
    reduction <- 1 - n / n[1]
    bound <- rmax2Continuous(delta2 / 0.02, alpha = 0.025, beta = 0.2)
    expect_true(all(diff(reduction) > 0))
    expect_lt(max(reduction), bound)
    expect_gt(max(reduction), bound - 0.01)
  }
})

test_that("rmax2Continuous decreases to zero as kappa increases", {
  kappa <- c(seq(1, 3, by = 0.1), 10, 1e6)
  rate <- vapply(kappa, rmax2Continuous, numeric(1), alpha = 0.025, beta = 0.2)
  expect_true(all(diff(rate) <= 0))
  expect_identical(rate[length(rate)], 0)
})

test_that("kappastar2Continuous agrees with an independent computation", {
  reference <- data.frame(
    epsilon = c(0.05, 0.01, 0.05, 0.10),
    alpha = c(0.025, 0.025, 0.05, 0.025),
    beta = c(0.2, 0.2, 0.1, 0.15),
    kappa = c(1.36925995097, 1.613727749586, 1.280468345629, 1.177937010713)
  )
  got <- mapply(kappastar2Continuous, reference$epsilon, reference$alpha,
                reference$beta)
  expect_lt(max(abs(got - reference$kappa)), 1e-10)
})

test_that("kappastar2Continuous is the inverse of rmax2Continuous", {
  for (beta in c(0.3, 0.2, 0.1)) {
    for (epsilon in c(0.001, 0.02, 0.1, 0.18)) {
      kappa <- kappastar2Continuous(epsilon, alpha = 0.025, beta = beta)
      expect_equal(rmax2Continuous(kappa, alpha = 0.025, beta = beta), epsilon,
                   tolerance = 1e-9)
    }
  }
})

test_that("kappastar2Continuous is 1 when every ratio satisfies the tolerance", {
  # The maximum reduction rate at kappa = 1 is 0.238 here
  expect_identical(kappastar2Continuous(0.24, alpha = 0.025, beta = 0.2), 1)
  expect_gt(kappastar2Continuous(0.23, alpha = 0.025, beta = 0.2), 1)
})

test_that("the arguments of both functions are validated", {
  for (case in list(list(fun = rmax2Continuous, first = 1.2, name = "kappa"),
                    list(fun = kappastar2Continuous, first = 0.05,
                         name = "epsilon"))) {
    f <- case$fun
    x <- case$first
    expect_error(f(c(x, x), 0.025, 0.2), "All parameters must be scalar values")
    expect_error(f(x, c(0.025, 0.05), 0.2),
                 "All parameters must be scalar values")
    expect_error(f(x, 0.025, c(0.2, 0.1)),
                 "All parameters must be scalar values")
    for (value in c(0, 1)) {
      expect_error(f(x, value, 0.2), "alpha must be in (0, 1)", fixed = TRUE)
      expect_error(f(x, 0.025, value), "beta must be in (0, 1)", fixed = TRUE)
    }
    expect_error(f(x, 0.2, 0.8), "must be greater than alpha", fixed = TRUE)
    expect_error(f(0, 0.025, 0.2), paste(case$name, "must be"), fixed = TRUE)
  }
  expect_error(rmax2Continuous(0.99, 0.025, 0.2), "kappa must be at least 1")
  expect_error(kappastar2Continuous(1, 0.025, 0.2),
               "epsilon must be in (0, 1)", fixed = TRUE)
})
