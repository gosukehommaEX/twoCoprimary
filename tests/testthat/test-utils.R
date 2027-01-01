# Internal helpers of the sample size search and of the bivariate normal
# distribution function

test_that(".ss_sequential_search finds the minimum from either side", {
  search <- twoCoprimary:::.ss_sequential_search
  # power = n2 / (n2 + 5) reaches 0.8 at n2 = 20, and the value there is
  # exactly the target
  pw <- function(n1, n2) list(powerCoprimary = n2 / (n2 + 5))
  for (start in c(1, 19, 20, 21, 60)) {
    res <- search(initial_n2 = start, r = 1.5, target_power = 0.8,
                  power_fun = pw)
    expect_equal(res, list(n1 = 30, n2 = 20, N = 50))
  }
  # The group 1 size is rounded up
  expect_equal(search(60, r = 1.01, target_power = 0.8, power_fun = pw)$n1, 21)
})

test_that(".ss_sequential_search stops at one subject", {
  res <- twoCoprimary:::.ss_sequential_search(
    initial_n2 = 4, r = 2, target_power = 0.8,
    power_fun = function(n1, n2) list(powerCoprimary = 0.95))
  expect_equal(res, list(n1 = 2, n2 = 1, N = 3))
})

test_that("ss1BinaryApprox steps down from a closed form that is too large", {
  # Values computed independently with scipy. AN with r = 0.3: the closed form
  # starts at n2 = 78, and the power at the realized (ceiling(0.3 n2), n2) is
  # 0.8055 at 77 and 0.7929 at 76. Fisher with r = 2: the start is 27, and the
  # exact power is 0.9552 at 25 and 0.9420 at 24.
  an <- ss1BinaryApprox(p1 = 0.5, p2 = 0.2, r = 0.3, alpha = 0.025, beta = 0.2,
                        Test = "AN")
  expect_equal(c(an$n1, an$n2, an$N), c(24, 77, 101))
  fisher <- ss1BinaryApprox(p1 = 0.3, p2 = 0.005, r = 2, alpha = 0.025,
                            beta = 0.05, Test = "Fisher")
  expect_equal(c(fisher$n1, fisher$n2, fisher$N), c(50, 25, 75))
})

test_that(".pbivnorm_safe rejects a correlation that is not a finite number", {
  f <- twoCoprimary:::.pbivnorm_safe
  for (rho in list(NA_real_, NaN, Inf, c(0.1, 0.2))) {
    expect_error(f(0, 0, rho), "is not a finite single number", fixed = TRUE)
  }
})

test_that(".pbivnorm_safe returns the limits of the joint probability", {
  f <- twoCoprimary:::.pbivnorm_safe
  # Orthant probability 1 / 4 + asin(rho) / (2 pi)
  expect_equal(f(0, 0, 0.5), 1 / 3, tolerance = 1e-10)
  # Comonotone and countermonotone pairs
  expect_equal(f(c(-1, 2), 0.5, 1), pnorm(c(-1, 0.5)))
  expect_equal(f(c(-1, 2), 0.5, -1),
               c(0, pnorm(2) + pnorm(0.5) - 1), tolerance = 1e-12)
  # Arguments far in the tails
  expect_equal(f(c(300, -300), 0.5, 0.3), c(pnorm(0.5), 0))
})

test_that(".pbivnorm_safe replaces a value that is not a number", {
  # pbivnorm() returned a number for every argument tried inside the range
  # that the wrapper passes to it, so the value is produced by a mock
  skip_if_not_installed("testthat", "3.2.0")
  local_mocked_bindings(pbivnorm = function(x, y, rho) c(NaN, 0.1),
                        .package = "twoCoprimary")
  # Midpoint of [max(0, px + py - 1), min(px, py)] at px = 0.5, py = 0.8
  expect_equal(twoCoprimary:::.pbivnorm_safe(c(0, -1), c(qnorm(0.8), 0), 0.5),
               c(0.4, 0.1))
})

test_that("the helpers of the tables and plots have usable defaults", {
  # An endpoint type without bounds on the correlation allows every value
  expect_true(twoCoprimary:::is_rho_valid(list(), 0.99, "other"))

  # The allocation and the target power are taken from the object when the
  # caller does not supply them: from r and beta of a sample size object, and
  # from n1 / n2 and the achieved power of a power object
  f <- twoCoprimary:::calculate_sample_size_for_plot
  ss <- ss2Continuous(delta1 = 0.5, delta2 = 0.4, sd1 = 1, sd2 = 1, rho = 0.3,
                      r = 2, alpha = 0.025, beta = 0.1, known_var = TRUE)
  pw <- power2Continuous(n1 = ss$n1, n2 = ss$n2, delta1 = 0.5, delta2 = 0.4,
                         sd1 = 1, sd2 = 1, rho = 0.3, alpha = 0.025,
                         known_var = TRUE)
  expect_equal(f(ss, "continuous", 0.3)$N, ss$N)
  expect_equal(f(pw, "continuous", 0.3)$N, ss$N)
})
