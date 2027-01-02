# Input validation of every exported function. Each block starts from a valid
# call, which has to succeed, and then changes one argument at a time, so that
# an error can only come from the argument that was changed. The message is
# compared as well, because a call can also fail further down for a reason
# that says nothing about the argument at fault.

# Call fun with the valid arguments in base after replacing those in change,
# and expect an error that contains message
expect_rejected <- function(fun, base, change, message) {
  args <- base
  args[names(change)] <- change
  expect_error(do.call(fun, args), message, fixed = TRUE)
}

# Expect the same message when any one of the named arguments has length two
expect_scalar <- function(fun, base, arguments, message) {
  for (a in arguments) {
    expect_rejected(fun, base, setNames(list(rep(base[[a]], 2)), a), message)
  }
}

# Expect the message "<argument> must be in (0, 1)" at both limits
expect_open_unit <- function(fun, base, arguments, message = NULL) {
  for (a in arguments) {
    msg <- if (is.null(message)) paste(a, "must be in (0, 1)") else message
    expect_rejected(fun, base, setNames(list(0), a), msg)
    expect_rejected(fun, base, setNames(list(1), a), msg)
  }
}

# Expect the message "<argument> must be positive" at zero and below
expect_positive <- function(fun, base, arguments, message = NULL) {
  for (a in arguments) {
    msg <- if (is.null(message)) paste(a, "must be positive") else message
    expect_rejected(fun, base, setNames(list(0), a), msg)
    expect_rejected(fun, base, setNames(list(-1), a), msg)
  }
}

# Expect the sample sizes to be positive integers of length one
expect_group_sizes <- function(fun, base) {
  expect_scalar(fun, base, c("n1", "n2"), "n1 and n2 must be scalar values")
  for (a in c("n1", "n2")) {
    msg <- paste(a, "must be a positive integer")
    expect_rejected(fun, base, setNames(list(0), a), msg)
    expect_rejected(fun, base, setNames(list(10.5), a), msg)
  }
}

# ==============================================================================
# Correlation bounds and the bivariate binomial distribution
# ==============================================================================

test_that("corrbound2Binary validates its arguments", {
  base <- list(p1 = 0.4, p2 = 0.3)
  expect_length(do.call(corrbound2Binary, base), 2)
  expect_scalar(corrbound2Binary, base, c("p1", "p2"),
                "p1 and p2 must be scalar values")
  expect_open_unit(corrbound2Binary, base, c("p1", "p2"))
})

test_that("corrbound2MixedCountContinuous validates its arguments", {
  base <- list(lambda = 1.25, nu = 0.8, mu = 0, sd = 250)
  expect_length(do.call(corrbound2MixedCountContinuous, base), 2)
  expect_scalar(corrbound2MixedCountContinuous, base, names(base),
                "All parameters must be scalar values")
  expect_positive(corrbound2MixedCountContinuous, base,
                  c("lambda", "nu", "sd"))
})

test_that("dbibinom validates its arguments", {
  base <- list(N = 10, y1 = 3, y2 = 4, p1 = 0.4, p2 = 0.3, rho = 0.2)
  expect_gt(do.call(dbibinom, base), 0)
  expect_scalar(dbibinom, base, "N", "N must be a scalar value")
  expect_rejected(dbibinom, base, list(N = 0), "N must be a positive integer")
  expect_rejected(dbibinom, base, list(N = 9.5), "N must be a positive integer")
  expect_rejected(dbibinom, base, list(y1 = 1:2),
                  "y1 and y2 must have the same length")
  for (a in c("y1", "y2")) {
    msg <- paste(a, "must contain integers between 0 and N")
    for (value in c(-1, 11, 2.5)) {
      expect_rejected(dbibinom, base, setNames(list(value), a), msg)
    }
  }
  expect_scalar(dbibinom, base, c("p1", "p2"),
                "p1 and p2 must be scalar values")
  expect_open_unit(dbibinom, base, c("p1", "p2"))
  expect_scalar(dbibinom, base, "rho", "rho must be a scalar value")
  expect_rejected(dbibinom, base, list(rho = 0.99), "rho must be within [")
  expect_rejected(dbibinom, base, list(rho = -0.99), "rho must be within [")
})

test_that("rr1Binary validates its arguments", {
  base <- list(n1 = 10, n2 = 10, alpha = 0.025, Test = "Fisher")
  expect_equal(dim(do.call(rr1Binary, base)), c(11, 11))
  expect_group_sizes(rr1Binary, base)
  expect_scalar(rr1Binary, base, "alpha", "alpha must be a scalar value")
  expect_open_unit(rr1Binary, base, "alpha")
  expect_rejected(rr1Binary, base, list(Test = "AN"),
                  "Test must be one of: Chisq, Fisher")
})

# ==============================================================================
# Single endpoint sample sizes
# ==============================================================================

test_that("ss1Continuous validates its arguments", {
  base <- list(delta = 0.5, sd = 1, r = 1, alpha = 0.025, beta = 0.2)
  expect_s3_class(do.call(ss1Continuous, base), "twoCoprimary")
  expect_scalar(ss1Continuous, base, names(base),
                "All parameters must be scalar values")
  expect_positive(ss1Continuous, base, c("delta", "sd", "r"))
  expect_open_unit(ss1Continuous, base, c("alpha", "beta"))
})

test_that("ss1Count validates its arguments", {
  base <- list(r1 = 1, r2 = 1.25, nu = 0.8, t = 1, r = 1, alpha = 0.025,
               beta = 0.2)
  expect_s3_class(do.call(ss1Count, base), "twoCoprimary")
  expect_scalar(ss1Count, base, names(base),
                "All parameters must be scalar values")
  expect_positive(ss1Count, base, c("r1", "r2", "nu", "t", "r"))
  expect_open_unit(ss1Count, base, c("alpha", "beta"))
})

test_that("ss1BinaryApprox validates its arguments", {
  base <- list(p1 = 0.6, p2 = 0.4, r = 1, alpha = 0.025, beta = 0.2,
               Test = "AN")
  expect_s3_class(do.call(ss1BinaryApprox, base), "twoCoprimary")
  expect_scalar(ss1BinaryApprox, base, c("p1", "p2", "r", "alpha", "beta"),
                "All parameters must be scalar values")
  expect_open_unit(ss1BinaryApprox, base, c("p1", "p2", "alpha", "beta"))
  expect_positive(ss1BinaryApprox, base, "r")
  expect_rejected(ss1BinaryApprox, base, list(Test = "Chisq"),
                  "Test must be one of: AN, ANc, AS, ASc, Fisher")
  expect_rejected(ss1BinaryApprox, base, list(p1 = 0.4),
                  "p1 must be greater than p2 for superiority trial")
})

# ==============================================================================
# Two continuous endpoints
# ==============================================================================

test_that("power2Continuous validates its arguments", {
  base <- list(n1 = 50, n2 = 50, delta1 = 0.5, delta2 = 0.5, sd1 = 1, sd2 = 1,
               rho = 0.3, alpha = 0.025, known_var = TRUE)
  expect_s3_class(do.call(power2Continuous, base), "twoCoprimary")
  expect_group_sizes(power2Continuous, base)
  expect_scalar(power2Continuous, base,
                c("delta1", "delta2", "sd1", "sd2", "rho", "alpha"),
                "All parameters must be scalar values")
  expect_positive(power2Continuous, base, c("sd1", "sd2"),
                  "sd1 and sd2 must be positive")
  for (rho in c(-1, 1)) {
    expect_rejected(power2Continuous, base, list(rho = rho),
                    "rho must be in (-1, 1)")
  }
  expect_open_unit(power2Continuous, base, "alpha")
  for (value in list(NA, "yes", c(TRUE, FALSE))) {
    expect_rejected(power2Continuous, base, list(known_var = value),
                    "known_var must be logical (TRUE or FALSE)")
  }
  for (value in list(0, Inf, c(100, 200))) {
    expect_rejected(power2Continuous, base,
                    list(known_var = FALSE, nMC = value),
                    "nMC must be a single positive number")
  }
})

test_that("ss2Continuous validates its arguments", {
  base <- list(delta1 = 0.5, delta2 = 0.5, sd1 = 1, sd2 = 1, rho = 0.3, r = 1,
               alpha = 0.025, beta = 0.2, known_var = TRUE)
  expect_s3_class(do.call(ss2Continuous, base), "twoCoprimary")
  expect_scalar(ss2Continuous, base, setdiff(names(base), "known_var"),
                "All parameters must be scalar values")
  expect_positive(ss2Continuous, base, c("delta1", "delta2"),
                  "delta1 and delta2 must be positive")
  expect_positive(ss2Continuous, base, c("sd1", "sd2"),
                  "sd1 and sd2 must be positive")
  for (rho in c(-1, 1)) {
    expect_rejected(ss2Continuous, base, list(rho = rho),
                    "rho must be in (-1, 1)")
  }
  expect_positive(ss2Continuous, base, "r")
  expect_open_unit(ss2Continuous, base, c("alpha", "beta"))
  expect_rejected(ss2Continuous, base, list(known_var = "yes"),
                  "known_var must be logical (TRUE or FALSE)")
})

# ==============================================================================
# Two binary endpoints
# ==============================================================================

# Expect the two correlations to be held within their bounds
expect_rho_bounds <- function(fun, base) {
  for (a in c("rho1", "rho2")) {
    for (rho in c(-0.99, 0.99)) {
      expect_rejected(fun, base, setNames(list(rho), a),
                      paste(a, "must be within ["))
    }
  }
}

test_that("power2BinaryApprox and power2BinaryExact validate their arguments", {
  for (case in list(list(fun = power2BinaryApprox, Test = "AN",
                         wrong = "Fisher"),
                    list(fun = power2BinaryExact, Test = "Fisher",
                         wrong = "AN"))) {
    base <- list(n1 = 10, n2 = 10, p11 = 0.8, p12 = 0.7, p21 = 0.3, p22 = 0.2,
                 rho1 = 0.3, rho2 = 0.3, alpha = 0.025, Test = case$Test)
    expect_s3_class(do.call(case$fun, base), "twoCoprimary")
    expect_group_sizes(case$fun, base)
    expect_scalar(case$fun, base,
                  c("p11", "p12", "p21", "p22", "rho1", "rho2", "alpha"),
                  "All parameters must be scalar values")
    expect_open_unit(case$fun, base, c("p11", "p12", "p21", "p22"),
                     "All probabilities must be in (0, 1)")
    expect_open_unit(case$fun, base, "alpha")
    expect_rejected(case$fun, base, list(Test = case$wrong),
                    "Test must be one of: ")
    expect_rho_bounds(case$fun, base)
  }
})

test_that("power2BinaryApprox takes one test at a time", {
  expect_error(power2BinaryApprox(n1 = 10, n2 = 10, p11 = 0.8, p12 = 0.7,
                                  p21 = 0.3, p22 = 0.2, rho1 = 0.3, rho2 = 0.3,
                                  alpha = 0.025, Test = c("AN", "AS")),
               "Test must be one of: AN, ANc, AS, ASc.", fixed = TRUE)
})

test_that("ss2BinaryApprox and ss2BinaryExact validate their arguments", {
  for (case in list(list(fun = ss2BinaryApprox, Test = "AN", wrong = "Fisher"),
                    list(fun = ss2BinaryExact, Test = "Fisher",
                         wrong = "AN"))) {
    base <- list(p11 = 0.8, p12 = 0.7, p21 = 0.3, p22 = 0.2, rho1 = 0.3,
                 rho2 = 0.3, r = 1, alpha = 0.025, beta = 0.2,
                 Test = case$Test)
    expect_s3_class(do.call(case$fun, base), "twoCoprimary")
    expect_scalar(case$fun, base, setdiff(names(base), "Test"),
                  "All parameters must be scalar values")
    expect_open_unit(case$fun, base, c("p11", "p12", "p21", "p22"),
                     "All probabilities must be in (0, 1)")
    expect_positive(case$fun, base, "r")
    expect_open_unit(case$fun, base, c("alpha", "beta"))
    expect_rejected(case$fun, base, list(Test = case$wrong),
                    "Test must be one of: ")
    expect_rho_bounds(case$fun, base)
  }
})

# ==============================================================================
# Mixed endpoints
# ==============================================================================

test_that("power2MixedContinuousBinary validates its arguments", {
  base <- list(n1 = 50, n2 = 50, delta = 0.5, sd = 1, p1 = 0.6, p2 = 0.4,
               rho = 0.3, alpha = 0.025, Test = "AN")
  expect_s3_class(do.call(power2MixedContinuousBinary, base), "twoCoprimary")
  expect_group_sizes(power2MixedContinuousBinary, base)
  expect_scalar(power2MixedContinuousBinary, base,
                c("delta", "sd", "p1", "p2", "rho", "alpha"),
                "All parameters must be scalar values")
  expect_positive(power2MixedContinuousBinary, base, c("delta", "sd"))
  expect_open_unit(power2MixedContinuousBinary, base, c("p1", "p2", "alpha"))
  for (rho in c(-1, 1)) {
    expect_rejected(power2MixedContinuousBinary, base, list(rho = rho),
                    "rho must be in (-1, 1)")
  }
  expect_rejected(power2MixedContinuousBinary, base, list(Test = "Chisq"),
                  "Test must be one of: AN, ANc, AS, ASc, Fisher")
})

test_that("ss2MixedContinuousBinary validates its arguments", {
  base <- list(delta = 0.5, sd = 1, p1 = 0.6, p2 = 0.4, rho = 0.3, r = 1,
               alpha = 0.025, beta = 0.2, Test = "AN")
  expect_s3_class(do.call(ss2MixedContinuousBinary, base), "twoCoprimary")
  expect_scalar(ss2MixedContinuousBinary, base, setdiff(names(base), "Test"),
                "All parameters must be scalar values")
  expect_positive(ss2MixedContinuousBinary, base, c("delta", "sd", "r"))
  expect_open_unit(ss2MixedContinuousBinary, base,
                   c("p1", "p2", "alpha", "beta"))
  for (rho in c(-1, 1)) {
    expect_rejected(ss2MixedContinuousBinary, base, list(rho = rho),
                    "rho must be in (-1, 1)")
  }
  expect_rejected(ss2MixedContinuousBinary, base, list(Test = "Chisq"),
                  "Test must be one of: AN, ANc, AS, ASc, Fisher")
})

test_that("power2MixedCountContinuous validates its arguments", {
  base <- list(n1 = 100, n2 = 100, r1 = 1, r2 = 1.25, nu = 0.8, t = 1,
               mu1 = -50, mu2 = 0, sd = 250, rho1 = 0.3, rho2 = 0.3,
               alpha = 0.025)
  expect_s3_class(do.call(power2MixedCountContinuous, base), "twoCoprimary")
  expect_group_sizes(power2MixedCountContinuous, base)
  expect_scalar(power2MixedCountContinuous, base,
                setdiff(names(base), c("n1", "n2")),
                "All parameters must be scalar values")
  expect_positive(power2MixedCountContinuous, base, c("r1", "r2"),
                  "r1 and r2 must be positive")
  expect_positive(power2MixedCountContinuous, base, c("nu", "t", "sd"))
  expect_open_unit(power2MixedCountContinuous, base, "alpha")
  expect_rho_bounds(power2MixedCountContinuous, base)
})

test_that("ss2MixedCountContinuous validates its arguments", {
  base <- list(r1 = 1, r2 = 1.25, nu = 0.8, t = 1, mu1 = -50, mu2 = 0,
               sd = 250, r = 1, rho1 = 0.3, rho2 = 0.3, alpha = 0.025,
               beta = 0.2)
  expect_s3_class(do.call(ss2MixedCountContinuous, base), "twoCoprimary")
  expect_scalar(ss2MixedCountContinuous, base, names(base),
                "All parameters must be scalar values")
  expect_positive(ss2MixedCountContinuous, base, c("r1", "r2"),
                  "r1 and r2 must be positive")
  expect_positive(ss2MixedCountContinuous, base, c("nu", "t", "sd", "r"))
  for (a in c("rho1", "rho2")) {
    for (rho in c(-1, 1)) {
      expect_rejected(ss2MixedCountContinuous, base, setNames(list(rho), a),
                      paste(a, "must be in (-1, 1)"))
    }
  }
  expect_open_unit(ss2MixedCountContinuous, base, c("alpha", "beta"))
  expect_rho_bounds(ss2MixedCountContinuous, base)
})

# ==============================================================================
# Unified interface
# ==============================================================================

test_that("the unified functions need either sample sizes or a power", {
  continuous <- list(delta1 = 0.5, delta2 = 0.5, sd1 = 1, sd2 = 1, rho = 0.3)
  binary <- list(p11 = 0.8, p12 = 0.7, p21 = 0.3, p22 = 0.2, rho1 = 0.3,
                 rho2 = 0.3)
  cases <- list(
    list(fun = twoCoprimary2Continuous, design = continuous),
    list(fun = twoCoprimary2BinaryApprox, design = binary),
    list(fun = twoCoprimary2BinaryExact, design = binary),
    list(fun = twoCoprimary2MixedContinuousBinary,
         design = list(delta = 0.5, sd = 1, p1 = 0.6, p2 = 0.4, rho = 0.3)),
    list(fun = twoCoprimary2MixedCountContinuous,
         design = list(r1 = 1, r2 = 1.25, nu = 0.8, t = 1, mu1 = -50, mu2 = 0,
                       sd = 250, rho1 = 0.3, rho2 = 0.3)),
    list(fun = twoCoprimary2Survival,
         design = list(hr1 = 0.7, hr2 = 0.7, surv1 = 0.3, surv2 = 0.3,
                       t_accrual = 2, t_followup = 3, rho1 = 0.3, rho2 = 0.3,
                       copula = "clayton"))
  )
  msg <- "Exactly one of {(n1, n2), (power, r)} must be NULL."
  for (case in cases) {
    # Neither of the two pairs, both of them, and one half of each
    expect_rejected(case$fun, case$design, list(), msg)
    expect_rejected(case$fun, case$design,
                    list(n1 = 20, n2 = 20, power = 0.8, r = 1), msg)
    expect_rejected(case$fun, case$design, list(n1 = 20, power = 0.8), msg)
  }
})
