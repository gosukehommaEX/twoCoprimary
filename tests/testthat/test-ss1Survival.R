# Sample size for a single survival endpoint, against published values of
# Sugimoto et al. (2013) and against the power for two endpoints.

test_that("ss1Survival reproduces published sample sizes", {
  # Supplementary Material, Section E
  got <- ss1Survival(hr = 1 / 1.5, surv = 0.6, t_accrual = 2, t_followup = 3,
                     r = 1, alpha = 0.025, beta = 0.2)
  expect_s3_class(got, c("twoCoprimary", "data.frame"), exact = TRUE)
  expect_named(got, c("hr", "surv", "t_accrual", "t_followup", "r", "alpha",
                      "beta", "n1", "n2", "N"))
  expect_equal(got$N, 682)
  expect_equal(ss1Survival(hr = 1 / 1.3, surv = 0.3, t_accrual = 2,
                           t_followup = 3, r = 1, alpha = 0.025,
                           beta = 0.2)$N, 810)
  # Table D.4 with 25 percent of the participants in the control group
  for (i in 1:5) {
    expect_equal(ss1Survival(hr = 1 / c(1.2, 1.3, 1.5, 1.7, 2)[i], surv = 0.5,
                             t_accrual = 2, t_followup = 3, r = 3,
                             alpha = 0.025, beta = 0.2)$N,
                 c(3164, 1572, 696, 428, 268)[i])
  }
})

test_that("ss1Survival returns the smallest sufficient sample size", {
  for (r in c(0.1, 1 / 3, 1, 1.37)) {
    got <- ss1Survival(hr = 0.7, surv = 0.4, t_accrual = 1, t_followup = 2,
                       r = r, alpha = 0.05, beta = 0.1)
    expect_equal(got$n1, ceiling(r * got$n2))
    expect_equal(got$N, got$n1 + got$n2)
    power_at <- function(n2) {
      power2Survival(n1 = ceiling(r * n2), n2 = n2, hr1 = 0.7, hr2 = 0.5,
                     surv1 = 0.4, surv2 = 0.5, t_accrual = 1, t_followup = 2,
                     rho1 = 0, rho2 = 0, copula = "clayton",
                     alpha = 0.05)$power1
    }
    expect_gte(power_at(got$n2), 0.9)
    expect_lt(power_at(got$n2 - 1), 0.9)
  }
})

test_that("ss1Survival returns one participant per group at the floor", {
  got <- ss1Survival(hr = 0.5, surv = 0.5, t_accrual = 2, t_followup = 3, r = 1,
                     alpha = 0.4, beta = 0.9)
  expect_equal(c(got$n1, got$n2, got$N), c(1, 1, 2))
})

test_that("ss1Survival validates its arguments", {
  design <- list(hr = 0.75, surv = 0.3, t_accrual = 2, t_followup = 3, r = 1,
                 alpha = 0.025, beta = 0.2)
  rejected <- function(message, ...) {
    expect_error(do.call(ss1Survival, utils::modifyList(design, list(...))),
                 message, fixed = TRUE)
  }
  rejected("All parameters must be scalar values", surv = c(0.3, 0.4))
  rejected("All parameters must be scalar values", r = c(1, 2))
  rejected("hr must be in (0, 1)", hr = 1)
  rejected("surv must be in (0, 1)", surv = 0)
  rejected("r must be positive", r = -1)
  rejected("beta must be in (0, 1)", beta = 0)
  rejected("alpha must be in (0, 1)", alpha = 0)
})
