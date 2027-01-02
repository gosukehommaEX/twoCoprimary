# Sample size for two survival endpoints. The reference values are the solutions
# of the power equation from an independent Python program (see
# test-power2Survival.R) and published sample sizes.

test_that("ss2Survival agrees with an independent computation", {
  # Total before rounding: 1106.691, 1078.912, 1077.483, 1076.202, 3073.582 and
  # 340.600. In the designs with an integer r n2, n2 is the rounded up share of
  # the control group
  reference <- read.csv(text = "
hr1,hr2,surv1,surv2,t_accrual,t_followup,rho1,rho2,copula,r,alpha,beta,n1,n2,N
0.75,0.75,0.3,0.5,2,3,0.5,0.5,clayton,1,0.025,0.2,554,554,1108
0.75,0.75,0.3,0.5,2,3,0.5,0.5,gumbel,1,0.025,0.2,540,540,1080
0.75,0.75,0.3,0.5,2,3,0.5,0.5,frank,1,0.025,0.2,539,539,1078
0.70,0.75,0.3,0.3,2,3,0.3,0.5,gumbel,2,0.025,0.1,718,359,1077
0.50,0.60,0.1,0.4,4,0,0.9,0.2,clayton,1,0.05,0.2,171,171,342
")
  for (i in seq_len(nrow(reference))) {
    got <- do.call(ss2Survival, as.list(reference[i, 1:12]))
    expect_s3_class(got, c("twoCoprimary", "data.frame"), exact = TRUE)
    expect_named(got, names(reference))
    expect_equal(c(got$n1, got$n2, got$N),
                 unlist(reference[i, c("n1", "n2", "N")], use.names = FALSE))
  }
})

test_that("ss2Survival reproduces published sample sizes", {
  # Sugimoto et al. (2013), Table 2, correlations 0.3, 0.5 and 0.8
  published <- list(clayton = c(328, 322, 306), gumbel = c(324, 316, 298),
                    frank = c(324, 314, 290))
  # Corrigendum (2016), the ARDENT study, correlation 0.5
  ardent <- c(clayton = 1216, gumbel = 1202, frank = 1204)
  for (copula in names(published)) {
    got <- vapply(c(0.3, 0.5, 0.8), function(rho) {
      ss2Survival(hr1 = 1 / 1.5, hr2 = 1 / 1.5, surv1 = 0.1, surv2 = 0.1,
                  t_accrual = 2, t_followup = 3, rho1 = rho, rho2 = rho,
                  copula = copula, r = 1, alpha = 0.025, beta = 0.2)$N
    }, numeric(1))
    expect_equal(got, published[[copula]])
    expect_equal(
      ss2Survival(hr1 = 0.56, hr2 = 0.72, surv1 = 0.75, surv2 = 0.55,
                  t_accrual = 0, t_followup = 96, rho1 = 0.5, rho2 = 0.5,
                  copula = copula, r = 1, alpha = 0.0125, beta = 0.1)$N,
      ardent[[copula]])
  }
})

test_that("ss2Survival returns the smallest sufficient sample size", {
  designs <- expand.grid(r = c(0.4, 1, 1.37, 3), beta = c(0.1, 0.5),
                         copula = c("clayton", "gumbel", "frank"),
                         stringsAsFactors = FALSE)
  for (i in seq_len(nrow(designs))) {
    r <- designs$r[i]
    beta <- designs$beta[i]
    args <- list(hr1 = 0.5, hr2 = 0.6, surv1 = 0.4, surv2 = 0.2, t_accrual = 1,
                 t_followup = 2, rho1 = 0.7, rho2 = 0.4,
                 copula = designs$copula[i], alpha = 0.025)
    got <- do.call(ss2Survival, c(args, list(r = r, beta = beta)))
    expect_equal(got$n1, ceiling(r * got$n2))
    expect_equal(got$N, got$n1 + got$n2)
    power_at <- function(n2) {
      do.call(power2Survival, c(list(n1 = ceiling(r * n2), n2 = n2),
                                args))$powerCoprimary
    }
    expect_gte(power_at(got$n2), 1 - beta)
    expect_lt(power_at(got$n2 - 1), 1 - beta)
  }
})

test_that("ss2Survival approaches the size of the more demanding endpoint", {
  one <- ss1Survival(hr = 0.8, surv = 0.3, t_accrual = 2, t_followup = 3, r = 1,
                     alpha = 0.025, beta = 0.1)
  # The other endpoint is almost certain to be significant
  two <- ss2Survival(hr1 = 0.3, hr2 = 0.8, surv1 = 0.1, surv2 = 0.3,
                     t_accrual = 2, t_followup = 3, rho1 = 0.5, rho2 = 0.5,
                     copula = "frank", r = 1, alpha = 0.025, beta = 0.1)
  expect_equal(two$n2, one$n2)
})

test_that("ss2Survival returns one participant per group at the floor", {
  # The size of the two tests already exceeds the target power
  got <- ss2Survival(hr1 = 0.5, hr2 = 0.5, surv1 = 0.5, surv2 = 0.5,
                     t_accrual = 2, t_followup = 3, rho1 = 0.5, rho2 = 0.5,
                     copula = "clayton", r = 1, alpha = 0.4, beta = 0.95)
  expect_equal(c(got$n1, got$n2, got$N), c(1, 1, 2))
})

test_that("ss2Survival validates its arguments", {
  design <- list(hr1 = 0.75, hr2 = 0.75, surv1 = 0.3, surv2 = 0.5,
                 t_accrual = 2, t_followup = 3, rho1 = 0.5, rho2 = 0.3,
                 copula = "clayton", r = 1, alpha = 0.025, beta = 0.2)
  rejected <- function(message, ...) {
    expect_error(do.call(ss2Survival, utils::modifyList(design, list(...))),
                 message, fixed = TRUE)
  }
  rejected("All parameters must be scalar values", r = c(1, 2))
  rejected("All parameters must be scalar values", beta = c(0.1, 0.2))
  rejected("r must be positive", r = 0)
  rejected("beta must be in (0, 1)", beta = 1)
  rejected("hr1 must be in (0, 1)", hr1 = 1.2)
  rejected("rho1 must be in [0, 1)", rho1 = 1)
  rejected("copula must be one of: clayton, gumbel, frank", copula = "joe")
})
