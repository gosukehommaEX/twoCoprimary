# Internal functions of the survival endpoints, each against a property or a
# formula that the function does not use itself.

test_that("the Gauss-Legendre rule integrates polynomials exactly", {
  for (n in c(2, 5, 16)) {
    rule <- .gauss_legendre(n)
    degree <- 0:(2 * n - 1)
    integral <- vapply(degree, function(k) sum(rule$w * rule$x ^ k), numeric(1))
    expect_equal(integral, 1 / (degree + 1), tolerance = 1e-12)
  }
})

test_that("the copulas equal their textbook formulas", {
  u <- c(0.1, 0.5, 0.8, 0.999)
  v <- c(0.7, 0.5, 0.2, 0.01)
  for (theta in c(0.3, 2)) {
    expect_equal(.copula_joint(u, v, theta, "clayton"),
                 (u ^ -theta + v ^ -theta - 1) ^ (-1 / theta),
                 tolerance = 1e-12)
  }
  for (theta in c(0.3, 0.9)) {
    expect_equal(.copula_joint(u, v, theta, "gumbel"),
                 exp(-((-log(u)) ^ (1 / theta) +
                         (-log(v)) ^ (1 / theta)) ^ theta),
                 tolerance = 1e-12)
  }
  # One value on each side of the change of the expression at 5
  for (theta in c(-2, -8)) {
    expect_equal(.copula_joint(u, v, theta, "frank"),
                 log(1 + (exp(theta * u) - 1) * (exp(theta * v) - 1) /
                       (exp(theta) - 1)) / theta, tolerance = 1e-12)
  }
})

test_that("the copulas keep their margins and limits", {
  u <- c(1e-12, 0.01, 0.5, 0.99, 1)
  extreme <- list(clayton = c(0, 1e-6, 1, 1e4), gumbel = c(1, 0.99, 0.5, 1e-4),
                  frank = c(0, -1e-6, -5, -1e4))
  for (copula in names(extreme)) {
    for (theta in extreme[[copula]]) {
      expect_equal(.copula_joint(u, rep(1, 5), theta, copula), u,
                   tolerance = 1e-9)
      expect_equal(.copula_joint(rep(1, 5), u, theta, copula), u,
                   tolerance = 1e-9)
    }
    # Independence and complete dependence
    first <- extreme[[copula]][1]
    last <- extreme[[copula]][4]
    expect_equal(.copula_joint(0.3, 0.6, first, copula), 0.18)
    expect_equal(.copula_joint(0.3, 0.6, last, copula), 0.3, tolerance = 1e-9)
  }
})

test_that("the correlation agrees with a simulation of the Clayton copula", {
  # The survival times of a Clayton copula share a gamma frailty. The standard
  # error of the simulated correlation is about 0.005
  set.seed(20130701)
  theta <- 1.2
  frailty <- rgamma(1e5, shape = 1 / theta)
  hazard <- function() -log((1 + rexp(1e5) / frailty) ^ (-1 / theta))
  expect_lt(abs(.copula_rho(theta, "clayton") - cor(hazard(), hazard())), 0.02)
  # The expansion near independence joins the closed form
  expect_equal(.copula_rho(0.999e-3, "clayton") / 0.999e-3,
               .copula_rho(1.001e-3, "clayton") / 1.001e-3, tolerance = 1e-5)
})

test_that("the end of the follow-up period is a grid point", {
  grid <- .logrank_grid(0.5, 0.7, 0.3, t_accrual = 1, t_followup = 6)
  expect_length(grid$t, 201)
  expect_true(any(abs(grid$t - 6) < 1e-12))
  expect_equal(range(grid$t), c(0, 7))
  expect_equal(grid$G, pmin(1, 7 - grid$t))
  expect_equal(grid$S[201, ], c(0.3 ^ 0.7, 0.3))
  # Each period keeps at least one interval, however short it is
  short <- .logrank_grid(0.5, 0.7, 0.3, t_accrual = 1e-9, t_followup = 1)
  expect_equal(short$t[200], 1)
  short <- .logrank_grid(0.5, 0.7, 0.3, t_accrual = 1, t_followup = 1e-9)
  expect_equal(short$t[2], 1e-9)
})

test_that("the correlation of identical endpoints approaches one", {
  hr <- c(0.7, 0.7)
  surv <- c(0.4, 0.4)
  theta <- rep(theta2Survival(0.999, "frank"), 2)
  moments <- .survival_moments(0.5, hr, surv, 2, 3, theta, "frank")
  expect_gt(moments$gamma, 0.99)
  expect_lte(moments$gamma, 1)
  expect_equal(moments$delta[1], moments$delta[2])
})
