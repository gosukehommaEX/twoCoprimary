# The closed-form formula and the Newton-Raphson algorithm of ss2Continuous().
# The reference values of the non-centrality parameter were computed with
# mpmath at 30 digits: the closed form from its definition with numerical
# derivatives, and the exact solution with the bivariate normal distribution
# function evaluated by quadrature.

reference <- data.frame(
  kappa = c(1, 1, 1.5, 1.25, 2.5, 1.1, 1, 3),
  rho = c(0.5, 0.8, 0.3, -0.5, 0.9, 0.95, 0, 0.5),
  alpha = c(0.025, 0.025, 0.025, 0.05, 0.005, 0.025, 0.025, 0.1),
  beta = c(0.1, 0.2, 0.2, 0.3, 0.05, 0.1, 0.2, 0.5),
  closed_form = c(3.536928558989, 3.026239801600, 2.823550319611,
                  2.421172489963, 4.220682930500, 3.259667520874,
                  3.210385475541, 1.282201860586),
  exact = c(3.536953415876, 3.026211808344, 2.823550141870, 2.421183437306,
            4.220682930500, 3.260895393264, 3.210385475541, 1.282201860738)
)

# The sample size of a standard design with one or more arguments replaced
ss_with <- function(...) {
  args <- list(delta1 = 0.3, delta2 = 0.3, sd1 = 1, sd2 = 1, rho = 0.5, r = 1,
               alpha = 0.025, beta = 0.1, known_var = TRUE)
  change <- list(...)
  args[names(change)] <- change
  do.call(ss2Continuous, args)
}

test_that("the closed form agrees with an independent implementation", {
  got <- mapply(twoCoprimary:::.lambda_closed_form, reference$kappa,
                reference$rho, reference$alpha, reference$beta)
  expect_lt(max(abs(got - reference$closed_form)), 1e-11)
})

test_that("the Newton-Raphson solution is just above the exact solution", {
  got <- mapply(twoCoprimary:::.lambda_newton, reference$kappa, reference$rho,
                reference$alpha, reference$beta)
  expect_true(all(got - reference$exact > -1e-10))
  expect_lt(max(got - reference$exact), 1e-6)
})

test_that("the Newton-Raphson iteration stops within 1e-5 of the target power", {
  # At this ratio the initial value exceeds the target power by about 3e-4
  lambda <- twoCoprimary:::.lambda_newton(1.001, 0.5, 0.025, 0.2)
  power <- pbivnorm::pbivnorm(1.001 * lambda - qnorm(0.975),
                              lambda - qnorm(0.975), rho = 0.5)
  expect_gte(power, 0.8)
  expect_lt(power, 0.8 + 1e-5)
})

test_that("method = 'newton' reproduces the example of Sugimoto et al. (2012)", {
  # Supporting Information, Appendix A.2.1: gamma = 8 / 7, rho = 0.5,
  # alpha = 0.025 and a power of 0.8 give C = 0.9988124, and the effect sizes
  # 0.4 and 0.35 give n = 142.93 per group
  lambda <- twoCoprimary:::.lambda_newton(8 / 7, 0.5, 0.025, 0.2)
  expect_equal(round(lambda - qnorm(0.975), 7), 0.9988124, tolerance = 1e-12)
  expect_equal(round(2 * lambda ^ 2 / 0.35 ^ 2, 2), 142.93, tolerance = 1e-12)
  res <- ss_with(delta1 = 0.4, delta2 = 0.35, beta = 0.2, method = "newton")
  expect_equal(c(res$n1, res$n2, res$N), c(143, 143, 286))
})

test_that("the three methods agree on the 96 designs of Homma", {
  # The exact value before rounding up is 278.0009 at delta = (0.3, 0.3),
  # sd = (1, 1), rho = 0.5, r = 1 and 90% power, and the closed form gives
  # 277.9970, so its sample size is one subject per group smaller there. This
  # is the only difference.
  grid <- expand.grid(rho = c(0, 0.3, 0.5, 0.8), beta = c(0.2, 0.15, 0.1),
                      r = 1:2, sd2 = c(1, 1.5), pair = 1:2)
  grid$delta1 <- c(0.3, 0.7)[grid$pair]
  grid$delta2 <- c(0.3, 0.5)[grid$pair]
  N <- vapply(c("search", "closed-form", "newton"), function(method) {
    mapply(function(delta1, delta2, sd2, rho, r, beta) {
      ss_with(delta1 = delta1, delta2 = delta2, sd2 = sd2, rho = rho, r = r,
              beta = beta, method = method)$N
    }, grid$delta1, grid$delta2, grid$sd2, grid$rho, grid$r, grid$beta)
  }, numeric(96))
  expect_equal(N[, "newton"], N[, "search"])
  differs <- which(N[, "closed-form"] != N[, "search"])
  expect_length(differs, 1)
  expect_equal(unname(N[differs, ]), c(558, 556, 558))
  expect_equal(unlist(grid[differs, c("delta1", "delta2", "sd2", "rho", "r",
                                      "beta")], use.names = FALSE),
               c(0.3, 0.3, 1, 0.5, 1, 0.1))
})

test_that("method adds one column and leaves the default result unchanged", {
  columns <- c("delta1", "delta2", "sd1", "sd2", "rho", "r", "alpha", "beta",
               "known_var", "nMC", "n1", "n2", "N")
  default <- ss_with()
  expect_named(default, columns)
  expect_identical(default, ss_with(method = "search"))
  for (method in c("closed-form", "newton")) {
    res <- ss_with(method = method)
    expect_s3_class(res, "twoCoprimary")
    expect_named(res, append(columns, "method", after = 10))
    expect_identical(res$method, method)
    expect_output(print(res), paste("method =", method), fixed = TRUE)
  }
})

test_that("the order and the scale of the endpoints do not matter", {
  for (method in c("closed-form", "newton")) {
    N <- ss_with(delta1 = 0.7, delta2 = 0.5, sd2 = 1.5, r = 2,
                 method = method)$N
    expect_equal(ss_with(delta1 = 0.5, delta2 = 0.7, sd1 = 1.5, sd2 = 1, r = 2,
                         method = method)$N, N)
    expect_equal(ss_with(delta1 = 7, delta2 = 0.05, sd1 = 10, sd2 = 0.15, r = 2,
                         method = method)$N, N)
  }
})

test_that("the group 1 size is rounded up when r n2 is not an integer", {
  for (method in c("closed-form", "newton")) {
    res <- ss_with(r = 1.3, method = method)
    expect_equal(res$n1, ceiling(1.3 * res$n2))
    expect_equal(res$N, res$n1 + res$n2)
  }
})

test_that("extreme designs give valid sample sizes", {
  # At a correlation of almost one and equal effect sizes the solution is
  # z_alpha + z_beta, and at a correlation of almost minus one it is
  # z_alpha + z_(beta / 2)
  expect_equal(twoCoprimary:::.lambda_newton(1, 1 - 1e-10, 0.025, 0.1),
               qnorm(0.975) + qnorm(0.9), tolerance = 1e-5)
  expect_equal(twoCoprimary:::.lambda_newton(1, -1 + 1e-10, 0.025, 0.1),
               qnorm(0.975) + qnorm(0.95), tolerance = 1e-5)
  # With a significance level above one half, one subject per group is enough
  for (method in c("search", "closed-form", "newton")) {
    expect_equal(ss_with(alpha = 0.95, beta = 0.5, method = method)$N, 2)
  }
})

test_that("method is validated", {
  for (method in list("bivariate", NA, c("search", "newton"))) {
    expect_error(ss_with(method = method),
                 "method must be one of: search, closed-form, newton",
                 fixed = TRUE)
  }
  for (method in c("closed-form", "newton")) {
    expect_error(ss_with(known_var = FALSE, method = method),
                 paste0("method = \"", method, "\" needs known_var = TRUE"),
                 fixed = TRUE)
  }
  expect_error(ss_with(beta = 0.51, method = "closed-form"),
               "needs a target power of at least 0.5", fixed = TRUE)
  expect_s3_class(ss_with(beta = 0.5, method = "closed-form"), "twoCoprimary")
  expect_error(twoCoprimary:::.lambda_newton(2, 0.5, 0.025, 0.2, max_iter = 0),
               "did not converge", fixed = TRUE)
  # A target power below the significance level sends the iteration to where
  # the power no longer changes
  expect_error(ss_with(delta2 = 3, rho = 0, alpha = 0.6, beta = 0.5,
                       method = "newton"), "did not converge", fixed = TRUE)
})

test_that("the unified function, the table and the plot pass method on", {
  # 556 with the closed form and 558 otherwise, as above
  N <- c(search = 558, "closed-form" = 556, newton = 558)
  pdf(NULL); on.exit(dev.off())
  for (method in names(N)) {
    unified <- twoCoprimary2Continuous(delta1 = 0.3, delta2 = 0.3, sd1 = 1,
                                       sd2 = 1, rho = 0.5, power = 0.9, r = 1,
                                       alpha = 0.025, method = method)
    expect_identical(unified, ss_with(beta = 1 - 0.9, method = method))
    tab <- design_table(data.frame(delta1 = 0.3, delta2 = 0.3, sd1 = 1, sd2 = 1),
                        rho_values = 0.5, beta = 0.1, method = method)
    expect_equal(tab$rho_0.5, N[[method]])
    out <- plot(unified, type = "sample_size_rho", rho_range = 0.5)
    expect_equal(2 * out$n2, N[[method]])
  }
})
