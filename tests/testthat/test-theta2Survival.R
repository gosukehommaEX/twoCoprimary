# Association parameters of the copulas. The reference values were computed in
# Python, by adaptive quadrature of the double integral of C(u, v) / (u v)
# followed by root finding.

test_that("theta2Survival agrees with an independent computation", {
  rho <- c(0.1, 0.5, 0.9)
  reference <- list(clayton = c(0.10100046, 0.64150366, 2.93656789),
                    gumbel = c(0.90326600, 0.55819961, 0.20034687),
                    frank = c(-0.79533480, -4.72988102, -28.61296917))
  for (copula in names(reference)) {
    got <- vapply(rho, theta2Survival, numeric(1), copula = copula)
    expect_lt(max(abs(got / reference[[copula]] - 1)), 2e-7)
  }
})

test_that("theta2Survival reproduces published association parameters", {
  # Sugimoto et al. (2013), Supplementary Material, Figure 1
  rho <- c(0.3, 0.5, 0.8, 0.95)
  published <- list(clayton = c(-1.1158, -0.4439, 0.5512, 1.5313),
                    gumbel = c(0.7249, 0.5582, 0.3027, 0.1357),
                    frank = c(0.9116, 1.5539, 2.6350, 4.0579))
  scale <- list(clayton = log, gumbel = identity, frank = function(x) log(-x))
  for (copula in names(published)) {
    got <- vapply(rho, theta2Survival, numeric(1), copula = copula)
    # One unit in the last printed digit
    expect_lt(max(abs(round(scale[[copula]](got), 4) - published[[copula]])),
              1.5e-4)
  }
})

test_that("theta2Survival covers weak and strong dependence", {
  expect_identical(theta2Survival(0, "clayton"), 0)
  expect_identical(theta2Survival(0, "gumbel"), 1)
  expect_identical(theta2Survival(0, "frank"), 0)
  rho <- c(1e-6, 1e-4, 0.3, 0.99, 1 - 1e-6)
  for (copula in c("clayton", "gumbel", "frank")) {
    theta <- vapply(rho, theta2Survival, numeric(1), copula = copula)
    distance <- abs(theta - if (copula == "gumbel") 1 else 0)
    expect_true(all(diff(distance) > 0))
    back <- vapply(theta, .copula_rho, numeric(1), copula = copula)
    expect_lt(max(abs(back - rho)), 1e-9)
  }
})

test_that("theta2Survival validates its arguments", {
  expect_error(theta2Survival(c(0.1, 0.2), "clayton"),
               "All parameters must be scalar values", fixed = TRUE)
  expect_error(theta2Survival(0.5, "normal"),
               "copula must be one of: clayton, gumbel, frank", fixed = TRUE)
  expect_error(theta2Survival(-0.1, "clayton"), "rho must be in [0, 1)",
               fixed = TRUE)
  expect_error(theta2Survival(1, "clayton"), "rho must be in [0, 1)",
               fixed = TRUE)
})
