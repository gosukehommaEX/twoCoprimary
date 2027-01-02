# design_table() for every endpoint type and both calculation modes. Every cell
# must equal the direct call of the function that the table is documented to
# use, and a correlation outside the bounds of a row must give NA there.

grid_cont <- data.frame(delta1 = c(0.5, 0.6), delta2 = c(0.5, 0.4),
                        sd1 = c(1, 1), sd2 = c(1, 1.2))
grid_bin <- data.frame(p11 = c(0.80, 0.90), p12 = c(0.70, 0.50),
                       p21 = c(0.30, 0.40), p22 = c(0.20, 0.10))
grid_mcb <- data.frame(delta = 0.5, sd = 1, p1 = 0.6, p2 = 0.4)
grid_mcc <- data.frame(r1 = 1, r2 = 1.25, nu = 0.8, t = 1, mu1 = -50, mu2 = 0,
                       sd = 250)
grid_surv <- data.frame(hr1 = c(0.6, 0.7), hr2 = c(0.7, 0.5), surv1 = 0.3,
                        surv2 = c(0.4, 0.5), t_accrual = 2, t_followup = 3)
sizes <- data.frame(n1 = 24, n2 = 20)

test_that("the continuous table equals the direct calls in both modes", {
  ss <- design_table(grid_cont, rho_values = c(0, 0.5), r = 2, alpha = 0.05,
                     beta = 0.1, endpoint_type = "continuous")
  pw <- design_table(cbind(sizes, grid_cont), rho_values = c(0, 0.5),
                     alpha = 0.05, endpoint_type = "continuous")
  expect_s3_class(ss, "twoCoprimary_table")
  expect_named(ss, c(names(grid_cont), "rho_0.0", "rho_0.5"))
  for (rho in c(0, 0.5)) {
    column <- paste0("rho_", format(rho, nsmall = 1))
    for (i in 1:2) {
      g <- grid_cont[i, ]
      expect_equal(ss[[column]][i], ss2Continuous(
        g$delta1, g$delta2, g$sd1, g$sd2, rho = rho, r = 2, alpha = 0.05,
        beta = 0.1, known_var = TRUE)$N)
      expect_equal(pw[[column]][i], power2Continuous(
        24, 20, g$delta1, g$delta2, g$sd1, g$sd2, rho = rho, alpha = 0.05,
        known_var = TRUE)$powerCoprimary)
    }
  }
})

test_that("the binary table uses the approximate or the exact functions", {
  for (Test in c("AN", "Fisher")) {
    exact <- Test == "Fisher"
    pw_fun <- if (exact) power2BinaryExact else power2BinaryApprox
    ss_fun <- if (exact) ss2BinaryExact else ss2BinaryApprox
    ss <- design_table(grid_bin[1, ], rho_values = 0.3, endpoint_type = "binary",
                       Test = Test)
    pw <- design_table(cbind(sizes, grid_bin[1, ]), rho_values = 0.3,
                       endpoint_type = "binary", Test = Test)
    expect_equal(ss$rho_0.3, ss_fun(0.80, 0.70, 0.30, 0.20, rho1 = 0.3,
                                    rho2 = 0.3, r = 1, alpha = 0.025,
                                    beta = 0.2, Test = Test)$N)
    expect_equal(pw$rho_0.3, pw_fun(24, 20, 0.80, 0.70, 0.30, 0.20, rho1 = 0.3,
                                    rho2 = 0.3, alpha = 0.025,
                                    Test = Test)$powerCoprimary)
  }
})

test_that("the mixed tables equal the direct calls in both modes", {
  ss <- design_table(grid_mcb, rho_values = 0.3, Test = "AS",
                     endpoint_type = "mixed_cont_binary")
  pw <- design_table(cbind(sizes, grid_mcb), rho_values = 0.3, Test = "AS",
                     endpoint_type = "mixed_cont_binary")
  expect_equal(ss$rho_0.3, ss2MixedContinuousBinary(
    0.5, 1, 0.6, 0.4, rho = 0.3, r = 1, alpha = 0.025, beta = 0.2,
    Test = "AS")$N)
  expect_equal(pw$rho_0.3, power2MixedContinuousBinary(
    24, 20, 0.5, 1, 0.6, 0.4, rho = 0.3, alpha = 0.025,
    Test = "AS")$powerCoprimary)

  ss <- design_table(grid_mcc, rho_values = 0.3, r = 2,
                     endpoint_type = "mixed_count_cont")
  pw <- design_table(cbind(n1 = 300, n2 = 250, grid_mcc), rho_values = 0.3,
                     endpoint_type = "mixed_count_cont")
  expect_equal(ss$rho_0.3, ss2MixedCountContinuous(
    1, 1.25, 0.8, 1, -50, 0, 250, r = 2, rho1 = 0.3, rho2 = 0.3,
    alpha = 0.025, beta = 0.2)$N)
  expect_equal(pw$rho_0.3, power2MixedCountContinuous(
    300, 250, 1, 1.25, 0.8, 1, -50, 0, 250, rho1 = 0.3, rho2 = 0.3,
    alpha = 0.025)$powerCoprimary)
})

test_that("the survival table equals the direct calls in both modes", {
  for (copula in c("clayton", "gumbel")) {
    ss <- design_table(grid_surv, rho_values = c(0, 0.5), r = 2, alpha = 0.05,
                       beta = 0.1, endpoint_type = "survival", copula = copula)
    pw <- design_table(cbind(n1 = 240, n2 = 200, grid_surv),
                       rho_values = c(0, 0.5), alpha = 0.05,
                       endpoint_type = "survival", copula = copula)
    for (rho in c(0, 0.5)) {
      column <- paste0("rho_", format(rho, nsmall = 1))
      for (i in 1:2) {
        design <- c(as.list(grid_surv[i, ]), rho1 = rho, rho2 = rho,
                    copula = copula, alpha = 0.05)
        expect_equal(ss[[column]][i],
                     do.call(ss2Survival, c(design, r = 2, beta = 0.1))$N)
        expect_equal(pw[[column]][i],
                     do.call(power2Survival,
                             c(n1 = 240, n2 = 200, design))$powerCoprimary)
      }
    }
  }
})

test_that("the survival table needs a copula", {
  msg <- "copula must be one of: clayton, gumbel, frank for endpoint_type ="
  for (copula in list(NULL, "normal", c("clayton", "frank"))) {
    expect_error(design_table(grid_surv, endpoint_type = "survival",
                              copula = copula), msg, fixed = TRUE)
  }
})

test_that("output_var selects the column of the result", {
  tab <- design_table(grid_cont, rho_values = 0.3, r = 2, output_var = "n1")
  direct <- ss2Continuous(0.5, 0.5, 1, 1, rho = 0.3, r = 2, alpha = 0.025,
                          beta = 0.2, known_var = TRUE)
  expect_equal(tab$rho_0.3[1], direct$n1)
  expect_false(isTRUE(all.equal(direct$n1, direct$N)))
})

test_that("a correlation outside the bounds of a row gives NA in that row", {
  # Upper bounds sqrt(p (1 - q) / (q (1 - p))) for p < q: 0.764 in both groups
  # in the first row, and 1 / 3 and 0.408 in the second row, so that 0.4 is
  # outside the bounds of one group only
  expect_silent(
    tab <- design_table(grid_bin, rho_values = c(0.3, 0.4),
                        endpoint_type = "binary"))
  expect_false(anyNA(tab$rho_0.3))
  expect_identical(is.na(tab$rho_0.4), c(FALSE, TRUE))

  # The biserial correlation of a count and a normal outcome cannot reach one
  expect_silent(
    tab <- design_table(grid_mcc, rho_values = 0.99,
                        endpoint_type = "mixed_count_cont"))
  expect_true(is.na(tab$rho_0.99))
})

test_that("a correlation outside [0, 1) gives NA for survival endpoints", {
  tab <- design_table(grid_surv, rho_values = c(-0.1, 0.5, 1),
                      endpoint_type = "survival", copula = "frank")
  expect_identical(vapply(tab[7:9], anyNA, logical(1), USE.NAMES = FALSE),
                   c(TRUE, FALSE, TRUE))
})

test_that("a row that cannot be calculated gives NA and a warning", {
  grid <- grid_cont
  grid$sd1[2] <- -1
  expect_warning(tab <- design_table(grid, rho_values = 0.3),
                 "Calculation failed for row 2 at rho = 0.3: sd1 and sd2 must",
                 fixed = TRUE)
  expect_identical(is.na(tab$rho_0.3), c(FALSE, TRUE))
})

test_that("param_grid is validated for every endpoint type", {
  expect_error(design_table(as.list(grid_cont)),
               "param_grid must be a data.frame", fixed = TRUE)
  grids <- list(continuous = grid_cont, binary = grid_bin,
                mixed_cont_binary = grid_mcb, mixed_count_cont = grid_mcc,
                survival = grid_surv)
  for (type in names(grids)) {
    grid <- grids[[type]]
    last <- names(grid)[ncol(grid)]
    msg <- paste0("param_grid is missing required columns: ", last)
    # Only the survival endpoints use the copula
    expect_error(design_table(grid[-ncol(grid)], endpoint_type = type,
                              copula = "clayton"), msg, fixed = TRUE)
    expect_error(design_table(cbind(sizes, grid[1, -ncol(grid)]),
                              endpoint_type = type, copula = "clayton"), msg,
                 fixed = TRUE)
  }
})

test_that("the table is printed below its heading and returned invisibly", {
  tab <- design_table(grid_cont, rho_values = 0.3)
  shown <- capture.output(returned <- withVisible(print(tab)))
  expect_false(returned$visible)
  expect_identical(returned$value, tab)
  expect_match(shown[2], "Design Comparison Table for Two Co-Primary Endpoints",
               fixed = TRUE)
  expect_match(shown[5], "delta1 +delta2 +sd1 +sd2 +rho_0.3")
  expect_match(shown[6], paste0(" ", tab$rho_0.3[1], "$"))
})
