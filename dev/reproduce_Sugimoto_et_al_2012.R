# Reproduce the published tables of
#   Sugimoto T, Sozu T, Hamasaki T (2012). A convenient formula for sample size
#   calculations in clinical trials with multiple co-primary continuous
#   endpoints. Pharmaceutical Statistics 11(2), 118-128.
#
# The article writes the sample size per group as n = 2 (C + z_alpha)^2 / d^2,
# where d is the smaller standardized effect size, and obtains the constant C by
# a Newton-Raphson algorithm. ss2Continuous(method = "newton") implements that
# algorithm, and ss2Continuous(method = "closed-form") a noniterative
# approximation of the same constant.
#
# Table I lists the power along a sequential search, Table II the convergence of
# the Newton-Raphson algorithm for the same two designs, and Tables III and IV
# the constant C for 15 effect size ratios and 7 correlations at 80% and 90%
# power. Appendix A.2.1 of the Supporting Information gives one more value of C,
# printed to seven decimals, with its sample size.
#
# The search and the Newton-Raphson algorithm are compared at the printed
# precision, so their tolerance is zero. The closed form is allowed one unit in
# the third decimal for correlations up to 0.8 and two units at 0.95, where its
# 5-point quadrature is less accurate.
#
# Run with:  source("dev/reproduce_Sugimoto_et_al_2012.R")

library(twoCoprimary)
source("dev/reproduce_helpers.R")

reproduce_begin(
  stem = "reproduce_Sugimoto_et_al_2012",
  article = "Sugimoto, Sozu and Hamasaki (2012), Pharm Stat 11(2), 118-128",
  tables = c("Table I (power along the search)",
             "Table II (converged constant and sample size)",
             "Tables III and IV (constant C)",
             "Appendix A.2.1 (constant C and sample size)")
)

ALPHA <- 0.025
Z_ALPHA <- qnorm(1 - ALPHA)

# The constant C of the article, which is the non-centrality parameter of the
# weaker endpoint less z_alpha
constant <- function(kappa, rho, beta, method) {
  f <- if (method == "newton") twoCoprimary:::.lambda_newton else
    twoCoprimary:::.lambda_closed_form
  f(kappa, rho, ALPHA, beta) - Z_ALPHA
}

# ---------------------------------------------------------------------------
# Tables I and II: standardized effect sizes (0.55, 0.50), correlation 0.5
# ---------------------------------------------------------------------------
table1 <- list(
  list(beta = 0.2, n = 63:72, digits = c(rep(3, 9), 4),
       power = c(0.734, 0.742, 0.750, 0.758, 0.765, 0.773, 0.780, 0.787,
                 0.794, 0.8001),
       C = 1.0397, n_unrounded = 71.98),
  list(beta = 0.1, n = 85:93, digits = rep(3, 9),
       power = c(0.871, 0.875, 0.879, 0.883, 0.888, 0.891, 0.895, 0.899,
                 0.902),
       C = 1.4374, n_unrounded = 92.34)
)
for (tb in table1) {
  for (i in seq_along(tb$n)) {
    pw <- power2Continuous(n1 = tb$n[i], n2 = tb$n[i], delta1 = 0.55,
                           delta2 = 0.50, sd1 = 1, sd2 = 1, rho = 0.5,
                           alpha = ALPHA, known_var = TRUE)$powerCoprimary
    cmp("Sugimoto 2012 Table I", sprintf("n = %d, power %.1f", tb$n[i], 1 - tb$beta),
        tb$power[i], round(pw, tb$digits[i]), quantity = "power")
  }
  for (m in c("search", "newton", "closed-form")) {
    res <- ss2Continuous(delta1 = 0.55, delta2 = 0.50, sd1 = 1, sd2 = 1,
                         rho = 0.5, r = 1, alpha = ALPHA, beta = tb$beta,
                         known_var = TRUE, method = m)
    cmp("Sugimoto 2012 Table I",
        sprintf("required n, power %.1f, %s", 1 - tb$beta, m), max(tb$n), res$n2)
  }
  C <- constant(0.55 / 0.50, 0.5, tb$beta, "newton")
  cmp("Sugimoto 2012 Table II", sprintf("constant, power %.1f", 1 - tb$beta),
      tb$C, round(C, 4), quantity = "constant")
  cmp("Sugimoto 2012 Table II", sprintf("n before rounding up, power %.1f", 1 - tb$beta),
      tb$n_unrounded, round(2 * (C + Z_ALPHA) ^ 2 / 0.50 ^ 2, 2))
}
table_report("Sugimoto 2012 Table I",
             "power at every candidate n per group, and the required n")
table_report("Sugimoto 2012 Table II",
             "last iteration of the Newton-Raphson algorithm")

# ---------------------------------------------------------------------------
# Tables III and IV: the constant C. One row per effect size ratio, then the
# constant at each correlation.
# ---------------------------------------------------------------------------
RHOS <- c(0.0, 0.2, 0.3, 0.5, 0.7, 0.8, 0.95)
as_table <- function(x) {
  out <- matrix(x, ncol = length(RHOS) + 1, byrow = TRUE)
  colnames(out) <- c("kappa", RHOS)
  out
}
constants <- list()
constants[["0.2"]] <- as_table(c(
  1.00, 1.250, 1.226, 1.210, 1.168, 1.109, 1.066, 0.961,
  1.02, 1.219, 1.195, 1.179, 1.138, 1.079, 1.038, 0.934,
  1.04, 1.190, 1.166, 1.151, 1.111, 1.053, 1.012, 0.912,
  1.07, 1.150, 1.127, 1.112, 1.073, 1.017, 0.978, 0.887,
  1.10, 1.114, 1.091, 1.077, 1.040, 0.986, 0.950, 0.869,
  1.13, 1.081, 1.060, 1.046, 1.010, 0.960, 0.927, 0.858,
  1.16, 1.051, 1.031, 1.018, 0.984, 0.938, 0.907, 0.850,
  1.20, 1.016, 0.998, 0.986, 0.955, 0.914, 0.887, 0.845,
  1.25, 0.979, 0.962, 0.952, 0.925, 0.890, 0.870, 0.843,
  1.30, 0.948, 0.934, 0.925, 0.902, 0.874, 0.858, 0.842,
  1.40, 0.902, 0.892, 0.886, 0.871, 0.854, 0.847, 0.842,
  1.50, 0.874, 0.868, 0.864, 0.855, 0.846, 0.843, 0.842,
  1.60, 0.857, 0.854, 0.852, 0.847, 0.843, 0.842, 0.842,
  1.80, 0.845, 0.844, 0.843, 0.842, 0.842, 0.842, 0.842,
  2.00, 0.842, 0.842, 0.842, 0.842, 0.842, 0.842, 0.842
))
constants[["0.1"]] <- as_table(c(
  1.00, 1.632, 1.617, 1.607, 1.577, 1.529, 1.493, 1.398,
  1.02, 1.598, 1.583, 1.573, 1.543, 1.496, 1.461, 1.367,
  1.04, 1.566, 1.552, 1.542, 1.513, 1.467, 1.432, 1.343,
  1.07, 1.523, 1.510, 1.500, 1.472, 1.428, 1.396, 1.317,
  1.10, 1.486, 1.473, 1.463, 1.437, 1.397, 1.367, 1.301,
  1.13, 1.453, 1.441, 1.432, 1.408, 1.371, 1.344, 1.291,
  1.16, 1.424, 1.413, 1.405, 1.383, 1.350, 1.327, 1.286,
  1.20, 1.392, 1.382, 1.375, 1.356, 1.328, 1.310, 1.283,
  1.25, 1.360, 1.352, 1.346, 1.331, 1.309, 1.296, 1.282,
  1.30, 1.336, 1.329, 1.325, 1.313, 1.297, 1.289, 1.282,
  1.40, 1.305, 1.302, 1.299, 1.293, 1.286, 1.283, 1.282,
  1.50, 1.291, 1.289, 1.288, 1.285, 1.283, 1.282, 1.282,
  1.60, 1.285, 1.284, 1.284, 1.283, 1.282, 1.282, 1.282,
  1.80, 1.282, 1.282, 1.282, 1.282, 1.282, 1.282, 1.282,
  2.00, 1.282, 1.282, 1.282, 1.282, 1.282, 1.282, 1.282
))

for (b in names(constants)) {
  tab <- constants[[b]]
  beta <- as.numeric(b)
  name <- if (b == "0.2") "Sugimoto 2012 Table III" else "Sugimoto 2012 Table IV"
  for (i in seq_len(nrow(tab))) {
    for (j in seq_along(RHOS)) {
      cell <- sprintf("kappa = %.2f, rho = %.2f", tab[i, 1], RHOS[j])
      cmp(paste0(name, ", Newton-Raphson"), cell, tab[i, j + 1],
          round(constant(tab[i, 1], RHOS[j], beta, "newton"), 3),
          quantity = "constant")
      cmp(paste0(name, ", closed form"), cell, tab[i, j + 1],
          round(constant(tab[i, 1], RHOS[j], beta, "closed-form"), 3),
          tol = if (RHOS[j] <= 0.8) 0.001 else 0.002, quantity = "constant")
    }
  }
  table_report(paste0(name, ", Newton-Raphson"), "constant C, three decimals")
  table_report(paste0(name, ", closed form"), "constant C, three decimals")
}

# ---------------------------------------------------------------------------
# Appendix A.2.1: effect sizes (0.40, 0.35), correlation 0.5, 80% power
# ---------------------------------------------------------------------------
C <- constant(8 / 7, 0.5, 0.2, "newton")
cmp("Sugimoto 2012 Appendix A.2.1", "constant", 0.9988124, round(C, 7),
    quantity = "constant")
cmp("Sugimoto 2012 Appendix A.2.1", "n before rounding up", 142.93,
    round(2 * (C + Z_ALPHA) ^ 2 / 0.35 ^ 2, 2))
cmp("Sugimoto 2012 Appendix A.2.1", "required n", 143,
    ss2Continuous(delta1 = 0.40, delta2 = 0.35, sd1 = 1, sd2 = 1, rho = 0.5,
                  r = 1, alpha = ALPHA, beta = 0.2, known_var = TRUE,
                  method = "newton")$n2)
table_report("Sugimoto 2012 Appendix A.2.1", "worked example of the R function")

reproduce_end()
