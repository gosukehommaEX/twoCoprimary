# Reproduce the tables of
#   Homma G. A noniterative closed-form sample size formula for clinical trials
#   with two co-primary continuous endpoints. Pharmaceutical Statistics, in
#   press.
#
# Table 2 gives the total sample size of the sequential search and of the
# closed-form formula, and the power at the closed-form sample size, for 32
# designs at three target powers. Table 3 gives the threshold of the effect size
# ratio, and Table 4 the sample sizes of the EXPEDITION 1 trial. The maximum
# reduction rates quoted in the text are included.
#
# Everything is compared at the printed precision, so the tolerance is zero. At
# one design of Table 2 the closed form gives 556 and the search 558, and both
# values are expected here.
#
# Run with:  source("dev/reproduce_Homma_closed_form.R")

library(twoCoprimary)
source("dev/reproduce_helpers.R")

reproduce_begin(
  stem = "reproduce_Homma_closed_form",
  article = "Homma (in press), Pharm Stat, closed-form sample size formula",
  tables = c("Table 2 (total sample size and power)",
             "Table 3 (threshold of the effect size ratio)",
             "Table 4 (EXPEDITION 1)", "text (maximum reduction rate)")
)

ALPHA <- 0.025

# ---------------------------------------------------------------------------
# Table 2. Columns: mean differences, standard deviations, allocation ratio,
# correlation, then N by the search, N by the closed form and the power at the
# latter, for target powers of 0.80, 0.85 and 0.90.
# ---------------------------------------------------------------------------
table2 <- as.data.frame(matrix(c(
   0.3,  0.3,  1.0,  1.0,    1,  0.0,  460,  460, 0.8022,  508,  508, 0.8507,  574,  574, 0.9003,
   0.3,  0.3,  1.0,  1.0,    1,  0.3,  448,  448, 0.8016,  498,  498, 0.8506,  566,  566, 0.9003,
   0.3,  0.3,  1.0,  1.0,    1,  0.5,  436,  436, 0.8011,  488,  488, 0.8512,  558,  556, 0.9000,
   0.3,  0.3,  1.0,  1.0,    1,  0.8,  408,  408, 0.8010,  460,  460, 0.8505,  530,  530, 0.9000,
   0.3,  0.3,  1.0,  1.0,    2,  0.0,  516,  516, 0.8007,  573,  573, 0.8519,  648,  648, 0.9016,
   0.3,  0.3,  1.0,  1.0,    2,  0.3,  504,  504, 0.8016,  561,  561, 0.8512,  639,  639, 0.9015,
   0.3,  0.3,  1.0,  1.0,    2,  0.5,  492,  492, 0.8026,  549,  549, 0.8512,  627,  627, 0.9008,
   0.3,  0.3,  1.0,  1.0,    2,  0.8,  459,  459, 0.8010,  519,  519, 0.8516,  597,  597, 0.9004,
   0.3,  0.3,  1.0,  1.5,    1,  0.0,  804,  804, 0.8005,  910,  910, 0.8503, 1058, 1058, 0.9004,
   0.3,  0.3,  1.0,  1.5,    1,  0.3,  798,  798, 0.8004,  906,  906, 0.8501, 1056, 1056, 0.9003,
   0.3,  0.3,  1.0,  1.5,    1,  0.5,  794,  794, 0.8009,  904,  904, 0.8506, 1054, 1054, 0.9002,
   0.3,  0.3,  1.0,  1.5,    1,  0.8,  786,  786, 0.8002,  900,  900, 0.8507, 1052, 1052, 0.9003,
   0.3,  0.3,  1.0,  1.5,    2,  0.0,  906,  906, 0.8012, 1026, 1026, 0.8511, 1191, 1191, 0.9005,
   0.3,  0.3,  1.0,  1.5,    2,  0.3,  897,  897, 0.8000, 1020, 1020, 0.8503, 1188, 1188, 0.9003,
   0.3,  0.3,  1.0,  1.5,    2,  0.5,  894,  894, 0.8013, 1017, 1017, 0.8506, 1185, 1185, 0.9000,
   0.3,  0.3,  1.0,  1.5,    2,  0.8,  885,  885, 0.8006, 1011, 1011, 0.8502, 1185, 1185, 0.9007,
   0.7,  0.5,  1.0,  1.0,    1,  0.0,  132,  132, 0.8031,  148,  148, 0.8510,  172,  172, 0.9025,
   0.7,  0.5,  1.0,  1.0,    1,  0.3,  130,  130, 0.8013,  148,  148, 0.8536,  170,  170, 0.9000,
   0.7,  0.5,  1.0,  1.0,    1,  0.5,  130,  130, 0.8057,  146,  146, 0.8511,  170,  170, 0.9012,
   0.7,  0.5,  1.0,  1.0,    1,  0.8,  128,  128, 0.8062,  144,  144, 0.8502,  170,  170, 0.9029,
   0.7,  0.5,  1.0,  1.0,    2,  0.0,  150,  150, 0.8076,  168,  168, 0.8544,  192,  192, 0.9002,
   0.7,  0.5,  1.0,  1.0,    2,  0.3,  147,  147, 0.8035,  165,  165, 0.8502,  192,  192, 0.9012,
   0.7,  0.5,  1.0,  1.0,    2,  0.5,  147,  147, 0.8078,  165,  165, 0.8527,  192,  192, 0.9023,
   0.7,  0.5,  1.0,  1.0,    2,  0.8,  144,  144, 0.8062,  162,  162, 0.8502,  192,  192, 0.9040,
   0.7,  0.5,  1.0,  1.5,    1,  0.0,  284,  284, 0.8020,  324,  324, 0.8508,  380,  380, 0.9013,
   0.7,  0.5,  1.0,  1.5,    1,  0.3,  284,  284, 0.8020,  324,  324, 0.8508,  380,  380, 0.9013,
   0.7,  0.5,  1.0,  1.5,    1,  0.5,  284,  284, 0.8020,  324,  324, 0.8508,  380,  380, 0.9013,
   0.7,  0.5,  1.0,  1.5,    1,  0.8,  284,  284, 0.8020,  324,  324, 0.8508,  380,  380, 0.9013,
   0.7,  0.5,  1.0,  1.5,    2,  0.0,  318,  318, 0.8001,  366,  366, 0.8523,  426,  426, 0.9003,
   0.7,  0.5,  1.0,  1.5,    2,  0.3,  318,  318, 0.8001,  366,  366, 0.8523,  426,  426, 0.9003,
   0.7,  0.5,  1.0,  1.5,    2,  0.5,  318,  318, 0.8001,  366,  366, 0.8523,  426,  426, 0.9003,
   0.7,  0.5,  1.0,  1.5,    2,  0.8,  318,  318, 0.8001,  366,  366, 0.8523,  426,  426, 0.9003
), ncol = 15, byrow = TRUE))
names(table2) <- c("delta1", "delta2", "sd1", "sd2", "r", "rho",
                   paste0(c("search_", "closed_", "power_"),
                          rep(c(80, 85, 90), each = 3)))

for (i in seq_len(nrow(table2))) {
  d <- table2[i, ]
  for (target in c(80, 85, 90)) {
    cell <- sprintf("d = (%.1f, %.1f), sd = (%.1f, %.1f), r = %g, rho = %.1f, %d%%",
                    d$delta1, d$delta2, d$sd1, d$sd2, d$r, d$rho, target)
    size <- function(method) {
      ss2Continuous(delta1 = d$delta1, delta2 = d$delta2, sd1 = d$sd1,
                    sd2 = d$sd2, rho = d$rho, r = d$r, alpha = ALPHA,
                    beta = 1 - target / 100, known_var = TRUE, method = method)
    }
    closed <- size("closed-form")
    cmp("Homma Table 2, search", cell, d[[paste0("search_", target)]],
        size("search")$N)
    cmp("Homma Table 2, Newton-Raphson", cell, d[[paste0("search_", target)]],
        size("newton")$N)
    cmp("Homma Table 2, closed form", cell, d[[paste0("closed_", target)]],
        closed$N)
    pw <- power2Continuous(n1 = closed$n1, n2 = closed$n2, delta1 = d$delta1,
                           delta2 = d$delta2, sd1 = d$sd1, sd2 = d$sd2,
                           rho = d$rho, alpha = ALPHA,
                           known_var = TRUE)$powerCoprimary
    cmp("Homma Table 2, power", cell, d[[paste0("power_", target)]],
        round(pw, 4), quantity = "power")
  }
}
table_report("Homma Table 2, search", "total N, method = \"search\"")
table_report("Homma Table 2, Newton-Raphson",
             "total N, method = \"newton\", against the column of the search")
table_report("Homma Table 2, closed form", "total N, method = \"closed-form\"")
table_report("Homma Table 2, power", "power at the closed-form sample size")

# ---------------------------------------------------------------------------
# Table 3: rows are target powers, columns tolerances of 0.05, 0.10 and 0.15
# ---------------------------------------------------------------------------
table3 <- rbind("0.8" = c(1.3693, 1.2299, 1.1321),
                "0.85" = c(1.3050, 1.1779, 1.0890),
                "0.9" = c(1.2394, 1.1259, 1.0467))
EPSILONS <- c(0.05, 0.10, 0.15)
for (p in rownames(table3)) {
  for (j in seq_along(EPSILONS)) {
    got <- kappastar2Continuous(epsilon = EPSILONS[j], alpha = ALPHA,
                                beta = 1 - as.numeric(p))
    cmp("Homma Table 3", sprintf("power %s, tolerance %.2f", p, EPSILONS[j]),
        table3[p, j], round(got, 4), quantity = "ratio")
    # The reduction rate at the threshold must be the tolerance itself
    cmp("Homma Table 3, round trip",
        sprintf("power %s, tolerance %.2f", p, EPSILONS[j]), EPSILONS[j],
        round(rmax2Continuous(got, ALPHA, 1 - as.numeric(p)), 8),
        quantity = "rate")
  }
}
table_report("Homma Table 3", "kappastar2Continuous")
table_report("Homma Table 3, round trip", "rmax2Continuous at the threshold")

# ---------------------------------------------------------------------------
# Table 4: EXPEDITION 1, power 0.87, and the rates quoted in the text
# ---------------------------------------------------------------------------
table4 <- data.frame(rho = c(0, 0.3, 0.5, 0.8), N = c(1000, 990, 980, 960))
for (i in seq_len(nrow(table4))) {
  for (m in c("search", "closed-form", "newton")) {
    got <- ss2Continuous(delta1 = 1.8, delta2 = 3.1, sd1 = 9, sd2 = 12,
                         rho = table4$rho[i], r = 1, alpha = ALPHA, beta = 0.13,
                         known_var = TRUE, method = m)$N
    cmp("Homma Table 4", sprintf("rho = %.1f, %s", table4$rho[i], m),
        table4$N[i], got)
  }
}
table_report("Homma Table 4", "total N of EXPEDITION 1")

rates <- data.frame(
  kappa = c(1, 1, 1, 1.25, (3.1 / 12) / (1.8 / 9), 1.25),
  power = c(0.80, 0.85, 0.90, 0.80, 0.87, 0.87),
  percent = c(23.8, 21.3, 18.6, 9.1, 4.6, 6.0)
)
for (i in seq_len(nrow(rates))) {
  cmp("Homma text", sprintf("kappa = %.3f, power %.2f", rates$kappa[i], rates$power[i]),
      rates$percent[i],
      round(100 * rmax2Continuous(rates$kappa[i], ALPHA, 1 - rates$power[i]), 1),
      quantity = "per cent")
}
table_report("Homma text", "maximum reduction rate in per cent")

reproduce_end()
