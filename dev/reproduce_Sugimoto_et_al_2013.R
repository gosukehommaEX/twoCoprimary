# Reproduce the published tables of
#   Sugimoto T, Sozu T, Hamasaki T, Evans SR (2013). A logrank test-based method
#   for sizing clinical trials with two co-primary time-to-event endpoints.
#   Biostatistics 14(3), 409-421, with its Supplementary Material, and
#   Corrigendum (2016), Biostatistics 17(3), 603-604.
#
# Table 2 and Tables D.1 to D.3 list the total sample size from formula (3.2)
# for 80% power at the one-sided level of 0.025, Table D.4 the one of a single
# endpoint. The corrigendum replaces the sample sizes of Section 4.2 (the ARDENT
# study). Figure 1 of the Supplementary Material lists the association
# parameters of the three copulas, Table C.1 the moments of the statistics, and
# Section E the output of the authors' program for one design.
#
# The article numbers the control group 1 and the treatment group 2, and its
# hazard ratio is control / treatment. The package does the opposite, so a
# proportion a of the article in group 1 is an allocation ratio r = (1 - a) / a.
#
# Rounding. The article rounds the solution n of formula (3.2) to
# ceiling(ceiling(a n) / a). If r n2 is an integer, ss2Survival() returns the
# same total. Otherwise it searches for the smallest n2 at the allocation that
# the integers n1 and n2 really have, so its total can differ by one or two.
# Tables D.3 and D.4 are therefore compared with both.
#
# Ten cells are not reproduced, each by one participant per group. They are
# registered below as explained. In all of them, the solution of formula (3.2)
# is next to an even integer, and a change of the correlation between the two
# statistics by at most 0.0025 gives the published value. The correlations of
# Table C.1 differ from the ones of the package by up to 0.0016, and three of
# the ten cells have the design of that table: the published correlation gives
# the published sample size there. Any other difference, and a registered cell
# that starts to match, is reported as DIFFERS.
#
# Run with:  source("dev/reproduce_Sugimoto_et_al_2013.R")

library(twoCoprimary)
source("dev/reproduce_helpers.R")

reproduce_begin(
  stem = "reproduce_Sugimoto_et_al_2013",
  article = "Sugimoto, Sozu, Hamasaki and Evans (2013), Biostatistics 14(3), 409-421",
  tables = c("Table 2", "Supplement Tables D.1 to D.4 (sample size)",
             "Corrigendum (Section 4.2)", "Supplement Figure 1 (theta)",
             "Supplement Table C.1 (moments)", "Supplement Section E (example)")
)

COPULAS <- c("clayton", "gumbel", "frank")

# Moments at the nominal allocation. a is the proportion in the control group,
# and psi the inverse hazard ratios, as in the article
moments_of <- function(a, psi, surv, rho, copula, t_accrual = 2, t_followup = 3) {
  theta <- rep(theta2Survival(rho, copula), 2)
  twoCoprimary:::.survival_moments(1 - a, 1 / psi, surv, t_accrual, t_followup,
                                   theta, copula)
}

# Solution of formula (3.2) before rounding
solve_3_2 <- function(moments, alpha = 0.025, beta = 0.2) {
  root_n <- function(b) {
    max((qnorm(1 - b) + qnorm(1 - alpha) * moments$sd_ratio) / moments$delta)
  }
  excess <- function(x) {
    twoCoprimary:::.power2Survival_core(x ^ 2, moments, alpha)$powerCoprimary -
      (1 - beta)
  }
  uniroot(excess, c(root_n(beta) * (1 - 1e-9), root_n(beta / 2)),
          tol = 1e-12)$root ^ 2
}

# Rounding rule of the article. The small number protects an exact integer
# against the last digits of the division
round_total <- function(n, a) {
  ceiling(ceiling(a * n - 1e-9) / a - 1e-9)
}

# Smallest change of the correlation that gives the published total, searched
# in steps of 0.0001
correlation_change <- function(moments, a, published) {
  for (step in seq(0, 0.01, by = 0.0001)) {
    for (sgn in c(-1, 1)) {
      shifted <- moments
      shifted$gamma <- moments$gamma + sgn * step
      if (round_total(solve_3_2(shifted), a) == published) return(step)
    }
  }
  Inf
}

# ---------------------------------------------------------------------------
# Tables 2, D.1 and D.2: equal allocation, periods of 2 and 3 years. One row per
# design: the two control survival probabilities, the two inverse hazard ratios,
# the sample size n_min of the single endpoint, the sample size without
# correlation, and the ones for the correlations 0.3, 0.5 and 0.8 under the
# Clayton, Gumbel and Frank copulas.
# ---------------------------------------------------------------------------
RHOS <- c(0, 0.3, 0.5, 0.8)
as_design_table <- function(x) matrix(x, ncol = 15, byrow = TRUE)

sizes <- list()
sizes[["Table 2"]] <- as_design_table(c(
  0.1, 0.1, 1.2, 1.2, 1174, 1544, 1516, 1488, 1410, 1502, 1462, 1374, 1498, 1452, 1340,
  0.1, 0.1, 1.2, 1.3, 1174, 1220, 1210, 1202, 1184, 1206, 1194, 1178, 1206, 1192, 1176,
  0.1, 0.1, 1.2, 1.5, 1174, 1174, 1174, 1174, 1174, 1174, 1174, 1174, 1174, 1174, 1174,
  0.1, 0.1, 1.5, 1.5,  253,  334,  328,  322,  306,  324,  316,  298,  324,  314,  290,
  0.1, 0.1, 1.5, 1.6,  253,  296,  292,  286,  274,  288,  282,  268,  288,  280,  262,
  0.1, 0.1, 1.5, 1.8,  253,  264,  262,  260,  256,  262,  258,  254,  262,  258,  254,
  0.5, 0.5, 1.2, 1.2, 2392, 3144, 3116, 3092, 3014, 3052, 2972, 2812, 3062, 2978, 2760,
  0.5, 0.5, 1.2, 1.3, 2392, 2490, 2480, 2472, 2446, 2458, 2434, 2402, 2462, 2436, 2398,
  0.5, 0.5, 1.2, 1.5, 2392, 2394, 2394, 2394, 2392, 2394, 2392, 2392, 2394, 2392, 2392,
  0.5, 0.5, 1.5, 1.5,  532,  700,  694,  688,  672,  680,  662,  626,  682,  664,  616,
  0.5, 0.5, 1.5, 1.6,  532,  622,  618,  614,  600,  606,  592,  566,  608,  594,  558,
  0.5, 0.5, 1.5, 1.8,  532,  558,  556,  554,  548,  550,  544,  536,  550,  544,  534
))
sizes[["Table D.1"]] <- as_design_table(c(
  0.5, 0.1, 1.2, 1.2, 2392, 2482, 2470, 2460, 2438, 2456, 2438, 2416, 2456, 2436, 2414,
  0.5, 0.1, 1.2, 1.3, 2392, 2394, 2394, 2394, 2394, 2394, 2394, 2392, 2394, 2394, 2392,
  0.5, 0.1, 1.2, 1.5, 2392, 2392, 2392, 2392, 2392, 2392, 2392, 2392, 2392, 2392, 2392,
  0.5, 0.1, 1.5, 1.5,  532,  550,  548,  546,  542,  544,  542,  536,  544,  540,  536,
  0.5, 0.1, 1.5, 1.6,  532,  536,  536,  534,  534,  534,  534,  532,  534,  534,  532,
  0.5, 0.1, 1.5, 1.8,  532,  532,  532,  532,  532,  532,  532,  532,  532,  532,  532,
  0.1, 0.5, 1.2, 1.2, 2392, 2482, 2470, 2460, 2438, 2456, 2438, 2416, 2456, 2436, 2414,
  0.1, 0.5, 1.2, 1.3, 1194, 1556, 1538, 1524, 1486, 1518, 1486, 1444, 1518, 1484, 1436,
  0.1, 0.5, 1.2, 1.5, 1174, 1204, 1200, 1198, 1190, 1196, 1190, 1182, 1196, 1188, 1182,
  0.1, 0.5, 1.5, 1.5,  532,  550,  548,  546,  542,  544,  542,  536,  544,  540,  536,
  0.1, 0.5, 1.5, 1.6,  407,  446,  442,  440,  432,  438,  432,  424,  438,  432,  424,
  0.1, 0.5, 1.5, 1.8,  275,  348,  344,  340,  334,  340,  332,  324,  340,  332,  322
))
sizes[["Table D.2"]] <- as_design_table(c(
  0.1, 0.1, 1.2, 1.2, 1177, 1544, 1516, 1488, 1412, 1502, 1462, 1374, 1498, 1452, 1340,
  0.1, 0.1, 1.3, 1.3,  581,  762,  748,  734,  698,  742,  722,  678,  740,  716,  660,
  0.1, 0.1, 1.5, 1.5,  256,  334,  328,  322,  306,  324,  316,  298,  324,  314,  290,
  0.1, 0.1, 1.7, 1.7,  157,  204,  200,  196,  186,  198,  192,  182,  198,  192,  176,
  0.1, 0.1,   2,   2,   99,  126,  124,  122,  116,  124,  120,  114,  124,  120,  110,
  0.5, 0.5, 1.2, 1.2, 2397, 3144, 3116, 3092, 3014, 3052, 2972, 2812, 3062, 2978, 2760,
  0.5, 0.5, 1.3, 1.3, 1199, 1570, 1556, 1544, 1506, 1524, 1484, 1404, 1530, 1488, 1380,
  0.5, 0.5, 1.5, 1.5,  537,  700,  694,  688,  672,  680,  662,  626,  682,  664,  616,
  0.5, 0.5,   2,   2,  213,  274,  272,  270,  264,  266,  260,  246,  268,  260,  242
))

# The registered cells: computed total less the published one
explained <- read.csv(strip.white = TRUE, text = "
table,     copula,  S1,  S2,  psi1, psi2, rho, difference
Table 2,   clayton, 0.1, 0.1, 1.2,  1.2,  0.8,  2
Table 2,   gumbel,  0.1, 0.1, 1.2,  1.2,  0.8,  2
Table 2,   gumbel,  0.5, 0.5, 1.2,  1.2,  0.5,  2
Table 2,   gumbel,  0.5, 0.5, 1.2,  1.3,  0.5,  2
Table D.1, gumbel,  0.1, 0.5, 1.2,  1.3,  0.5,  2
Table D.1, gumbel,  0.1, 0.5, 1.5,  1.8,  0.5,  2
Table D.1, frank,   0.1, 0.5, 1.2,  1.5,  0.8, -2
Table D.2, gumbel,  0.1, 0.1, 1.2,  1.2,  0.8,  2
Table D.2, gumbel,  0.5, 0.5, 1.2,  1.2,  0.5,  2
Table D.2, gumbel,  0.5, 0.5, 1.3,  1.3,  0.5,  2
")
known_difference <- function(table, copula, design, rho) {
  k <- explained$table == table & explained$copula == copula &
    abs(explained$S1 - design[1]) < 1e-9 & abs(explained$S2 - design[2]) < 1e-9 &
    abs(explained$psi1 - design[3]) < 1e-9 &
    abs(explained$psi2 - design[4]) < 1e-9 & abs(explained$rho - rho) < 1e-9
  if (any(k)) explained$difference[k] else NA
}

CHANGE <- "Sugimoto 2013 change of the correlation"
for (name in names(sizes)) {
  tab <- sizes[[name]]
  id <- paste("Sugimoto 2013", name)
  for (i in seq_len(nrow(tab))) {
    design <- tab[i, 1:4]
    label <- sprintf("S = (%.1f, %.1f), 1/HR = (%.1f, %.1f)", design[1],
                     design[2], design[3], design[4])
    for (k in seq_along(COPULAS)) {
      published <- tab[i, c(6, 6 + 3 * (k - 1) + 1:3)]
      for (j in seq_along(RHOS)) {
        cell <- sprintf("%s, %s %.1f", label, COPULAS[k], RHOS[j])
        res <- ss2Survival(hr1 = 1 / design[3], hr2 = 1 / design[4],
                           surv1 = design[1], surv2 = design[2], t_accrual = 2,
                           t_followup = 3, rho1 = RHOS[j], rho2 = RHOS[j],
                           copula = COPULAS[k], r = 1, alpha = 0.025, beta = 0.2)
        known <- known_difference(name, COPULAS[k], design, RHOS[j])
        cmp(id, cell, published[j], res$N, known = known)
        if (!is.na(known)) {
          m <- moments_of(0.5, design[3:4], design[1:2], RHOS[j], COPULAS[k])
          cmp(CHANGE,
              sprintf("%s, (%.1f, %.1f), (%.1f, %.1f), %s %.1f", name,
                      design[1], design[2], design[3], design[4], COPULAS[k],
                      RHOS[j]),
              0, correlation_change(m, 0.5, published[j]), tol = 0.0025,
              quantity = "correlation")
        }
      }
    }
    # Table D.2 takes n_min from Freedman's formula, which the package does not
    # implement. The other two round the larger single-endpoint size up
    if (name != "Table D.2") {
      m <- moments_of(0.5, design[3:4], design[1:2], 0, "clayton")
      n_single <- ((qnorm(0.8) + qnorm(0.975) * m$sd_ratio) / m$delta) ^ 2
      cmp(paste0(id, ", single endpoint"), label, tab[i, 5],
          ceiling(max(n_single)))
    }
  }
  table_report(id, "total sample size, ss2Survival()")
  if (name != "Table D.2") {
    table_report(paste0(id, ", single endpoint"),
                 "total sample size of the more demanding endpoint alone")
  }
}
table_report(CHANGE, "smallest change that gives the published total, explained cells")

# ---------------------------------------------------------------------------
# Table C.1: standardized mean and correlation of the two statistics, both
# endpoints with a control survival of 0.1 and the correlation 0.8. The values
# are the ones of the largest number of intervals.
# ---------------------------------------------------------------------------
c1 <- list(
  list(psi = 1.2, delta = -0.081495, total = c(1410, 1374, 1340),
       gamma = c(0.695933, 0.791495, 0.863879)),
  list(psi = 1.5, delta = -0.173693, total = c(306, 298, 290),
       gamma = c(0.683005, 0.787000, 0.859496))
)
for (d in c1) {
  for (k in seq_along(COPULAS)) {
    m <- moments_of(0.5, rep(d$psi, 2), c(0.1, 0.1), 0.8, COPULAS[k])
    cell <- sprintf("1/HR = %.1f, %s", d$psi, COPULAS[k])
    cmp("Sugimoto 2013 Table C.1, mean", cell, d$delta, -m$delta[1],
        tol = 2e-6, quantity = "standardized mean")
    cmp("Sugimoto 2013 Table C.1, correlation", cell, d$gamma[k], m$gamma,
        tol = 0.002, quantity = "correlation")
    m$gamma <- d$gamma[k]
    cmp("Sugimoto 2013 Table 2, correlation of Table C.1", cell, d$total[k],
        round_total(solve_3_2(m), 0.5))
  }
}
table_report("Sugimoto 2013 Table C.1, mean")
table_report("Sugimoto 2013 Table C.1, correlation")
table_report("Sugimoto 2013 Table 2, correlation of Table C.1",
             "formula (3.2) with the published correlation in place of the computed one")

# ---------------------------------------------------------------------------
# Table D.3: unequal allocation, both control survival probabilities 0.1, the
# correlation 0.8. Columns: proportion in the control group, inverse hazard
# ratio of both endpoints, and the total under the three copulas.
# ---------------------------------------------------------------------------
d3 <- matrix(ncol = 5, byrow = TRUE, c(
  0.25, 1.2, 1904, 1860, 1808,
  0.25, 1.3,  944,  920,  896,
  0.25, 1.5,  416,  404,  396,
  0.25, 1.7,  256,  248,  240,
  0.25,   2,  160,  156,  152,
   0.4, 1.2, 1478, 1440, 1403,
   0.4, 1.3,  733,  713,  693,
   0.4, 1.5,  323,  313,  305,
   0.4, 1.7,  198,  190,  185,
   0.4,   2,  123,  120,  118,
   0.6, 1.2, 1462, 1424, 1387,
   0.6, 1.3,  720,  702,  684,
   0.6, 1.5,  315,  307,  299,
   0.6, 1.7,  192,  187,  182,
   0.6,   2,  120,  117,  114,
  0.75, 1.2, 1854, 1806, 1758,
  0.75, 1.3,  911,  886,  862,
  0.75, 1.5,  395,  384,  374,
  0.75, 1.7,  240,  232,  227,
  0.75,   2,  148,  144,  140
))
for (i in seq_len(nrow(d3))) {
  a <- d3[i, 1]
  r <- (1 - a) / a
  for (k in seq_along(COPULAS)) {
    cell <- sprintf("control %.2f, 1/HR = %.1f, %s", a, d3[i, 2], COPULAS[k])
    m <- moments_of(a, rep(d3[i, 2], 2), c(0.1, 0.1), 0.8, COPULAS[k])
    cmp("Sugimoto 2013 Table D.3", cell, d3[i, 2 + k],
        round_total(solve_3_2(m), a))
    res <- ss2Survival(hr1 = 1 / d3[i, 2], hr2 = 1 / d3[i, 2], surv1 = 0.1,
                       surv2 = 0.1, t_accrual = 2, t_followup = 3, rho1 = 0.8,
                       rho2 = 0.8, copula = COPULAS[k], r = r, alpha = 0.025,
                       beta = 0.2)
    cmp("Sugimoto 2013 Table D.3, integer search", cell, d3[i, 2 + k], res$N,
        tol = if (abs(r - 3) < 1e-9) 0 else 2)
  }
}
table_report("Sugimoto 2013 Table D.3", "formula (3.2), rounded as in the article")
table_report("Sugimoto 2013 Table D.3, integer search", "ss2Survival()")

# ---------------------------------------------------------------------------
# Table D.4: one endpoint. Columns: proportion in the control group, inverse
# hazard ratio, and the total for a control survival of 0.5 and 0.1. This table
# rounds the total down after the control group has been rounded up, so the size
# of the control group is compared, and the total that follows from it.
# ---------------------------------------------------------------------------
d4 <- matrix(ncol = 4, byrow = TRUE, c(
  0.25, 1.2, 3164, 1580,
  0.25, 1.3, 1572,  780,
  0.25, 1.5,  696,  344,
  0.25, 1.7,  428,  208,
  0.25,   2,  268,  128,
   0.4, 1.2, 2485, 1227,
   0.4, 1.3, 1237,  607,
   0.4, 1.5,  550,  265,
   0.4, 1.7,  340,  162,
   0.4,   2,  212,  100,
   0.5, 1.2, 2392, 1174,
   0.5, 1.3, 1194,  580,
   0.5, 1.5,  532,  254,
   0.5, 1.7,  328,  154,
   0.5,   2,  208,   96,
   0.6, 1.2, 2500, 1218,
   0.6, 1.3, 1250,  600,
   0.6, 1.5,  558,  261,
   0.6, 1.7,  345,  158,
   0.6,   2,  220,   98,
  0.75, 1.2, 3212, 1548,
  0.75, 1.3, 1608,  760,
  0.75, 1.5,  720,  329,
  0.75, 1.7,  448,  200,
  0.75,   2,  285,  124
))
for (i in seq_len(nrow(d4))) {
  a <- d4[i, 1]
  r <- (1 - a) / a
  for (j in 1:2) {
    surv <- c(0.5, 0.1)[j]
    cell <- sprintf("control %.2f, 1/HR = %.1f, S = %.1f", a, d4[i, 2], surv)
    published <- ceiling(a * d4[i, 2 + j] - 1e-9)
    m <- twoCoprimary:::.logrank_marginal(1 - a, 1 / d4[i, 2], surv, 2, 3)
    n <- ((qnorm(0.8) + qnorm(0.975) * m$sd_ratio) / m$delta) ^ 2
    cmp("Sugimoto 2013 Table D.4", cell, published, ceiling(a * n - 1e-9))
    res <- ss1Survival(hr = 1 / d4[i, 2], surv = surv, t_accrual = 2,
                       t_followup = 3, r = r, alpha = 0.025, beta = 0.2)
    cmp("Sugimoto 2013 Table D.4, integer search", cell,
        ceiling(published / a - 1e-9), res$N,
        tol = if (any(abs(r - c(1, 3)) < 1e-9)) 0 else 2)
  }
}
table_report("Sugimoto 2013 Table D.4", "size of the control group, formula")
table_report("Sugimoto 2013 Table D.4, integer search",
             "total sample size rounded up, ss1Survival()")

# ---------------------------------------------------------------------------
# Corrigendum: the ARDENT study, 96 weeks without an accrual period, 90% power
# at the one-sided level of 0.0125. The text gives the inverse hazard ratios as
# 1.77 and 1.39. All twelve sample sizes are reproduced with the hazard ratios
# 0.56 and 0.72, and not with 1 / 1.77 and 1 / 1.39.
# ---------------------------------------------------------------------------
corrigendum <- rbind(clayton = c(1220, 1218, 1216, 1210),
                     gumbel = c(1220, 1210, 1202, 1188),
                     frank = c(1220, 1212, 1204, 1188))
for (cp in COPULAS) {
  for (j in seq_along(RHOS)) {
    cmp("Sugimoto 2016 corrigendum", sprintf("%s, rho = %.1f", cp, RHOS[j]),
        corrigendum[cp, j],
        ss2Survival(hr1 = 0.56, hr2 = 0.72, surv1 = 0.75, surv2 = 0.55,
                    t_accrual = 0, t_followup = 96, rho1 = RHOS[j],
                    rho2 = RHOS[j], copula = cp, r = 1, alpha = 0.0125,
                    beta = 0.1)$N)
  }
}
table_report("Sugimoto 2016 corrigendum", "total sample size of the ARDENT study")

# ---------------------------------------------------------------------------
# Supplement Figure 1: association parameters, as log(theta) for the Clayton
# copula, theta for the Gumbel copula and log(-theta) for the Frank copula. One
# unit in the last printed digit is allowed.
# ---------------------------------------------------------------------------
THETA_RHOS <- c(0.3, 0.5, 0.8, 0.95)
theta_published <- rbind(clayton = c(-1.1158, -0.4439, 0.5512, 1.5313),
                         gumbel = c(0.7249, 0.5582, 0.3027, 0.1357),
                         frank = c(0.9116, 1.5539, 2.6350, 4.0579))
for (cp in COPULAS) {
  for (j in seq_along(THETA_RHOS)) {
    theta <- theta2Survival(THETA_RHOS[j], cp)
    value <- switch(cp, clayton = log(theta), gumbel = theta, frank = log(-theta))
    cmp("Sugimoto 2013 Figure 1 of the supplement",
        sprintf("%s, rho = %.2f", cp, THETA_RHOS[j]), theta_published[cp, j],
        round(value, 4), tol = 1e-4, quantity = "association parameter")
  }
}
table_report("Sugimoto 2013 Figure 1 of the supplement", "theta2Survival()")

# ---------------------------------------------------------------------------
# Supplement Section E: output of the authors' program for the hazard ratios
# 1 / 1.5 and 1 / 1.3, which its input lines show. The sentence above them
# states 1 / 1.2 and 1 / 1.3.
# ---------------------------------------------------------------------------
m <- moments_of(0.5, c(1.5, 1.3), c(0.6, 0.3), 0.8, "clayton")
cmp("Sugimoto 2013 Section E", "total before rounding", 945.6165,
    round(solve_3_2(m), 4), tol = 0.005)
cmp("Sugimoto 2013 Section E", "total", 946,
    ss2Survival(1 / 1.5, 1 / 1.3, 0.6, 0.3, 2, 3, 0.8, 0.8, "clayton", 1, 0.025,
                0.2)$N)
cmp("Sugimoto 2013 Section E", "first endpoint alone", 682,
    ss1Survival(1 / 1.5, 0.6, 2, 3, 1, 0.025, 0.2)$N)
cmp("Sugimoto 2013 Section E", "second endpoint alone", 810,
    ss1Survival(1 / 1.3, 0.3, 2, 3, 1, 0.025, 0.2)$N)
table_report("Sugimoto 2013 Section E", "worked example of the R program")

reproduce_end()
