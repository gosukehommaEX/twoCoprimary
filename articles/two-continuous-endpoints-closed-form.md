# Closed-Form Sample Size for Two Continuous Co-Primary Endpoints

## Overview

The sample size for two co-primary continuous endpoints is usually found
by a search, because the co-primary power is a bivariate normal
probability that cannot be inverted for the sample size. This vignette
describes two alternatives to the search that
[`ss2Continuous()`](https://gosukehommaex.github.io/twoCoprimary/reference/ss2Continuous.md)
offers when the variances are known:

- a **noniterative closed-form formula** (Homma, in press), selected by
  `method = "closed-form"`
- the **Newton-Raphson algorithm** of Sugimoto et al. (2012), selected
  by `method = "newton"`

It also describes two functions that tell how much the correlation
between the endpoints can reduce the sample size of a design,
[`rmax2Continuous()`](https://gosukehommaex.github.io/twoCoprimary/reference/rmax2Continuous.md)
and
[`kappastar2Continuous()`](https://gosukehommaex.github.io/twoCoprimary/reference/kappastar2Continuous.md)
(Homma, in press).

The model, the hypotheses and the default method are described in
[`vignette("two-continuous-endpoints")`](https://gosukehommaex.github.io/twoCoprimary/articles/two-continuous-endpoints.md).

``` r

library(twoCoprimary)
library(knitr)
```

## Methodology

### One Equation in One Unknown

Let $`\delta_{k}^{\ast} = \delta_{k} / \sigma_{k}`$ be the standardized
effect size of endpoint $`k`$ ($`k = 1, 2`$), and let
$`\delta_{w}^{\ast}`$ and $`\delta_{s}^{\ast}`$ be the smaller and the
larger of the two, the effect sizes of the weaker and the stronger
endpoint. Two quantities describe the design:

- $`\kappa = \delta_{s}^{\ast} / \delta_{w}^{\ast} \geq 1`$, the ratio
  of the standardized effect sizes
- $`\lambda = \delta_{w}^{\ast} \sqrt{r n_{2} / (1 + r)}`$, the
  non-centrality parameter of the weaker endpoint

The non-centrality parameter of the stronger endpoint is
$`\kappa \lambda`$, so the co-primary power equals the target
$`1 - \beta`$ when

``` math
\Phi_{2}(\lambda - z_{1-\alpha}, \kappa \lambda - z_{1-\alpha} \mid \rho) = 1 - \beta.
```

The solution depends only on $`\alpha`$, $`\beta`$, $`\kappa`$ and
$`\rho`$. Once $`\lambda`$ is known, the sample size follows from

``` math
n_{2} = \left\lceil \left(1 + \frac{1}{r}\right) \frac{\lambda^{2}}{(\delta_{w}^{\ast})^{2}} \right\rceil, \qquad n_{1} = \lceil r n_{2} \rceil.
```

The methods differ in how they find $`\lambda`$.

### Closed-Form Formula

The closed-form formula gives $`\lambda`$ in two steps.

**Step 1: starting value.** The target power is split into the marginal
powers $`(1 - \beta)^{\theta}`$ of the weaker endpoint and
$`(1 - \beta)^{1 - \theta}`$ of the stronger endpoint, with

``` math
\theta = \frac{1}{2} + \frac{(\kappa - 1)(u_{p} + z_{1-\alpha}) \phi(u_{p})}{(1 + \kappa) |2 \log p| p}, \qquad p = \sqrt{1 - \beta}, \qquad u_{p} = \Phi^{-1}(p),
```

limited to the interval $`[0, 1]`$. The starting value is
$`\lambda^{(0)} = z_{1-\alpha} + \Phi^{-1}\{(1 - \beta)^{\theta}\}`$.

**Step 2: correction.** The bivariate normal distribution function is
replaced by

``` math
P(\lambda) = \Phi(u_{w}) \Phi(u_{s}) + \frac{\rho}{2} \sum_{i=1}^{5} w_{i} \phi_{2}(u_{w}, u_{s}; t_{i}), \qquad u_{w} = \lambda - z_{1-\alpha}, \qquad u_{s} = \kappa \lambda - z_{1-\alpha},
```

where $`\phi_{2}(\cdot, \cdot; t)`$ is the bivariate normal density with
correlation $`t`$. The sum is the 5-point Gauss-Legendre rule, with
nodes $`t_{i}`$ on the interval from 0 to $`\rho`$ and weights
$`w_{i}`$, applied to Plackett’s identity. Solving the second-order
Taylor expansion of $`P(\lambda) = 1 - \beta`$ around $`\lambda^{(0)}`$
gives

``` math
\lambda = \lambda^{(0)} - \frac{2 C_{0}}{P' + \sqrt{(P')^{2} - 2 P'' C_{0}}}, \qquad C_{0} = P(\lambda^{(0)}) - (1 - \beta),
```

where $`P'`$ and $`P''`$ are the first two derivatives of $`P`$ at
$`\lambda^{(0)}`$. Every term is explicit, so the formula needs only
univariate normal and elementary functions, without iteration and
without a routine for the bivariate normal distribution.

### Newton-Raphson Algorithm

Sugimoto et al. (2012) write the same solution as
$`\lambda = C + z_{1-\alpha}`$, so that the formula for a single
endpoint carries over with $`C`$ in place of $`z_{1-\beta}`$. They
tabulate $`C`$ and give a Newton-Raphson algorithm for it. The iteration
stops when the power is at least the target and exceeds it by less than
$`10^{-5}`$.

### Comparison of the Methods

| `method` | How $`\lambda`$ or $`n_{2}`$ is found | Variance | Result |
|----|----|----|----|
| `"search"` (default) | Power evaluated at successive candidates of $`n_{2}`$ | Known or unknown | Smallest $`n_{2}`$ that attains the target power |
| `"closed-form"` | Explicit formula | Known | Approximation, target power of at least 0.5 |
| `"newton"` | Newton-Raphson iteration | Known | Attains the target power |

## Example: EXPEDITION 1

### Design Assumptions

EXPEDITION 1 was a Phase III trial of solanezumab in mild-to-moderate
Alzheimer’s disease (Doody et al., 2014). Its co-primary endpoints were
the changes from baseline in a cognitive scale (ADAS-Cog11) and in a
functional scale (ADCS-ADL). The design assumed mean differences of 1.8
and 3.1 with standard deviations of 9 and 12, a one-sided significance
level of 0.025, equal allocation, and an overall power of 0.87, which is
the product of the two marginal powers and therefore corresponds to a
correlation of zero.

``` r

result <- ss2Continuous(
  delta1 = 1.8,      # Mean difference in ADAS-Cog11
  delta2 = 3.1,      # Mean difference in ADCS-ADL
  sd1 = 9,           # Standard deviation in ADAS-Cog11
  sd2 = 12,          # Standard deviation in ADCS-ADL
  rho = 0,           # Correlation between endpoints
  r = 1,             # Balanced allocation
  alpha = 0.025,     # One-sided significance level
  beta = 0.13,       # Type II error (87% power)
  known_var = TRUE,
  method = "closed-form"
)

print(result)
#> 
#> Sample size calculation for two continuous co-primary endpoints
#> 
#>              n1 = 500
#>              n2 = 500
#>               N = 1000
#>           delta = 1.8, 3.1
#>              sd = 9, 12
#>             rho = 0
#>      allocation = 1
#>           alpha = 0.025
#>            beta = 0.13
#>       known_var = TRUE
#>          method = closed-form
```

The formula returns 500 patients per group, the sample size of the trial
protocol.

### Three Methods

``` r

correlations <- c(0, 0.3, 0.5, 0.8)
methods <- c("search", "closed-form", "newton")

total_N <- sapply(methods, function(method) {
  sapply(correlations, function(rho) {
    ss2Continuous(
      delta1 = 1.8, delta2 = 3.1,
      sd1 = 9, sd2 = 12,
      rho = rho, r = 1,
      alpha = 0.025, beta = 0.13,
      known_var = TRUE,
      method = method
    )$N
  })
})

kable(data.frame(correlations, total_N),
      caption = "Total Sample Size of EXPEDITION 1 by Method",
      col.names = c("Correlation (rho)", "Search", "Closed form", "Newton-Raphson"))
```

| Correlation (rho) | Search | Closed form | Newton-Raphson |
|------------------:|-------:|------------:|---------------:|
|               0.0 |   1000 |        1000 |           1000 |
|               0.3 |    990 |         990 |            990 |
|               0.5 |    980 |         980 |            980 |
|               0.8 |    960 |         960 |            960 |

Total Sample Size of EXPEDITION 1 by Method {.table}

The three methods agree at every correlation. As the correlation
increases from 0 to 0.8, the total sample size decreases from 1000 to
960.

### Power at the Closed-Form Sample Size

The closed form approximates the solution of the power equation, so it
is good practice to evaluate the power at the sample size that it
returns.
[`power2Continuous()`](https://gosukehommaex.github.io/twoCoprimary/reference/power2Continuous.md)
uses the bivariate normal distribution function itself.

``` r

result_rho05 <- ss2Continuous(
  delta1 = 1.8, delta2 = 3.1,
  sd1 = 9, sd2 = 12,
  rho = 0.5, r = 1,
  alpha = 0.025, beta = 0.13,
  known_var = TRUE,
  method = "closed-form"
)

power_rho05 <- power2Continuous(
  n1 = result_rho05$n1, n2 = result_rho05$n2,
  delta1 = 1.8, delta2 = 3.1,
  sd1 = 9, sd2 = 12,
  rho = 0.5,
  alpha = 0.025,
  known_var = TRUE
)

power_rho05$powerCoprimary
#> [1] 0.8702423
```

The `method` argument is also available in the unified interface
[`twoCoprimary2Continuous()`](https://gosukehommaex.github.io/twoCoprimary/reference/twoCoprimary2Continuous.md)
and in
[`design_table()`](https://gosukehommaex.github.io/twoCoprimary/reference/design_table.md):

``` r

design_table(
  param_grid = data.frame(delta1 = 1.8, delta2 = c(2.4, 3.1, 3.6), sd1 = 9, sd2 = 12),
  rho_values = correlations,
  r = 1,
  alpha = 0.025,
  beta = 0.13,
  endpoint_type = "continuous",
  method = "closed-form"
)
#> 
#> Design Comparison Table for Two Co-Primary Endpoints
#> ======================================================
#> 
#>  delta1 delta2 sd1 sd2 rho_0.0 rho_0.3 rho_0.5 rho_0.8
#>     1.8    2.4   9  12    1196    1174    1152    1092
#>     1.8    3.1   9  12    1000     990     980     960
#>     1.8    3.6   9  12     962     960     958     954
```

## How Much Can the Correlation Reduce the Sample Size?

The correlation is often uncertain at the design stage. Before spending
effort on its estimation, it helps to know how much it can matter.

### Maximum Reduction Rate

For nonnegative correlations, the required sample size is largest at
$`\rho = 0`$ and decreases as $`\rho`$ increases. As $`\rho`$ approaches
one, $`\lambda`$ approaches $`z_{1-\alpha} + z_{1-\beta}`$, the value
for the weaker endpoint alone. The maximum reduction rate is therefore

``` math
R_{\max} = 1 - \frac{(z_{1-\alpha} + z_{1-\beta})^{2}}{\lambda(0)^{2}},
```

where $`\lambda(0)`$ solves the power equation at $`\rho = 0`$. It
depends only on $`\alpha`$, $`\beta`$ and $`\kappa`$, and refers to the
sample size before rounding up to an integer.

``` r

kappa <- (3.1 / 12) / (1.8 / 9)
rmax <- rmax2Continuous(kappa = kappa, alpha = 0.025, beta = 0.13)
c(kappa = kappa, rmax = rmax)
#>      kappa       rmax 
#> 1.29166667 0.04618346
```

For EXPEDITION 1, no nonnegative correlation can reduce the sample size
by more than about 4.6%.

The maximum reduction rate is largest when the two standardized effect
sizes are equal, and decreases quickly as they differ:

``` r

kappas <- seq(1, 2, by = 0.02)
powers <- c(0.8, 0.85, 0.9)
rates <- sapply(powers, function(power) {
  sapply(kappas, rmax2Continuous, alpha = 0.025, beta = 1 - power)
})

matplot(kappas, 100 * rates, type = "l", lty = 1:3, lwd = 2, col = "black",
        xlab = "Ratio of the standardized effect sizes (kappa)",
        ylab = "Maximum reduction rate (%)")
legend("topright", legend = paste0("Power = ", powers), lty = 1:3, lwd = 2)
```

![](two-continuous-endpoints-closed-form_files/figure-html/plot_rmax-1.png)

At $`\kappa = 1`$ it is 23.8%, 21.3% and 18.6% for target powers of
0.80, 0.85 and 0.90. These are limits for $`\rho`$ close to one. At a
correlation that is realistic for two endpoints, the reduction is often
much smaller: for equal effect sizes, 80% power and $`\rho = 0.5`$ it is
about 5%.

### Threshold of the Effect Size Ratio

[`kappastar2Continuous()`](https://gosukehommaex.github.io/twoCoprimary/reference/kappastar2Continuous.md)
inverts the relationship. It returns the smallest $`\kappa`$ for which
the maximum reduction rate is at most a tolerance $`\epsilon`$.

``` r

epsilons <- c(0.05, 0.10, 0.15)
thresholds <- sapply(epsilons, function(epsilon) {
  sapply(1 - powers, function(beta) {
    kappastar2Continuous(epsilon = epsilon, alpha = 0.025, beta = beta)
  })
})

kable(data.frame(powers, thresholds),
      caption = "Threshold of the Effect Size Ratio (alpha = 0.025)",
      digits = 2,
      col.names = c("Power", "Tolerance 5%", "Tolerance 10%", "Tolerance 15%"))
```

| Power | Tolerance 5% | Tolerance 10% | Tolerance 15% |
|------:|-------------:|--------------:|--------------:|
|  0.80 |         1.37 |          1.23 |          1.13 |
|  0.85 |         1.31 |          1.18 |          1.09 |
|  0.90 |         1.24 |          1.13 |          1.05 |

Threshold of the Effect Size Ratio (alpha = 0.025) {.table}

When $`\kappa`$ of a design exceeds the threshold, planning the trial
with $`\rho = 0`$ costs at most the fraction $`\epsilon`$ of the sample
size, whatever the true nonnegative correlation is. For EXPEDITION 1:

``` r

kappastar2Continuous(epsilon = 0.05, alpha = 0.025, beta = 0.13)
#> [1] 1.279183
```

The ratio of the design, 1.292, is larger than this threshold, which
agrees with the maximum reduction rate of less than 5% found above. The
sample size at $`\rho = 0`$ is an upper limit only for nonnegative
correlations. A negative correlation requires a larger sample size.

## Accuracy of the Closed-Form Formula

### Comparison with the Search

The following grid is the one of Homma (in press): four combinations of
mean differences and standard deviations, two allocation ratios, four
correlations and three target powers.

``` r

grid <- expand.grid(
  rho = correlations,
  beta = c(0.2, 0.15, 0.1),
  r = c(1, 2),
  design = 1:4
)
effects <- data.frame(
  delta1 = c(0.3, 0.3, 0.7, 0.7),
  delta2 = c(0.3, 0.3, 0.5, 0.5),
  sd1 = 1,
  sd2 = c(1, 1.5, 1, 1.5)
)
grid <- data.frame(effects[grid$design, ], grid[c("rho", "r", "beta")])

sample_size <- function(method) {
  mapply(function(delta1, delta2, sd1, sd2, rho, r, beta) {
    ss2Continuous(delta1, delta2, sd1, sd2, rho, r, alpha = 0.025, beta = beta,
                  known_var = TRUE, method = method)$N
  }, grid$delta1, grid$delta2, grid$sd1, grid$sd2, grid$rho, grid$r, grid$beta)
}
grid$search <- sample_size("search")
grid$closed_form <- sample_size("closed-form")
grid$newton <- sample_size("newton")

differs <- grid[grid$closed_form != grid$search, ]
kable(differs, row.names = FALSE,
      caption = "Designs Where the Closed Form and the Search Differ (Total N)")
```

| delta1 | delta2 | sd1 | sd2 | rho |   r | beta | search | closed_form | newton |
|-------:|-------:|----:|----:|----:|----:|-----:|-------:|------------:|-------:|
|    0.3 |    0.3 |   1 |   1 | 0.5 |   1 |  0.1 |    558 |         556 |    558 |

Designs Where the Closed Form and the Search Differ (Total N) {.table}

The closed form gives the same sample size as the search in 95 of the 96
designs, and the Newton-Raphson algorithm in 96.

``` r

power_differs <- power2Continuous(
  n1 = differs$closed_form / 2, n2 = differs$closed_form / 2,
  delta1 = differs$delta1, delta2 = differs$delta2,
  sd1 = differs$sd1, sd2 = differs$sd2,
  rho = differs$rho,
  alpha = 0.025,
  known_var = TRUE
)$powerCoprimary

print(power_differs, digits = 7)
#> [1] 0.8999989
```

In the remaining design, the sample size before rounding up is almost an
integer, and the small error of the approximation moves it below that
integer. The power misses the target by about $`10^{-6}`$.

### Correlations Close to One

The error of the formula grows as the correlation approaches one,
because the 5-point rule becomes less accurate. The effect sizes in the
following table are very small and the sample sizes large, so that
rounding does not hide the error. The Newton-Raphson algorithm is the
reference, because the search would need thousands of steps.

``` r

high_rhos <- c(0.5, 0.8, 0.9, 0.95, 0.99)
n2_by_method <- sapply(c("newton", "closed-form"), function(method) {
  sapply(high_rhos, function(rho) {
    ss2Continuous(
      delta1 = 0.02, delta2 = 0.02,
      sd1 = 1, sd2 = 1,
      rho = rho, r = 1,
      alpha = 0.025, beta = 0.2,
      known_var = TRUE,
      method = method
    )$n2
  })
})
relative_error <- 100 * (n2_by_method[, 2] / n2_by_method[, 1] - 1)

kable(data.frame(high_rhos, n2_by_method, relative_error),
      caption = "Sample Size per Group for Equal Effect Sizes of 0.02",
      digits = c(2, 0, 0, 3),
      col.names = c("Correlation (rho)", "Newton-Raphson", "Closed form", "Relative error (%)"))
```

| Correlation (rho) | Newton-Raphson | Closed form | Relative error (%) |
|------------------:|---------------:|------------:|-------------------:|
|              0.50 |          48935 |       48935 |              0.000 |
|              0.80 |          45790 |       45791 |              0.002 |
|              0.90 |          43997 |       43996 |             -0.002 |
|              0.95 |          42661 |       42673 |              0.028 |
|              0.99 |          40803 |       41040 |              0.581 |

Sample Size per Group for Equal Effect Sizes of 0.02 {.table}

## Which Method to Use

- **`"search"`** is the default. It works for known and unknown
  variances, and its result is the smallest sample size that attains the
  target power, also when $`r n_{2}`$ is not an integer.
- **`"closed-form"`** suits correlations up to about 0.95, for example
  to write the calculation in a spreadsheet or to check the result of a
  search by a formula that can be followed by hand. Evaluate the power
  at the sample size that it returns.
- **`"newton"`** suits comparisons with the formula and the tables of
  Sugimoto et al. (2012), for example with their design of standardized
  effect sizes 0.55 and 0.50 and a correlation of 0.5:

``` r

sapply(c(0.2, 0.1), function(beta) {
  ss2Continuous(
    delta1 = 0.55, delta2 = 0.50,
    sd1 = 1, sd2 = 1,
    rho = 0.5, r = 1,
    alpha = 0.025, beta = beta,
    known_var = TRUE,
    method = "newton"
  )$n2
})
#> [1] 72 93
```

The results are the published sample sizes per group of 72 for 80% power
and 93 for 90% power.

The closed form and the Newton-Raphson algorithm derive $`n_{2}`$ with
$`n_{1} = r n_{2}`$. When $`r n_{2}`$ is not an integer, $`n_{1}`$ is
rounded up afterwards, which adds power, and the search can then return
a slightly smaller sample size.

## References

Doody, R. S., Thomas, R. G., Farlow, M., et al. (2014). Phase 3 trials
of solanezumab for mild-to-moderate Alzheimer’s disease. *New England
Journal of Medicine*, 370(4), 311-321.

Homma, G. A noniterative closed-form sample size formula for clinical
trials with two co-primary continuous endpoints. *Pharmaceutical
Statistics*, in press.

Sugimoto, T., Sozu, T., & Hamasaki, T. (2012). A convenient formula for
sample size calculations in clinical trials with multiple co-primary
continuous endpoints. *Pharmaceutical Statistics*, 11(2), 118-128.
