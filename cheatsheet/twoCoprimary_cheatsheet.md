## Endpoint types at a glance

| Endpoints | `Test` | Sample size | Power | Sample size or power | One endpoint |
|----|----|----|----|----|----|
| [Two continuous](https://gosukehommaex.github.io/twoCoprimary/articles/two-continuous-endpoints.md) | z-test (`known_var = TRUE`) or t-test | [`ss2Continuous()`](https://gosukehommaex.github.io/twoCoprimary/reference/ss2Continuous.md) | [`power2Continuous()`](https://gosukehommaex.github.io/twoCoprimary/reference/power2Continuous.md) | [`twoCoprimary2Continuous()`](https://gosukehommaex.github.io/twoCoprimary/reference/twoCoprimary2Continuous.md) | [`ss1Continuous()`](https://gosukehommaex.github.io/twoCoprimary/reference/ss1Continuous.md) |
| [Two binary, asymptotic](https://gosukehommaex.github.io/twoCoprimary/articles/two-binary-endpoints-approx.md) | `"AN"`, `"ANc"`, `"AS"`, `"ASc"` | [`ss2BinaryApprox()`](https://gosukehommaex.github.io/twoCoprimary/reference/ss2BinaryApprox.md) | [`power2BinaryApprox()`](https://gosukehommaex.github.io/twoCoprimary/reference/power2BinaryApprox.md) | [`twoCoprimary2BinaryApprox()`](https://gosukehommaex.github.io/twoCoprimary/reference/twoCoprimary2BinaryApprox.md) | [`ss1BinaryApprox()`](https://gosukehommaex.github.io/twoCoprimary/reference/ss1BinaryApprox.md) |
| [Two binary, exact](https://gosukehommaex.github.io/twoCoprimary/articles/two-binary-endpoints-exact.md) | `"Chisq"`, `"Fisher"`, `"Fisher-midP"`, `"Z-pool"`, `"Boschloo"` | [`ss2BinaryExact()`](https://gosukehommaex.github.io/twoCoprimary/reference/ss2BinaryExact.md) | [`power2BinaryExact()`](https://gosukehommaex.github.io/twoCoprimary/reference/power2BinaryExact.md) | [`twoCoprimary2BinaryExact()`](https://gosukehommaex.github.io/twoCoprimary/reference/twoCoprimary2BinaryExact.md) |  |
| [Continuous and binary](https://gosukehommaex.github.io/twoCoprimary/articles/mixed-continuous-binary.md) | `"AN"`, `"ANc"`, `"AS"`, `"ASc"`, `"Fisher"` | [`ss2MixedContinuousBinary()`](https://gosukehommaex.github.io/twoCoprimary/reference/ss2MixedContinuousBinary.md) | [`power2MixedContinuousBinary()`](https://gosukehommaex.github.io/twoCoprimary/reference/power2MixedContinuousBinary.md) | [`twoCoprimary2MixedContinuousBinary()`](https://gosukehommaex.github.io/twoCoprimary/reference/twoCoprimary2MixedContinuousBinary.md) | [`ss1Continuous()`](https://gosukehommaex.github.io/twoCoprimary/reference/ss1Continuous.md), [`ss1BinaryApprox()`](https://gosukehommaex.github.io/twoCoprimary/reference/ss1BinaryApprox.md) |
| [Count and continuous](https://gosukehommaex.github.io/twoCoprimary/articles/mixed-count-continuous.md) | Negative binomial rate ratio and z-test | [`ss2MixedCountContinuous()`](https://gosukehommaex.github.io/twoCoprimary/reference/ss2MixedCountContinuous.md) | [`power2MixedCountContinuous()`](https://gosukehommaex.github.io/twoCoprimary/reference/power2MixedCountContinuous.md) | [`twoCoprimary2MixedCountContinuous()`](https://gosukehommaex.github.io/twoCoprimary/reference/twoCoprimary2MixedCountContinuous.md) | [`ss1Count()`](https://gosukehommaex.github.io/twoCoprimary/reference/ss1Count.md), [`ss1Continuous()`](https://gosukehommaex.github.io/twoCoprimary/reference/ss1Continuous.md) |
| [Two survival](https://gosukehommaex.github.io/twoCoprimary/articles/two-survival-endpoints.md) | Logrank test | [`ss2Survival()`](https://gosukehommaex.github.io/twoCoprimary/reference/ss2Survival.md) | [`power2Survival()`](https://gosukehommaex.github.io/twoCoprimary/reference/power2Survival.md) | [`twoCoprimary2Survival()`](https://gosukehommaex.github.io/twoCoprimary/reference/twoCoprimary2Survival.md) | [`ss1Survival()`](https://gosukehommaex.github.io/twoCoprimary/reference/ss1Survival.md) |

`AN` is the normal approximation and `AS` the arcsine transformation;
`c` adds the continuity correction. The functions of the fifth column
give the sample size when `power` and `r` are given, and the power when
`n1` and `n2` are given.

## Two co-primary endpoints must both be significant

\\\text{Reject } \mathrm{H}\_0 = \mathrm{H}\_{01} \cup \mathrm{H}\_{02}
\text{ if } Z_1 \> z\_{1-\alpha} \text{ and } Z_2 \> z\_{1-\alpha}\\

\\1 - \beta = \Phi_2(\omega_1 - z\_{1-\alpha},\\ \omega_2 -
z\_{1-\alpha} \mid \gamma)\\

Each endpoint is tested one-sided at the full level \\\alpha\\, without
an adjustment for multiplicity. \\\omega_1\\ and \\\omega_2\\ are the
means of the test statistics under the assumed effects, and \\\gamma\\
is the correlation between the test statistics. The package calculates
\\\gamma\\ from the correlation \\\rho\\ between the endpoints of a
participant; the two are equal for two continuous endpoints only.

**\\\rho \> 0\\**higher power, smaller sample size

**\\\rho = 0\\**power is the product of the two powers

**\\\rho \< 0\\**lower power, larger sample size

The sample size is the smallest \\n_2\\, with \\n_1 = \lceil r n_2
\rceil\\, that reaches the target power, found by a sequential search.
The correlation matters most when both endpoints have about the same
power; when one endpoint needs far more participants than the other, it
alone fixes the sample size.

## The correlation of each endpoint type

| Endpoints | Argument and meaning | Range |
|----|----|----|
| Two continuous | `rho`: correlation between the outcomes | \\(-1, 1)\\ |
| Two binary | `rho1`, `rho2`: correlation between the responses in groups 1 and 2 | [`corrbound2Binary()`](https://gosukehommaex.github.io/twoCoprimary/reference/corrbound2Binary.md) |
| Continuous, binary | `rho`: biserial correlation, with the latent variable behind the binary endpoint | \\(-1, 1)\\ |
| Count, continuous | `rho1`, `rho2`: correlation between the outcomes in groups 1 and 2 | [`corrbound2MixedCountContinuous()`](https://gosukehommaex.github.io/twoCoprimary/reference/corrbound2MixedCountContinuous.md) |
| Two survival | `rho1`, `rho2`: correlation between the cumulative hazards in groups 1 and 2 | \\\[0, 1)\\ |

``` r
library(twoCoprimary)

# Two binary endpoints with response probabilities of 0.7 and 0.5
corrbound2Binary(p1 = 0.7, p2 = 0.5)
#>    L_bound    U_bound 
#> -0.6546537  0.6546537 

# A count with mean 1.25 and a continuous outcome
corrbound2MixedCountContinuous(lambda = 1.25, nu = 0.8, mu = 0, sd = 250)
#>    L_bound    U_bound 
#> -0.8457747  0.8457747 
```

## Two continuous endpoints

``` r
ss <- ss2Continuous(delta1 = 0.5, delta2 = 0.5, sd1 = 1, sd2 = 1,
                    rho = 0.5, r = 1, alpha = 0.025, beta = 0.2,
                    known_var = TRUE)
ss                                    # prints the whole design
ss$N                                  # total sample size
#> [1] 158

pw <- power2Continuous(n1 = 79, n2 = 79, delta1 = 0.5, delta2 = 0.5,
                       sd1 = 1, sd2 = 1, rho = 0.5, alpha = 0.025)
pw$power1                             # power of endpoint 1 alone
#> [1] 0.8814938
pw$powerCoprimary                     # power of both endpoints together
#> [1] 0.8042224
```

![Step curve of the sample size per group against the correlation
between the endpoints, falling from 83 at a correlation of 0 to 71 at
0.9, with reference lines at the design with a correlation of 0.5 and 79
participants per group.](figures/sample_size_rho.png)

`plot(ss)`: the sample size against the correlation, with the design
marked.

For known variances, `method` selects other algorithms than the search.
`"closed-form"` is a formula without iterations, `"newton"` a
Newton-Raphson algorithm.

``` r
ss2Continuous(delta1 = 0.5, delta2 = 0.4, sd1 = 1, sd2 = 1, rho = 0.5,
              r = 1, alpha = 0.025, beta = 0.2, method = "closed-form")

# Largest reduction of the sample size that the correlation can bring,
# when the larger standardized effect size is 1.5 times the smaller one
rmax2Continuous(kappa = 1.5, alpha = 0.025, beta = 0.2)
#> [1] 0.02259105

# Ratio of the effect sizes from which the reduction is at most 5%
kappastar2Continuous(epsilon = 0.05, alpha = 0.025, beta = 0.2)
#> [1] 1.36926

# Unknown variances: t-tests, with the power by Monte Carlo simulation
set.seed(1)
ss2Continuous(delta1 = 0.5, delta2 = 0.5, sd1 = 1, sd2 = 1, rho = 0.5,
              r = 1, alpha = 0.025, beta = 0.2, known_var = FALSE,
              nMC = 10000)
```

[`rmax2Continuous()`](https://gosukehommaex.github.io/twoCoprimary/reference/rmax2Continuous.md)
and
[`kappastar2Continuous()`](https://gosukehommaex.github.io/twoCoprimary/reference/kappastar2Continuous.md)
are for known variances. See [closed-form sample
size](https://gosukehommaex.github.io/twoCoprimary/articles/two-continuous-endpoints-closed-form.md).
The search is preferable for correlations above 0.95.

## Two binary endpoints

In `p11`, `p12`, `p21` and `p22`, the first digit is the group and the
second the endpoint.

``` r
# Asymptotic tests
ss2BinaryApprox(p11 = 0.7, p12 = 0.6, p21 = 0.4, p22 = 0.3,
                rho1 = 0.5, rho2 = 0.5, r = 1, alpha = 0.025,
                beta = 0.2, Test = "AN")$N
#> [1] 104

# Exact power and sample size
ex <- ss2BinaryExact(p11 = 0.7, p12 = 0.6, p21 = 0.4, p22 = 0.3,
                     rho1 = 0.5, rho2 = 0.5, r = 1, alpha = 0.025,
                     beta = 0.2, Test = "Fisher")
ex$N
#> [1] 118
power2BinaryExact(n1 = 59, n2 = 59, p11 = 0.7, p12 = 0.6, p21 = 0.4,
                  p22 = 0.3, rho1 = 0.5, rho2 = 0.5, alpha = 0.025,
                  Test = "Boschloo")$powerCoprimary
#> [1] 0.8485489
```

|  |  |
|----|----|
| `"Chisq"` | Pearson chi-squared test, one-sided |
| `"Fisher"` | Fisher exact test, conservative |
| `"Fisher-midP"` | Fisher test with the mid p-value, less conservative |
| `"Z-pool"`, `"Boschloo"` | Exact unconditional tests; `n_grid` sets the grid of the nuisance parameter |

The exact functions calculate the power of a test exactly. Whether the
test itself keeps the level \\\alpha\\ is another question: `"Chisq"`
and `"Fisher-midP"` do not guarantee it.
[`rr1Binary()`](https://gosukehommaex.github.io/twoCoprimary/reference/rr1Binary.md)
gives the rejection region of a test and
[`dbibinom()`](https://gosukehommaex.github.io/twoCoprimary/reference/dbibinom.md)
the probabilities of the bivariate binomial distribution.

## Continuous and binary endpoints

``` r
ss2MixedContinuousBinary(delta = 0.5, sd = 1, p1 = 0.6, p2 = 0.4,
                         rho = 0.5, r = 1, alpha = 0.025, beta = 0.2,
                         Test = "AN")$N
#> [1] 210
```

`delta` is the mean difference of the continuous endpoint, `p1` and `p2`
the response probabilities of the binary endpoint. With
`Test = "Fisher"` the power comes from `nMC` simulated trials; set a
seed with `set.seed()`.

## Count and continuous endpoints

``` r
ss2MixedCountContinuous(r1 = 1.0, r2 = 1.25, nu = 0.8, t = 1,
                        mu1 = -50, mu2 = 0, sd = 250, r = 1,
                        rho1 = 0.5, rho2 = 0.5, alpha = 0.025,
                        beta = 0.2)$N
#> [1] 1410
```

The count has a negative binomial distribution with the rates `r1` and
`r2` per unit of time, the follow-up time `t` and the dispersion `nu`
(variance \\\lambda + \lambda^2 / \nu\\). Lower values are better for
both endpoints. The rate ratio `r1 / r2` is not the allocation ratio
`r`.

## Two survival endpoints

``` r
# Control medians of 12 and 24 months, 12 months of accrual and
# 24 months of follow-up after the end of accrual
surv <- ss2Survival(hr1 = 0.7, hr2 = 0.7,
                    surv1 = 0.5 ^ (36 / 12), surv2 = 0.5 ^ (36 / 24),
                    t_accrual = 12, t_followup = 24,
                    rho1 = 0.5, rho2 = 0.5, copula = "gumbel",
                    r = 1, alpha = 0.025, beta = 0.2)
surv$N
#> [1] 524
```

`surv1` and `surv2` are the survival probabilities of the control group
at the end of the study, \\0.5^{\tau/m}\\ for a median \\m\\ and a study
of length \\\tau\\. The `copula` says when the two event times depend on
each other, and has no default:

|             |                                              |
|-------------|----------------------------------------------|
| `"clayton"` | Late dependency: strongest for late events   |
| `"gumbel"`  | Early dependency: strongest for early events |
| `"frank"`   | Symmetric dependency                         |

``` r
# Association parameter of the copula for a correlation of 0.5
theta2Survival(rho = 0.5, copula = "gumbel")
#> [1] 0.5581996
```

[`theta2Survival()`](https://gosukehommaex.github.io/twoCoprimary/reference/theta2Survival.md)
defines the copulas. Exponential survival times with proportional
hazards. The method does not apply when the event of one endpoint
censors the other, as death does for the time to progression. Dropout is
not included; increase the sample size for it.

## Common arguments

|  |  |
|----|----|
| `n1`, `n2` | Sample sizes of group 1 (treatment) and group 2 (control) |
| `r` | Allocation ratio \\n_1 / n_2\\: `r = 2` is 2:1 |
| `alpha` | One-sided significance level of each endpoint, usually 0.025 |
| `beta` | Type II error rate for both endpoints together; the target power is `1 - beta` |
| `power` | Target power, in the `twoCoprimary2*()` functions in place of `beta` |
| `rho`, `rho1`, `rho2` | Correlation between the endpoints, common or by group |
| `Test` | Test of the binary endpoints |
| `known_var` | Known variances (`TRUE`, analytical) or unknown ones (`FALSE`, simulation) |
| `nMC` | Number of simulated trials, where the power is simulated (10,000) |

The effects must favor group 1 for both endpoints: positive differences,
higher response probabilities, lower rates and means for a count and a
continuous endpoint, hazard ratios below one.

## One function for both calculations

``` r
# Sample size: give the power and the allocation ratio
twoCoprimary2Continuous(delta1 = 0.5, delta2 = 0.5, sd1 = 1, sd2 = 1,
                        rho = 0.5, power = 0.8, r = 1)$N
#> [1] 158

# Power: give the sample sizes
twoCoprimary2Continuous(n1 = 79, n2 = 79, delta1 = 0.5, delta2 = 0.5,
                        sd1 = 1, sd2 = 1, rho = 0.5)$powerCoprimary
#> [1] 0.8042224

# Sample size of one endpoint alone
ss1Continuous(delta = 0.5, sd = 1, r = 1, alpha = 0.025, beta = 0.2)$N
#> [1] 126
```

Every result is a data frame with one row: the design, then `n1`, `n2`
and `N`, or `power1`, `power2` and `powerCoprimary`.
[`print()`](https://gosukehommaex.github.io/twoCoprimary/reference/print.twoCoprimary.md)
shows it as a list.

## Compare assumptions with [`design_table()`](https://gosukehommaex.github.io/twoCoprimary/reference/design_table.md)

One row for every set of assumptions and one column for every
correlation. With `n1` and `n2` in the grid the table holds the power,
otherwise the total sample size.

``` r
grid <- expand.grid(delta1 = 0.5, delta2 = c(0.5, 0.6, 0.75),
                    sd1 = 1, sd2 = 1)
design_table(grid, rho_values = c(0, 0.3, 0.5, 0.8), r = 1,
             alpha = 0.025, beta = 0.2, endpoint_type = "continuous")
#>  delta1 delta2 sd1 sd2 rho_0.0 rho_0.3 rho_0.5 rho_0.8
#>     0.5   0.50   1   1     166     162     158     148
#>     0.5   0.60   1   1     142     140     136     130
#>     0.5   0.75   1   1     130     128     128     126

design_table(data.frame(n1 = c(70, 80, 90), n2 = c(70, 80, 90),
                        p11 = 0.7, p12 = 0.6, p21 = 0.5, p22 = 0.4),
             rho_values = c(0, 0.5), endpoint_type = "binary",
             Test = "Fisher")
```

| `endpoint_type` | Columns of the grid |
|----|----|
| `"continuous"` | `delta1`, `delta2`, `sd1`, `sd2` |
| `"binary"` | `p11`, `p12`, `p21`, `p22`; `Test` selects the asymptotic or the exact functions |
| `"mixed_cont_binary"` | `delta`, `sd`, `p1`, `p2` |
| `"mixed_count_cont"` | `r1`, `r2`, `nu`, `t`, `mu1`, `mu2`, `sd` |
| `"survival"` | `hr1`, `hr2`, `surv1`, `surv2`, `t_accrual`, `t_followup`; give `copula` |

A correlation outside the range of the parameters gives `NA`.

## Plots of every result

``` r
plot(pw)                              # power against the sample size
plot(ss)                              # sample size against the correlation
plot(ss, type = "power_curve")
plot(ss, type = "effect_contour")     # two continuous endpoints only
plot(ex, n_points = 10)               # fewer points for the exact tests
```

![Two plots. Left, the power of both endpoints together rising with the
sample size per group, with the design of 79 per group and a power of
0.804 marked. Right, contour lines of the power from 20 to 90 percent
against the two standardized effect sizes, with the effects of the
design marked.](figures/power_contour.png)

`type = "power_curve"` and `type = "effect_contour"`, drawn for `ss`.

[`plot()`](https://gosukehommaex.github.io/twoCoprimary/reference/plot.twoCoprimary.md):
`n_range` and `rho_range` set the horizontal axis, and
`show_reference = FALSE` removes the reference lines. The data of the
curve are returned invisibly.

## How the package is checked

- Scripts in
  [`dev/`](https://github.com/gosukehommaEX/twoCoprimary/tree/main/dev)
  recalculate the tables of the articles of the methods and compare them
  with the published values.
- The rejection regions of the Z-pooled and Boschloo tests agree with
  those of the package 'Exact'.
- Two more scripts check the contract of every function and sweep the
  arguments over their whole range.

## Install and documentation

``` r
install.packages("twoCoprimary")
# The development version
pak::pak("gosukehommaEX/twoCoprimary")

vignette("overview", package = "twoCoprimary")
citation("twoCoprimary")
```

- Articles:
  [overview](https://gosukehommaex.github.io/twoCoprimary/articles/overview.md),
  [two continuous
  endpoints](https://gosukehommaex.github.io/twoCoprimary/articles/two-continuous-endpoints.md)
  and their [closed-form sample
  size](https://gosukehommaex.github.io/twoCoprimary/articles/two-continuous-endpoints-closed-form.md),
  two binary endpoints,
  [asymptotic](https://gosukehommaex.github.io/twoCoprimary/articles/two-binary-endpoints-approx.md)
  and
  [exact](https://gosukehommaex.github.io/twoCoprimary/articles/two-binary-endpoints-exact.md),
  [continuous and
  binary](https://gosukehommaex.github.io/twoCoprimary/articles/mixed-continuous-binary.md),
  [count and
  continuous](https://gosukehommaex.github.io/twoCoprimary/articles/mixed-count-continuous.md),
  [two survival
  endpoints](https://gosukehommaex.github.io/twoCoprimary/articles/two-survival-endpoints.md).
- [Reference](https://gosukehommaex.github.io/twoCoprimary/reference/index.md)
  of all functions and
  [changelog](https://gosukehommaex.github.io/twoCoprimary/news/index.md).
- Source and issues:
  [github.com/gosukehommaEX/twoCoprimary](https://github.com/gosukehommaEX/twoCoprimary).

### Articles of the methods

|  |  |
|----|----|
| Two continuous | Sozu et al. (2011), [doi:10.1080/10543406.2011.551329](https://doi.org/10.1080/10543406.2011.551329); Sugimoto et al. (2012), [doi:10.1002/pst.505](https://doi.org/10.1002/pst.505) (`"newton"`); Homma, *Pharmaceutical Statistics*, in press (`"closed-form"`) |
| Two binary | Sozu et al. (2010), [doi:10.1002/sim.3972](https://doi.org/10.1002/sim.3972); Homma and Yoshida (2025), [doi:10.1177/09622802251368697](https://doi.org/10.1177/09622802251368697) (exact) |
| Continuous, binary | Sozu et al. (2012), [doi:10.1002/bimj.201100221](https://doi.org/10.1002/bimj.201100221) |
| Count, continuous | Homma and Yoshida (2024), [doi:10.1002/pst.2337](https://doi.org/10.1002/pst.2337) |
| Two survival | Sugimoto et al. (2013), [doi:10.1093/biostatistics/kxs057](https://doi.org/10.1093/biostatistics/kxs057) |
