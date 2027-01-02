# Sample Size Calculation for Two Co-Primary Survival Endpoints

Calculates the required sample size for a two-arm superiority trial with
two co-primary survival (time-to-event) endpoints that are tested with
the logrank test, as described in Sugimoto et al. (2013).

## Usage

``` r
ss2Survival(
  hr1,
  hr2,
  surv1,
  surv2,
  t_accrual,
  t_followup,
  rho1,
  rho2,
  copula,
  r,
  alpha,
  beta
)
```

## Arguments

- hr1:

  Hazard ratio (treatment / control) for the first endpoint, in (0, 1)

- hr2:

  Hazard ratio (treatment / control) for the second endpoint, in (0, 1)

- surv1:

  Survival probability of the control group at the end of the study
  (time `t_accrual + t_followup`) for the first endpoint, in (0, 1)

- surv2:

  Survival probability of the control group at the end of the study
  (time `t_accrual + t_followup`) for the second endpoint, in (0, 1)

- t_accrual:

  Accrual period. Participants enter at a uniform rate during this
  period

- t_followup:

  Follow-up period after the end of accrual

- rho1:

  Correlation between the cumulative hazards of the two endpoints in the
  treatment group, in \[0, 1)

- rho2:

  Correlation between the cumulative hazards of the two endpoints in the
  control group, in \[0, 1)

- copula:

  Copula that joins the two survival times: `"clayton"` (late
  dependency), `"gumbel"` (early dependency) or `"frank"`. There is no
  default, because the sample size depends on this assumption

- r:

  Allocation ratio of group 1 to group 2 (group 1:group 2 = r:1, where r
  \> 0)

- alpha:

  One-sided significance level (typically 0.025 or 0.05)

- beta:

  Target type II error rate (typically 0.1 or 0.2)

## Value

A data frame with the following columns:

- hr1:

  Hazard ratio for endpoint 1

- hr2:

  Hazard ratio for endpoint 2

- surv1:

  Survival probability of the control group for endpoint 1

- surv2:

  Survival probability of the control group for endpoint 2

- t_accrual:

  Accrual period

- t_followup:

  Follow-up period

- rho1:

  Correlation in the treatment group

- rho2:

  Correlation in the control group

- copula:

  Copula

- r:

  Allocation ratio

- alpha:

  One-sided significance level

- beta:

  Type II error rate

- n1:

  Required sample size for group 1

- n2:

  Required sample size for group 2

- N:

  Total sample size (n1 + n2)

## Details

The function uses a two-step approach:

**Step 1:** The equation for the power (Sugimoto et al. 2013, equation
2.4) is solved for the total sample size, which is not an integer in
general. The solution, divided in the ratio \\r:1\\ and rounded up,
gives the initial sample sizes. This is equation (3.2) of the article.

**Step 2:** A sequential search around the initial value finds the
smallest \\n_2\\, with \\n_1 = \lceil r n_2 \rceil\\, for which the
power reaches \\1 - \beta\\. The power is calculated at the allocation
that \\n_1\\ and \\n_2\\ actually have.

The assumptions, the conversion of a median or of a survival probability
at another time to `surv1` and `surv2`, and the meaning of `rho1` and
`rho2` are described in
[`power2Survival`](https://gosukehommaex.github.io/twoCoprimary/reference/power2Survival.md).

**Unequal allocation:** The power is asymptotic. In the simulations of
Sugimoto et al. (2013, Supplementary Material, Table D.3), the power of
a trial with more participants in the control group than in the
treatment group was lower than the target by one to two points.

## References

Sugimoto, T., Sozu, T., Hamasaki, T., & Evans, S. R. (2013). A logrank
test-based method for sizing clinical trials with two co-primary
time-to-event endpoints. *Biostatistics*, 14(3), 409-421.

Hsu, L., & Prentice, R. L. (1996). On assessing the strength of
dependency between failure time variates. *Biometrika*, 83(3), 491-506.

## See also

[`power2Survival`](https://gosukehommaex.github.io/twoCoprimary/reference/power2Survival.md)
for the power,
[`ss1Survival`](https://gosukehommaex.github.io/twoCoprimary/reference/ss1Survival.md)
for a single endpoint,
[`theta2Survival`](https://gosukehommaex.github.io/twoCoprimary/reference/theta2Survival.md)
for the association parameter of the copula

## Examples

``` r
# Two endpoints with late dependency
ss2Survival(
  hr1 = 0.75,
  hr2 = 0.75,
  surv1 = 0.3,
  surv2 = 0.5,
  t_accrual = 2,
  t_followup = 3,
  rho1 = 0.5,
  rho2 = 0.5,
  copula = "clayton",
  r = 1,
  alpha = 0.025,
  beta = 0.2
)
#> 
#> Sample size calculation for two survival co-primary endpoints
#> 
#>              n1 = 554
#>              n2 = 554
#>               N = 1108
#>              hr = 0.75, 0.75
#>            surv = 0.3, 0.5
#>       t_accrual = 2
#>      t_followup = 3
#>             rho = 0.5, 0.5
#>          copula = clayton
#>      allocation = 1
#>           alpha = 0.025
#>            beta = 0.2
#> 

# Control medians of 12 and 24 months in a study of 36 months
ss2Survival(
  hr1 = 0.7,
  hr2 = 0.7,
  surv1 = 0.5 ^ (36 / 12),
  surv2 = 0.5 ^ (36 / 24),
  t_accrual = 12,
  t_followup = 24,
  rho1 = 0.3,
  rho2 = 0.3,
  copula = "gumbel",
  r = 1,
  alpha = 0.025,
  beta = 0.1
)
#> 
#> Sample size calculation for two survival co-primary endpoints
#> 
#>              n1 = 343
#>              n2 = 343
#>               N = 686
#>              hr = 0.7, 0.7
#>            surv = 0.125, 0.353553
#>       t_accrual = 12
#>      t_followup = 24
#>             rho = 0.3, 0.3
#>          copula = gumbel
#>      allocation = 1
#>           alpha = 0.025
#>            beta = 0.1
#> 
```
