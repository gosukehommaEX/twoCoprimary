# Power Calculation for Two Co-Primary Survival Endpoints

Calculates the power of the logrank tests for a two-arm superiority
trial with two co-primary survival (time-to-event) endpoints, as
described in Sugimoto et al. (2013).

## Usage

``` r
power2Survival(
  n1,
  n2,
  hr1,
  hr2,
  surv1,
  surv2,
  t_accrual,
  t_followup,
  rho1,
  rho2,
  copula,
  alpha
)
```

## Arguments

- n1:

  Sample size for group 1 (treatment group)

- n2:

  Sample size for group 2 (control group)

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

- alpha:

  One-sided significance level (typically 0.025 or 0.05)

## Value

A data frame with the following columns:

- n1:

  Sample size for group 1

- n2:

  Sample size for group 2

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

- alpha:

  One-sided significance level

- power1:

  Power for the first endpoint alone

- power2:

  Power for the second endpoint alone

- powerCoprimary:

  Power for both co-primary endpoints

## Details

Each endpoint is tested with the one-sided logrank test at the level
`alpha`, and the trial is successful if both tests are significant. The
two statistics are asymptotically bivariate normal, which gives
(Sugimoto et al. 2013, equation 2.4) \$\$1 - \beta = \Phi_2(\sqrt{N}
\delta_1 - z\_\alpha q_1, \sqrt{N} \delta_2 - z\_\alpha q_2;
\gamma),\$\$ where \\N = n_1 + n_2\\, \\\delta_j\\ is the standardized
mean of the statistic of the endpoint \\j\\ for one participant, \\q_j\\
is the standard deviation that the test uses divided by the one under
the alternative, and \\\gamma\\ is the correlation between the two
statistics. The three quantities are integrals over the study period,
which the function calculates with the trapezoid rule of Section 3.1 of
the article on 200 intervals.

**Assumptions:** The survival times are exponentially distributed, and
the hazards are proportional. The only censoring is administrative: a
participant is censored at the end of the study, at the same time for
both endpoints. The method does not apply if the event of one endpoint
ends the observation of the other, as death does for the time to
progression.

**Survival probability of the control group:** `surv1` and `surv2` refer
to the end of the study. With the median \\m\\ of the control group, the
value is \\0.5^{\tau / m}\\, where \\\tau\\ is `t_accrual + t_followup`.
With a survival probability \\s\\ at a time \\t_0\\, it is \\s^{\tau /
t_0}\\.

**Correlation:** `rho1` and `rho2` are the correlations between the
cumulative hazards, which equal the correlations between the exponential
survival times themselves.
[`theta2Survival`](https://gosukehommaex.github.io/twoCoprimary/reference/theta2Survival.md)
converts them to the association parameter of the copula.

**Indexing:** Group 1 is the treatment group and group 2 is the control
group, as in the other functions of this package. The article numbers
them the other way round, and it defines the hazard ratio as control /
treatment.

## References

Sugimoto, T., Sozu, T., Hamasaki, T., & Evans, S. R. (2013). A logrank
test-based method for sizing clinical trials with two co-primary
time-to-event endpoints. *Biostatistics*, 14(3), 409-421.

Hsu, L., & Prentice, R. L. (1996). On assessing the strength of
dependency between failure time variates. *Biometrika*, 83(3), 491-506.

## See also

[`ss2Survival`](https://gosukehommaex.github.io/twoCoprimary/reference/ss2Survival.md)
for the sample size,
[`theta2Survival`](https://gosukehommaex.github.io/twoCoprimary/reference/theta2Survival.md)
for the association parameter of the copula

## Examples

``` r
# Two endpoints with late dependency
power2Survival(
  n1 = 500,
  n2 = 500,
  hr1 = 0.75,
  hr2 = 0.75,
  surv1 = 0.3,
  surv2 = 0.5,
  t_accrual = 2,
  t_followup = 3,
  rho1 = 0.5,
  rho2 = 0.5,
  copula = "clayton",
  alpha = 0.025
)
#> 
#> Power calculation for two survival co-primary endpoints
#> 
#>              n1 = 500
#>              n2 = 500
#>              hr = 0.75, 0.75
#>            surv = 0.3, 0.5
#>       t_accrual = 2
#>      t_followup = 3
#>             rho = 0.5, 0.5
#>          copula = clayton
#>           alpha = 0.025
#>          power1 = 0.92481
#>          power2 = 0.798722
#>  powerCoprimary = 0.749572
#> 

# Unbalanced design with early dependency
power2Survival(
  n1 = 600,
  n2 = 300,
  hr1 = 0.7,
  hr2 = 0.75,
  surv1 = 0.3,
  surv2 = 0.3,
  t_accrual = 2,
  t_followup = 3,
  rho1 = 0.3,
  rho2 = 0.5,
  copula = "gumbel",
  alpha = 0.025
)
#> 
#> Power calculation for two survival co-primary endpoints
#> 
#>              n1 = 600
#>              n2 = 300
#>              hr = 0.7, 0.75
#>            surv = 0.3, 0.3
#>       t_accrual = 2
#>      t_followup = 3
#>             rho = 0.3, 0.5
#>          copula = gumbel
#>           alpha = 0.025
#>          power1 = 0.95804
#>          power2 = 0.859222
#>  powerCoprimary = 0.836794
#> 
```
