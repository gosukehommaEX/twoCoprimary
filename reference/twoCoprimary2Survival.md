# Unified Interface for Two Co-Primary Survival Endpoints

This function provides a unified interface for both power calculation
and sample size determination for two co-primary survival
(time-to-event) endpoints that are tested with the logrank test.
Depending on which parameters are provided (sample sizes or power), the
function performs the appropriate calculation.

## Usage

``` r
twoCoprimary2Survival(
  n1 = NULL,
  n2 = NULL,
  hr1,
  hr2,
  surv1,
  surv2,
  t_accrual,
  t_followup,
  rho1,
  rho2,
  copula,
  power = NULL,
  r = NULL,
  alpha = 0.025
)
```

## Arguments

- n1:

  Sample size for group 1 (treatment group). If NULL, will be
  calculated.

- n2:

  Sample size for group 2 (control group). If NULL, will be calculated.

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

  Accrual period

- t_followup:

  Follow-up period after the end of accrual

- rho1:

  Correlation between the cumulative hazards of the two endpoints in
  group 1, in \[0, 1)

- rho2:

  Correlation between the cumulative hazards of the two endpoints in
  group 2, in \[0, 1)

- copula:

  Copula that joins the two survival times: `"clayton"`, `"gumbel"` or
  `"frank"`

- power:

  Target power (1 - beta). If NULL, will be calculated.

- r:

  Allocation ratio (n1/n2). Required when calculating sample size.

- alpha:

  One-sided significance level (typically 0.025 or 0.05)

## Value

An object of class "twoCoprimary" containing either:

- Power calculation results (when n1 and n2 are specified)

- Sample size calculation results (when power and r are specified)

## Details

This function serves as a unified interface similar to
[`power.prop.test()`](https://rdrr.io/r/stats/power.prop.test.html). The
function determines the operation mode based on which parameters are
NULL.

Exactly one of {(n1, n2), (power, r)} must be NULL.

The assumptions and the meaning of the parameters are described in
[`power2Survival`](https://gosukehommaex.github.io/twoCoprimary/reference/power2Survival.md).

## Examples

``` r
# Calculate power given sample sizes
twoCoprimary2Survival(
  n1 = 500, n2 = 500,
  hr1 = 0.75, hr2 = 0.75,
  surv1 = 0.3, surv2 = 0.5,
  t_accrual = 2, t_followup = 3,
  rho1 = 0.5, rho2 = 0.5,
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

# Calculate sample size given target power
twoCoprimary2Survival(
  hr1 = 0.75, hr2 = 0.75,
  surv1 = 0.3, surv2 = 0.5,
  t_accrual = 2, t_followup = 3,
  rho1 = 0.5, rho2 = 0.5,
  copula = "clayton",
  power = 0.8, r = 1,
  alpha = 0.025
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
```
