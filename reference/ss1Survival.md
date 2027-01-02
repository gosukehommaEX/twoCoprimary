# Sample Size Calculation for a Single Survival Endpoint

Calculates the required sample size for a two-arm superiority trial with
a single survival (time-to-event) endpoint that is tested with the
logrank test.

## Usage

``` r
ss1Survival(hr, surv, t_accrual, t_followup, r, alpha, beta)
```

## Arguments

- hr:

  Hazard ratio (treatment / control), in (0, 1)

- surv:

  Survival probability of the control group at the end of the study
  (time `t_accrual + t_followup`), in (0, 1)

- t_accrual:

  Accrual period. Participants enter at a uniform rate during this
  period

- t_followup:

  Follow-up period after the end of accrual

- r:

  Allocation ratio of group 1 to group 2 (group 1:group 2 = r:1, where r
  \> 0)

- alpha:

  One-sided significance level (typically 0.025 or 0.05)

- beta:

  Target type II error rate (typically 0.1 or 0.2)

## Value

A data frame with the following columns:

- hr:

  Hazard ratio

- surv:

  Survival probability of the control group

- t_accrual:

  Accrual period

- t_followup:

  Follow-up period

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

The initial total sample size follows from the power of one logrank test
(Sugimoto et al. 2013), \$\$N = \left(\frac{z\_\alpha q +
z\_\beta}{\delta}\right)^2,\$\$ where \\\delta\\ is the standardized
mean of the logrank statistic for one participant and \\q\\ is the
standard deviation that the test uses divided by the one under the
alternative. As in
[`ss2Survival`](https://gosukehommaex.github.io/twoCoprimary/reference/ss2Survival.md),
a sequential search then finds the smallest \\n_2\\, with \\n_1 = \lceil
r n_2 \rceil\\, for which the power reaches \\1 - \beta\\.

The assumptions and the conversion of a median or of a survival
probability at another time to `surv` are described in
[`power2Survival`](https://gosukehommaex.github.io/twoCoprimary/reference/power2Survival.md).

## References

Sugimoto, T., Sozu, T., Hamasaki, T., & Evans, S. R. (2013). A logrank
test-based method for sizing clinical trials with two co-primary
time-to-event endpoints. *Biostatistics*, 14(3), 409-421.

## Examples

``` r
# Balanced design with 1:1 allocation
ss1Survival(hr = 0.75, surv = 0.3, t_accrual = 2, t_followup = 3, r = 1,
            alpha = 0.025, beta = 0.2)
#> 
#> Sample size calculation for single survival endpoint
#> 
#>              n1 = 340
#>              n2 = 340
#>               N = 680
#>              hr = 0.75
#>            surv = 0.3
#>       t_accrual = 2
#>      t_followup = 3
#>      allocation = 1
#>           alpha = 0.025
#>            beta = 0.2
#> 

# Unbalanced design with 2:1 allocation
ss1Survival(hr = 0.7, surv = 0.5, t_accrual = 2, t_followup = 3, r = 2,
            alpha = 0.025, beta = 0.1)
#> 
#> Sample size calculation for single survival endpoint
#> 
#>              n1 = 676
#>              n2 = 338
#>               N = 1014
#>              hr = 0.7
#>            surv = 0.5
#>       t_accrual = 2
#>      t_followup = 3
#>      allocation = 2
#>           alpha = 0.025
#>            beta = 0.1
#> 
```
