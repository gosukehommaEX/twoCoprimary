# Two Survival Co-Primary Endpoints

## Overview

This vignette describes sample size and power calculation for two
co-primary survival (time-to-event) endpoints that are tested with the
logrank test. The method is the one of Sugimoto et al. (2013).

``` r

library(twoCoprimary)
library(knitr)
```

## Background

### Clinical Context

Two time-to-event outcomes are co-primary when a treatment has to delay
both of them. An example is a trial in HIV infection with

- the time to **virologic failure**, and
- the time to **regimen failure** because of poor tolerability.

Both events can occur in the same participant, in either order, and the
one does not end the observation of the other.

### When the Method Applies

The method assumes that a participant who has not had an event is
censored at the end of the study, at the same time for both endpoints.
It is **not** suitable when the event of one endpoint censors the other,
such as death for the time to progression. The censoring is then
dependent, and Sugimoto et al. (2013, Section 5) exclude this case.

## Statistical Framework

### Model and Assumptions

Consider a two-arm parallel-group superiority trial comparing treatment
(group 1) with control (group 2), with $`n_{1}`$ and $`n_{2}`$
participants, $`N = n_{1} + n_{2}`$, and the allocation ratio
$`r = n_{1} / n_{2}`$. Let $`T_{i,j,k}`$ be the survival time of
participant $`i`$ in group $`j`$ for endpoint $`k`$ ($`k = 1, 2`$).

- **Marginal distributions**: $`T_{i,j,k}`$ is exponentially distributed
  with hazard $`\lambda_{j,k}`$.
- **Treatment effect**: the hazard ratio
  $`\psi_{k} = \lambda_{1,k} / \lambda_{2,k}`$ (arguments `hr1`, `hr2`).
  Values below one favor the treatment.
- **Control group**: the survival probability $`S_{2,k}(\tau)`$ at the
  end of the study (arguments `surv1`, `surv2`) determines
  $`\lambda_{2,k}`$.
- **Study duration**: participants enter at a uniform rate during the
  accrual period (`t_accrual`) and are followed until the end of the
  study at $`\tau =`$`t_accrual` + `t_followup`. With `t_accrual = 0`,
  all participants are followed for the time $`\tau`$. The unit of time
  is arbitrary.

Sugimoto et al. (2013) number the groups the other way round and report
the hazard ratio as control / treatment. Their value of 1.5 corresponds
to `hr1 = 1 / 1.5` here.

### Correlation Between the Endpoints

The correlation of group $`j`$ is the one between the cumulative hazards
(Hsu and Prentice, 1996),

``` math
\rho_{j} = \text{Cor}\{\Lambda_{j,1}(T_{i,j,1}), \Lambda_{j,2}(T_{i,j,2})\}.
```

For exponential survival times it is simply the correlation between
$`T_{i,j,1}`$ and $`T_{i,j,2}`$. The arguments `rho1` and `rho2` are the
values in the treatment and in the control group, in $`[0, 1)`$.

### Copulas

The correlation alone does not determine the joint distribution of the
two survival times. A copula $`C(u, v; \theta_{j})`$ joins the marginal
survival functions to

``` math
\Pr(T_{i,j,1} > t, T_{i,j,2} > s) = C\{S_{j,1}(t), S_{j,2}(s); \theta_{j}\}.
```

| `copula` | $`C(u, v; \theta)`$ | Range of $`\theta`$ | Dependence |
|----|----|----|----|
| `"clayton"` | $`(u^{-\theta} + v^{-\theta} - 1)^{-1/\theta}`$ | $`\theta \geq 0`$ | Late: strongest for late events |
| `"gumbel"` | $`\exp[-\{(-\log u)^{1/\theta} + (-\log v)^{1/\theta}\}^{\theta}]`$ | $`0 < \theta \leq 1`$ | Early: strongest for early events |
| `"frank"` | $`\theta^{-1} \log\{1 + (e^{\theta u} - 1)(e^{\theta v} - 1) / (e^{\theta} - 1)\}`$ | $`\theta \leq 0`$ | Symmetric in early and late events |

[`theta2Survival()`](https://gosukehommaex.github.io/twoCoprimary/reference/theta2Survival.md)
converts a correlation to the association parameter:

``` r

sapply(c(clayton = "clayton", gumbel = "gumbel", frank = "frank"),
       function(copula) theta2Survival(rho = 0.5, copula = copula))
#>    clayton     gumbel      frank 
#>  0.6415037  0.5581996 -4.7298810
```

The functions for the power and the sample size do this conversion
themselves. Their argument `copula` has no default, because the copula
is an assumption that changes the result.

### Hypothesis Testing

**Null hypothesis**:
$`\text{H}_{0} = \text{H}_{01} \cup \text{H}_{02}`$, where
$`\text{H}_{0k}: \psi_{k} \geq 1`$

**Alternative hypothesis**:
$`\text{H}_{1} = \text{H}_{11} \cap \text{H}_{12}`$, where
$`\text{H}_{1k}: \psi_{k} < 1`$

$`\text{H}_{0}`$ is rejected if and only if both one-sided logrank tests
are significant at the level $`\alpha`$.

### Power

Let $`a = n_{1} / N`$, let $`y_{k}(t)`$ be the expected proportion of
the participants who are at risk for endpoint $`k`$ at time $`t`$, and
let $`p_{k}(t)`$ be the share of the treatment group among them. The
logrank statistic of endpoint $`k`$ has the following mean for one
participant, variance under $`\text{H}_{1}`$, and limit of the variance
that the test uses:

``` math
\begin{aligned}
\mu_{k} &= \int_{0}^{\tau} y_{k} p_{k} (1 - p_{k}) (\lambda_{2,k} - \lambda_{1,k}) dt, \\
V_{k} &= \int_{0}^{\tau} y_{k} p_{k} (1 - p_{k}) \{(1 - p_{k}) \lambda_{1,k} + p_{k} \lambda_{2,k}\} dt, \\
V_{k}^{0} &= \int_{0}^{\tau} y_{k} p_{k} (1 - p_{k}) \{p_{k} \lambda_{1,k} + (1 - p_{k}) \lambda_{2,k}\} dt.
\end{aligned}
```

With $`\delta_{k} = \mu_{k} / \sqrt{V_{k}}`$ and
$`q_{k} = \sqrt{V_{k}^{0} / V_{k}}`$, the co-primary power is (Sugimoto
et al., 2013, equation 2.4)

``` math
1 - \beta = \Phi_{2}(\sqrt{N} \delta_{1} - z_{1-\alpha} q_{1}, \sqrt{N} \delta_{2} - z_{1-\alpha} q_{2} \mid \gamma),
```

where $`\gamma`$ is the correlation between the two logrank statistics.
It depends on $`\rho_{1}`$, $`\rho_{2}`$, the copula and the amount of
censoring, because only the events before the end of the study
contribute to the statistics. The package calculates $`\gamma`$ and the
integrals numerically with the trapezoid rule of the article.

### Sample Size

[`ss2Survival()`](https://gosukehommaex.github.io/twoCoprimary/reference/ss2Survival.md)
solves this equation for $`N`$ and then searches from the solution for
the smallest $`n_{2}`$, with $`n_{1} = \lceil r n_{2} \rceil`$, that
attains the target power.

## Example: The ARDENT Study

### Design Assumptions

Sugimoto et al. (2013, Section 4.2) illustrate the method with a
superiority comparison of two groups based on the ARDENT study, a Phase
III trial of antiretroviral regimens in HIV infection. At 96 weeks,
failure rates of 25% (virologic failure) and 45% (regimen failure) are
expected in the control group, and a reduction by 10 percentage points
in the treatment group. Every participant is followed for 96 weeks.

``` r

surv <- 1 - c(0.25, 0.45)                 # Control group at 96 weeks
surv_treatment <- 1 - c(0.15, 0.35)       # Treatment group at 96 weeks
hr <- round(log(surv_treatment) / log(surv), 2)
hr
#> [1] 0.56 0.72
```

The hazard ratios are rounded to two decimals as in the article. The
one-sided significance level is 0.0125 and the target power 90%.

### Sample Size

``` r

ardent <- ss2Survival(
  hr1 = hr[1],         # Virologic failure
  hr2 = hr[2],         # Regimen failure
  surv1 = surv[1],     # Control group at 96 weeks
  surv2 = surv[2],
  t_accrual = 0,       # Every participant is followed for 96 weeks
  t_followup = 96,
  rho1 = 0.5,          # Correlation in the treatment group
  rho2 = 0.5,          # Correlation in the control group
  copula = "gumbel",
  r = 1,               # Balanced allocation
  alpha = 0.0125,      # One-sided significance level
  beta = 0.1           # Type II error (90% power)
)

print(ardent)
#> 
#> Sample size calculation for two survival co-primary endpoints
#> 
#>              n1 = 601
#>              n2 = 601
#>               N = 1202
#>              hr = 0.56, 0.72
#>            surv = 0.75, 0.55
#>       t_accrual = 0
#>      t_followup = 96
#>             rho = 0.5, 0.5
#>          copula = gumbel
#>      allocation = 1
#>           alpha = 0.0125
#>            beta = 0.1
```

The total sample size for the three copulas and several correlations:

``` r

correlations <- c(0, 0.3, 0.5, 0.8)
copulas <- c("clayton", "gumbel", "frank")

ardent_N <- sapply(copulas, function(copula) {
  sapply(correlations, function(rho) {
    ss2Survival(
      hr1 = hr[1], hr2 = hr[2],
      surv1 = surv[1], surv2 = surv[2],
      t_accrual = 0, t_followup = 96,
      rho1 = rho, rho2 = rho, copula = copula,
      r = 1, alpha = 0.0125, beta = 0.1
    )$N
  })
})

kable(data.frame(correlations, ardent_N),
      caption = "Total Sample Size of the ARDENT Example",
      col.names = c("Correlation (rho)", "Clayton", "Gumbel", "Frank"))
```

| Correlation (rho) | Clayton | Gumbel | Frank |
|------------------:|--------:|-------:|------:|
|               0.0 |    1220 |   1220 |  1220 |
|               0.3 |    1218 |   1210 |  1212 |
|               0.5 |    1216 |   1202 |  1204 |
|               0.8 |    1210 |   1188 |  1188 |

Total Sample Size of the ARDENT Example {.table}

All of them equal the values of the corrigendum to the article (Sugimoto
et al., 2016), which replaces the sample sizes printed in Section 4.2.

### Limits of the Sample Size

The sample sizes of the two endpoints alone show how much the
correlation can matter:

``` r

ss1Survival(hr = hr[1], surv = surv[1], t_accrual = 0, t_followup = 96,
            r = 1, alpha = 0.0125, beta = 0.1)$N
#> [1] 776
ss1Survival(hr = hr[2], surv = surv[2], t_accrual = 0, t_followup = 96,
            r = 1, alpha = 0.0125, beta = 0.1)$N
#> [1] 1166
```

Whatever the copula and the nonnegative correlation are, the co-primary
sample size lies between the larger of these two values, 1166, and the
sample size at $`\rho = 0`$, 1220. Planning this trial with independent
endpoints therefore costs at most 4.4% of the sample size.

### Power Verification

``` r

ardent_power <- power2Survival(
  n1 = ardent$n1, n2 = ardent$n2,
  hr1 = hr[1], hr2 = hr[2],
  surv1 = surv[1], surv2 = surv[2],
  t_accrual = 0, t_followup = 96,
  rho1 = 0.5, rho2 = 0.5, copula = "gumbel",
  alpha = 0.0125
)

print(ardent_power)
#> 
#> Power calculation for two survival co-primary endpoints
#> 
#>              n1 = 601
#>              n2 = 601
#>              hr = 0.56, 0.72
#>            surv = 0.75, 0.55
#>       t_accrual = 0
#>      t_followup = 96
#>             rho = 0.5, 0.5
#>          copula = gumbel
#>           alpha = 0.0125
#>          power1 = 0.983893
#>          power2 = 0.909549
#>  powerCoprimary = 0.900476
```

[`twoCoprimary2Survival()`](https://gosukehommaex.github.io/twoCoprimary/reference/twoCoprimary2Survival.md)
is the unified interface to both calculations. It returns the sample
size if `power` and `r` are given, and the power if `n1` and `n2` are
given.

## Effect of the Copula and the Correlation

### Part of Table 2 of Sugimoto et al. (2013)

The designs have an accrual period of 2 and a follow-up period of 3, the
same survival probability of the control group for both endpoints, a
one-sided significance level of 0.025 and a target power of 80%.

``` r

grid <- expand.grid(rho = correlations, inv_hr2 = c(1.5, 1.8), surv = c(0.1, 0.5))

table2_N <- sapply(copulas, function(copula) {
  mapply(function(rho, inv_hr2, surv) {
    ss2Survival(
      hr1 = 1 / 1.5, hr2 = 1 / inv_hr2,
      surv1 = surv, surv2 = surv,
      t_accrual = 2, t_followup = 3,
      rho1 = rho, rho2 = rho, copula = copula,
      r = 1, alpha = 0.025, beta = 0.2
    )$N
  }, grid$rho, grid$inv_hr2, grid$surv)
})

kable(data.frame(grid$surv, 1.5, grid$inv_hr2, grid$rho, table2_N),
      caption = "Total Sample Size (1:1 Allocation, alpha = 0.025, 80% Power)",
      col.names = c("Survival probability", "1 / HR 1", "1 / HR 2",
                    "Correlation (rho)", "Clayton", "Gumbel", "Frank"))
```

| Survival probability | 1 / HR 1 | 1 / HR 2 | Correlation (rho) | Clayton | Gumbel | Frank |
|---------------------:|---------:|---------:|------------------:|--------:|-------:|------:|
|                  0.1 |      1.5 |      1.5 |               0.0 |     334 |    334 |   334 |
|                  0.1 |      1.5 |      1.5 |               0.3 |     328 |    324 |   324 |
|                  0.1 |      1.5 |      1.5 |               0.5 |     322 |    316 |   314 |
|                  0.1 |      1.5 |      1.5 |               0.8 |     306 |    298 |   290 |
|                  0.1 |      1.5 |      1.8 |               0.0 |     264 |    264 |   264 |
|                  0.1 |      1.5 |      1.8 |               0.3 |     262 |    262 |   262 |
|                  0.1 |      1.5 |      1.8 |               0.5 |     260 |    258 |   258 |
|                  0.1 |      1.5 |      1.8 |               0.8 |     256 |    254 |   254 |
|                  0.5 |      1.5 |      1.5 |               0.0 |     700 |    700 |   700 |
|                  0.5 |      1.5 |      1.5 |               0.3 |     694 |    680 |   682 |
|                  0.5 |      1.5 |      1.5 |               0.5 |     688 |    662 |   664 |
|                  0.5 |      1.5 |      1.5 |               0.8 |     672 |    626 |   616 |
|                  0.5 |      1.5 |      1.8 |               0.0 |     558 |    558 |   558 |
|                  0.5 |      1.5 |      1.8 |               0.3 |     556 |    550 |   550 |
|                  0.5 |      1.5 |      1.8 |               0.5 |     554 |    544 |   544 |
|                  0.5 |      1.5 |      1.8 |               0.8 |     548 |    536 |   534 |

Total Sample Size (1:1 Allocation, alpha = 0.025, 80% Power) {.table}

All of these values equal the published ones. The table shows three
tendencies:

- **Effect sizes**: the correlation matters most when the two hazard
  ratios are equal. When they differ, the endpoint with the hazard ratio
  closer to one largely determines the sample size.
- **Copula**: the Clayton copula requires the largest sample size,
  because its dependence is strongest for late events, which the end of
  the study censors.
- **Censoring**: for equal hazard ratios, a correlation of 0.8 reduces
  the sample size under the Clayton copula by 8% at a survival
  probability of 0.1, but only by 4% at 0.5. Under the Gumbel and Frank
  copulas, the reduction changes little: 11% and 13% at 0.1, 11% and 12%
  at 0.5.

### Sample Size Against the Correlation

``` r

rhos <- seq(0, 0.9, by = 0.1)
N_rho <- sapply(copulas, function(copula) {
  sapply(rhos, function(rho) {
    ss2Survival(
      hr1 = 1 / 1.5, hr2 = 1 / 1.5,
      surv1 = 0.5, surv2 = 0.5,
      t_accrual = 2, t_followup = 3,
      rho1 = rho, rho2 = rho, copula = copula,
      r = 1, alpha = 0.025, beta = 0.2
    )$N
  })
})

matplot(rhos, N_rho, type = "b", pch = 1:3, lty = 1:3, lwd = 2, col = "black",
        xlab = "Correlation between the cumulative hazards (rho)",
        ylab = "Total sample size")
legend("bottomleft", legend = c("Clayton", "Gumbel", "Frank"),
       pch = 1:3, lty = 1:3, lwd = 2)
```

![](two-survival-endpoints_files/figure-html/plot_copulas-1.png)

## Comparing Designs

[`design_table()`](https://gosukehommaex.github.io/twoCoprimary/reference/design_table.md)
calculates the sample size for several designs and correlations. The
correlation is the same in both groups, and the copula is an argument of
the function.

``` r

design_table(
  param_grid = expand.grid(
    hr1 = c(0.65, 0.70), hr2 = c(0.65, 0.70),
    surv1 = 0.3, surv2 = 0.5,
    t_accrual = 2, t_followup = 3
  ),
  rho_values = correlations,
  r = 1,
  alpha = 0.025,
  beta = 0.2,
  endpoint_type = "survival",
  copula = "frank"
)
#> 
#> Design Comparison Table for Two Co-Primary Endpoints
#> ======================================================
#> 
#>   hr1  hr2 surv1 surv2 t_accrual t_followup rho_0.0 rho_0.3 rho_0.5 rho_0.8
#>  0.65 0.65   0.3   0.5         2          3     534     522     512     492
#>  0.70 0.65   0.3   0.5         2          3     612     596     580     550
#>  0.65 0.70   0.3   0.5         2          3     696     688     682     674
#>  0.70 0.70   0.3   0.5         2          3     754     738     722     696
```

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows the power
against the sample size, or the sample size against the correlation
(`type = "sample_size_rho"`). The point marks the design of the ARDENT
example:

``` r

plot(ardent_power, type = "power_curve")
```

![](two-survival-endpoints_files/figure-html/plot_power-1.png)

## Design Inputs

### Survival Probability of the Control Group

`surv1` and `surv2` refer to the end of the study,
$`\tau =`$`t_accrual` + `t_followup`. Other information on the control
group converts to them through the exponential distribution:

- a median $`m`$: $`S(\tau) = 0.5^{\tau / m}`$
- a survival probability $`s`$ at another time $`t_{0}`$:
  $`S(\tau) = s^{\tau / t_{0}}`$

For control medians of 12 and 24 months, 12 months of accrual and 24
months of follow-up:

``` r

tau <- 12 + 24
ss2Survival(
  hr1 = 0.7, hr2 = 0.7,
  surv1 = 0.5 ^ (tau / 12),
  surv2 = 0.5 ^ (tau / 24),
  t_accrual = 12, t_followup = 24,
  rho1 = 0.3, rho2 = 0.3, copula = "clayton",
  r = 1, alpha = 0.025, beta = 0.2
)
#> 
#> Sample size calculation for two survival co-primary endpoints
#> 
#>              n1 = 269
#>              n2 = 269
#>               N = 538
#>              hr = 0.7, 0.7
#>            surv = 0.125, 0.353553
#>       t_accrual = 12
#>      t_followup = 24
#>             rho = 0.3, 0.3
#>          copula = clayton
#>      allocation = 1
#>           alpha = 0.025
#>            beta = 0.2
```

### Unequal Allocation

``` r

allocation_N <- sapply(c(3, 1, 1 / 3), function(r) {
  ss2Survival(
    hr1 = 1 / 1.5, hr2 = 1 / 1.5,
    surv1 = 0.1, surv2 = 0.1,
    t_accrual = 2, t_followup = 3,
    rho1 = 0.8, rho2 = 0.8, copula = "clayton",
    r = r, alpha = 0.025, beta = 0.2
  )$N
})

kable(data.frame(c("3:1", "1:1", "1:3"), allocation_N),
      caption = "Total Sample Size by Allocation",
      col.names = c("Treatment : control", "Total N"))
```

| Treatment : control | Total N |
|:--------------------|--------:|
| 3:1                 |     416 |
| 1:1                 |     306 |
| 1:3                 |     394 |

Total Sample Size by Allocation {.table}

The power formula is asymptotic, and its error depends on the
allocation. In the simulations of Sugimoto et al. (2013, Supplementary
Material, Table D.3), the power at the calculated sample size was above
the target with more participants in the treatment group. With 75% of
the participants in the **control** group, it was about one to two
percentage points **below** the target. A simulation of the final design
is advisable when more participants are allocated to the control group.

## Practical Recommendations

1.  **Check the type of censoring first.** Do not use the method when
    one event ends the observation of the other.

2.  **Correlation**: if it is uncertain, $`\rho = 0`$ gives the largest
    sample size among the nonnegative correlations, and the three
    copulas then agree.

3.  **Copula**: if a positive correlation is assumed but the shape of
    the dependence is unknown, compare the three copulas. The Clayton
    copula gives the largest sample size in all comparisons of this
    vignette.

4.  **Hazard ratios**: if the sample size of one endpoint alone is much
    larger than that of the other, the correlation and the copula have
    little influence.

5.  **Dropout**: the functions consider administrative censoring only.
    Increase the sample size for the expected dropout.

## References

Hsu, L., & Prentice, R. L. (1996). On assessing the strength of
dependency between failure time variates. *Biometrika*, 83(3), 491-506.

Sugimoto, T., Sozu, T., Hamasaki, T., & Evans, S. R. (2013). A logrank
test-based method for sizing clinical trials with two co-primary
time-to-event endpoints. *Biostatistics*, 14(3), 409-421.

Sugimoto, T., Sozu, T., Hamasaki, T., & Evans, S. R. (2016).
Corrigendum: A logrank test-based method for sizing clinical trials with
two co-primary time-to-event endpoints. *Biostatistics*, 17(3), 603-604.
