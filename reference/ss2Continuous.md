# Sample Size Calculation for Two Co-Primary Continuous Endpoints (Approximate)

Calculates the required sample size for a two-arm superiority trial with
two co-primary continuous endpoints using sequential search algorithm.
For known variances, a noniterative closed-form formula and a
Newton-Raphson algorithm are available as alternatives.

## Usage

``` r
ss2Continuous(
  delta1,
  delta2,
  sd1,
  sd2,
  rho,
  r,
  alpha,
  beta,
  known_var = TRUE,
  nMC = 10000,
  method = "search"
)
```

## Arguments

- delta1:

  Mean difference for the first endpoint

- delta2:

  Mean difference for the second endpoint

- sd1:

  Common standard deviation for the first endpoint

- sd2:

  Common standard deviation for the second endpoint

- rho:

  Common correlation between the two outcomes

- r:

  Allocation ratio of group 1 to group 2 (group 1:group 2 = r:1, where r
  \> 0)

- alpha:

  One-sided significance level (typically 0.025 or 0.05)

- beta:

  Target type II error rate (typically 0.1 or 0.2)

- known_var:

  Logical value indicating whether variance is known (TRUE) or unknown
  (FALSE). If TRUE, power is calculated analytically; if FALSE, Monte
  Carlo simulation is used

- nMC:

  Number of Monte Carlo simulations when known_var = FALSE (default is
  10000)

- method:

  Calculation method. `"search"` (default) is the sequential search,
  `"closed-form"` the noniterative formula of Homma (in press), and
  `"newton"` the Newton-Raphson algorithm of Sugimoto et al. (2012). The
  last two need known_var = TRUE, and `"closed-form"` also needs a
  target power of at least 0.5 (beta \<= 0.5)

## Value

A data frame with the following columns:

- delta1, delta2:

  Mean differences

- sd1, sd2:

  Standard deviations

- rho:

  Correlation

- r:

  Allocation ratio

- alpha:

  One-sided significance level

- beta:

  Type II error rate

- known_var:

  Variance assumption

- nMC:

  Number of Monte Carlo simulations (NA if known_var = TRUE)

- method:

  Calculation method, only when it is not `"search"`

- n1:

  Required sample size for group 1

- n2:

  Required sample size for group 2

- N:

  Total sample size (n1 + n2)

## Details

By default (`method = "search"`), this function uses a sequential search
algorithm (Homma and Yoshida 2025, Algorithm 1) for both known and
unknown variance cases:

**Step 1:** Initialize with sample sizes from single endpoint formulas.

**Step 2:** Use sequential search:

- Calculate power at initial sample size

- If power \>= target: decrease n2 until power \< target, then add 1
  back

- If power \< target: increase n2 until power \>= target

**Step 3:** Return final sample sizes.

For known variance, the standardized test statistics are: \$\$Z_k =
\frac{\delta_k}{\sigma_k \sqrt{1/n_1 + 1/n_2}}\$\$ For unknown variance,
t-statistics with \\\nu = n_1 + n_2 - 2\\ degrees of freedom are used,
and power is calculated using Monte Carlo simulation following Sozu et
al. (2011).

The other two methods solve the power equation for the non-centrality
parameter \\\lambda\\ of the endpoint with the smaller standardized
effect size \\\delta_w / \sigma_w\\, and return \$\$n_2 = \left\lceil
\frac{(1 + 1 / r) \sigma_w^2}{\delta_w^2} \lambda^2 \right\rceil, \quad
n_1 = \lceil r n_2 \rceil.\$\$

- `method = "closed-form"` gives \\\lambda\\ as an explicit function of
  the design. The bivariate normal distribution function is replaced by
  a 5-point Gauss-Legendre approximation based on Plackett's identity,
  and the power equation is solved by two Taylor expansions. For target
  powers of 0.70 to 0.95 and one-sided significance levels of 0.005 to
  0.05, the relative error of \\n_2\\ before rounding up was at most
  about 0.14% for correlations of -0.5 to 0.9 and about 1.1% at 0.99
  (Homma, in press), so `"search"` is preferable for correlations above
  0.95. When the value before rounding up is almost an integer, the
  sample size can be one subject per group off, and the power can then
  miss the target by a negligible amount.

- `method = "newton"` finds \\\lambda\\ by the Newton-Raphson algorithm
  of Sugimoto et al. (2012), whose solution attains the target power.
  For target powers of about 0.5 or less and strongly negative
  correlations, the algorithm can fail to converge, and the function
  then stops with an error.

Both treat \\n_1 = r n_2\\ as exact. When \\r n_2\\ is not an integer,
rounding \\n_1\\ up adds power, and `"search"` can return a slightly
smaller sample size.

## References

Sozu, T., Sugimoto, T., & Hamasaki, T. (2011). Sample size determination
in superiority clinical trials with multiple co-primary correlated
endpoints. *Journal of Biopharmaceutical Statistics*, 21(4), 650-668.

Homma, G., & Yoshida, T. (2025). Exact power and sample size in clinical
trials with two co-primary binary endpoints. *Statistical Methods in
Medical Research*, 34(11), 2183-2201.

Homma, G. A noniterative closed-form sample size formula for clinical
trials with two co-primary continuous endpoints. *Pharmaceutical
Statistics*, in press.

Sugimoto, T., Sozu, T., & Hamasaki, T. (2012). A convenient formula for
sample size calculations in clinical trials with multiple co-primary
continuous endpoints. *Pharmaceutical Statistics*, 11(2), 118-128.

## See also

[`rmax2Continuous`](https://gosukehommaex.github.io/twoCoprimary/reference/rmax2Continuous.md)
and
[`kappastar2Continuous`](https://gosukehommaex.github.io/twoCoprimary/reference/kappastar2Continuous.md)
for how much the correlation can reduce the sample size

## Examples

``` r
# Sample size calculation with known variance
ss2Continuous(
  delta1 = 0.2,
  delta2 = 0.2,
  sd1 = 1,
  sd2 = 1,
  rho = 0.5,
  r = 1,
  alpha = 0.025,
  beta = 0.1,
  known_var = TRUE
)
#> 
#> Sample size calculation for two continuous co-primary endpoints
#> 
#>              n1 = 626
#>              n2 = 626
#>               N = 1252
#>           delta = 0.2, 0.2
#>              sd = 1, 1
#>             rho = 0.5
#>      allocation = 1
#>           alpha = 0.025
#>            beta = 0.1
#>       known_var = TRUE
#> 

# Sample size calculation with unequal allocation
ss2Continuous(
  delta1 = 0.3,
  delta2 = 0.25,
  sd1 = 1,
  sd2 = 1,
  rho = 0.3,
  r = 2,
  alpha = 0.025,
  beta = 0.2,
  known_var = TRUE
)
#> 
#> Sample size calculation for two continuous co-primary endpoints
#> 
#>              n1 = 418
#>              n2 = 209
#>               N = 627
#>           delta = 0.3, 0.25
#>              sd = 1, 1
#>             rho = 0.3
#>      allocation = 2
#>           alpha = 0.025
#>            beta = 0.2
#>       known_var = TRUE
#> 

# Noniterative closed-form formula
ss2Continuous(
  delta1 = 0.2,
  delta2 = 0.2,
  sd1 = 1,
  sd2 = 1,
  rho = 0.5,
  r = 1,
  alpha = 0.025,
  beta = 0.1,
  known_var = TRUE,
  method = "closed-form"
)
#> 
#> Sample size calculation for two continuous co-primary endpoints
#> 
#>              n1 = 626
#>              n2 = 626
#>               N = 1252
#>           delta = 0.2, 0.2
#>              sd = 1, 1
#>             rho = 0.5
#>      allocation = 1
#>           alpha = 0.025
#>            beta = 0.1
#>       known_var = TRUE
#>          method = closed-form
#> 

# \donttest{
# Sample size calculation with unknown variance (uses sequential search)
ss2Continuous(
  delta1 = 0.5,
  delta2 = 0.4,
  sd1 = 1,
  sd2 = 1,
  rho = 0.4,
  r = 1,
  alpha = 0.025,
  beta = 0.1,
  known_var = FALSE,
  nMC = 10000
)
#> 
#> Sample size calculation for two continuous co-primary endpoints
#> 
#>              n1 = 138
#>              n2 = 138
#>               N = 276
#>           delta = 0.5, 0.4
#>              sd = 1, 1
#>             rho = 0.4
#>      allocation = 1
#>           alpha = 0.025
#>            beta = 0.1
#>       known_var = FALSE
#>             nMC = 10000
#> 
# }
```
