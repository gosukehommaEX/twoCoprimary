# twoCoprimary <img src="man/figures/logo.png" align="right" height="139" alt="" />

<!-- badges: start -->
[![R-CMD-check](https://github.com/gosukehommaEX/twoCoprimary/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/gosukehommaEX/twoCoprimary/actions/workflows/R-CMD-check.yaml)
[![Codecov test coverage](https://codecov.io/gh/gosukehommaEX/twoCoprimary/graph/badge.svg)](https://app.codecov.io/gh/gosukehommaEX/twoCoprimary)
[![CRAN status](https://www.r-pkg.org/badges/version/twoCoprimary)](https://CRAN.R-project.org/package=twoCoprimary)
[![The R Journal](https://img.shields.io/badge/The_R_Journal-10.32614%2FRJ--2026--065-blue)](https://doi.org/10.32614/RJ-2026-065)
[![Lifecycle: stable](https://img.shields.io/badge/lifecycle-stable-brightgreen.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![CRAN downloads](https://cranlogs.r-pkg.org/badges/grand-total/twoCoprimary)](https://CRAN.R-project.org/package=twoCoprimary)
[![Monthly downloads](https://cranlogs.r-pkg.org/badges/twoCoprimary)](https://CRAN.R-project.org/package=twoCoprimary)
<!-- badges: end -->

## Overview

`twoCoprimary` provides comprehensive tools for sample size and power calculation in clinical trials with two co-primary endpoints. In co-primary endpoint trials, treatment success requires demonstrating statistically significant effects on **all** primary endpoints simultaneously. This package implements state-of-the-art methodologies that properly account for correlation between endpoints, leading to more efficient trial designs.

📖 **[Documentation Website](https://gosukehommaEX.github.io/twoCoprimary/)** | **[Cheat Sheet](https://gosukehommaEX.github.io/twoCoprimary/cheatsheet/twoCoprimary_cheatsheet.html)**

## Key Features

The package supports six combinations of co-primary endpoints:

- **Two continuous endpoints** - Normal distribution with correlation (Sozu et al., 2011), with a noniterative closed-form sample size formula (Homma, in press) and a Newton-Raphson algorithm (Sugimoto et al., 2012) as options for known variances
- **Two binary endpoints (asymptotic)** - Large sample approximation methods (Sozu et al., 2010)
- **Two binary endpoints (exact)** - Exact inference for small to medium samples (Homma & Yoshida, 2025)
- **Mixed continuous and binary** - Biserial correlation structure (Sozu et al., 2012)
- **Mixed count and continuous** - Negative binomial for overdispersed counts (Homma & Yoshida, 2024)
- **Two survival endpoints** - Logrank tests with a Clayton, Gumbel or Frank copula (Sugimoto et al., 2013)

All methods provide:

- ✅ Sample size calculation given target power
- ✅ Power calculation given sample size
- ✅ Proper Type I error control without multiplicity adjustment
- ✅ Accounting for correlation between endpoints
- ✅ Support for unbalanced allocation ratios

The exact methods for binary endpoints use a compiled kernel for the bivariate
binomial distribution and evaluate the co-primary power as a matrix product, so
a complete sample size search at a total sample size of several hundred takes
about a second. The rejection regions of the Z-pooled and Boschloo exact
unconditional tests agree with those of the
[Exact](https://CRAN.R-project.org/package=Exact) package.

See [NEWS](https://gosukehommaEX.github.io/twoCoprimary/news/index.html) for
what changed in each version.

## Installation

Install from CRAN:

``` r
install.packages("twoCoprimary")
```

Or install the development version from GitHub:

``` r
# install.packages("pak")
pak::pak("gosukehommaEX/twoCoprimary")
```

## Quick Start

### Example 1: Two Continuous Endpoints

Calculate sample size for a trial with two continuous co-primary endpoints:

``` r
library(twoCoprimary)

# Sample size calculation
result <- ss2Continuous(
  delta1 = 0.5,      # Effect size for endpoint 1
  delta2 = 0.5,      # Effect size for endpoint 2
  sd1 = 1,           # Standard deviation for endpoint 1
  sd2 = 1,           # Standard deviation for endpoint 2
  rho = 0.5,         # Correlation between endpoints
  r = 1,             # Balanced allocation
  alpha = 0.025,     # One-sided significance level
  beta = 0.2,        # Type II error (80% power)
  known_var = TRUE
)

print(result)
# Sample size calculation for two continuous co-primary endpoints
# 
#              n1 = 79
#              n2 = 79
#               N = 158
#           delta = 0.5, 0.5
#              sd = 1, 1
#             rho = 0.5
#      allocation = 1
#           alpha = 0.025
#            beta = 0.2
#       known_var = TRUE
```

### Example 2: Two Binary Endpoints (Exact Method)

For small to medium sample sizes, use exact methods:

``` r
# Sample size with exact inference
result_exact <- ss2BinaryExact(
  p11 = 0.50, p12 = 0.30,    # Response rates for group 1
  p21 = 0.30, p22 = 0.10,    # Response rates for group 2
  rho1 = 0.3, rho2 = 0.3,    # Within-group correlations
  alpha = 0.025,             # One-sided significance level
  beta = 0.2,                # Type II error (80% power)
  r = 1,                     # Allocation ratio
  Test = "Fisher"            # Exact test method
)

print(result_exact)
# Sample size calculation for two binary co-primary endpoints
# 
#              n1 = 111
#              n2 = 111
#               N = 222
#     p (group 1) = 0.5, 0.3
#     p (group 2) = 0.3, 0.1
#             rho = 0.3, 0.3
#      allocation = 1
#           alpha = 0.025
#            beta = 0.2
#            Test = Fisher
```

### Example 3: Mixed Count and Continuous Endpoints

For COPD/asthma trials with exacerbation count and lung function:

``` r
# Sample size calculation
result <- ss2MixedCountContinuous(
    r1 = 1.0,              # Count rate in treatment group
    r2 = 1.25,             # Count rate in control group
    nu = 0.8,              # Dispersion parameter
    t = 1,                 # Follow-up time
    mu1 = -50,             # Mean for treatment (negative = benefit)
    mu2 = 0,               # Mean for control
    sd = 250,              # Standard deviation
    r = 1,                 # Balanced allocation
    rho1 = 0.5,            # Correlation in treatment group
    rho2 = 0.5,            # Correlation in control group
    alpha = 0.025,         # One-sided significance level
    beta = 0.2             # Type II error (80% power)
)

print(result)
# Sample size calculation for mixed count and continuous co-primary endpoints
# 
#              n1 = 705
#              n2 = 705
#               N = 1410
#              sd = 250
#            rate = 1, 1.25
#              nu = 0.8
#               t = 1
#              mu = -50, 0
#             rho = 0.5, 0.5
#      allocation = 1
#           alpha = 0.025
#            beta = 0.2
```

### Example 4: Two Survival Endpoints

For trials with two time-to-event outcomes tested with the logrank test:

``` r
# Sample size calculation
result <- ss2Survival(
  hr1 = 0.7, hr2 = 0.7,      # Hazard ratios (treatment / control)
  surv1 = 0.3, surv2 = 0.5,  # Control group survival at the end of the study
  t_accrual = 2,             # Accrual period
  t_followup = 3,            # Follow-up after the end of accrual
  rho1 = 0.5, rho2 = 0.5,    # Correlations in the two groups
  copula = "clayton",        # Joint distribution (late dependency)
  r = 1,                     # Balanced allocation
  alpha = 0.025,             # One-sided significance level
  beta = 0.2                 # Type II error (80% power)
)

print(result)
# Sample size calculation for two survival co-primary endpoints
# 
#              n1 = 371
#              n2 = 371
#               N = 742
#              hr = 0.7, 0.7
#            surv = 0.3, 0.5
#       t_accrual = 2
#      t_followup = 3
#             rho = 0.5, 0.5
#          copula = clayton
#      allocation = 1
#           alpha = 0.025
#            beta = 0.2
```

## Documentation

Comprehensive vignettes are available:

- [Overview of co-primary endpoints](https://gosukehommaEX.github.io/twoCoprimary/articles/overview.html)
- [Two continuous endpoints](https://gosukehommaEX.github.io/twoCoprimary/articles/two-continuous-endpoints.html)
- [Two continuous endpoints (closed-form sample size)](https://gosukehommaEX.github.io/twoCoprimary/articles/two-continuous-endpoints-closed-form.html)
- [Two binary endpoints (asymptotic)](https://gosukehommaEX.github.io/twoCoprimary/articles/two-binary-endpoints-approx.html)
- [Two binary endpoints (exact)](https://gosukehommaEX.github.io/twoCoprimary/articles/two-binary-endpoints-exact.html)
- [Mixed continuous and binary](https://gosukehommaEX.github.io/twoCoprimary/articles/mixed-continuous-binary.html)
- [Mixed count and continuous](https://gosukehommaEX.github.io/twoCoprimary/articles/mixed-count-continuous.html)
- [Two survival endpoints](https://gosukehommaEX.github.io/twoCoprimary/articles/two-survival-endpoints.html)

## References

1. Homma, G. A noniterative closed-form sample size formula for clinical trials with two co-primary continuous endpoints. *Pharmaceutical Statistics*, in press.

2. Homma, G., & Yoshida, T. (2024). Sample size calculation in clinical trials with two co-primary endpoints including overdispersed count and continuous outcomes. *Pharmaceutical Statistics*, 23(1), 46-59. https://doi.org/10.1002/pst.2337

3. Homma, G., & Yoshida, T. (2025). Exact power and sample size in clinical trials with two co-primary binary endpoints. *Statistical Methods in Medical Research*, 34(11), 2183-2201. https://doi.org/10.1177/09622802251368697

4. Sozu, T., Sugimoto, T., & Hamasaki, T. (2010). Sample size determination in clinical trials with multiple co-primary binary endpoints. *Statistics in Medicine*, 29(21), 2169-2179. https://doi.org/10.1002/sim.3972

5. Sozu, T., Sugimoto, T., & Hamasaki, T. (2011). Sample size determination in superiority clinical trials with multiple co-primary correlated endpoints. *Journal of Biopharmaceutical Statistics*, 21(4), 650-668. https://doi.org/10.1080/10543406.2011.551329

6. Sozu, T., Sugimoto, T., & Hamasaki, T. (2012). Sample size determination in clinical trials with multiple co-primary endpoints including mixed continuous and binary variables. *Biometrical Journal*, 54(5), 716-729. https://doi.org/10.1002/bimj.201100221

7. Sugimoto, T., Sozu, T., & Hamasaki, T. (2012). A convenient formula for sample size calculations in clinical trials with multiple co-primary continuous endpoints. *Pharmaceutical Statistics*, 11(2), 118-128. https://doi.org/10.1002/pst.505

8. Sugimoto, T., Sozu, T., Hamasaki, T., & Evans, S. R. (2013). A logrank test-based method for sizing clinical trials with two co-primary time-to-event endpoints. *Biostatistics*, 14(3), 409-421. https://doi.org/10.1093/biostatistics/kxs057

## Citation

The package is described in an article in The R Journal. Please cite it when you use the package:

Homma, G. (2026). twoCoprimary: Sample Size and Power Calculation for Two Co-Primary Endpoints in Clinical Trials. *The R Journal*, 18(4), 309-328. https://doi.org/10.32614/RJ-2026-065

```r
citation("twoCoprimary")
```

## Getting Help

- For bug reports and feature requests, please use the [GitHub issue tracker](https://github.com/gosukehommaEX/twoCoprimary/issues)
- For questions about usage, see the [documentation website](https://gosukehommaEX.github.io/twoCoprimary/)

## License

MIT © Gosuke Homma
