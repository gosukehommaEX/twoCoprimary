# Effect Size Ratio Above Which the Correlation Hardly Matters

Calculates the smallest ratio of the two standardized effect sizes for
which a nonnegative correlation between two co-primary continuous
endpoints cannot reduce the sample size, compared with a correlation of
zero, by more than a chosen tolerance.

## Usage

``` r
kappastar2Continuous(epsilon, alpha, beta)
```

## Arguments

- epsilon:

  Tolerance for the reduction of the sample size, in (0, 1), for example
  0.05 for 5%

- alpha:

  One-sided significance level (typically 0.025 or 0.05)

- beta:

  Target type II error rate (typically 0.1 or 0.2)

## Value

The threshold \\\kappa^\*\\, a number of at least 1. For every ratio
\\\kappa \geq \kappa^\*\\ of the larger to the smaller standardized
effect size,
[`rmax2Continuous`](https://gosukehommaex.github.io/twoCoprimary/reference/rmax2Continuous.md)
is at most `epsilon`.

## Details

The threshold is the inverse of
[`rmax2Continuous`](https://gosukehommaex.github.io/twoCoprimary/reference/rmax2Continuous.md)
in \\\kappa\\ and has the explicit form \$\$\kappa^\* =
\frac{z\_\alpha + \Phi^{-1}\[(1 - \beta) / \Phi(\lambda\_\epsilon -
z\_\alpha)\]}{\lambda\_\epsilon}, \quad \lambda\_\epsilon =
\frac{z\_\alpha + z\_\beta}{\sqrt{1 - \epsilon}}.\$\$ When `epsilon` is
at least the maximum reduction rate at \\\kappa = 1\\, every ratio
satisfies the tolerance and the threshold is 1.

If the ratio of a design exceeds the threshold, planning the trial with
a correlation of zero costs at most the fraction `epsilon` of the sample
size, whatever the true nonnegative correlation is.

## References

Homma, G. A noniterative closed-form sample size formula for clinical
trials with two co-primary continuous endpoints. *Pharmaceutical
Statistics*, in press.

## See also

[`rmax2Continuous`](https://gosukehommaex.github.io/twoCoprimary/reference/rmax2Continuous.md),
[`ss2Continuous`](https://gosukehommaex.github.io/twoCoprimary/reference/ss2Continuous.md)

## Examples

``` r
# Tolerance of 5% at 80% power: about 1.37
kappastar2Continuous(epsilon = 0.05, alpha = 0.025, beta = 0.2)
#> [1] 1.36926

# Tolerance of 5% at 90% power: about 1.24
kappastar2Continuous(epsilon = 0.05, alpha = 0.025, beta = 0.1)
#> [1] 1.239413
```
