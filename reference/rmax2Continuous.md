# Maximum Reduction Rate of the Sample Size Due to Correlation

Calculates the largest relative reduction of the sample size, compared
with a correlation of zero, that a nonnegative correlation between two
co-primary continuous endpoints can bring.

## Usage

``` r
rmax2Continuous(kappa, alpha, beta)
```

## Arguments

- kappa:

  Ratio of the larger to the smaller standardized effect size (kappa \>=
  1)

- alpha:

  One-sided significance level (typically 0.025 or 0.05)

- beta:

  Target type II error rate (typically 0.1 or 0.2)

## Value

The maximum reduction rate, a number in \\\[0, 1)\\. For example, 0.05
means that no nonnegative correlation reduces the sample size by more
than 5%.

## Details

For known variances, the sample size is proportional to \\\lambda^2\\,
where \\\lambda\\ is the non-centrality parameter of the endpoint with
the smaller standardized effect size at which the co-primary power
attains its target. As the correlation approaches one, the power
approaches that of this endpoint alone, and \\\lambda\\ decreases to
\\z\_\alpha + z\_\beta\\. At a correlation of zero, \\\lambda(0)\\
solves \$\$\Phi(\lambda - z\_\alpha) \Phi(\kappa \lambda - z\_\alpha) =
1 - \beta.\$\$ The maximum reduction rate is \$\$R\_{\max}(\kappa,
\beta) = 1 - \frac{(z\_\alpha + z\_\beta)^2} {\lambda(0)^2}.\$\$ It is
largest at \\\kappa = 1\\ and decreases as \\\kappa\\ increases. It
refers to the sample size before rounding up to an integer.

The target power \\1 - \beta\\ must exceed \\\alpha\\, because
\\z\_\alpha + z\_\beta\\ is not positive otherwise.

## References

Homma, G. A noniterative closed-form sample size formula for clinical
trials with two co-primary continuous endpoints. *Pharmaceutical
Statistics*, in press.

## See also

[`kappastar2Continuous`](https://gosukehommaex.github.io/twoCoprimary/reference/kappastar2Continuous.md),
[`ss2Continuous`](https://gosukehommaex.github.io/twoCoprimary/reference/ss2Continuous.md)

## Examples

``` r
# Equal standardized effect sizes: at most about 24%
rmax2Continuous(kappa = 1, alpha = 0.025, beta = 0.2)
#> [1] 0.238459

# The larger effect size is 1.5 times the smaller one: at most about 2%
rmax2Continuous(kappa = 1.5, alpha = 0.025, beta = 0.2)
#> [1] 0.02259105
```
