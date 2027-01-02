# Association Parameter of a Copula for Two Survival Endpoints

Calculates the association parameter of the Clayton, Gumbel or Frank
copula that gives two survival times a specified correlation between
their cumulative hazards.

## Usage

``` r
theta2Survival(rho, copula)
```

## Arguments

- rho:

  Correlation between the cumulative hazards of the two endpoints, in
  \[0, 1)

- copula:

  Copula that joins the two survival functions: `"clayton"`, `"gumbel"`
  or `"frank"`

## Value

The association parameter, a single number. It is at least 0 for the
Clayton copula, in (0, 1\] for the Gumbel copula, and at most 0 for the
Frank copula. Independence corresponds to 0, 1 and 0, respectively.

## Details

The three copulas are parametrized as in Sugimoto et al. (2013):

- Clayton: \\C(u, v) = (u^{-\theta} + v^{-\theta} - 1)^{-1 / \theta}\\

- Gumbel: \\C(u, v) = \exp\[-\\(-\log u)^{1 / \theta} + (-\log v)^{1 /
  \theta}\\^{\theta}\]\\

- Frank: \\C(u, v) = \theta^{-1} \log\\1 + (e^{\theta u} - 1) (e^{\theta
  v} - 1) / (e^{\theta} - 1)\\\\

where \\u\\ and \\v\\ are the survival probabilities of the two
endpoints. Other software often uses \\1 / \theta\\ for the Gumbel
copula and \\-\theta\\ for the Frank copula.

The correlation is the one of Hsu and Prentice (1996), \$\$\rho =
corr\[\Lambda_1(T_1), \Lambda_2(T_2)\] = \int_0^1 \int_0^1 \frac{C(u,
v)}{u v} du dv - 1,\$\$ where \\\Lambda_j\\ is the cumulative hazard
function of the endpoint \\j\\. It does not depend on the two marginal
distributions, and it equals the correlation between the two survival
times if both are exponentially distributed. The function solves this
equation for \\\theta\\.

## References

Sugimoto, T., Sozu, T., Hamasaki, T., & Evans, S. R. (2013). A logrank
test-based method for sizing clinical trials with two co-primary
time-to-event endpoints. *Biostatistics*, 14(3), 409-421.

Hsu, L., & Prentice, R. L. (1996). On assessing the strength of
dependency between failure time variates. *Biometrika*, 83(3), 491-506.

## Examples

``` r
# Association parameters for a correlation of 0.5
theta2Survival(rho = 0.5, copula = "clayton")
#> [1] 0.6415037
theta2Survival(rho = 0.5, copula = "gumbel")
#> [1] 0.5581996
theta2Survival(rho = 0.5, copula = "frank")
#> [1] -4.729881
```
