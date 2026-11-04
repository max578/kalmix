# A fitted mean-reverting spread model

An S7 object holding the Ornstein-Uhlenbeck (OU) parameters of a
cointegration spread, as returned by
[`ou_fit()`](https://max578.github.io/kalmix/reference/ou_fit.md). The
continuous-time model is \$\$dX_t = \kappa (\theta - X_t)\\ dt +
\sigma\\ dW_t,\$\$ so `kappa` is the speed of mean reversion, `theta`
the long-run mean, and `sigma` the instantaneous volatility. The
mean-reversion half-life is \\\log 2 / \kappa\\.

## Usage

``` r
spread_model(
  kappa = numeric(0),
  theta = numeric(0),
  sigma = numeric(0),
  dt = 1,
  n_obs = NA_integer_,
  hedge_ratio = NA_real_,
  call = NULL
)
```

## Arguments

- kappa:

  Numeric scalar — the mean-reversion speed (per unit time). Strictly
  positive for a mean-reverting spread.

- theta:

  Numeric scalar — the long-run mean the spread reverts to.

- sigma:

  Numeric scalar — the instantaneous volatility. Strictly positive.

- dt:

  Numeric scalar — the sampling interval the model was fitted at, in the
  same time units as `kappa`.

- n_obs:

  Integer scalar — the number of spread observations used.

- hedge_ratio:

  Numeric scalar — the cointegration hedge ratio the spread was built
  with, or `NA_real_` if the spread was supplied directly.

- call:

  The matched call to
  [`ou_fit()`](https://max578.github.io/kalmix/reference/ou_fit.md).

## Value

An S7 object of class `spread_model`.

## See also

Other classes:
[`half_life()`](https://max578.github.io/kalmix/reference/half_life.md)

## Examples

``` r
x <- as.numeric(stats::arima.sim(list(ar = 0.8), n = 500))
ou_fit(x)
#> <spread_model>: Ornstein-Uhlenbeck (n = 500, dt = 1)
#>   kappa (reversion) : 0.28885
#>   theta (long mean) : -0.21074
#>   sigma (vol)       : 1.20502
#>   half-life         : 2.400
```
