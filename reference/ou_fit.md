# Fit Ornstein-Uhlenbeck mean reversion to a spread

Estimates the mean-reverting (Ornstein-Uhlenbeck) dynamics of a spread
by fitting the exact discrete-time autoregression \$\$X_t = a + b\\
X\_{t-1} + \varepsilon_t,\$\$ then mapping the autoregressive
coefficients back to the continuous-time parameters: \\\kappa =
-\log(b)/\Delta t\\, \\\theta = a/(1-b)\\, and \\\sigma^2 = 2\kappa\\
\mathrm{Var}(\varepsilon) / (1 - b^2)\\.

## Usage

``` r
ou_fit(x, dt = 1)
```

## Arguments

- x:

  Numeric vector — the spread series (for example from
  [`spread_series()`](https://max578.github.io/kalmix/reference/spread_series.md)).

- dt:

  Numeric scalar — the sampling interval, in the time units the reported
  `kappa` should use. Defaults to `1`.

## Value

A
[spread_model](https://max578.github.io/kalmix/reference/spread_model.md).

## Details

A spread that is not mean-reverting has an autoregressive coefficient
outside `(0, 1)`; the function refuses such a series rather than report
a meaningless negative half-life.

## See also

Other spread:
[`spread_series()`](https://max578.github.io/kalmix/reference/spread_series.md)

## Examples

``` r
x <- as.numeric(stats::arima.sim(list(ar = 0.85), n = 800))
ou_fit(x)
#> <spread_model>: Ornstein-Uhlenbeck (n = 800, dt = 1)
#>   kappa (reversion) : 0.22155
#>   theta (long mean) : -0.02305
#>   sigma (vol)       : 1.16881
#>   half-life         : 3.129
```
