# Mean-reversion half-life of a spread model

Returns the time for a deviation from the long-run mean to halve in
expectation, \\\log 2 / \kappa\\, in the time units of the fit.

## Usage

``` r
half_life(model)
```

## Arguments

- model:

  A
  [spread_model](https://max578.github.io/kalmix/reference/spread_model.md).

## Value

Numeric scalar.

## See also

Other classes:
[`spread_model()`](https://max578.github.io/kalmix/reference/spread_model.md)

## Examples

``` r
x <- as.numeric(stats::arima.sim(list(ar = 0.8), n = 500))
half_life(ou_fit(x))
#> [1] 3.358609
```
