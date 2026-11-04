# Build a cointegration spread from two price series

Forms the spread `a - alpha - beta * b` whose stationarity underlies a
pairs trade, where `beta` is the ordinary-least-squares hedge ratio of
`a` on `b` and `alpha` the intercept. The hedge ratio and intercept are
attached to the result as attributes.

## Usage

``` r
spread_series(a, b, intercept = TRUE)
```

## Arguments

- a:

  Numeric vector — the first asset's price (or log-price) series.

- b:

  Numeric vector — the second asset's series, the same length as `a`.

- intercept:

  Logical scalar — whether to include an intercept in the hedge
  regression. Defaults to `TRUE`.

## Value

A numeric vector of the same length as `a`, the spread, carrying
`hedge_ratio` and `intercept` attributes.

## See also

Other spread:
[`ou_fit()`](https://max578.github.io/kalmix/reference/ou_fit.md)

## Examples

``` r
set.seed(1)
b <- cumsum(stats::rnorm(300))
a <- 2 * b + stats::rnorm(300)
s <- spread_series(a, b)
attr(s, "hedge_ratio")
#> [1] 1.985062
```
