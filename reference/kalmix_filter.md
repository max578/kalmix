# Filter a regime-switching spread state (mixture Kalman)

Filters the latent mean-reverting state of a spread through a finite
Gaussian-mixture Kalman recursion, the regime-switching generalisation
of the scalar filter of Elliott, van der Hoek and Malcolm (2005). The
fitted
[spread_model](https://max578.github.io/kalmix/reference/spread_model.md)
is expanded into `n_regimes` linear-Gaussian regimes that share the
spread's mean-reversion dynamics but differ in observation noise, from
calm to turbulent; the observed spread is filtered through
[`mixture_filter()`](https://max578.github.io/kalmix/reference/mixture_filter.md),
and the returned
[regime_fit](https://max578.github.io/kalmix/reference/regime_fit.md)
carries both the filtered spread state and the posterior probability of
each volatility regime at every step.

## Usage

``` r
kalmix_filter(model, y, n_regimes = 2L, vol_multipliers = NULL)
```

## Arguments

- model:

  A
  [spread_model](https://max578.github.io/kalmix/reference/spread_model.md)
  giving the mean-reversion dynamics of the spread, as returned by
  [`ou_fit()`](https://max578.github.io/kalmix/reference/ou_fit.md).

- y:

  A numeric vector — the observed spread series to filter.

- n_regimes:

  Integer scalar — the number of volatility regimes to track. Defaults
  to `2`.

- vol_multipliers:

  A numeric vector of length `n_regimes` giving each regime's
  observation-noise multiple of the fitted spread variance, or `NULL`
  for a geometric spread from calm to turbulent. Defaults to `NULL`.

## Value

A [regime_fit](https://max578.github.io/kalmix/reference/regime_fit.md)
over the spread's volatility regimes. When `n_regimes = 1` the regime
machinery is skipped and the
[kalman_fit](https://max578.github.io/kalmix/reference/kalman_fit.md) of
a plain Kalman pass is returned instead.

## Details

The recursion runs on the package's native engine and needs no sibling
package.

The regime models operate on deviations from the fitted long-run mean:
the discrete-time Ornstein-Uhlenbeck dynamics are the plain
autoregressive contraction of \\x_t - \theta\\, so the observed spread
is de-meaned by `model@theta` before filtering and the returned state
estimates are reported back on the observed scale. A spread whose
long-run mean is far from zero is therefore tracked around \\\theta\\,
not pulled toward zero.

## References

Elliott, R. J., van der Hoek, J. and Malcolm, W. P. (2005). Pairs
trading. *Quantitative Finance*, 5(3), 271–276.

## See also

[`mixture_filter()`](https://max578.github.io/kalmix/reference/mixture_filter.md)
for the general engine;
[`ou_fit()`](https://max578.github.io/kalmix/reference/ou_fit.md) for
the model.

## Examples

``` r
x <- as.numeric(stats::arima.sim(list(ar = 0.85), n = 400))
model <- ou_fit(x)
fit <- kalmix_filter(model, x)
tail(round(fit@regime_prob, 2))
#>        [,1] [,2]
#> [395,] 0.65 0.35
#> [396,] 0.66 0.34
#> [397,] 0.63 0.37
#> [398,] 0.62 0.38
#> [399,] 0.64 0.36
#> [400,] 0.65 0.35
```
