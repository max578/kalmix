# Single-case interrupted-time-series causal effect

Estimates the causal effect of an intervention on a single time series
by contrasting the observed post-intervention path with the
counterfactual a state-space model forecasts from the pre-intervention
segment. A local-level or local-linear-trend
[ssm](https://max578.github.io/kalmix/reference/ssm.md) is fitted to
`x[1:(intervention - 1)]`, its state is projected forward across the
post-intervention window, and the observed values are differenced
against that forecast. The forecast covariance gives a predictive
interval, so the pointwise, cumulative and average effects each carry a
calibrated uncertainty band, and a genuinely null effect shows an
interval that straddles zero.

## Usage

``` r
its_causal(x, intervention, trend = FALSE, level = 0.95)
```

## Arguments

- x:

  A numeric vector — the full series, pre- and post-intervention.

- intervention:

  Integer scalar — the index of the first post-intervention observation.
  The pre-period is `x[1:(intervention - 1)]`.

- trend:

  Logical scalar — whether to use a local-linear-trend model (`TRUE`)
  rather than a local level (`FALSE`). A trend lets the counterfactual
  continue a pre-period slope. Defaults to `FALSE`.

- level:

  Numeric scalar in `(0, 1)` — the predictive-interval coverage.
  Defaults to `0.95`.

## Value

An [its_fit](https://max578.github.io/kalmix/reference/its_fit.md).

## Details

The design is the single-case (N-of-1) interrupted time series; it is
causal only under the maintained assumption that, absent the
intervention, the pre-period dynamics would have continued. That
assumption is the user's to defend; the function quantifies the contrast
it implies.

## References

Brodersen, K. H., Gallusser, F., Koehler, J., Remy, N. and Scott, S. L.
(2015). Inferring causal impact using Bayesian structural time-series
models. *Annals of Applied Statistics*, 9(1), 247–274.

## See also

[`ssm()`](https://max578.github.io/kalmix/reference/ssm.md),
[`kalman_filter()`](https://max578.github.io/kalmix/reference/kalman_filter.md).

Other causal:
[`aci()`](https://max578.github.io/kalmix/reference/aci.md),
[`aci_fit()`](https://max578.github.io/kalmix/reference/aci_fit.md),
[`causal_information_rate()`](https://max578.github.io/kalmix/reference/causal_information_rate.md),
[`estimate_obs_df()`](https://max578.github.io/kalmix/reference/estimate_obs_df.md),
[`innov_diag()`](https://max578.github.io/kalmix/reference/innov_diag.md),
[`innovation_diagnostics()`](https://max578.github.io/kalmix/reference/innovation_diagnostics.md),
[`its_fit()`](https://max578.github.io/kalmix/reference/its_fit.md)

## Examples

``` r
## A series with a genuine post-intervention lift of about +3.
set.seed(1)
pre <- cumsum(rnorm(60, sd = 0.2))
post <- pre[60] + cumsum(rnorm(40, sd = 0.2)) + 3
x <- c(pre, post)
fit <- its_causal(x, intervention = 61L)
fit@avg_effect
#> [1] 3.680657
```
