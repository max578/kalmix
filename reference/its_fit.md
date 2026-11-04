# A single-case interrupted-time-series causal contrast

An S7 object holding the output of
[`its_causal()`](https://max578.github.io/kalmix/reference/its_causal.md):
the observed post-intervention series, the model's counterfactual
forecast and its predictive interval, the pointwise and cumulative
effects, and the average post-intervention effect with an interval.

## Usage

``` r
its_fit(
  time = numeric(0),
  observed = numeric(0),
  counterfactual = numeric(0),
  counterfactual_lower = numeric(0),
  counterfactual_upper = numeric(0),
  pointwise_effect = numeric(0),
  cumulative_effect = numeric(0),
  avg_effect = numeric(0),
  avg_effect_lower = numeric(0),
  avg_effect_upper = numeric(0),
  level = numeric(0)
)
```

## Arguments

- time:

  A numeric or integer vector of the post-intervention time indices.

- observed:

  A numeric vector of the observed post-intervention values.

- counterfactual:

  A numeric vector of the forecast counterfactual.

- counterfactual_lower, counterfactual_upper:

  Numeric vectors — the predictive-interval bounds of the
  counterfactual.

- pointwise_effect:

  A numeric vector — observed minus counterfactual.

- cumulative_effect:

  A numeric vector — the running sum of the pointwise effect.

- avg_effect:

  Numeric scalar — the average post-intervention effect.

- avg_effect_lower, avg_effect_upper:

  Numeric scalars — the interval on the average effect.

- level:

  Numeric scalar — the interval coverage used.

## Value

An S7 object of class `its_fit`.

## See also

Other causal:
[`aci()`](https://max578.github.io/kalmix/reference/aci.md),
[`aci_fit()`](https://max578.github.io/kalmix/reference/aci_fit.md),
[`causal_information_rate()`](https://max578.github.io/kalmix/reference/causal_information_rate.md),
[`estimate_obs_df()`](https://max578.github.io/kalmix/reference/estimate_obs_df.md),
[`innov_diag()`](https://max578.github.io/kalmix/reference/innov_diag.md),
[`innovation_diagnostics()`](https://max578.github.io/kalmix/reference/innovation_diagnostics.md),
[`its_causal()`](https://max578.github.io/kalmix/reference/its_causal.md)
