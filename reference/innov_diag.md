# Innovation diagnostics for a fitted state-space model

An S7 object holding the model-adequacy diagnostics of
[`innovation_diagnostics()`](https://max578.github.io/kalmix/reference/innovation_diagnostics.md):
the standardised one-step-ahead innovations and the three residual tests
read off them – whiteness, scale calibration and normality – together
with the combined adequacy verdict.

## Usage

``` r
innov_diag(
  standardised = numeric(0),
  whiteness_p = NA_real_,
  calibration_p = NA_real_,
  normality_p = NA_real_,
  p_value = NA_real_,
  adequate = NA,
  alpha = 0.05,
  lags = NA_integer_,
  n_obs = NA_integer_,
  obs_dim = NA_integer_,
  obs_family = "gaussian",
  reason = NA_character_
)
```

## Arguments

- standardised:

  An `n` by `d` matrix of standardised innovations.

- whiteness_p:

  Numeric scalar – the Ljung-Box whiteness p-value, Bonferroni-combined
  across the observation dimensions.

- calibration_p:

  Numeric scalar – the two-sided p-value of the
  normalised-innovation-squared scale test.

- normality_p:

  Numeric scalar – the Jarque-Bera normality p-value of the pooled
  standardised innovations.

- p_value:

  Numeric scalar – the combined adequacy p-value, the Bonferroni minimum
  across the three test families.

- adequate:

  Logical scalar – `TRUE` when no test rejects at `alpha`, `FALSE` when
  the model is rejected, `NA` when there is too little data to judge.

- alpha:

  Numeric scalar – the per-battery significance level.

- lags:

  Integer scalar – the Ljung-Box lag.

- n_obs:

  Integer scalar – the series length.

- obs_dim:

  Integer scalar – the observation dimension.

- obs_family:

  Character scalar – the observation-noise family the diagnostics were
  taken under (`"gaussian"` or `"student_t"`), which selects the
  reference distribution of the scale and family-fit tests.

- reason:

  Character scalar – a short label for the verdict (`"adequate"`,
  `"model_inadequate"` or `"insufficient_data"`).

## Value

An S7 object of class `innov_diag`.

## See also

Other causal:
[`aci()`](https://max578.github.io/kalmix/reference/aci.md),
[`aci_fit()`](https://max578.github.io/kalmix/reference/aci_fit.md),
[`causal_information_rate()`](https://max578.github.io/kalmix/reference/causal_information_rate.md),
[`estimate_obs_df()`](https://max578.github.io/kalmix/reference/estimate_obs_df.md),
[`innovation_diagnostics()`](https://max578.github.io/kalmix/reference/innovation_diagnostics.md),
[`its_causal()`](https://max578.github.io/kalmix/reference/its_causal.md),
[`its_fit()`](https://max578.github.io/kalmix/reference/its_fit.md)
