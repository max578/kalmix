# An Assimilative Causal Inference read-out

An S7 object holding the output of
[`aci()`](https://max578.github.io/kalmix/reference/aci.md): the
per-step causal information series, its time aggregate (the mean causal
information), the objective causal information rate and the implied
decision lead-time, alongside the filter and smoother passes the
read-out was computed from.

## Usage

``` r
aci_fit(
  causal_information = numeric(0),
  mean_causal_information = numeric(0),
  causal_information_rate = NA_real_,
  lead_time = NA_real_,
  dt = 1,
  filter = NULL,
  smoother = NULL,
  grounding = "ungrounded",
  grounding_reason = NA_character_,
  adequacy = NULL,
  censored = FALSE,
  monotone = NA,
  anchors = data.frame()
)
```

## Arguments

- causal_information:

  A numeric vector of length `n` – the per-step causal information
  series \\I_t\\, the smoother-from-filter relative entropy at each
  step.

- mean_causal_information:

  Numeric scalar – the time-average of `causal_information`, a single
  summary of how much the future informs the state over the series.

- causal_information_rate:

  Numeric scalar – the objective, threshold-free causal information rate
  (a lead-time in the time units of the series), or `NA_real_` if it was
  not requested.

- lead_time:

  Numeric scalar – the decision lead-time, an alias of the causal
  information rate in time units, or `NA_real_` if not requested.

- dt:

  Numeric scalar – the sampling interval the lead-time is expressed in.
  Defaults to `1`, so the lead-time is in steps.

- filter:

  The forward pass the read-out was computed from: a
  [kalman_fit](https://max578.github.io/kalmix/reference/kalman_fit.md),
  or a
  [regime_fit](https://max578.github.io/kalmix/reference/regime_fit.md)
  for a regime-switching model.

- smoother:

  The smoothing pass: an
  [rts_fit](https://max578.github.io/kalmix/reference/rts_fit.md), or a
  [regime_smooth](https://max578.github.io/kalmix/reference/regime_smooth.md)
  for a regime-switching model.

- grounding:

  Character scalar – the grounding token of the causal verdict,
  `"grounded"` or `"ungrounded"`; see the token definitions in
  [`innovation_diagnostics()`](https://max578.github.io/kalmix/reference/innovation_diagnostics.md).

- grounding_reason:

  Character scalar – a short label for why the verdict carries that
  token (`"grounded"`, `"mechanism_unverified"`, `"model_inadequate"` or
  `"insufficient_data"`).

- adequacy:

  The
  [innov_diag](https://max578.github.io/kalmix/reference/innov_diag.md)
  model-adequacy diagnostics the grounding was read from.

- censored:

  Logical scalar – whether any lead-time anchor was right-censored, that
  is whether its future window ran past the end of the record or its
  divergence profile had not decayed by the last lag it could be
  evaluated at. A censored lead-time is a lower bound, not an estimate,
  and degrades the grounding token.

- monotone:

  Logical scalar – whether every anchor's divergence profile decreases
  with lag, the condition under which the efficient and exact range
  functionals are the same functional.

- anchors:

  A data frame with one row per lead-time anchor, as returned in
  `attr(, "anchors")` by
  [`causal_information_rate()`](https://max578.github.io/kalmix/reference/causal_information_rate.md):
  each anchor's range and whether it was censored, truncated by the end
  of the record or undecayed at its last lag. Empty when the lead-time
  was not requested.

## Value

An S7 object of class `aci_fit`.

## Details

The causal information at step `t` is the relative entropy of the
smoothing distribution from the filtering distribution of the latent
state, \$\$I_t = D\_{\mathrm{KL}}\\\left( N(x\_{t\mid n}, P\_{t\mid n})
\\\Vert\\ N(x\_{t\mid t}, P\_{t\mid t}) \right),\$\$ the information the
future of the series adds to the present estimate of the state. It is
non-negative and zero only where the future is uninformative about the
state at `t`.

## See also

Other causal:
[`aci()`](https://max578.github.io/kalmix/reference/aci.md),
[`causal_information_rate()`](https://max578.github.io/kalmix/reference/causal_information_rate.md),
[`estimate_obs_df()`](https://max578.github.io/kalmix/reference/estimate_obs_df.md),
[`innov_diag()`](https://max578.github.io/kalmix/reference/innov_diag.md),
[`innovation_diagnostics()`](https://max578.github.io/kalmix/reference/innovation_diagnostics.md),
[`its_causal()`](https://max578.github.io/kalmix/reference/its_causal.md),
[`its_fit()`](https://max578.github.io/kalmix/reference/its_fit.md)
