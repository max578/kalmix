# A maximum-likelihood ssm fit

An S7 object holding the output of
[`ssm_fit()`](https://max578.github.io/kalmix/reference/ssm_fit.md): the
fitted [ssm](https://max578.github.io/kalmix/reference/ssm.md) (ready
for every verb that accepts one), the maximised log-likelihood, the
estimates and standard errors of the estimated entries, and the
optimiser diagnostics.

## Usage

``` r
ssm_mle(
  model = ssm(),
  log_lik = numeric(0),
  estimates = list(),
  std_errors = list(),
  convergence = integer(0),
  n_start = integer(0),
  start_log_lik = numeric(0)
)
```

## Arguments

- model:

  The fitted [ssm](https://max578.github.io/kalmix/reference/ssm.md).

- log_lik:

  Numeric scalar — the maximised prediction-error log-likelihood.

- estimates:

  A named list of the estimated matrices (`state_cov`, `obs_cov` and,
  when requested, `transition`).

- std_errors:

  A named list matching `estimates`, each entry a matrix of delta-method
  standard errors for the corresponding estimates.

- convergence:

  Integer scalar — the
  [`stats::optim()`](https://rdrr.io/r/stats/optim.html) convergence
  code of the winning start (`0` means converged).

- n_start:

  Integer scalar — the number of optimisation starts run.

- start_log_lik:

  A numeric vector with the best log-likelihood reached from each start.

## Value

An S7 object of class `ssm_mle`.

## See also

Other state-space:
[`kalman_filter()`](https://max578.github.io/kalmix/reference/kalman_filter.md),
[`kalman_fit()`](https://max578.github.io/kalmix/reference/kalman_fit.md),
[`mixture_filter()`](https://max578.github.io/kalmix/reference/mixture_filter.md),
[`mixture_smoother()`](https://max578.github.io/kalmix/reference/mixture_smoother.md),
[`regime_fit()`](https://max578.github.io/kalmix/reference/regime_fit.md),
[`regime_smooth()`](https://max578.github.io/kalmix/reference/regime_smooth.md),
[`rts_fit()`](https://max578.github.io/kalmix/reference/rts_fit.md),
[`rts_smoother()`](https://max578.github.io/kalmix/reference/rts_smoother.md),
[`ssm()`](https://max578.github.io/kalmix/reference/ssm.md),
[`ssm_fit()`](https://max578.github.io/kalmix/reference/ssm_fit.md)
