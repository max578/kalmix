# A regime-switching mixture filter pass

An S7 object holding the output of
[`mixture_filter()`](https://max578.github.io/kalmix/reference/mixture_filter.md).
The regime probabilities give the filtered posterior over which regime
is active at each step; the collapsed state mean and covariance are the
mixture-marginalised state estimate.

## Usage

``` r
regime_fit(
  regime_prob = numeric(0),
  state_mean = numeric(0),
  state_cov = list(),
  innovation = numeric(0),
  innovation_cov = list(),
  innovation_pit = numeric(0),
  log_lik = numeric(0),
  n_regimes = integer(0)
)
```

## Arguments

- regime_prob:

  An `n` by `k` matrix of filtered regime probabilities, row `t` summing
  to one over the `k` regimes.

- state_mean:

  An `n` by `m` matrix of collapsed (mixture-marginalised) state means.

- state_cov:

  A list of `n` collapsed state covariances.

- innovation:

  An `n` by `d` matrix of collapsed one-step innovations: the
  observation minus the mixture predictive mean under the chain-prior
  regime weights (`NA` at a missing observation).

- innovation_cov:

  A list of `n` collapsed one-step predictive covariances matching
  `innovation`.

- innovation_pit:

  For a univariate series, the length-`n` probability-integral transform
  of each observation under its one-step mixture predictive (`NA` at a
  missing observation; empty for `d > 1`). This is the exact reference
  for the adequacy diagnostics, where the collapsed Gaussian would
  wrongly fail a well-specified mixture.

- log_lik:

  Numeric scalar — the mixture model log-likelihood.

- n_regimes:

  Integer scalar — the number of regimes `k`.

## Value

An S7 object of class `regime_fit`.

## See also

Other state-space:
[`kalman_filter()`](https://max578.github.io/kalmix/reference/kalman_filter.md),
[`kalman_fit()`](https://max578.github.io/kalmix/reference/kalman_fit.md),
[`mixture_filter()`](https://max578.github.io/kalmix/reference/mixture_filter.md),
[`mixture_smoother()`](https://max578.github.io/kalmix/reference/mixture_smoother.md),
[`regime_smooth()`](https://max578.github.io/kalmix/reference/regime_smooth.md),
[`rts_fit()`](https://max578.github.io/kalmix/reference/rts_fit.md),
[`rts_smoother()`](https://max578.github.io/kalmix/reference/rts_smoother.md),
[`ssm()`](https://max578.github.io/kalmix/reference/ssm.md),
[`ssm_fit()`](https://max578.github.io/kalmix/reference/ssm_fit.md),
[`ssm_mle()`](https://max578.github.io/kalmix/reference/ssm_mle.md)
