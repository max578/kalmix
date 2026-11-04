# A regime-switching smoother pass

An S7 object holding the output of
[`mixture_smoother()`](https://max578.github.io/kalmix/reference/mixture_smoother.md):
the smoothed regime probabilities and the collapsed smoothed state
moments, each conditioning on the whole observed series.

## Usage

``` r
regime_smooth(
  smoothed_prob = numeric(0),
  smoothed_mean = numeric(0),
  smoothed_cov = list(),
  log_lik = numeric(0),
  n_regimes = integer(0)
)
```

## Arguments

- smoothed_prob:

  An `n` by `k` matrix of smoothed regime probabilities, row `t` summing
  to one.

- smoothed_mean:

  An `n` by `m` matrix of collapsed smoothed state means.

- smoothed_cov:

  A list of `n` collapsed smoothed state covariances.

- log_lik:

  Numeric scalar — the mixture model log-likelihood, carried through
  from the forward pass.

- n_regimes:

  Integer scalar — the number of regimes `k`.

## Value

An S7 object of class `regime_smooth`.

## See also

Other state-space:
[`kalman_filter()`](https://max578.github.io/kalmix/reference/kalman_filter.md),
[`kalman_fit()`](https://max578.github.io/kalmix/reference/kalman_fit.md),
[`mixture_filter()`](https://max578.github.io/kalmix/reference/mixture_filter.md),
[`mixture_smoother()`](https://max578.github.io/kalmix/reference/mixture_smoother.md),
[`regime_fit()`](https://max578.github.io/kalmix/reference/regime_fit.md),
[`rts_fit()`](https://max578.github.io/kalmix/reference/rts_fit.md),
[`rts_smoother()`](https://max578.github.io/kalmix/reference/rts_smoother.md),
[`ssm()`](https://max578.github.io/kalmix/reference/ssm.md),
[`ssm_fit()`](https://max578.github.io/kalmix/reference/ssm_fit.md),
[`ssm_mle()`](https://max578.github.io/kalmix/reference/ssm_mle.md)
