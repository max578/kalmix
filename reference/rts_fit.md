# A Rauch-Tung-Striebel smoother pass

An S7 object holding the output of a backward RTS smoothing pass, as
returned by
[`rts_smoother()`](https://max578.github.io/kalmix/reference/rts_smoother.md).
Each smoothed quantity conditions on the whole observed series, \\E\[x_t
\mid y\_{1:n}\]\\ and its covariance.

## Usage

``` r
rts_fit(
  smoothed_mean = numeric(0),
  smoothed_cov = list(),
  log_lik = numeric(0),
  model = ssm()
)
```

## Arguments

- smoothed_mean:

  An `n` by `m` matrix of smoothed state means.

- smoothed_cov:

  A list of `n` smoothed state covariances.

- log_lik:

  Numeric scalar — the model log-likelihood (carried through from the
  filter pass for convenience).

- model:

  The [ssm](https://max578.github.io/kalmix/reference/ssm.md) that was
  smoothed.

## Value

An S7 object of class `rts_fit`.

## See also

Other state-space:
[`kalman_filter()`](https://max578.github.io/kalmix/reference/kalman_filter.md),
[`kalman_fit()`](https://max578.github.io/kalmix/reference/kalman_fit.md),
[`mixture_filter()`](https://max578.github.io/kalmix/reference/mixture_filter.md),
[`mixture_smoother()`](https://max578.github.io/kalmix/reference/mixture_smoother.md),
[`regime_fit()`](https://max578.github.io/kalmix/reference/regime_fit.md),
[`regime_smooth()`](https://max578.github.io/kalmix/reference/regime_smooth.md),
[`rts_smoother()`](https://max578.github.io/kalmix/reference/rts_smoother.md),
[`ssm()`](https://max578.github.io/kalmix/reference/ssm.md),
[`ssm_fit()`](https://max578.github.io/kalmix/reference/ssm_fit.md),
[`ssm_mle()`](https://max578.github.io/kalmix/reference/ssm_mle.md)
