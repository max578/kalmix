# A Kalman filter pass

An S7 object holding the output of a forward Kalman pass over an
[ssm](https://max578.github.io/kalmix/reference/ssm.md), as returned by
[`kalman_filter()`](https://max578.github.io/kalmix/reference/kalman_filter.md).
The filtered quantities condition on observations up to and including
each step; the predicted quantities condition on observations strictly
before it. The innovations and their covariances are retained because
the log-likelihood and the interrupted-time-series contrast are read off
them.

## Usage

``` r
kalman_fit(
  filtered_mean = numeric(0),
  filtered_cov = list(),
  predicted_mean = numeric(0),
  predicted_cov = list(),
  innovation = numeric(0),
  innovation_cov = list(),
  log_lik = numeric(0),
  model = ssm()
)
```

## Arguments

- filtered_mean:

  An `n` by `m` matrix of filtered state means, row `t` being \\E\[x_t
  \mid y\_{1:t}\]\\.

- filtered_cov:

  A list of `n` filtered state covariances.

- predicted_mean:

  An `n` by `m` matrix of one-step-ahead predicted state means, row `t`
  being \\E\[x_t \mid y\_{1:t-1}\]\\.

- predicted_cov:

  A list of `n` one-step-ahead predicted state covariances.

- innovation:

  An `n` by `d` matrix of innovations (prediction errors).

- innovation_cov:

  A list of `n` innovation covariances.

- log_lik:

  Numeric scalar — the model log-likelihood from the prediction error
  decomposition.

- model:

  The [ssm](https://max578.github.io/kalmix/reference/ssm.md) that was
  filtered.

## Value

An S7 object of class `kalman_fit`.

## See also

Other state-space:
[`kalman_filter()`](https://max578.github.io/kalmix/reference/kalman_filter.md),
[`mixture_filter()`](https://max578.github.io/kalmix/reference/mixture_filter.md),
[`mixture_smoother()`](https://max578.github.io/kalmix/reference/mixture_smoother.md),
[`regime_fit()`](https://max578.github.io/kalmix/reference/regime_fit.md),
[`regime_smooth()`](https://max578.github.io/kalmix/reference/regime_smooth.md),
[`rts_fit()`](https://max578.github.io/kalmix/reference/rts_fit.md),
[`rts_smoother()`](https://max578.github.io/kalmix/reference/rts_smoother.md),
[`ssm()`](https://max578.github.io/kalmix/reference/ssm.md),
[`ssm_fit()`](https://max578.github.io/kalmix/reference/ssm_fit.md),
[`ssm_mle()`](https://max578.github.io/kalmix/reference/ssm_mle.md)
