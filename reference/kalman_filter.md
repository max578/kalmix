# Kalman filter for a linear-Gaussian state-space model

Runs the closed-form forward recursion of Kalman (1960) over an
[ssm](https://max578.github.io/kalmix/reference/ssm.md). Starting from
the model's prior, each step predicts the state through the transition
and then updates it with the observation through the Kalman gain \$\$K_t
= P\_{t\|t-1} B_t^\top S_t^{-1}, \qquad S_t = B_t P\_{t\|t-1} B_t^\top +
R_t,\$\$ where \\S_t\\ is the innovation covariance. The model
log-likelihood is accumulated from the prediction error decomposition,
\$\$\log p(y\_{1:n}) = -\tfrac12 \sum_t \left( d \log 2\pi + \log\lvert
S_t\rvert + e_t^\top S_t^{-1} e_t \right),\$\$ with innovation \\e_t =
y_t - B_t x\_{t\|t-1}\\.

## Usage

``` r
kalman_filter(model, y)
```

## Arguments

- model:

  An [ssm](https://max578.github.io/kalmix/reference/ssm.md).

- y:

  A numeric vector (univariate) or `n` by `d` matrix (multivariate) of
  observations. A fully `NA` entry (row) marks a missing observation:
  the filter runs a prediction-only step there, records an `NA`
  innovation and adds nothing to the log-likelihood. Partially missing
  multivariate rows are refused.

## Value

A [kalman_fit](https://max578.github.io/kalmix/reference/kalman_fit.md).

## Details

The recursion is exact for a linear-Gaussian model. Time-varying system
matrices are honoured: a model whose `transition`, `observation`,
`state_cov` or `obs_cov` was supplied as a list of `n` matrices uses the
step-`t` matrix at step `t`.

## Assimilative causal inference

The filtering distribution \\N(x\_{t\|t}, P\_{t\|t})\\ returned here is
one of the two distributions
[`aci()`](https://max578.github.io/kalmix/reference/aci.md) compares
step by step: the time-resolved causal information is its relative
entropy from the smoothing distribution of
[`rts_smoother()`](https://max578.github.io/kalmix/reference/rts_smoother.md)
(Andreou, Chen and Bollt 2026, eq. 7). See
[`aci()`](https://max578.github.io/kalmix/reference/aci.md) and
[`causal_information_rate()`](https://max578.github.io/kalmix/reference/causal_information_rate.md).

## References

Kalman, R. E. (1960). A new approach to linear filtering and prediction
problems. *Journal of Basic Engineering*, 82(1), 35–45.

## See also

[`rts_smoother()`](https://max578.github.io/kalmix/reference/rts_smoother.md)
for the backward smoothing pass;
[`ssm()`](https://max578.github.io/kalmix/reference/ssm.md) for the
model.

Other state-space:
[`kalman_fit()`](https://max578.github.io/kalmix/reference/kalman_fit.md),
[`mixture_filter()`](https://max578.github.io/kalmix/reference/mixture_filter.md),
[`mixture_smoother()`](https://max578.github.io/kalmix/reference/mixture_smoother.md),
[`regime_fit()`](https://max578.github.io/kalmix/reference/regime_fit.md),
[`regime_smooth()`](https://max578.github.io/kalmix/reference/regime_smooth.md),
[`rts_fit()`](https://max578.github.io/kalmix/reference/rts_fit.md),
[`rts_smoother()`](https://max578.github.io/kalmix/reference/rts_smoother.md),
[`ssm()`](https://max578.github.io/kalmix/reference/ssm.md),
[`ssm_fit()`](https://max578.github.io/kalmix/reference/ssm_fit.md),
[`ssm_mle()`](https://max578.github.io/kalmix/reference/ssm_mle.md)

## Examples

``` r
## Recover a smooth signal from a noisy local-level series.
model <- ssm(
  transition = 1, observation = 1,
  state_cov = 0.01, obs_cov = 1,
  init_state = 0, init_cov = 10
)
set.seed(1)
level <- cumsum(rnorm(100, sd = 0.1))
y <- level + rnorm(100)
fit <- kalman_filter(model, y)
fit@log_lik
#> [1] -144.6366
```
