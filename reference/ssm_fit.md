# Fit ssm noise parameters by maximum likelihood

Estimates the process covariance, the observation covariance and
(optionally) the transition matrix of an
[ssm](https://max578.github.io/kalmix/reference/ssm.md) by maximising
the prediction-error log-likelihood of
[`kalman_filter()`](https://max578.github.io/kalmix/reference/kalman_filter.md)
with [`stats::optim()`](https://rdrr.io/r/stats/optim.html). The
supplied model is the template: its non-estimated components, its prior
and its observation family are kept as given, and its current values
seed the first optimisation start.

## Usage

``` r
ssm_fit(
  model,
  y,
  estimate = c("state_cov", "obs_cov"),
  transition = FALSE,
  n_start = 3L,
  control = list()
)
```

## Arguments

- model:

  An [ssm](https://max578.github.io/kalmix/reference/ssm.md) — the
  template supplying structure, prior, family and starting values.
  Estimated components must be time-invariant.

- y:

  A numeric vector or `n` by `d` matrix of observations (`NA` rows
  allowed).

- estimate:

  A character vector naming the components to estimate, from
  `"state_cov"` and `"obs_cov"`. Defaults to both.

- transition:

  Logical scalar — whether to estimate the transition matrix as well
  (unconstrained; a fit whose spectral radius reaches one is reported
  with a warning). Defaults to `FALSE`.

- n_start:

  Integer scalar — the number of optimisation starts. Defaults to `3`.

- control:

  A list passed to
  [`stats::optim()`](https://rdrr.io/r/stats/optim.html)'s `control`
  argument.

## Value

An [ssm_mle](https://max578.github.io/kalmix/reference/ssm_mle.md).

## Details

Covariances are optimised through their log-Cholesky factors (the
logarithm of the factor's diagonal, the off-diagonal entries free), so
the search is unconstrained and every iterate is a valid covariance. The
fit is repeated from `n_start` starts (the template plus a deterministic
ladder of log-scale shifts, so no seed is involved) and the best optimum
is kept, guarding against local optima at a modest cost. Standard errors
are read from the numerical Hessian at the optimum and mapped to the
covariance entries by a numerical delta method; they are asymptotic and
can be optimistic on short series, where the likelihood separates the
two noise sources weakly (a wide interval there is a finding about the
data, not a defect of the fit).

Missing observations (fully `NA` rows) are handled by the filter as
prediction-only steps, so a gappy series can be fitted directly. Under a
Student-t observation family the same machinery maximises the robust
filter's likelihood at the template's fixed degrees of freedom; combine
with
[`estimate_obs_df()`](https://max578.github.io/kalmix/reference/estimate_obs_df.md)
to choose the degrees of freedom.

## References

Harvey, A. C. (1989). *Forecasting, Structural Time Series Models and
the Kalman Filter*. Cambridge University Press. (Prediction-error
decomposition maximum likelihood.)

Durbin, J. and Koopman, S. J. (2012). *Time Series Analysis by State
Space Methods*. 2nd ed. Oxford University Press.

## See also

[`kalman_filter()`](https://max578.github.io/kalmix/reference/kalman_filter.md)
for the likelihood;
[`estimate_obs_df()`](https://max578.github.io/kalmix/reference/estimate_obs_df.md)
for the Student-t degrees of freedom;
[`ssm()`](https://max578.github.io/kalmix/reference/ssm.md) for the
template.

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
[`ssm_mle()`](https://max578.github.io/kalmix/reference/ssm_mle.md)

## Examples

``` r
## Recover the noise split of a local-level series. One start keeps the
## example fast; the default multi-start is the safer everyday setting.
set.seed(1)
level <- cumsum(rnorm(150, sd = 0.5))
y <- level + rnorm(150)
template <- ssm(
  transition = 1, observation = 1, state_cov = 1, obs_cov = 1,
  init_state = y[1], init_cov = 10
)
fit <- ssm_fit(template, y, n_start = 1L)
fit@estimates$state_cov
#>           [,1]
#> [1,] 0.1572074
fit@estimates$obs_cov
#>          [,1]
#> [1,] 1.121456
```
