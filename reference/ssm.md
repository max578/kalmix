# A linear-Gaussian state-space model

An S7 object specifying a discrete-time linear-Gaussian state-space
model, built by the constructor of the same name. The latent state of
dimension `m` evolves through a transition matrix, an optional intercept
(control input) and Gaussian process noise, and is observed through an
observation matrix, an optional observation intercept and Gaussian
observation noise: \$\$x_t = A_t\\ x\_{t-1} + c_t + w_t, \qquad w_t \sim
N(0, Q_t),\$\$ \$\$y_t = B_t\\ x_t + d_t + v_t, \qquad v_t \sim N(0,
R_t).\$\$ The intercepts default to zero, recovering the intercept-free
form; a non-zero \\c_t\\ is the standard way to give a stationary state
a non-zero long-run mean (for an AR(1) state with coefficient \\\phi\\
and mean \\\theta\\, set \\c = \theta(1 - \phi)\\).

## Usage

``` r
ssm(
  transition,
  observation,
  state_cov,
  obs_cov,
  init_state,
  init_cov,
  state_intercept = 0,
  obs_intercept = 0,
  obs_family = c("gaussian", "student_t"),
  obs_df = Inf
)
```

## Arguments

- transition:

  The state transition matrix \\A\\ (`m` by `m`), or a list of such
  matrices for a time-varying transition.

- observation:

  The observation matrix \\B\\ (`d` by `m`, where `d` is the observation
  dimension), or a list of such matrices.

- state_cov:

  The process-noise covariance \\Q\\ (`m` by `m`, symmetric positive
  semi-definite), or a list of such matrices.

- obs_cov:

  The observation-noise covariance \\R\\ (`d` by `d`, symmetric positive
  definite), or a list of such matrices.

- init_state:

  The prior mean of the initial state \\x_0\\, a numeric vector of
  length `m`.

- init_cov:

  The prior covariance of the initial state, an `m` by `m` symmetric
  positive semi-definite matrix.

- state_intercept:

  The state intercept \\c\\ (a scalar or length-`m` vector, or a list of
  such for a time-varying control input). Defaults to `0`.

- obs_intercept:

  The observation intercept \\d\\ (a scalar or length-`d` vector, or a
  list of such). Defaults to `0`.

- obs_family:

  The observation-noise family, `"gaussian"` (the default) or
  `"student_t"`. A Student-t family gives a heavy-tailed observation
  model whose filter is robust to outliers; `obs_cov` is then the t
  *scale* matrix \\R\\ rather than a covariance. See
  [`kalman_filter()`](https://max578.github.io/kalmix/reference/kalman_filter.md)
  for the recursion.

- obs_df:

  The Student-t degrees of freedom \\\nu\\ (a finite scalar greater than
  two) when `obs_family = "student_t"`; ignored, and held at `Inf`, for
  the Gaussian family.
  [`estimate_obs_df()`](https://max578.github.io/kalmix/reference/estimate_obs_df.md)
  selects it by profile likelihood. As \\\nu \to \infty\\ the Student-t
  model collapses to the Gaussian one.

## Value

An S7 object of class `ssm`.

## Details

Each of `transition`, `observation`, `state_cov` and `obs_cov` is
accepted as a single matrix (static, reused at every step) or as a list
of matrices, one per time step (time-varying). Scalars and length-`m`
vectors are promoted to matrices, so a univariate local-level model can
be written with bare numbers. Internally every system matrix is stored
as a list of one or more matrices; the filtering and smoothing
recursions index it per step.

The dimensions must be mutually consistent: with state dimension `m` and
observation dimension `d`, the transition matrices are `m` by `m`, the
observation matrices `d` by `m`, the process covariances `m` by `m`, and
the observation covariances `d` by `d`. The initial covariance is `m` by
`m`.

## References

Durbin, J. and Koopman, S. J. (2012). *Time Series Analysis by State
Space Methods*, 2nd ed. Oxford University Press.

## See also

[`kalman_filter()`](https://max578.github.io/kalmix/reference/kalman_filter.md),
[`rts_smoother()`](https://max578.github.io/kalmix/reference/rts_smoother.md),
[`mixture_filter()`](https://max578.github.io/kalmix/reference/mixture_filter.md).

Other state-space:
[`kalman_filter()`](https://max578.github.io/kalmix/reference/kalman_filter.md),
[`kalman_fit()`](https://max578.github.io/kalmix/reference/kalman_fit.md),
[`mixture_filter()`](https://max578.github.io/kalmix/reference/mixture_filter.md),
[`mixture_smoother()`](https://max578.github.io/kalmix/reference/mixture_smoother.md),
[`regime_fit()`](https://max578.github.io/kalmix/reference/regime_fit.md),
[`regime_smooth()`](https://max578.github.io/kalmix/reference/regime_smooth.md),
[`rts_fit()`](https://max578.github.io/kalmix/reference/rts_fit.md),
[`rts_smoother()`](https://max578.github.io/kalmix/reference/rts_smoother.md),
[`ssm_fit()`](https://max578.github.io/kalmix/reference/ssm_fit.md),
[`ssm_mle()`](https://max578.github.io/kalmix/reference/ssm_mle.md)

## Examples

``` r
## A local-level (random-walk-plus-noise) model written with bare numbers.
model <- ssm(
  transition = 1,
  observation = 1,
  state_cov = 0.1,
  obs_cov = 1,
  init_state = 0,
  init_cov = 10
)
model
#> <ssm>: linear-Gaussian state-space model (state 1, obs 1)
#>   transition  : static
#>   observation : static
#>   state_cov   : static
#>   obs_cov     : static

## A constant-velocity tracking model with a vector state.
velocity <- ssm(
  transition = matrix(c(1, 0, 1, 1), nrow = 2),
  observation = matrix(c(1, 0), nrow = 1),
  state_cov = diag(c(0.01, 0.01)),
  obs_cov = 1,
  init_state = c(0, 0),
  init_cov = diag(c(10, 10))
)
velocity
#> <ssm>: linear-Gaussian state-space model (state 2, obs 1)
#>   transition  : static
#>   observation : static
#>   state_cov   : static
#>   obs_cov     : static
```
