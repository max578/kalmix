# Choose the Student-t degrees of freedom by profile likelihood

Profiles the one-step-ahead predictive log-likelihood of a state-space
model over a grid of Student-t degrees of freedom and returns the
maximiser. The grid includes `Inf` (the Gaussian model), so a series
whose innovations are not heavy-tailed selects `Inf` and the model
collapses to the linear-Gaussian filter – the estimator never imposes
heavy tails that the data do not show.

## Usage

``` r
estimate_obs_df(
  model,
  y,
  df_grid = c(3, 4, 5, 7, 10, 15, 30, Inf),
  lrt_margin = stats::qchisq(0.95, 1)/2
)
```

## Arguments

- model:

  An [ssm](https://max578.github.io/kalmix/reference/ssm.md) giving the
  dynamics and the observation scale. Its own `obs_family` is ignored;
  each grid value is evaluated on a clone.

- y:

  A numeric vector or `n` by `d` matrix of observations.

- df_grid:

  A numeric vector of candidate degrees of freedom to profile over.
  Every value must exceed `2` (the
  [ssm](https://max578.github.io/kalmix/reference/ssm.md) validator
  requires a finite observation variance); may include `Inf`. Defaults
  to `c(3, 4, 5, 7, 10, 15, 30, Inf)`.

- lrt_margin:

  The parsimony margin in log-likelihood units. The Gaussian model
  (`df = Inf`) is preferred unless a finite `df` improves the
  log-likelihood by more than this much, so a finite Gaussian sample –
  whose profile peaks at a large but finite `df` by chance – still
  selects the Gaussian. Defaults to half the 95% one-degree-of-freedom
  chi-squared quantile (a likelihood-ratio test at the 5% level), about
  `1.92`.

## Value

A list with `df` (the selected degrees of freedom), `family`
(`"gaussian"` if `df` is `Inf`, else `"student_t"`), `log_lik` (the
maximised log-likelihood), `grid` (the grid evaluated) and `profile`
(the log-likelihood at each grid value).

## Details

The supplied `model` provides the dynamics (transition, process noise,
prior) and the observation *scale* `obs_cov`; only the observation
family and its degrees of freedom are varied. The log-likelihood is the
Student-t predictive density accumulated by
[`kalman_filter()`](https://max578.github.io/kalmix/reference/kalman_filter.md)
(an approximation that treats the one-step-ahead distribution as
Student-t; see
[`kalman_filter()`](https://max578.github.io/kalmix/reference/kalman_filter.md)).

## References

Roth, M., Ozkan, E. and Gustafsson, F. (2013). A Student's t filter for
heavy tailed process and measurement noise. *ICASSP*, 5770–5774.

## See also

[`ssm()`](https://max578.github.io/kalmix/reference/ssm.md) for building
the chosen model;
[`aci()`](https://max578.github.io/kalmix/reference/aci.md) for the
causal read-out the chosen family grounds.

Other causal:
[`aci()`](https://max578.github.io/kalmix/reference/aci.md),
[`aci_fit()`](https://max578.github.io/kalmix/reference/aci_fit.md),
[`causal_information_rate()`](https://max578.github.io/kalmix/reference/causal_information_rate.md),
[`innov_diag()`](https://max578.github.io/kalmix/reference/innov_diag.md),
[`innovation_diagnostics()`](https://max578.github.io/kalmix/reference/innovation_diagnostics.md),
[`its_causal()`](https://max578.github.io/kalmix/reference/its_causal.md),
[`its_fit()`](https://max578.github.io/kalmix/reference/its_fit.md)

## Examples

``` r
## A heavy-tailed series: the profile prefers a finite df over the Gaussian.
model <- ssm(
  transition = 1, observation = 1,
  state_cov = 0.04, obs_cov = 1,
  init_state = 0, init_cov = 10
)
set.seed(1)
level <- cumsum(rnorm(300, sd = 0.2))
y <- level + rt(300, df = 3)
est <- estimate_obs_df(model, y)
est$df
#> [1] 3
```
