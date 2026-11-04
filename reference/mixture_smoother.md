# Regime-switching (Kim) smoother

Smooths a regime-switching series: runs the Gaussian pseudo-Bayesian
(GPB1) forward pass of
[`mixture_filter()`](https://max578.github.io/kalmix/reference/mixture_filter.md)
and the backward recursion of Kim (1994), returning the regime
probabilities and collapsed state moments conditioned on the whole
series. Smoothed regime probabilities use the future as well as the
past, so a regime that only becomes apparent in hindsight is attributed
to the steps where it held.

## Usage

``` r
mixture_smoother(models, y, transition = NULL, init_prob = NULL)
```

## Arguments

- models:

  A list of two or more
  [ssm](https://max578.github.io/kalmix/reference/ssm.md) objects, one
  per regime, sharing a common state and observation dimension.

- y:

  A numeric vector or `n` by `d` matrix of observations (fully `NA` rows
  allowed).

- transition:

  A `k` by `k` regime-transition probability matrix, or `NULL` for the
  sticky default of
  [`mixture_filter()`](https://max578.github.io/kalmix/reference/mixture_filter.md).
  Defaults to `NULL`.

- init_prob:

  A length-`k` vector of initial regime probabilities, or `NULL` for
  uniform. Defaults to `NULL`.

## Value

A
[regime_smooth](https://max578.github.io/kalmix/reference/regime_smooth.md).

## Details

Each backward step collapses a Gaussian mixture to one Gaussian per
regime under the smoothed pair weights, mirroring the forward collapse,
so the smoother is the standard approximation for Markov-switching
state-space models rather than the (exponentially costly) exact mixture
smoother. Missing observations are handled by the forward pass as
prediction-only steps and flow through the backward pass unchanged.

## References

Kim, C.-J. (1994). Dynamic linear models with Markov-switching. *Journal
of Econometrics*, 60(1–2), 1–22.

## See also

[`mixture_filter()`](https://max578.github.io/kalmix/reference/mixture_filter.md)
for the forward pass;
[`rts_smoother()`](https://max578.github.io/kalmix/reference/rts_smoother.md)
for the single-regime smoother.

Other state-space:
[`kalman_filter()`](https://max578.github.io/kalmix/reference/kalman_filter.md),
[`kalman_fit()`](https://max578.github.io/kalmix/reference/kalman_fit.md),
[`mixture_filter()`](https://max578.github.io/kalmix/reference/mixture_filter.md),
[`regime_fit()`](https://max578.github.io/kalmix/reference/regime_fit.md),
[`regime_smooth()`](https://max578.github.io/kalmix/reference/regime_smooth.md),
[`rts_fit()`](https://max578.github.io/kalmix/reference/rts_fit.md),
[`rts_smoother()`](https://max578.github.io/kalmix/reference/rts_smoother.md),
[`ssm()`](https://max578.github.io/kalmix/reference/ssm.md),
[`ssm_fit()`](https://max578.github.io/kalmix/reference/ssm_fit.md),
[`ssm_mle()`](https://max578.github.io/kalmix/reference/ssm_mle.md)

## Examples

``` r
calm <- ssm(
  transition = 1, observation = 1, state_cov = 0.01, obs_cov = 0.25,
  init_state = 0, init_cov = 1
)
wild <- ssm(
  transition = 1, observation = 1, state_cov = 0.01, obs_cov = 4,
  init_state = 0, init_cov = 1
)
set.seed(1)
y <- c(rnorm(60, sd = 0.5), rnorm(60, sd = 2))
sm <- mixture_smoother(list(calm, wild), y)
tail(round(sm@smoothed_prob, 2))
#>        [,1] [,2]
#> [115,] 0.41 0.59
#> [116,] 0.56 0.44
#> [117,] 0.66 0.34
#> [118,] 0.70 0.30
#> [119,] 0.69 0.31
#> [120,] 0.72 0.28
```
