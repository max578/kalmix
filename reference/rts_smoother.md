# Rauch-Tung-Striebel smoother for a linear-Gaussian state-space model

Runs the backward recursion of Rauch, Tung and Striebel (1965) over a
completed Kalman pass to obtain the state estimates conditioned on the
whole series, \\E\[x_t \mid y\_{1:n}\]\\. From the last filtered state
backwards, each step blends the filtered estimate with the smoothed
estimate of the next state through the smoother gain \$\$C_t = P\_{t\|t}
A\_{t+1}^\top P\_{t+1\|t}^{-1},\$\$ giving \\x\_{t\|n} = x\_{t\|t} + C_t
(x\_{t+1\|n} - x\_{t+1\|t})\\ and the matching covariance update. The
result is exact for a linear-Gaussian model.

## Usage

``` r
rts_smoother(object, y = NULL)
```

## Arguments

- object:

  A
  [kalman_fit](https://max578.github.io/kalmix/reference/kalman_fit.md)
  from
  [`kalman_filter()`](https://max578.github.io/kalmix/reference/kalman_filter.md),
  or an [ssm](https://max578.github.io/kalmix/reference/ssm.md).

- y:

  A numeric vector or matrix of observations. Required when `object` is
  an [ssm](https://max578.github.io/kalmix/reference/ssm.md); ignored
  when `object` is already a
  [kalman_fit](https://max578.github.io/kalmix/reference/kalman_fit.md).

## Value

An [rts_fit](https://max578.github.io/kalmix/reference/rts_fit.md).

## Details

Either a fitted
[kalman_fit](https://max578.github.io/kalmix/reference/kalman_fit.md) or
an [ssm](https://max578.github.io/kalmix/reference/ssm.md) plus
observations may be supplied; in the latter case the filter pass is run
first.

## Assimilative causal inference

This smoother supplies the second of the two Gaussian distributions
[`aci()`](https://max578.github.io/kalmix/reference/aci.md) compares:
the time-resolved causal information is the relative entropy of the
smoothing distribution \\N(x\_{t\|n}, P\_{t\|n})\\ from the filtering
distribution (Andreou, Chen and Bollt 2026, eq. 7). See
[`aci()`](https://max578.github.io/kalmix/reference/aci.md).

## References

Rauch, H. E., Tung, F. and Striebel, C. T. (1965). Maximum likelihood
estimates of linear dynamic systems. *AIAA Journal*, 3(8), 1445–1450.

## See also

[`kalman_filter()`](https://max578.github.io/kalmix/reference/kalman_filter.md).

Other state-space:
[`kalman_filter()`](https://max578.github.io/kalmix/reference/kalman_filter.md),
[`kalman_fit()`](https://max578.github.io/kalmix/reference/kalman_fit.md),
[`mixture_filter()`](https://max578.github.io/kalmix/reference/mixture_filter.md),
[`mixture_smoother()`](https://max578.github.io/kalmix/reference/mixture_smoother.md),
[`regime_fit()`](https://max578.github.io/kalmix/reference/regime_fit.md),
[`regime_smooth()`](https://max578.github.io/kalmix/reference/regime_smooth.md),
[`rts_fit()`](https://max578.github.io/kalmix/reference/rts_fit.md),
[`ssm()`](https://max578.github.io/kalmix/reference/ssm.md),
[`ssm_fit()`](https://max578.github.io/kalmix/reference/ssm_fit.md),
[`ssm_mle()`](https://max578.github.io/kalmix/reference/ssm_mle.md)

## Examples

``` r
model <- ssm(
  transition = 1, observation = 1,
  state_cov = 0.01, obs_cov = 1,
  init_state = 0, init_cov = 10
)
set.seed(1)
y <- cumsum(rnorm(100, sd = 0.1)) + rnorm(100)
smoothed <- rts_smoother(model, y)
head(smoothed@smoothed_mean)
#>           [,1]
#> [1,] 0.1696795
#> [2,] 0.1783759
#> [3,] 0.1888778
#> [4,] 0.2116561
#> [5,] 0.2346539
#> [6,] 0.2658977
```
