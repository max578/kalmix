# Model-adequacy diagnostics for a fitted state-space model

Runs the standard innovation diagnostics of linear-Gaussian state-space
model checking over a completed Kalman pass and reduces them to a single
adequacy verdict. Under a correctly specified model the standardised
one-step-ahead innovations are independent standard Gaussian, so three
departures from that are tested: serial correlation (a Ljung-Box
whiteness test on each observation dimension), a mis-scaled noise level
(a two-sided test of the total normalised innovation squared against its
\\\chi^2\\ reference) and non-Gaussianity (a Jarque-Bera test on the
pooled innovations). The model is declared inadequate when any family
rejects at `alpha`, combined conservatively across the families by the
Bonferroni rule.

## Usage

``` r
innovation_diagnostics(object, lags = NULL, alpha = 0.05)
```

## Arguments

- object:

  A
  [kalman_fit](https://max578.github.io/kalmix/reference/kalman_fit.md),
  or a
  [regime_fit](https://max578.github.io/kalmix/reference/regime_fit.md)
  from
  [`mixture_filter()`](https://max578.github.io/kalmix/reference/mixture_filter.md)
  /
  [`kalmix_filter()`](https://max578.github.io/kalmix/reference/kalmix_filter.md),
  whose collapsed one-step innovations are tested the same way (the
  collapsed mixture predictive is treated as Gaussian, the same collapse
  the GPB1 recursion itself makes). Innovations at missing observations
  are skipped; the tests run on the complete steps.

- lags:

  Integer scalar – the Ljung-Box lag. Defaults to `NULL`, which uses one
  fifth of the series length, capped between one and ten.

- alpha:

  Numeric scalar – the per-battery significance level the adequacy
  verdict is taken at. Defaults to `0.05`.

## Value

An
[innov_diag](https://max578.github.io/kalmix/reference/innov_diag.md).

## Details

The diagnostics are what
[`aci()`](https://max578.github.io/kalmix/reference/aci.md) uses to
decide whether to trust its causal read-out: a model whose innovations
reject it is not a credible data-generating mechanism, so the read-out
is labelled `"ungrounded"` and the decision abstains. Passing the
diagnostics establishes self-consistency only, which is necessary but
not sufficient for a grounded causal claim (see
[`aci()`](https://max578.github.io/kalmix/reference/aci.md) on declaring
mechanism provenance).

## References

Harvey, A. C. (1989). *Forecasting, Structural Time Series Models and
the Kalman Filter*. Cambridge University Press.

Durbin, J. and Koopman, S. J. (2012). *Time Series Analysis by State
Space Methods*. 2nd ed. Oxford University Press.

Jarque, C. M. and Bera, A. K. (1980). Efficient tests for normality,
homoscedasticity and serial independence of regression residuals.
*Economics Letters*, 6(3), 255–259.

## See also

[`aci()`](https://max578.github.io/kalmix/reference/aci.md), which calls
this to ground its causal verdict.

Other causal:
[`aci()`](https://max578.github.io/kalmix/reference/aci.md),
[`aci_fit()`](https://max578.github.io/kalmix/reference/aci_fit.md),
[`causal_information_rate()`](https://max578.github.io/kalmix/reference/causal_information_rate.md),
[`estimate_obs_df()`](https://max578.github.io/kalmix/reference/estimate_obs_df.md),
[`innov_diag()`](https://max578.github.io/kalmix/reference/innov_diag.md),
[`its_causal()`](https://max578.github.io/kalmix/reference/its_causal.md),
[`its_fit()`](https://max578.github.io/kalmix/reference/its_fit.md)

## Examples

``` r
## A correctly specified local level: the innovations pass the diagnostics.
model <- ssm(
  transition = 1, observation = 1,
  state_cov = 0.04, obs_cov = 1,
  init_state = 0, init_cov = 10
)
set.seed(1)
level <- cumsum(rnorm(300, sd = 0.2))
y <- level + rnorm(300)
innovation_diagnostics(kalman_filter(model, y))
#> <innov_diag>: state-space model adequacy -- adequate
#>   whiteness (Ljung-Box)   : p = 0.956
#>   scale (NIS chi-squared) : p = 0.476
#>   normality (Jarque-Bera) : p = 0.662
#>   combined                : p = 1 (alpha = 0.05)
```
