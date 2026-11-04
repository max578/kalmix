# Objective causal influence range and decision lead-time

Computes the objective, threshold-free causal influence range of
Andreou, Chen and Bollt (2026, eqs. 8–9) for a state-space model: the
effective horizon over which the future of the observed series keeps
informing the estimate of the latent state, returned as a decision
lead-time in the time units of the series.

## Usage

``` r
causal_information_rate(
  model,
  y,
  dt = 1,
  eval_points = NULL,
  max_lag = NULL,
  n_lag = NULL,
  engine = c("online", "expanding"),
  functional = c("objective", "objective_exact"),
  epsilon = NULL,
  margin = 0.1,
  tol = 0.02,
  transition = NULL,
  init_prob = NULL
)
```

## Arguments

- model:

  An [ssm](https://max578.github.io/kalmix/reference/ssm.md).

- y:

  A numeric vector or matrix of observations.

- dt:

  Numeric scalar – the sampling interval; the returned lead-time is in
  these time units. Defaults to `1`.

- eval_points:

  An optional integer vector of anchor step indices. Defaults to `NULL`,
  which places anchors across the interior of the series (avoiding the
  ends, where the future window is short).

- max_lag:

  Integer scalar – the largest future-window lag in steps. Defaults to
  one fifth of the series length, capped so an anchor still has future
  to integrate over.

- n_lag:

  Integer scalar or `NULL` – the number of window lengths the divergence
  profile is evaluated at, including zero. Defaults to `NULL`, which
  evaluates every lag in the window, the finest grid the record
  supports, capped at `401` points. A thinned grid over-estimates the
  integral of a sharply decaying profile, so whenever the grid is
  thinned the quadrature is compared with the same reduction on every
  other point and a warning of class `kalmix_unconverged` is issued when
  the two disagree by more than `tol` in relative terms.

- engine:

  Character – `"online"` (default) computes the lead-time with a
  fixed-point smoother recursion that avoids re-smoothing and handles
  time-varying models; `"expanding"` reruns the smoother on each
  truncated series and requires a time-invariant model. The two agree to
  numerical precision and cross-check the smoother recursion. A
  regime-switching model always uses the expanding construction (the
  online recursion is linear-Gaussian only) and `engine` is ignored.

- functional:

  Character – `"objective"` (default) for the efficient integral form,
  `"objective_exact"` for the threshold-averaged form. See the details.

- epsilon:

  Deprecated and ignored, with a warning of class `kalmix_deprecated`.
  The exact functional now integrates the subjective range over every
  tolerance in closed form, so no tolerance grid is used. Defaults to
  `NULL`.

- margin:

  Numeric scalar in `(0, 1)` – the fraction of its peak the profile must
  have decayed below by its last evaluated lag for the anchor to count
  as resolved. Defaults to `0.1`.

- tol:

  Numeric scalar – the relative disagreement between the quadrature and
  the same quadrature on half the grid points above which the
  `kalmix_unconverged` warning is issued and `attr(x, "converged")` is
  `FALSE`. Defaults to `0.02`. Set to `Inf` to switch the check off.

- transition, init_prob:

  The regime-transition matrix and initial regime distribution when
  `model` is a list of regimes; passed to
  [`mixture_filter()`](https://max578.github.io/kalmix/reference/mixture_filter.md)
  and
  [`mixture_smoother()`](https://max578.github.io/kalmix/reference/mixture_smoother.md).
  Ignored for an
  [ssm](https://max578.github.io/kalmix/reference/ssm.md).

## Value

Numeric scalar – the objective causal influence range (a lead-time in
the time units set by `dt`), `0` where no future information is
recoverable, carrying the attributes `censored` (logical),
`censored_fraction` (numeric), `monotone` (logical, whether every
anchor's profile decreases with lag), `n_lag` (the grid size used),
`converged` (logical, whether a thinned grid agreed with this one to
within `tol`; `NA` when the check does not apply, for example a fully
resolved grid) and `anchors`, a data frame with one row per anchor:
`anchor` (the step index), `range` (that anchor's range in the time
units set by `dt`), `peak` (the profile's maximum, in nats), `last_lag`
(the largest lag the record let it evaluate, in steps), `truncated` (the
record ended before `max_lag`), `undecayed` (the profile was still above
`margin` of its peak at `last_lag`), `censored` (either of the two) and
`monotone`. The reported range is the mean of the `range` column.

## Details

At an anchor step \\t_0\\ the smoother is recomputed on an expanding
future window: the relative entropy \\D(L)\\ of the complete smoother
from the smoother that has seen the series only up to \\t_0 + L\\ (their
eq. 8, with the complete smoother as the integrating density) falls from
its filter value at \\L = 0\\ – the per-step causal information of eq. 7
– towards zero as the window grows.

Two functionals reduce that profile to a range, and they are different
functionals rather than two quadratures of one. The subjective range at
tolerance \\\varepsilon\\ is the *last* lag at which the profile still
exceeds \\\varepsilon\\, \\\tau\_\varepsilon = \sup\\L : D(L) \>
\varepsilon\\\\, and `functional = "objective_exact"` averages it over
the tolerance, \\M^{-1}\int_0^M \tau\_\varepsilon \\ d\varepsilon\\ with
\\M = \max_L D(L)\\ (Supplementary Information, eqs. 1.19 and 1.22). The
default `functional = "objective"` is the computationally efficient
lower bound the source gives (Supplementary Information, eq. 1.25),
\$\$\tau(t_0) = \frac1M \int_0^{L\_{\max}} D(L)\\ dL.\$\$ The two are
equal exactly when the profile does not increase with lag (Supplementary
Information, Theorem 1.1), and the integral form is strictly the smaller
as soon as it does; a profile that rises before it decays is the
ordinary case near the start of a record. `attr(x, "monotone")` records
whether the two agree. Both functionals are evaluated on the profile
interpolated linearly between the evaluated lags: the integral form by
the trapezoidal rule, and the exact form by integrating the interpolated
subjective range over every tolerance in closed form, so on a
non-increasing profile the two agree to rounding error. The range is
averaged over the anchors and scaled to time units by `dt`.

Two engines compute the same divergence profile. The default `"online"`
engine grows the future window through a fixed-point smoother recursion:
the smoothed estimate of the anchor state is updated in place as each
later observation is assimilated, by accumulating the
Rauch-Tung-Striebel gains, so the whole profile costs one
filter-smoother pass plus `length(eval_points)` light forward recursions
and no re-smoothing. It is exact and applies to time-varying models. The
`"expanding"` engine instead reruns the filter and smoother on each
truncated series – the direct construction of the published equations,
retained as a cross-check on the smoother recursion and restricted to
time-invariant models. The two share the quadrature and the reduction,
so their agreement grades the recursion and not the range functional;
the functional is graded separately in the test suite, against the
published definitions evaluated by direct Gaussian conditioning and
against closed-form special cases.

An anchor whose future window runs past the end of the record cannot be
resolved. The profile is then integrated over the lags the record does
support and no further – the value is a lower bound, not an estimate –
and the anchor is marked censored. So is an anchor whose profile has not
decayed to within `margin` of its peak by the last lag it could be
evaluated at, since the window was too short to see the influence
expire. `attr(x, "censored")` is `TRUE` when any anchor is censored,
`attr(x, "censored_fraction")` gives the proportion that are, and
`attr(x, "anchors")` lists every anchor with its own range and censoring
record.

## References

Andreou, M., Chen, N. and Bollt, E. (2026). Assimilative causal
inference. *Nature Communications*, 17, 1854.

## See also

[`aci()`](https://max578.github.io/kalmix/reference/aci.md).

Other causal:
[`aci()`](https://max578.github.io/kalmix/reference/aci.md),
[`aci_fit()`](https://max578.github.io/kalmix/reference/aci_fit.md),
[`estimate_obs_df()`](https://max578.github.io/kalmix/reference/estimate_obs_df.md),
[`innov_diag()`](https://max578.github.io/kalmix/reference/innov_diag.md),
[`innovation_diagnostics()`](https://max578.github.io/kalmix/reference/innovation_diagnostics.md),
[`its_causal()`](https://max578.github.io/kalmix/reference/its_causal.md),
[`its_fit()`](https://max578.github.io/kalmix/reference/its_fit.md)

## Examples

``` r
model <- ssm(
  transition = matrix(c(0.6, -0.5, 0.5, 0.6), nrow = 2),
  observation = matrix(c(1, 0), nrow = 1),
  state_cov = diag(c(0.2, 0.2)),
  obs_cov = 1,
  init_state = c(0, 0),
  init_cov = diag(c(5, 5))
)
set.seed(1)
x <- numeric(200)
s <- c(0, 0)
for (t in seq_len(200)) {
  s <- as.numeric(model@transition[[1]] %*% s) + rnorm(2, sd = 0.45)
  x[t] <- s[1] + rnorm(1)
}
causal_information_rate(model, x)
#> [1] 1.602323
#> attr(,"censored")
#> [1] FALSE
#> attr(,"censored_fraction")
#> [1] 0
#> attr(,"monotone")
#> [1] FALSE
#> attr(,"n_lag")
#> [1] 41
#> attr(,"converged")
#> [1] NA
#> attr(,"anchors")
#>   anchor     range       peak last_lag truncated undecayed censored monotone
#> 1     20 0.5664693 0.40662475       40     FALSE     FALSE    FALSE    FALSE
#> 2     48 1.7646541 0.33791013       40     FALSE     FALSE    FALSE    FALSE
#> 3     76 1.7099034 0.07680930       40     FALSE     FALSE    FALSE    FALSE
#> 4    104 1.2018687 0.05616254       40     FALSE     FALSE    FALSE    FALSE
#> 5    132 1.7244864 0.10392541       40     FALSE     FALSE    FALSE    FALSE
#> 6    160 2.6465581 0.11150081       40     FALSE     FALSE    FALSE    FALSE
```
