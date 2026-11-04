# Assimilative Causal Inference read-out for a state-space model

Runs the closed-form Kalman filter and Rauch-Tung-Striebel smoother of
[`kalman_filter()`](https://max578.github.io/kalmix/reference/kalman_filter.md)
and
[`rts_smoother()`](https://max578.github.io/kalmix/reference/rts_smoother.md)
over an [ssm](https://max578.github.io/kalmix/reference/ssm.md), then
reads the time-resolved causal information series off the two passes
following Andreou, Chen and Bollt (2026). The causal information at each
step is the relative entropy of the smoothing distribution of the latent
state from its filtering distribution, \$\$I_t =
D\_{\mathrm{KL}}\\\left( N(x\_{t\mid n}, P\_{t\mid n}) \\\Vert\\
N(x\_{t\mid t}, P\_{t\mid t}) \right),\$\$ the information the future of
the series adds to the present estimate of the state (their eq. 7). The
series is summarised by its time-average, the mean causal information.

## Usage

``` r
aci(
  model,
  y,
  lead_time = TRUE,
  dt = 1,
  eval_points = NULL,
  max_lag = NULL,
  n_lag = NULL,
  engine = c("online", "expanding"),
  functional = c("objective", "objective_exact"),
  mechanism = NULL,
  alpha = 0.05,
  transition = NULL,
  init_prob = NULL,
  margin = 0.1,
  tol = 0.02
)
```

## Arguments

- model:

  An [ssm](https://max578.github.io/kalmix/reference/ssm.md), or a list
  of two or more [ssm](https://max578.github.io/kalmix/reference/ssm.md)
  regimes for a regime-switching read-out.

- y:

  A numeric vector or `n` by `d` matrix of observations.

- lead_time:

  Logical scalar – whether to compute the objective causal information
  rate and lead-time as well as the causal information series. Defaults
  to `TRUE`.

- dt:

  Numeric scalar – the sampling interval, so the lead-time is in
  meaningful time units (for example years for an annual ENSO index).
  Defaults to `1`, giving the lead-time in steps.

- eval_points:

  An optional integer vector of step indices at which to anchor the
  lead-time computation; passed to
  [`causal_information_rate()`](https://max578.github.io/kalmix/reference/causal_information_rate.md).
  Defaults to `NULL`, which spreads a handful of anchors across the
  interior of the series.

- max_lag:

  Integer scalar – the largest future-window lag, in steps, used for the
  lead-time. Defaults to one fifth of the series length.

- n_lag:

  Integer scalar or `NULL` – the number of window lengths the divergence
  profile behind the lead-time is evaluated at; passed to
  [`causal_information_rate()`](https://max578.github.io/kalmix/reference/causal_information_rate.md),
  which also checks the quadrature has converged. Defaults to `NULL`
  (every lag, capped at 401 points).

- engine:

  Character – the lead-time engine, `"online"` (default) or
  `"expanding"`; passed to
  [`causal_information_rate()`](https://max578.github.io/kalmix/reference/causal_information_rate.md).

- functional:

  Character – `"objective"` (default) for the efficient integral form of
  the range, `"objective_exact"` for the threshold-averaged form; passed
  to
  [`causal_information_rate()`](https://max578.github.io/kalmix/reference/causal_information_rate.md).

- mechanism:

  Optional declared provenance for the model as the data-generating
  mechanism: `NULL` (the default, an unverified mechanism), or a list
  carrying a `verified_on` `Date` on which the model was checked against
  the external authority that owns it. Only a verified mechanism can
  raise an adequate read-out to a `"grounded"` verdict.

- alpha:

  Numeric scalar – the significance level the model-adequacy diagnostics
  abstain at. Defaults to `0.05`.

- transition, init_prob:

  The regime-transition matrix and initial regime distribution when
  `model` is a list of regimes (see
  [`mixture_filter()`](https://max578.github.io/kalmix/reference/mixture_filter.md));
  ignored for an
  [ssm](https://max578.github.io/kalmix/reference/ssm.md). Default to
  `NULL`.

- margin:

  Numeric scalar in `(0, 1)` – the fraction of its peak an anchor's
  divergence profile must have decayed below by its last evaluated lag
  for that anchor to count as resolved; an anchor still above it is
  censored. Passed to
  [`causal_information_rate()`](https://max578.github.io/kalmix/reference/causal_information_rate.md).
  Defaults to `0.1`.

- tol:

  Numeric scalar – the relative change a thinned quadrature grid may
  make to the lead-time before it counts as unconverged; passed to
  [`causal_information_rate()`](https://max578.github.io/kalmix/reference/causal_information_rate.md).
  Defaults to `0.02`.

## Value

An [aci_fit](https://max578.github.io/kalmix/reference/aci_fit.md).

## Details

By default the objective causal information rate and the decision
lead-time are also computed (`lead_time = TRUE`), through
[`causal_information_rate()`](https://max578.github.io/kalmix/reference/causal_information_rate.md):
the divergence of the complete smoother from an expanding-future-window
smoother is integrated into a single threshold-free lead-time in the
time units of the series (their eqs. 8–9). Set `lead_time = FALSE` to
return the causal information series alone, which is cheaper for long
series.

Under a Student-t observation family (`obs_family = "student_t"`) the
filter pass is the outlier-robust variational update, whose per-step
posteriors are Gaussian approximations. The relative-entropy chain
treats those approximations as exact Gaussians, so the causal
information and lead-time inherit the variational approximation; the
Gaussian family involves no approximation.

A regime-switching model is supplied as a list of
[ssm](https://max578.github.io/kalmix/reference/ssm.md) regimes (with
the optional `transition` and `init_prob` of
[`mixture_filter()`](https://max578.github.io/kalmix/reference/mixture_filter.md)):
the read-out then compares the Kim smoother's collapsed posteriors with
the GPB1 filter's. Both are the model class's own Gaussian collapses of
the true mixtures, so the causal information inherits that
approximation; the verdict is grounded through the mixture-PIT
diagnostics, and the lead-time uses the expanding-window construction
(the online recursion is linear-Gaussian only).

The recovered state is interpretable as a cause of the observed series
only under the maintained assumption that the
[ssm](https://max578.github.io/kalmix/reference/ssm.md) is the
data-generating mechanism. That assumption is not taken on trust: the
read-out is grounded through
[`innovation_diagnostics()`](https://max578.github.io/kalmix/reference/innovation_diagnostics.md),
and a model whose standardised innovations are not white, not correctly
scaled, or not Gaussian is declared inadequate, so the verdict abstains
with an `"ungrounded"` grounding token and the returned
[aci_fit](https://max578.github.io/kalmix/reference/aci_fit.md)
additionally carries the `c("orchestra_refusal", "kalmix_abstention")`
classes (as does a fit whose adequacy could not be judged at all, or
whose lead-time is censored or unconverged – see `censored`/the
quadrature convergence check), so a cross-member caller can recognise
the read-out as unreliable without parsing the grounding string. Passing
the diagnostics establishes self-consistency only; the verdict is
labelled `"grounded"` solely when an adequate model is accompanied by
declared, dated `mechanism` provenance, and is `"ungrounded"` otherwise
– that ordinary, expected case is not itself abstained on.

## References

Andreou, M., Chen, N. and Bollt, E. (2026). Assimilative causal
inference. *Nature Communications*, 17, 1854.

Kalman, R. E. (1960). A new approach to linear filtering and prediction
problems. *Journal of Basic Engineering*, 82(1), 35–45.

Rauch, H. E., Tung, F. and Striebel, C. T. (1965). Maximum likelihood
estimates of linear dynamic systems. *AIAA Journal*, 3(8), 1445–1450.

## See also

[`causal_information_rate()`](https://max578.github.io/kalmix/reference/causal_information_rate.md)
for the lead-time alone;
[`kalman_filter()`](https://max578.github.io/kalmix/reference/kalman_filter.md)
and
[`rts_smoother()`](https://max578.github.io/kalmix/reference/rts_smoother.md)
for the underlying passes.

Other causal:
[`aci_fit()`](https://max578.github.io/kalmix/reference/aci_fit.md),
[`causal_information_rate()`](https://max578.github.io/kalmix/reference/causal_information_rate.md),
[`estimate_obs_df()`](https://max578.github.io/kalmix/reference/estimate_obs_df.md),
[`innov_diag()`](https://max578.github.io/kalmix/reference/innov_diag.md),
[`innovation_diagnostics()`](https://max578.github.io/kalmix/reference/innovation_diagnostics.md),
[`its_causal()`](https://max578.github.io/kalmix/reference/its_causal.md),
[`its_fit()`](https://max578.github.io/kalmix/reference/its_fit.md)

## Examples

``` r
## A latent oscillation seen through a slow, noisy observation channel: the
## future of the series is informative about the hidden state, so the causal
## information is positive.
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
fit <- aci(model, x, lead_time = FALSE)
fit@mean_causal_information
#> [1] 0.1505718
```
