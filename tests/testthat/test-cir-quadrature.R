## The quadrature grid and the censoring contract of the causal influence
## range. The oracles here are arithmetic rather than external: the range is an
## integral of the divergence profile, so evaluating that profile at every lag
## the window contains is the exact quadrature and a thinned grid is an
## approximation to it, and an integral over the lags the record supports
## cannot exceed the largest of those lags.

.cir_quadrature_case <- function(n = 600L, seed = 5L) {
  sim <- .sim_enso_osse(n = n, kappa = 0.6, seed = seed)
  list(sim = sim, model = .enso_osse_model(sim, kappa = 0.6))
}

test_that("the default lag grid resolves the window, a 12-point grid does not", {
  case <- .cir_quadrature_case()
  max_lag <- 120L

  ## Oracle: the fully resolved quadrature, every integer lag in the window.
  dense <- suppressWarnings(causal_information_rate(
    case$model, case$sim$x, max_lag = max_lag, n_lag = max_lag + 1L
  ))
  coarse <- suppressWarnings(causal_information_rate(
    case$model, case$sim$x, max_lag = max_lag, n_lag = 12L
  ))
  default <- suppressWarnings(causal_information_rate(
    case$model, case$sim$x, max_lag = max_lag
  ))

  ## A twelve-point trapezoid over a convex decaying profile over-estimates the
  ## integral, and does so by far more than the tolerance a lead-time reported
  ## to two significant figures can carry.
  expect_gt(abs(coarse - dense) / dense, 0.05)
  ## The default must land on the resolved value, not on the coarse one.
  expect_lt(abs(default - dense) / dense, 0.02)
  expect_equal(attr(default, "n_lag"), max_lag + 1L)
  expect_equal(attr(dense, "n_lag"), max_lag + 1L)
})

test_that("a grid too coarse to have converged warns", {
  case <- .cir_quadrature_case()
  expect_warning(
    causal_information_rate(
      case$model, case$sim$x, max_lag = 120L, n_lag = 12L
    ),
    "converged"
  )
  ## A grid that already carries every lag has nothing finer to converge to,
  ## so the check is silent there.
  expect_no_warning(
    causal_information_rate(
      case$model, case$sim$x, max_lag = 120L, n_lag = 121L
    )
  )
})

test_that("aci() exposes the quadrature grid so the lead-time can be refined", {
  case <- .cir_quadrature_case()
  max_lag <- 120L
  dense <- suppressWarnings(causal_information_rate(
    case$model, case$sim$x, max_lag = max_lag, n_lag = max_lag + 1L
  ))
  fit <- suppressWarnings(aci(
    case$model, case$sim$x, dt = case$sim$dt,
    max_lag = max_lag, n_lag = max_lag + 1L
  ))
  expect_equal(fit@lead_time, as.numeric(dense) * case$sim$dt,
               tolerance = 1e-8)
})

test_that("an unresolvable anchor is censored rather than extrapolated", {
  case <- .cir_quadrature_case()
  ## Anchor 580 of 600 has twenty future steps, so a 120-step window cannot be
  ## closed. Oracle: the objective range is the integral of a non-negative
  ## profile over the lags the record supports, normalised by that profile's
  ## peak, so it is bounded above by the largest resolved lag -- twenty steps.
  ## Carrying the last divergence forward across the missing hundred lags
  ## breaks that bound.
  res <- suppressWarnings(causal_information_rate(
    case$model, case$sim$x, eval_points = 580L, max_lag = 120L
  ))
  expect_true(attr(res, "censored"))
  expect_lte(as.numeric(res), 20)

  ## An interior anchor with the same window is fully resolved.
  ok <- suppressWarnings(causal_information_rate(
    case$model, case$sim$x, eval_points = 300L, max_lag = 120L
  ))
  expect_false(attr(ok, "censored"))
})

test_that("a censored lead-time cannot carry a grounded verdict", {
  case <- .cir_quadrature_case()
  mechanism <- list(
    verified_on = as.Date("2026-01-01"),
    source = "the simulated data-generating process"
  )
  fit <- suppressWarnings(aci(
    case$model, case$sim$x, dt = case$sim$dt,
    eval_points = 580L, max_lag = 120L, mechanism = mechanism
  ))
  expect_true(fit@censored)
  expect_identical(fit@grounding, "ungrounded")
  expect_identical(fit@grounding_reason, "censored_horizon")
  expect_output(print(fit), "censored")
})

test_that("an unconverged lead-time cannot carry a grounded verdict", {
  ## KM-D1 (orchestra fitness audit, 2026-08-25): the convergence check
  ## (test above, "a grid too coarse to have converged warns") only warned;
  ## it never touched aci()'s grounding token, so a caller reading `grounding`
  ## alone -- rather than parsing warnings -- saw "grounded" on a lead-time
  ## known not to have converged. This mirrors the censoring degrade already
  ## in place and rides on the same `converged` attribute wave 2 added to
  ## causal_information_rate().
  case <- .cir_quadrature_case()
  mechanism <- list(
    verified_on = as.Date("2026-01-01"),
    source = "the simulated data-generating process"
  )
  fit <- suppressWarnings(aci(
    case$model, case$sim$x, dt = case$sim$dt,
    max_lag = 120L, n_lag = 12L, mechanism = mechanism
  ))
  expect_false(isTRUE(attr(
    suppressWarnings(causal_information_rate(
      case$model, case$sim$x, max_lag = 120L, n_lag = 12L
    )),
    "converged"
  )))
  expect_identical(fit@grounding, "ungrounded")
  expect_identical(fit@grounding_reason, "not_converged")
})

test_that("an unconverged aci_fit carries the orchestra abstention contract classes", {
  case <- .cir_quadrature_case()
  fit <- suppressWarnings(aci(
    case$model, case$sim$x, dt = case$sim$dt,
    max_lag = 120L, n_lag = 12L
  ))
  expect_true(inherits(fit, "kalmix_abstention"))
  expect_true(inherits(fit, "orchestra_refusal"))

  ## A fully resolved grid has nothing to abstain on for this reason: it is
  ## not stamped with the convergence-abstention class.
  resolved <- suppressWarnings(aci(
    case$model, case$sim$x, dt = case$sim$dt,
    max_lag = 120L, n_lag = 121L
  ))
  expect_false(inherits(resolved, "kalmix_abstention"))
})

test_that("the exact and efficient functionals bracket a non-monotone profile", {
  ## Oracle: the layer-cake identity. Integrating the divergence profile and
  ## integrating its superlevel-set measure over the tolerance give the same
  ## number; the published subjective range takes the LAST crossing rather than
  ## the measure of the superlevel set, so the exact functional is at least the
  ## efficient one, with equality exactly when the profile is monotone. On the
  ## linearly interpolated profile both sides are exact integrals, so the
  ## equality holds to rounding error, at any scale of the profile.
  lag <- 0:20
  mono <- exp(-lag / 5)
  for (scale in c(1, 5, 1e-3)) {
    a <- kalmix:::.cir_reduce(lag, scale * mono, functional = "objective")
    b <- kalmix:::.cir_reduce(lag, scale * mono,
                              functional = "objective_exact")
    expect_true(a$monotone)
    expect_equal(b$value, a$value, tolerance = 1e-12)
  }

  ## A profile that rises before it decays: the efficient form is strictly
  ## smaller, and the monotonicity flag says so.
  bump <- mono
  bump[2:4] <- bump[2:4] + 0.6
  c2 <- kalmix:::.cir_reduce(lag, bump, functional = "objective")
  d2 <- kalmix:::.cir_reduce(lag, bump, functional = "objective_exact")
  expect_false(c2$monotone)
  expect_lt(c2$value, d2$value)
})

test_that("an unconverged grid raises a typed warning that aci() can tune", {
  case <- .cir_quadrature_case()
  expect_warning(
    causal_information_rate(
      case$model, case$sim$x, max_lag = 120L, n_lag = 12L
    ),
    class = "kalmix_unconverged"
  )
  ## aci() carries the stated tolerance through: the same grid with the check
  ## switched off is not marked unconverged, and with it on it is.
  checked <- suppressWarnings(aci(
    case$model, case$sim$x, max_lag = 120L, n_lag = 12L, tol = 0.02
  ))
  unchecked <- aci(
    case$model, case$sim$x, max_lag = 120L, n_lag = 12L, tol = Inf
  )
  expect_true(inherits(checked, "kalmix_abstention"))
  expect_false(inherits(unchecked, "kalmix_abstention"))
  expect_equal(checked@lead_time, unchecked@lead_time)
})

test_that("a supplied tolerance grid is deprecated and does not change the range", {
  case <- .cir_quadrature_case()
  plain <- causal_information_rate(
    case$model, case$sim$x, max_lag = 60L, functional = "objective_exact"
  )
  expect_warning(
    gridded <- causal_information_rate(
      case$model, case$sim$x, max_lag = 60L, functional = "objective_exact",
      epsilon = 10^seq(-6, 0.5, length.out = 129L)
    ),
    class = "kalmix_deprecated"
  )
  expect_identical(as.numeric(gridded), as.numeric(plain))
})

test_that("every anchor carries its own range and censoring record", {
  case <- .cir_quadrature_case()
  anchors <- c(100L, 300L, 580L, 597L)
  res <- suppressWarnings(causal_information_rate(
    case$model, case$sim$x, eval_points = anchors, max_lag = 120L
  ))
  record <- attr(res, "anchors")
  expect_s3_class(record, "data.frame")
  expect_identical(record$anchor, anchors)
  ## The anchors twenty and three steps from the end are truncated by the
  ## record. Oracle: a range is the integral of a non-negative profile over
  ## the lags the record resolved, normalised by that profile's peak, so it
  ## cannot exceed the last of those lags. Three steps from the end the
  ## profile has not decayed, so extending it past the record breaks the bound.
  expect_identical(record$truncated, c(FALSE, FALSE, TRUE, TRUE))
  expect_identical(record$last_lag, c(120, 120, 20, 3))
  expect_true(all(record$range <= record$last_lag))
  ## At the end of the record the lagged smoother is the complete smoother,
  ## so the profile is zero there. On a thinned grid the last resolved lag
  ## falls short of that point, where the profile is not yet zero, and the
  ## bound must still hold.
  thin <- attr(suppressWarnings(causal_information_rate(
    case$model, case$sim$x, eval_points = 580L, max_lag = 120L, n_lag = 12L
  )), "anchors")
  expect_identical(thin$last_lag, 11)
  expect_true(thin$truncated)
  expect_lte(thin$range, thin$last_lag)
  expect_identical(record$censored, record$truncated | record$undecayed)
  expect_equal(mean(record$range), as.numeric(res))
  expect_equal(attr(res, "censored_fraction"), mean(record$censored))

  fit <- suppressWarnings(aci(
    case$model, case$sim$x, eval_points = anchors, max_lag = 120L
  ))
  expect_identical(fit@anchors, record)
  expect_output(print(fit), "censored at 2 of 4 anchors")
  expect_identical(nrow(aci(case$model, case$sim$x,
                            lead_time = FALSE)@anchors), 0L)
})

test_that("a window too short for the profile to decay censors the anchor", {
  ## The record is long enough, but five lags do not let the profile fall to a
  ## tenth of its peak: the anchor is censored for being undecayed, not for
  ## being truncated.
  case <- .cir_quadrature_case()
  res <- suppressWarnings(causal_information_rate(
    case$model, case$sim$x, eval_points = 300L, max_lag = 5L
  ))
  record <- attr(res, "anchors")
  expect_false(record$truncated)
  expect_true(record$undecayed)
  expect_true(attr(res, "censored"))
})

test_that("aci() passes the censoring margin to the lead-time", {
  ## Twelve lags do not let the profile fall to a tenth of its peak but do let
  ## it fall below three tenths: the default margin censors the anchors and a
  ## margin of 0.3 resolves them. The per-anchor record aci() keeps must be the
  ## one causal_information_rate() returns for the same margin.
  case <- .cir_quadrature_case()
  tight <- aci(case$model, case$sim$x, max_lag = 12L)
  wide <- aci(case$model, case$sim$x, max_lag = 12L, margin = 0.3)
  expect_true(tight@censored)
  expect_false(wide@censored)
  direct <- causal_information_rate(
    case$model, case$sim$x, max_lag = 12L, margin = 0.3
  )
  expect_identical(wide@anchors, attr(direct, "anchors"))
})

test_that("aci() rejects a bad margin or tolerance whether or not it reads the lead-time", {
  case <- .cir_quadrature_case()
  for (lead_time in c(FALSE, TRUE)) {
    expect_error(
      aci(case$model, case$sim$x, lead_time = lead_time, margin = 2),
      "`margin` must be a scalar in `(0, 1)`", fixed = TRUE
    )
    expect_error(
      aci(case$model, case$sim$x, lead_time = lead_time, margin = list(0.1)),
      "`margin` must be a scalar in `(0, 1)`", fixed = TRUE
    )
    expect_error(
      aci(case$model, case$sim$x, lead_time = lead_time, tol = -1),
      "`tol` must be a positive scalar", fixed = TRUE
    )
  }
})

test_that("a positional call written for the earlier signature reaches the same arguments", {
  ## Every argument up to `init_prob` keeps its 0.6.0 position, so a call that
  ## passes them by position gives what the same call with every argument
  ## named gives.
  case <- .cir_quadrature_case()
  mech <- list(verified_on = as.Date("2026-11-02"))
  positional <- aci(
    case$model, case$sim$x, FALSE, 1, NULL, NULL, NULL,
    "online", "objective", mech, 0.01
  )
  named <- aci(
    case$model, case$sim$x, lead_time = FALSE, mechanism = mech, alpha = 0.01
  )
  expect_identical(positional@grounding, "grounded")
  expect_identical(positional@adequacy@alpha, 0.01)
  expect_identical(positional@grounding, named@grounding)
  expect_identical(positional@causal_information, named@causal_information)

  positional <- aci(
    case$model, case$sim$x, TRUE, 1, NULL, 60L, NULL,
    "online", "objective", mech, 0.01
  )
  named <- aci(
    case$model, case$sim$x, max_lag = 60L, mechanism = mech, alpha = 0.01
  )
  expect_identical(positional@grounding, "grounded")
  expect_identical(positional@lead_time, named@lead_time)
  expect_identical(positional@anchors, named@anchors)
})
