## Conformance of the ACI core with the published definitions of Andreou,
## Chen and Bollt (2026) and their Supplementary Information (SI). None of the
## oracles below runs a Kalman recursion. The filter and smoother laws are
## built by conditioning the joint Gaussian law of the states and observations
## directly, the published functionals are evaluated on those laws by code
## written from the equations, and closed-form special cases fix the values
## the model class implies.
##
## Tolerances. Every factorised covariance in the package carries a jitter of
## sqrt(.Machine$double.eps) * (1 + mean variance), about 1.5e-8 here, so a
## divergence computed through the recursions can differ from the directly
## conditioned one by a small multiple of that. Divergences and causal
## information are therefore compared at 1e-6 nats absolute and ranges at
## 1e-6 relative, two orders above the propagated jitter.

# Direct Gaussian conditioning ----------------------------------------------

## The joint law of (x_1, ..., x_n, y_1, ..., y_n) for the model
## x_t = A x_{t-1} + c_t + w_t, y_t = B x_t + d_t + v_t, x_0 ~ N(m0, P0),
## written as a linear map of the independent innovations (x_0 - m0, w_1, ...,
## w_n) and the observation noise.
.joint_law <- function(a, b, q, r, m0, p0, c_t, d_t) {
  m <- length(m0)
  n <- nrow(c_t)
  g <- matrix(0, n * m, m + n * m)
  prev <- cbind(diag(m), matrix(0, m, n * m))
  mu_x <- numeric(n * m)
  mean_prev <- m0
  for (t in seq_len(n)) {
    rows <- (t - 1L) * m + seq_len(m)
    cur <- a %*% prev
    cur[, m + rows] <- cur[, m + rows] + diag(m)
    g[rows, ] <- cur
    mean_prev <- as.numeric(a %*% mean_prev) + c_t[t, ]
    mu_x[rows] <- mean_prev
    prev <- cur
  }
  omega <- matrix(0, m + n * m, m + n * m)
  omega[seq_len(m), seq_len(m)] <- p0
  omega[-seq_len(m), -seq_len(m)] <- kronecker(diag(n), q)
  sigma_x <- g %*% omega %*% t(g)
  b_big <- kronecker(diag(n), b)
  list(
    m = m,
    mu_x = mu_x,
    mu_y = as.numeric(b_big %*% mu_x) + d_t,
    sigma_x = sigma_x,
    sigma_xy = sigma_x %*% t(b_big),
    sigma_y = b_big %*% sigma_x %*% t(b_big) + kronecker(diag(n), r)
  )
}

## The law of the state at step `t` given the observations y_1, ..., y_s.
.condition_on <- function(law, y, t, s) {
  rows <- (t - 1L) * law$m + seq_len(law$m)
  if (s == 0L) {
    return(list(
      mean = law$mu_x[rows],
      cov = law$sigma_x[rows, rows, drop = FALSE]
    ))
  }
  idx <- seq_len(s)
  cross <- law$sigma_xy[rows, idx, drop = FALSE]
  s_yy <- law$sigma_y[idx, idx, drop = FALSE]
  list(
    mean = law$mu_x[rows] +
      as.numeric(cross %*% solve(s_yy, y[idx] - law$mu_y[idx])),
    cov = law$sigma_x[rows, rows, drop = FALSE] -
      cross %*% solve(s_yy, t(cross))
  )
}

## Relative entropy KL(p || q) of two Gaussians, written from its definition.
.kl_direct <- function(p, q) {
  k <- length(p$mean)
  q_inv <- solve(q$cov)
  delta <- q$mean - p$mean
  0.5 * (sum(diag(q_inv %*% p$cov)) + sum(delta * (q_inv %*% delta)) - k +
           log(det(q$cov)) - log(det(p$cov)))
}

## The eq. 8 profile at anchor `t0`: the complete smoother against the
## smoother that has seen the series to t0 + L.
.direct_profile <- function(law, y, t0, lags) {
  complete <- .condition_on(law, y, t0, length(y))
  vapply(
    lags,
    function(lag) .kl_direct(complete, .condition_on(law, y, t0, t0 + lag)),
    numeric(1L)
  )
}

## The published range functionals on a profile interpolated linearly between
## evaluated lags: SI eq. 1.25 by the trapezoidal rule and SI eq. 1.22 by a
## dense midpoint rule over the tolerance. The supremum in eq. 1.19 is found
## from the suffix maxima of the profile, a different construction from the
## package's. The midpoint rule is exact between breakpoints and errs by at
## most `lag_max / n_eps` per breakpoint, which `bound` reports.
.published_ranges <- function(lag, d, n_eps = 1e6L) {
  k <- length(lag)
  peak <- max(d)
  area <- sum(diff(lag) * (d[-k] + d[-1L]) / 2)
  eps <- (seq_len(n_eps) - 0.5) * peak / n_eps
  suffix_max <- rev(cummax(rev(d)))
  last_above <- k - findInterval(eps, rev(suffix_max))
  safe <- pmin(last_above, k - 1L)
  crossing <- lag[safe] + (lag[safe + 1L] - lag[safe]) *
    (d[safe] - eps) / (d[safe] - d[safe + 1L])
  tau <- ifelse(last_above >= k, lag[k], crossing)
  list(
    objective = area / peak,
    objective_exact = mean(tau),
    bound = k * max(lag) / n_eps
  )
}

# Fixtures ------------------------------------------------------------------

## A scalar store driven by an intermittent forcing and observed through a
## seasonal offset: both intercepts vary in time, the shape of the soil-water
## class. Simulated from the model itself.
.forced_scalar_case <- function(n = 40L, seed = 31L) {
  withr::with_seed(seed, {
    forcing <- stats::rbinom(n, 1L, 0.3) * stats::rgamma(n, 2, 1)
    c_t <- matrix(0.4 * forcing, ncol = 1L)
    d_t <- -0.2 + 0.1 * sin(2 * pi * seq_len(n) / 12)
    x <- numeric(n)
    prev <- stats::rnorm(1L, 0, sqrt(2))
    for (t in seq_len(n)) {
      prev <- 0.85 * prev + c_t[t, 1L] + stats::rnorm(1L, sd = sqrt(0.3))
      x[t] <- prev
    }
    y <- 0.7 * x + d_t + stats::rnorm(n, sd = sqrt(0.5))
  })
  model <- ssm(
    transition = 0.85, observation = 0.7, state_cov = 0.3, obs_cov = 0.5,
    state_intercept = as.list(c_t[, 1L]), obs_intercept = as.list(d_t),
    init_state = 0, init_cov = 2
  )
  law <- .joint_law(
    a = matrix(0.85), b = matrix(0.7), q = matrix(0.3), r = matrix(0.5),
    m0 = 0, p0 = matrix(2), c_t = c_t, d_t = d_t
  )
  list(model = model, law = law, y = y)
}

## A two-state damped rotation seen through its first component: a vector
## state with a time-invariant model, so both lead-time engines apply.
.rotation_case <- function(n = 40L, seed = 32L) {
  a <- 0.9 * matrix(c(cos(0.5), sin(0.5), -sin(0.5), cos(0.5)), nrow = 2L)
  b <- matrix(c(1, 0), nrow = 1L)
  q <- diag(c(0.2, 0.2))
  withr::with_seed(seed, {
    s <- c(0, 0)
    y <- numeric(n)
    for (t in seq_len(n)) {
      s <- as.numeric(a %*% s) + stats::rnorm(2L, sd = sqrt(0.2))
      y[t] <- s[1L] + stats::rnorm(1L)
    }
  })
  model <- ssm(
    transition = a, observation = b, state_cov = q, obs_cov = 1,
    init_state = c(0, 0), init_cov = diag(c(1, 1))
  )
  law <- .joint_law(
    a = a, b = b, q = q, r = matrix(1), m0 = c(0, 0), p0 = diag(c(1, 1)),
    c_t = matrix(0, n, 2L), d_t = rep(0, n)
  )
  list(model = model, law = law, y = y)
}

## The stationary scalar model in closed form: the steady-state Riccati
## solution for the predicted variance, the filter variance, the smoother
## gain, and the variance of the anchor state given the series to t0 + L,
## P_L = P_f - (P_p - P_f) C^2 (1 - C^(2L)) / (1 - C^2), whose limit is the
## steady-state two-sided smoother variance (P_f - C^2 P_p) / (1 - C^2).
.steady_state <- function(phi, b, q, r) {
  lin <- r * (1 - phi^2) - q * b^2
  p_p <- (-lin + sqrt(lin^2 + 4 * b^2 * q * r)) / (2 * b^2)
  p_f <- p_p * r / (b^2 * p_p + r)
  gain <- phi * p_f / p_p
  list(
    p_f = p_f,
    p_s = (p_f - gain^2 * p_p) / (1 - gain^2),
    p_lag = function(lag) {
      p_f - (p_p - p_f) * gain^2 * (1 - gain^(2 * lag)) / (1 - gain^2)
    }
  )
}

# Eq. 7: the per-step causal information -------------------------------------

test_that("the causal information is eq. 7 under direct conditioning", {
  for (case in list(.forced_scalar_case(), .rotation_case())) {
    n <- length(case$y)
    direct <- vapply(
      seq_len(n),
      function(t) {
        .kl_direct(
          .condition_on(case$law, case$y, t, n),
          .condition_on(case$law, case$y, t, t)
        )
      },
      numeric(1L)
    )
    fit <- aci(case$model, case$y, lead_time = FALSE)
    expect_lt(max(abs(fit@causal_information - direct)), 1e-6)
    ## At the last step the smoother has seen nothing the filter has not.
    expect_gt(min(direct[-n]), 0)
    expect_lt(abs(direct[n]), 1e-12)
  }
})

# Eq. 8: the divergence profile ---------------------------------------------

test_that("the divergence profile is eq. 8 under direct conditioning", {
  t0 <- 12L
  lags <- 0:20
  for (case in list(.forced_scalar_case(), .rotation_case())) {
    direct <- .direct_profile(case$law, case$y, t0, lags)
    filter <- kalman_filter(case$model, case$y)
    online <- kalmix:::.cir_profile_online(
      filter, rts_smoother(filter), t0, lags
    )
    expect_true(all(online$resolved))
    expect_lt(max(abs(online$divergence - direct)), 1e-6)
  }

  ## The expanding engine reruns the smoother on truncated series, the direct
  ## construction of eq. 8, on the time-invariant case.
  case <- .rotation_case()
  direct <- .direct_profile(case$law, case$y, t0, lags)
  filter <- kalman_filter(case$model, case$y)
  expanding <- kalmix:::.cir_profile_expanding(
    case$model, matrix(case$y, ncol = 1L), t0, lags, rts_smoother(filter)
  )
  expect_lt(max(abs(expanding$divergence - direct)), 1e-6)
})

# SI eqs. 1.22 and 1.25: the two range functionals --------------------------

test_that("both range functionals are SI eqs. 1.22 and 1.25", {
  ## Every anchor from step 2 to step 20 with a 20-lag window. Several of the
  ## forced fixture's profiles peak after lag zero, so the normaliser (the
  ## peak, eq. 1.22) is graded as well as the integral.
  anchors <- 2:20
  lags <- 0:20
  cases <- list(forced = .forced_scalar_case(), rotation = .rotation_case())
  for (case in cases) {
    profiles <- lapply(
      anchors,
      function(t0) .direct_profile(case$law, case$y, t0, lags)
    )
    oracle <- lapply(profiles, .published_ranges, lag = lags, n_eps = 2e5L)
    pick <- function(name) vapply(oracle, function(o) o[[name]], numeric(1L))
    objective <- attr(causal_information_rate(
      case$model, case$y, eval_points = anchors, max_lag = 20L,
      functional = "objective"
    ), "anchors")
    exact <- attr(causal_information_rate(
      case$model, case$y, eval_points = anchors, max_lag = 20L,
      functional = "objective_exact"
    ), "anchors")
    expect_equal(objective$range, pick("objective"), tolerance = 1e-6)
    expect_true(all(
      abs(exact$range - pick("objective_exact")) <
        pick("bound") + 1e-6 * pick("objective_exact")
    ))
    ## SI eq. 1.24: the integral form never exceeds the exact form.
    expect_true(all(objective$range <= exact$range + 1e-10))
  }
  forced <- cases$forced
  peaks_late <- vapply(
    anchors,
    function(t0) {
      which.max(.direct_profile(forced$law, forced$y, t0, lags)) > 1L
    },
    logical(1L)
  )
  expect_true(any(peaks_late))
})

test_that("the two functionals are equal on a non-increasing profile (SI Theorem 1.1)", {
  ## With every observation at zero and a zero-mean prior, every posterior
  ## mean is zero, the profile is its covariance part alone and that part
  ## falls with lag because each further observation shrinks the variance.
  model <- ssm(
    transition = 0.8, observation = 1, state_cov = 0.5, obs_cov = 1,
    init_state = 0, init_cov = 1
  )
  y <- rep(0, 300L)
  anchors <- c(100L, 150L, 200L)
  objective <- causal_information_rate(
    model, y, eval_points = anchors, max_lag = 60L, functional = "objective"
  )
  exact <- causal_information_rate(
    model, y, eval_points = anchors, max_lag = 60L,
    functional = "objective_exact"
  )
  expect_true(attr(objective, "monotone"))
  expect_equal(as.numeric(exact), as.numeric(objective), tolerance = 1e-10)

  ## A profile that rises before it decays: the integral form is strictly
  ## the smaller, as eq. 1.24 says it must be off the monotone case.
  lag <- 0:20
  bump <- exp(-lag / 5)
  bump[2:4] <- bump[2:4] + 0.6
  low <- kalmix:::.cir_reduce(lag, bump, functional = "objective")
  high <- kalmix:::.cir_reduce(lag, bump, functional = "objective_exact")
  oracle <- .published_ranges(lag, bump)
  expect_false(low$monotone)
  expect_lt(low$value, high$value)
  expect_lt(abs(high$value - oracle$objective_exact), oracle$bound)
})

# Closed-form special cases --------------------------------------------------

test_that("the stationary scalar model reproduces its closed-form profile and range", {
  phi <- 0.8
  q <- 0.5
  r <- 1
  model <- ssm(
    transition = phi, observation = 1, state_cov = q, obs_cov = r,
    init_state = 0, init_cov = 1
  )
  steady <- .steady_state(phi, b = 1, q = q, r = r)
  lags <- 0:60
  ## With y identically zero the profile is the covariance part of the
  ## divergence, D(L) = (rho - 1 - log rho) / 2 with rho = P_s / P_L.
  rho <- steady$p_s / steady$p_lag(lags)
  closed <- 0.5 * (rho - 1 - log(rho))
  closed_range <- sum(diff(lags) * (closed[-61L] + closed[-1L]) / 2) /
    closed[1L]

  y <- rep(0, 400L)
  filter <- kalman_filter(model, y)
  online <- kalmix:::.cir_profile_online(filter, rts_smoother(filter), 200L,
                                          lags)
  expect_lt(max(abs(online$divergence - closed)), 1e-6)
  range <- causal_information_rate(model, y, eval_points = 200L,
                                   max_lag = 60L)
  expect_equal(as.numeric(range), closed_range, tolerance = 1e-6)
})

test_that("the expected profile is half the log variance ratio", {
  ## Under the model that generated the data, the smoother mean given the
  ## series to t0 + L is the conditional expectation of the complete smoother
  ## mean, so their squared difference has expectation P_L - P_s and the
  ## expected eq. 8 divergence is log(P_L / P_s) / 2. Dropping or mis-scaling
  ## the mean term moves that expectation at first order in P_L / P_s - 1, so
  ## this grades the mean term on data; the direction of the divergence is
  ## graded by the direct-conditioning and closed-form tests above. Anchors
  ## sixty steps apart are effectively independent at this persistence; the
  ## mean over them is compared with the closed form at four standard errors.
  phi <- 0.8
  q <- 0.5
  r <- 1
  model <- ssm(
    transition = phi, observation = 1, state_cov = q, obs_cov = r,
    init_state = 0, init_cov = q / (1 - phi^2)
  )
  y <- withr::with_seed(41L, {
    x <- as.numeric(stats::arima.sim(list(ar = phi), n = 6000L,
                                     sd = sqrt(q)))
    x + stats::rnorm(6000L, sd = sqrt(r))
  })
  steady <- .steady_state(phi, b = 1, q = q, r = r)
  lags <- c(0L, 2L, 5L, 10L)
  filter <- kalman_filter(model, y)
  complete <- rts_smoother(filter)
  anchors <- seq(200L, 5800L, by = 60L)
  profiles <- vapply(
    anchors,
    function(t0) {
      kalmix:::.cir_profile_online(filter, complete, t0, lags)$divergence
    },
    numeric(length(lags))
  )
  expected <- 0.5 * log(steady$p_lag(lags) / steady$p_s)
  se <- apply(profiles, 1L, stats::sd) / sqrt(length(anchors))
  expect_true(all(abs(rowMeans(profiles) - expected) < 4 * se))
})

test_that("an observation blind to the state carries no causal information", {
  ## The discrete counterpart of the nil-causality principle (SI Theorem 3.1):
  ## when the observation does not depend on the hidden state, the future of
  ## the series cannot sharpen the state, so the smoother equals the filter at
  ## every step, the profile is zero and so is the range.
  model <- ssm(
    transition = 0.9, observation = 0, state_cov = 1, obs_cov = 1,
    init_state = 0, init_cov = 1
  )
  y <- withr::with_seed(51L, stats::rnorm(200L))
  fit <- aci(model, y, max_lag = 40L)
  expect_lt(max(fit@causal_information), 1e-12)
  expect_identical(fit@lead_time, 0)
  expect_true(all(fit@anchors$peak < 1e-12))
})
