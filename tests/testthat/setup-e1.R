## Planted-truth fixtures for the soil-water class: a hidden root-zone store S,
## an observed surface layer X, and rainfall P and evaporation E as known
## functions of time. On a daily step the store and the surface follow
##
##   S_t     = (1 - k) S_{t-1} + c P_{t-1} - a E_{t-1} + w_t,  w ~ N(0, s_s^2)
##   X_{t+1} = (1 - l) X_t + g S_t + e P_t - b E_t + v_t,      v ~ N(0, s_x^2)
##
## so the store enters the surface drift linearly and the forcings enter both.
## Because the surface is observed, the surface increment X_{t+1} - X_t is a
## linear-Gaussian observation of the store with an intercept built from the
## observed surface and the forcings, and the store is the state of a scalar
## ssm. The record is unbalanced the way a field record is: rainfall is
## intermittent, skewed and seasonal, evaporation is seasonal, the surface
## sensor drops out in irregular gaps, and the analysis is confined to a
## uniform gap-free 1,460-day window.

## The planted parameters (per day). The store e-folds in 40 days, the surface
## in five; g is the store's pull on the surface, zero for the nil control.
.e1_truth <- function(g = 0.04) {
  list(
    k = 0.025, c = 0.3, a = 0.08, sigma_s = 0.8,
    l = 0.2, g = g, e = 0.5, b = 0.15, sigma_x = 0.6
  )
}

## Simulate an eight-year daily record from the planted parameters, with
## surface gaps in the first two years (sensor teething) and an outage late in
## the record, and occasional single missing days in the measured store.
.sim_e1 <- function(truth = .e1_truth(), n_days = 2920L, seed = 1L) {
  withr::with_seed(seed, {
    day <- seq_len(n_days)
    wet_prob <- 0.12 + 0.18 * (1 + cos(2 * pi * (day - 200) / 365)) / 2
    rain <- stats::rbinom(n_days, 1L, wet_prob) *
      stats::rgamma(n_days, shape = 0.7, scale = 8)
    evap_noise <- as.numeric(stats::arima.sim(list(ar = 0.7), n = n_days,
                                              sd = 0.6))
    evap <- pmax(4 + 3 * sin(2 * pi * (day - 80) / 365) + evap_noise, 0.3)

    store <- numeric(n_days)
    surface <- numeric(n_days)
    store_prev <- 0
    surface[1L] <- 0
    for (t in day) {
      p_prev <- if (t == 1L) 0 else rain[t - 1L]
      e_prev <- if (t == 1L) 4 else evap[t - 1L]
      store[t] <- (1 - truth$k) * store_prev + truth$c * p_prev -
        truth$a * e_prev + stats::rnorm(1L, sd = truth$sigma_s)
      store_prev <- store[t]
      if (t < n_days) {
        surface[t + 1L] <- (1 - truth$l) * surface[t] + truth$g * store[t] +
          truth$e * rain[t] - truth$b * evap[t] +
          stats::rnorm(1L, sd = truth$sigma_x)
      }
    }

    surface_missing <- logical(n_days)
    n_early <- stats::rpois(1L, 6) + 1L
    for (start in sample(1:680, n_early)) {
      span <- start + seq_len(1L + stats::rgeom(1L, 0.1)) - 1L
      surface_missing[span[span <= 700L]] <- TRUE
    }
    outage <- sample(2260:2480, 1L) + seq_len(sample(30:90, 1L)) - 1L
    surface_missing[outage] <- TRUE
    store_missing <- stats::runif(n_days) < 0.01

    list(
      rain = rain, evap = evap, store = store, surface = surface,
      surface_missing = surface_missing, store_missing = store_missing,
      truth = truth
    )
  })
}

## The first gap-free window of `len` days in the surface record, as the day
## indices it covers; an error when the record holds none.
.e1_window <- function(missing, len = 1460L) {
  run <- rle(!missing)
  ends <- cumsum(run$lengths)
  starts <- ends - run$lengths + 1L
  ok <- which(run$values & run$lengths >= len)
  if (!length(ok)) {
    stop("The record holds no gap-free window of ", len, " days.",
         call. = FALSE)
  }
  starts[ok[1L]] + seq_len(len) - 1L
}

## Calibrate by increment regression on the days `cal` of the window, where the
## store is measured (`store` may carry NA on missing days). `forcing = FALSE`
## omits rainfall from both equations, the misspecification that treats the
## forcing as noise.
.e1_calibrate <- function(rec, days, cal, store = rec$store, forcing = TRUE) {
  d <- days[cal]
  s_now <- store[d]
  s_prev <- store[d - 1L]
  p_prev <- rec$rain[d - 1L]
  e_prev <- rec$evap[d - 1L]
  d_x <- d[-length(d)]
  x_now <- rec$surface[d_x]
  dx <- rec$surface[d_x + 1L] - x_now
  if (forcing) {
    fit_s <- stats::lm(I(s_now - s_prev) ~ s_prev + p_prev + e_prev)
    fit_x <- stats::lm(dx ~ x_now + store[d_x] + rec$rain[d_x] +
                         rec$evap[d_x])
    cs <- stats::coef(fit_s)
    cx <- stats::coef(fit_x)
    list(
      s0 = cs[[1L]], k = -cs[[2L]], c = cs[[3L]], a = -cs[[4L]],
      sigma_s = stats::sigma(fit_s),
      x0 = cx[[1L]], l = -cx[[2L]], g = cx[[3L]], e = cx[[4L]],
      b = -cx[[5L]], sigma_x = stats::sigma(fit_x),
      s_mean = mean(s_now, na.rm = TRUE), s_var = stats::var(s_now,
                                                             na.rm = TRUE)
    )
  } else {
    fit_s <- stats::lm(I(s_now - s_prev) ~ s_prev + e_prev)
    fit_x <- stats::lm(dx ~ x_now + store[d_x] + rec$evap[d_x])
    cs <- stats::coef(fit_s)
    cx <- stats::coef(fit_x)
    list(
      s0 = cs[[1L]], k = -cs[[2L]], c = 0, a = -cs[[3L]],
      sigma_s = stats::sigma(fit_s),
      x0 = cx[[1L]], l = -cx[[2L]], g = cx[[3L]], e = 0,
      b = -cx[[4L]], sigma_x = stats::sigma(fit_x),
      s_mean = mean(s_now, na.rm = TRUE), s_var = stats::var(s_now,
                                                             na.rm = TRUE)
    )
  }
}

## The store-state ssm over the window and its observations, the surface
## increments. The state at window step t is the store on day days[t]; its
## prior is the store on the day before the window.
.e1_model <- function(par, rec, days) {
  n <- length(days) - 1L
  d <- days[seq_len(n)]
  s0 <- if (is.null(par$s0)) 0 else par$s0
  x0 <- if (is.null(par$x0)) 0 else par$x0
  state_intercept <- s0 + par$c * rec$rain[d - 1L] - par$a * rec$evap[d - 1L]
  obs_intercept <- x0 - par$l * rec$surface[d] + par$e * rec$rain[d] -
    par$b * rec$evap[d]
  model <- ssm(
    transition = 1 - par$k,
    observation = par$g,
    state_cov = par$sigma_s^2,
    obs_cov = par$sigma_x^2,
    state_intercept = as.list(state_intercept),
    obs_intercept = as.list(obs_intercept),
    init_state = if (is.null(par$s_mean)) 0 else par$s_mean,
    init_cov = if (is.null(par$s_var)) 50 else par$s_var
  )
  list(
    model = model,
    y = rec$surface[d + 1L] - rec$surface[d],
    store = rec$store[d]
  )
}

## A phase-randomised surrogate of a series: the same amplitude spectrum, the
## Fourier phases drawn uniformly, so the persistence is kept and any relation
## to another series is destroyed.
.phase_surrogate <- function(x, seed) {
  n <- length(x)
  centre <- mean(x)
  spec <- stats::fft(x - centre)
  half <- 2:ceiling(n / 2)
  phases <- withr::with_seed(seed, stats::runif(length(half), 0, 2 * pi))
  spec[half] <- Mod(spec[half]) * exp(1i * phases)
  spec[n + 2L - half] <- Conj(spec[half])
  if (n %% 2L == 0L) {
    spec[n / 2L + 1L] <- Mod(spec[n / 2L + 1L])
  }
  Re(stats::fft(spec, inverse = TRUE)) / n + centre
}

## The measured store with its calibration span replaced by a phase-randomised
## surrogate. Missing days are filled linearly only to draw the surrogate and
## stay missing in it, so the surrogate store is recalibrated on the same days.
.e1_surrogate_store <- function(rec, days, cal, seed) {
  measured <- ifelse(rec$store_missing, NA, rec$store)
  span <- c(days[1L] - 1L, days[cal])
  observed <- measured[span]
  at <- seq_along(observed)
  filled <- stats::approx(at, observed, at, rule = 2L)$y
  surrogate <- .phase_surrogate(filled, seed)
  surrogate[is.na(observed)] <- NA
  measured[span] <- surrogate
  measured
}
