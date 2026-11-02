## The soil-water class on planted truth (fixtures in setup-e1.R): a hidden
## store, an observed surface, rainfall and evaporation as known forcings,
## calibration by increment regression on the first two years of a uniform
## 1,460-day window, and the store withheld on the last two. Each tolerance is
## either a rule fixed by the design (the reconstruction gate, the adequacy
## level) or a multiple of a seed-to-seed spread measured inside the test on a
## reference batch of records distinct from the records it is applied to.

.e1_par_names <- c("k", "c", "a", "sigma_s", "l", "g", "e", "b", "sigma_x")

## One record, windowed and calibrated, with the calibrated and planted models.
.e1_case <- function(seed, truth = .e1_truth(), forcing = TRUE) {
  rec <- .sim_e1(truth = truth, seed = seed)
  days <- .e1_window(rec$surface_missing)
  store <- ifelse(rec$store_missing, NA, rec$store)
  par <- .e1_calibrate(rec, days, 1:730, store = store, forcing = forcing)
  list(
    rec = rec, days = days, par = par,
    hat = .e1_model(par, rec, days),
    planted = .e1_model(truth, rec, days)
  )
}

test_that("the analysis window is uniform and gap-free", {
  rec <- .sim_e1(seed = 1L)
  expect_gt(sum(rec$surface_missing), 0L)
  days <- .e1_window(rec$surface_missing)
  expect_length(days, 1460L)
  expect_true(all(diff(days) == 1L))
  expect_false(any(rec$surface_missing[days]))
  expect_error(.e1_window(rep(c(FALSE, TRUE), 1000L)), "gap-free")
})

test_that("increment regression recovers the planted parameters", {
  ## Rule: the seed-to-seed spread of each estimate is measured over thirty
  ## reference records; each of five further records must land within four of
  ## those standard deviations of the planted value.
  truth <- unlist(.e1_truth()[.e1_par_names])
  estimate <- function(seed) unlist(.e1_case(seed)$par[.e1_par_names])
  reference <- vapply(101:130, estimate, numeric(length(truth)))
  spread <- apply(reference, 1L, stats::sd)
  for (seed in 1:5) {
    expect_true(all(abs(estimate(seed) - truth) <= 4 * spread))
  }
})

test_that("the withheld store is reconstructed and the lead-time tracks the planted model", {
  skip_on_cran()
  ## Rule: on the held-out half of the window, where the store never entered a
  ## fit, the smoothed store correlates with the truth above a fixed threshold
  ## of 0.7; the calibrated model's lead-time lies within four measured
  ## standard deviations of the planted model's lead-time on the same record,
  ## the spread measured over twelve reference records.
  test_days <- 731:1459
  lead_gap <- function(case) {
    aci(case$hat$model, case$hat$y)@lead_time -
      aci(case$planted$model, case$planted$y)@lead_time
  }
  spread <- stats::sd(vapply(201:212, function(s) lead_gap(.e1_case(s)),
                             numeric(1L)))
  for (seed in 1:3) {
    case <- .e1_case(seed)
    fit <- aci(case$hat$model, case$hat$y)
    store_hat <- fit@smoother@smoothed_mean[test_days, 1L]
    expect_gt(stats::cor(store_hat, case$hat$store[test_days]), 0.7)
    expect_false(fit@censored)
    expect_gt(fit@lead_time, 0)
    expect_lte(abs(lead_gap(case)), 4 * spread)
  }
})

test_that("innovations adequacy gates the read-out before any claim", {
  skip_on_cran()
  ## With rainfall omitted from the calibration the rain is left in the
  ## surface innovations as skewed noise, and every read-out abstains, typed,
  ## for the model's inadequacy.
  omitted <- vapply(
    301:320,
    function(seed) {
      wrong <- .e1_case(seed, forcing = FALSE)
      fit <- aci(wrong$hat$model, wrong$hat$y, lead_time = FALSE)
      inherits(fit, "kalmix_abstention") &&
        identical(fit@grounding_reason, "model_inadequate")
    },
    logical(1L)
  )
  expect_true(all(omitted))
})

test_that("the nil control reports no causal information", {
  ## The planted store does not enter the surface (g = 0). With that model the
  ## smoother cannot improve on the filter: no causal information and no
  ## lead-time, on the full forced class.
  nil <- .e1_case(1L, truth = .e1_truth(g = 0))
  fit <- aci(nil$planted$model, nil$planted$y)
  expect_lt(max(fit@causal_information), 1e-12)
  expect_identical(fit@lead_time, 0)
})

test_that("a calibrated read-out is read against its surrogate band", {
  skip_on_cran()
  ## The store's calibration span is replaced by phase-randomised surrogates,
  ## which keep its persistence and break its link to the surface, and each is
  ## recalibrated and read through the same calls. Rule: a nil record's mean
  ## causal information does not exceed all nineteen of its surrogates (a
  ## rank test at 0.05).
  band <- function(case, seed_base) {
    vapply(
      seq_len(19L),
      function(i) {
        store <- .e1_surrogate_store(case$rec, case$days, 1:730,
                                     seed = seed_base + i)
        par <- .e1_calibrate(case$rec, case$days, 1:730, store = store)
        sur <- .e1_model(par, case$rec, case$days)
        aci(sur$model, sur$y, lead_time = FALSE)@mean_causal_information
      },
      numeric(1L)
    )
  }
  nil <- .e1_case(1L, truth = .e1_truth(g = 0))
  info <- aci(nil$hat$model, nil$hat$y,
              lead_time = FALSE)@mean_causal_information
  expect_lte(info, max(band(nil, 8000L)))
})
