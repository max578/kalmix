# Package index

## Linear-Gaussian state space

Build a state-space model and run the closed-form Kalman filter and
Rauch-Tung-Striebel smoother.

- [`ssm()`](https://max578.github.io/kalmix/reference/ssm.md) : A
  linear-Gaussian state-space model
- [`kalman_filter()`](https://max578.github.io/kalmix/reference/kalman_filter.md)
  : Kalman filter for a linear-Gaussian state-space model
- [`rts_smoother()`](https://max578.github.io/kalmix/reference/rts_smoother.md)
  : Rauch-Tung-Striebel smoother for a linear-Gaussian state-space model
- [`kalman_fit()`](https://max578.github.io/kalmix/reference/kalman_fit.md)
  : A Kalman filter pass
- [`rts_fit()`](https://max578.github.io/kalmix/reference/rts_fit.md) :
  A Rauch-Tung-Striebel smoother pass
- [`ssm_fit()`](https://max578.github.io/kalmix/reference/ssm_fit.md) :
  Fit ssm noise parameters by maximum likelihood
- [`ssm_mle()`](https://max578.github.io/kalmix/reference/ssm_mle.md) :
  A maximum-likelihood ssm fit
- [`estimate_obs_df()`](https://max578.github.io/kalmix/reference/estimate_obs_df.md)
  : Choose the Student-t degrees of freedom by profile likelihood
- [`innovation_diagnostics()`](https://max578.github.io/kalmix/reference/innovation_diagnostics.md)
  : Model-adequacy diagnostics for a fitted state-space model
- [`innov_diag()`](https://max578.github.io/kalmix/reference/innov_diag.md)
  : Innovation diagnostics for a fitted state-space model

## Regime switching

Filter a series that switches between several linear-Gaussian regimes.

- [`mixture_filter()`](https://max578.github.io/kalmix/reference/mixture_filter.md)
  : Regime-switching Gaussian-mixture filter
- [`mixture_smoother()`](https://max578.github.io/kalmix/reference/mixture_smoother.md)
  : Regime-switching (Kim) smoother
- [`regime_fit()`](https://max578.github.io/kalmix/reference/regime_fit.md)
  : A regime-switching mixture filter pass
- [`regime_smooth()`](https://max578.github.io/kalmix/reference/regime_smooth.md)
  : A regime-switching smoother pass

## Hidden Markov models

Discrete-state filtering, smoothing and Viterbi decoding.

- [`hmm()`](https://max578.github.io/kalmix/reference/hmm.md) : A hidden
  Markov model specification
- [`hmm_filter()`](https://max578.github.io/kalmix/reference/hmm_filter.md)
  : Hidden Markov model filtering and smoothing
- [`hmm_viterbi()`](https://max578.github.io/kalmix/reference/hmm_viterbi.md)
  : Most likely hidden-state path (Viterbi)
- [`hmm_fit()`](https://max578.github.io/kalmix/reference/hmm_fit.md) :
  A hidden Markov model fit

## Change-point detection

Detect shifts in the mean of a sequence.

- [`detect_changepoint()`](https://max578.github.io/kalmix/reference/detect_changepoint.md)
  : Detect change-points in the mean of a sequence
- [`changepoint_fit()`](https://max578.github.io/kalmix/reference/changepoint_fit.md)
  : A change-point detection result

## Causal inference

The single-case interrupted-time-series causal contrast and the
time-resolved assimilative-causal-inference read-out.

- [`its_causal()`](https://max578.github.io/kalmix/reference/its_causal.md)
  : Single-case interrupted-time-series causal effect
- [`its_fit()`](https://max578.github.io/kalmix/reference/its_fit.md) :
  A single-case interrupted-time-series causal contrast
- [`aci()`](https://max578.github.io/kalmix/reference/aci.md) :
  Assimilative Causal Inference read-out for a state-space model
- [`causal_information_rate()`](https://max578.github.io/kalmix/reference/causal_information_rate.md)
  : Objective causal influence range and decision lead-time
- [`aci_fit()`](https://max578.github.io/kalmix/reference/aci_fit.md) :
  An Assimilative Causal Inference read-out

## Pairs-trading application

Mean-reverting spread estimation and the volatility-regime filter.

- [`spread_series()`](https://max578.github.io/kalmix/reference/spread_series.md)
  : Build a cointegration spread from two price series
- [`ou_fit()`](https://max578.github.io/kalmix/reference/ou_fit.md) :
  Fit Ornstein-Uhlenbeck mean reversion to a spread
- [`spread_model()`](https://max578.github.io/kalmix/reference/spread_model.md)
  : A fitted mean-reverting spread model
- [`half_life()`](https://max578.github.io/kalmix/reference/half_life.md)
  : Mean-reversion half-life of a spread model
- [`kalmix_filter()`](https://max578.github.io/kalmix/reference/kalmix_filter.md)
  : Filter a regime-switching spread state (mixture Kalman)
