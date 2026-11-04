# A hidden Markov model fit

An S7 object holding the output of
[`hmm_filter()`](https://max578.github.io/kalmix/reference/hmm_filter.md):
the filtered and smoothed state posteriors, the smoothed most-likely
state at each step, and the model log-likelihood.

## Usage

``` r
hmm_fit(
  filtered = numeric(0),
  smoothed = numeric(0),
  state_path = integer(0),
  log_lik = numeric(0),
  model = hmm()
)
```

## Arguments

- filtered:

  An `n` by `k` matrix of filtered state posteriors.

- smoothed:

  An `n` by `k` matrix of smoothed state posteriors.

- state_path:

  An integer vector of the per-step smoothed modal state.

- log_lik:

  Numeric scalar — the model log-likelihood.

- model:

  The [hmm](https://max578.github.io/kalmix/reference/hmm.md) that was
  filtered.

## Value

An S7 object of class `hmm_fit`.

## See also

Other hidden-markov:
[`hmm()`](https://max578.github.io/kalmix/reference/hmm.md),
[`hmm_filter()`](https://max578.github.io/kalmix/reference/hmm_filter.md),
[`hmm_viterbi()`](https://max578.github.io/kalmix/reference/hmm_viterbi.md)
