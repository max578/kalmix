# A hidden Markov model specification

An S7 object specifying a discrete-state hidden Markov model with
univariate Gaussian emissions, as built by the constructor of the same
name. The hidden state follows a Markov chain with the given initial
distribution and transition matrix; in state `j` the observation is
Gaussian with mean `emission_mean[j]` and standard deviation
`emission_sd[j]`.

## Usage

``` r
hmm(
  init_prob = numeric(0),
  transition = numeric(0),
  emission_mean = numeric(0),
  emission_sd = numeric(0)
)
```

## Arguments

- init_prob:

  A length-`k` vector of initial state probabilities, summing to one.

- transition:

  A `k` by `k` row-stochastic transition matrix.

- emission_mean:

  A length-`k` vector of per-state emission means.

- emission_sd:

  A length-`k` vector of per-state emission standard deviations, all
  strictly positive.

## Value

An S7 object of class `hmm`.

## See also

[`hmm_filter()`](https://max578.github.io/kalmix/reference/hmm_filter.md),
[`hmm_viterbi()`](https://max578.github.io/kalmix/reference/hmm_viterbi.md).

Other hidden-markov:
[`hmm_filter()`](https://max578.github.io/kalmix/reference/hmm_filter.md),
[`hmm_fit()`](https://max578.github.io/kalmix/reference/hmm_fit.md),
[`hmm_viterbi()`](https://max578.github.io/kalmix/reference/hmm_viterbi.md)

## Examples

``` r
## A two-state mean-shift model: a low state and a high state.
model <- hmm(
  init_prob = c(0.5, 0.5),
  transition = matrix(c(0.95, 0.05, 0.05, 0.95), nrow = 2, byrow = TRUE),
  emission_mean = c(0, 3),
  emission_sd = c(1, 1)
)
model
#> <hmm>: 2-state Gaussian hidden Markov model
#>   emission means : 0, 3 
#>   emission sds   : 1, 1 
```
