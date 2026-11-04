# Most likely hidden-state path (Viterbi)

Returns the single most likely sequence of hidden states given the whole
observed series, by the Viterbi (1967) dynamic-programming recursion in
the log domain. Unlike the per-step smoothed mode from
[`hmm_filter()`](https://max578.github.io/kalmix/reference/hmm_filter.md),
the Viterbi path is jointly optimal: it is the state sequence that
maximises the joint posterior, and so respects the transition structure
across steps.

## Usage

``` r
hmm_viterbi(model, y)
```

## Arguments

- model:

  An [hmm](https://max578.github.io/kalmix/reference/hmm.md).

- y:

  A numeric vector of observations.

## Value

An integer vector of length `length(y)`, the most likely state index at
each step.

## References

Viterbi, A. (1967). Error bounds for convolutional codes and an
asymptotically optimum decoding algorithm. *IEEE Transactions on
Information Theory*, 13(2), 260–269.

## See also

[`hmm_filter()`](https://max578.github.io/kalmix/reference/hmm_filter.md).

Other hidden-markov:
[`hmm()`](https://max578.github.io/kalmix/reference/hmm.md),
[`hmm_filter()`](https://max578.github.io/kalmix/reference/hmm_filter.md),
[`hmm_fit()`](https://max578.github.io/kalmix/reference/hmm_fit.md)

## Examples

``` r
model <- hmm(
  init_prob = c(0.5, 0.5),
  transition = matrix(c(0.95, 0.05, 0.05, 0.95), nrow = 2, byrow = TRUE),
  emission_mean = c(0, 3), emission_sd = c(1, 1)
)
set.seed(1)
y <- c(rnorm(40, 0), rnorm(40, 3))
table(hmm_viterbi(model, y))
#> 
#>  1  2 
#> 40 40 
```
