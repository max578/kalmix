# Hidden Markov model filtering and smoothing

Runs the forward-backward recursion over an
[hmm](https://max578.github.io/kalmix/reference/hmm.md). The forward
pass gives the filtered state posteriors \\P(s_t = j \mid y\_{1:t})\\
and the model log-likelihood; the backward pass combines with it to give
the smoothed posteriors \\P(s_t = j \mid y\_{1:n})\\. The recursion is
carried in the log domain and renormalised each step, so it is stable
over long series.

## Usage

``` r
hmm_filter(model, y)
```

## Arguments

- model:

  An [hmm](https://max578.github.io/kalmix/reference/hmm.md).

- y:

  A numeric vector of observations.

## Value

An [hmm_fit](https://max578.github.io/kalmix/reference/hmm_fit.md).

## References

Rabiner, L. R. (1989). A tutorial on hidden Markov models and selected
applications in speech recognition. *Proceedings of the IEEE*, 77(2),
257–286.

## See also

[`hmm_viterbi()`](https://max578.github.io/kalmix/reference/hmm_viterbi.md)
for the most likely path.

Other hidden-markov:
[`hmm()`](https://max578.github.io/kalmix/reference/hmm.md),
[`hmm_fit()`](https://max578.github.io/kalmix/reference/hmm_fit.md),
[`hmm_viterbi()`](https://max578.github.io/kalmix/reference/hmm_viterbi.md)

## Examples

``` r
model <- hmm(
  init_prob = c(0.5, 0.5),
  transition = matrix(c(0.95, 0.05, 0.05, 0.95), nrow = 2, byrow = TRUE),
  emission_mean = c(0, 3), emission_sd = c(1, 1)
)
set.seed(1)
y <- c(rnorm(40, 0), rnorm(40, 3))
fit <- hmm_filter(model, y)
fit@log_lik
#> [1] -113.5288
```
