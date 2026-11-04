# Detect change-points in the mean of a sequence

Finds shifts in the mean of a Gaussian sequence by binary segmentation
on the single-change-point likelihood-ratio statistic. At each stage the
segment is split at the location whose two-mean fit most improves the
Gaussian fit over a single-mean fit; the split is kept only when the
improvement clears a penalty, otherwise the segment is declared
homogeneous.

## Usage

``` r
detect_changepoint(x, penalty = "mbic", min_segment = 5L)
```

## Arguments

- x:

  A numeric vector — the sequence to scan.

- penalty:

  Numeric scalar, `"mbic"`, `"sic"`, or `"bic"`. A number is used
  directly as the per-split penalty on the statistic; `"mbic"` (the
  default) uses \\3\log(n)\\ and `"sic"` (alias `"bic"`) uses
  \\\log(n)\\. Larger penalties yield fewer change-points.

- min_segment:

  Integer scalar — the shortest admissible segment length, so a single
  outlier is not declared its own segment. Defaults to `5`.

## Value

A
[changepoint_fit](https://max578.github.io/kalmix/reference/changepoint_fit.md).

## Details

The single-change statistic at split \\\tau\\ is the drop in the
Gaussian twice-negative-profile-log-likelihood, computed in closed form
from the segment sums and sums of squares, \$\$n \log
\hat\sigma^2\_{1:n} - \tau \log \hat\sigma^2\_{1:\tau} - (n - \tau)\log
\hat\sigma^2\_{\tau+1:n},\$\$ the variance being estimated within each
candidate segment.

The penalty matters more than the statistic. Under the null of one
homogeneous segment the best-split statistic is far from zero – on a
length-100 series its null mean is near `7` and its 95th percentile near
`13` – so the plain Schwarz penalty \\\log(n)\\ (about `4.6` at that
length) over-segments badly. The default `"mbic"` penalty here is an
empirically calibrated \\3\log(n)\\, strengthened in the spirit of the
modified Bayesian information criterion of Zhang and Siegmund (2007) to
account for the change location being estimated (their criterion is a
different functional; the name is kept for the shared motivation). On
homogeneous Gaussian series it was calibrated to a false-detection rate
at or below `6\%` from `n = 100` upward while retaining full power
against a one-standard-deviation mean shift. The weaker `"sic"`
(\\\log(n)\\, alias `"bic"`) penalty and any numeric value are offered
for callers who want to tune sensitivity deliberately, accepting more
false positives.

## References

Scott, A. J. and Knott, M. (1974). A cluster analysis method for
grouping means in the analysis of variance. *Biometrics*, 30(3),
507–512. (Binary segmentation.) Killick, R., Fearnhead, P. and Eckley,
I. A. (2012). Optimal detection of changepoints with a linear
computational cost. *Journal of the American Statistical Association*,
107(500), 1590–1598.

Zhang, N. R. and Siegmund, D. O. (2007). A modified Bayes information
criterion with applications to the analysis of comparative genomic
hybridization data. *Biometrics*, 63(1), 22–32. (The motivation for
strengthening the per-split penalty; the `"mbic"` value here is an
empirically calibrated \\3\log(n)\\, not their functional.)

## See also

Other change-point:
[`changepoint_fit()`](https://max578.github.io/kalmix/reference/changepoint_fit.md)

## Examples

``` r
set.seed(1)
x <- c(rnorm(50, 0), rnorm(50, 4), rnorm(50, 1))
fit <- detect_changepoint(x)
fit@changepoints
#> [1]  50 100
```
