# A change-point detection result

An S7 object holding the output of
[`detect_changepoint()`](https://max578.github.io/kalmix/reference/detect_changepoint.md):
the detected change-point locations, the per-segment means, and the
penalised criterion the search used.

## Usage

``` r
changepoint_fit(
  changepoints = integer(0),
  n_segments = integer(0),
  segment_means = numeric(0),
  penalty = numeric(0),
  method = character(0)
)
```

## Arguments

- changepoints:

  An integer vector of the detected change-point indices (the last index
  of each segment but the last); empty if no change is supported.

- n_segments:

  Integer scalar — the number of segments, `length(changepoints) + 1`.

- segment_means:

  A numeric vector of the fitted mean of each segment.

- penalty:

  Numeric scalar — the per-split penalty that was applied.

- method:

  Character scalar — the detection method used.

## Value

An S7 object of class `changepoint_fit`.

## See also

Other change-point:
[`detect_changepoint()`](https://max578.github.io/kalmix/reference/detect_changepoint.md)
