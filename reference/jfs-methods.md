# Methods for jfs objects

Collection of methods for objects of class `jfs`.

`p.adjust()` is an S3 generic for adjusting p-values in flip-score
results or numeric vectors.

## Usage

``` r
p.adjust(p, ..., object)

# Default S3 method
p.adjust(p, method = "holm", n = length(p), ...)

# S3 method for class 'flipscores'
p.adjust(p, method = "maxT", tail = 0, ...)

# S3 method for class 'jfs'
p.adjust(p, method = "maxT", tail = 0, ...)

# S3 method for class 'fs_lm'
p.adjust(p, method = "maxT", tail = 0, ...)

# S3 method for class 'fs_contrasts'
p.adjust(p, method = "maxT", tail = 0, ...)
```

## Arguments

- p:

  A numeric vector of p-values, or an object of class `flipscores`,
  `jfs`, `fs_lm`, or `fs_contrasts`.

- ...:

  Additional arguments passed to the flip-score adjustment procedure,
  such as `alphas` and `weights` for maxT.

- object:

  Compatibility alias for `p`. Supply only one of them.

- method:

  For flip-score results, `"maxT"` (default), `"minP"` (also `"minp"`,
  `"Tippet"`, or `"Tippett"`), or a function that takes the
  tail-transformed `Tspace` matrix and returns one adjusted p-value per
  column. For numeric vectors, a method supported by
  [`stats::p.adjust`](https://rdrr.io/r/stats/p.adjust.html), defaulting
  to `"holm"`.

- n:

  Total number of hypotheses, used only for numeric vectors.

- tail:

  argument: expresses the tail direction of the alternative hypothesis.
  It can be "two.sided" (or 0, the default), "less" (or -1) or "greater"
  (or +1).

## Value

For flip-score results, the object with adjusted p-values in
`summary_table$p.adj` and the method in `p.adjust.method`. For numeric
input, a vector of adjusted p-values.

## Details

After loading `flipscores`, use `p.adjust(result)` to dispatch on the
result's class. Flip-score methods add `p.adj` to `summary_table` and
retain the original object class. The default method delegates numeric
input to [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html).
Calling [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html)
directly does not perform S3 dispatch.
