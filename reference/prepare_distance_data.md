# Check and prepare distance data for fitting

Checks a table of detections and returns it in the form
[`mrds::ddf()`](https://rdrr.io/pkg/mrds/man/ddf.html) expects.
[`sweep_models()`](https://camilleross.org/dsfit/reference/sweep_models.md)
calls it before fitting. It is exported so the checks can be run on
their own.

## Usage

``` r
prepare_distance_data(data, truncation, left = NULL, breaks = NULL)
```

## Arguments

- data:

  Data frame, one row per detection. Needs a numeric `distance` column
  (exact) or numeric `distbegin` and `distend` columns (binned).
  Optional columns: `object` (detection ID) and `distance_source`.

- truncation:

  Number. Right truncation distance, in the units of the distances.
  Required. For binned data it must not fall inside a bin.

- left:

  Number or `NULL` (default). Left truncation distance. `NULL` or 0
  means no left truncation. For binned data it must not fall inside a
  bin.

- breaks:

  Numeric vector or `NULL` (default). Bin cutpoints for binned data,
  strictly increasing, from `left` (or 0) to `truncation`. Derived from
  the bins when `NULL`. Ignored, with a warning, for exact data.

## Value

A list:

- `data`:

  The prepared data frame, ready for
  [`mrds::ddf()`](https://rdrr.io/pkg/mrds/man/ddf.html). For binned
  data, `distance` holds each bin's midpoint.

- `binned`:

  `TRUE` for binned data, `FALSE` for exact.

- `breaks`:

  The cutpoints used (binned), or `NULL` (exact).

- `n_dropped`:

  Number of input rows not in `data`.

- `dropped`:

  Named integer vector splitting the drops by reason: `no_distance`,
  `beyond_truncation`, `inside_left`. It shows whether truncation
  trimmed a tail or removed most of the survey.

## Details

Distances are *exact* (one `distance` per detection) or *binned* (an
interval from `distbegin` to `distend` per detection, as recorded by
strip or band surveys). The two are fitted with different likelihoods.

## How it works

The steps run in this order. The first refusal stops the function with
an error. Bin edges are compared with a small relative tolerance, so
edges converted between units (`0.1 * 3` against `0.3`) count as equal.

1.  Check the arguments. `data` must be a data frame; a tibble is
    converted to a plain data frame. `truncation` must be one positive
    finite number. `left`, if given, must be one non-negative finite
    number smaller than `truncation`.

2.  Check the distance columns. Each of `distance`, `distbegin` and
    `distend` that is present must be numeric (an all-`NA` column is
    allowed) and not negative.

3.  Decide the distance type. Refuse a table with no distances, naming a
    lone `distbegin` or `distend` column if that is the cause. Refuse a
    table with both exact and binned distances.

4.  Check `distance_source`, if present, on the exact distances that
    will be fitted (within `left` to `truncation`). Refuse `"break_off"`
    distances. Warn about `"circling"` distances.

5.  Count, by reason, the rows that will be dropped: no distance, beyond
    `truncation`, or inside `left`.

6.  For binned data:

    1.  Drop rows with a missing `distbegin` or `distend`.

    2.  Refuse any `distend` of `Inf`.

    3.  Refuse any bin with `distend` not greater than `distbegin`.

    4.  Refuse a `truncation` or `left` that falls strictly inside a
        recorded bin. This applies whether or not `breaks` is supplied.

    5.  Drop bins that end beyond `truncation` or begin inside `left`.

    6.  Refuse if no rows remain.

    7.  Derive `breaks` from the bins, refusing bins that do not tile.
        If `breaks` is supplied instead, check that it is strictly
        increasing and contains every recorded bin edge, and refuse it
        if it runs past `left` (or 0) to `truncation`.

    8.  Refuse if the highest break is not `truncation`.

    9.  Refuse if the lowest break is not `left` (or 0 when `left` is
        `NULL`).

    10. Set `distance` to each bin's midpoint, as `Distance::ds()` does.
        The binned likelihood uses only `distbegin` and `distend`.

7.  For exact data:

    1.  Warn that `breaks` is ignored, if it was supplied.

    2.  Remove the `distbegin` and `distend` columns.

    3.  Drop rows with no distance, beyond `truncation`, or inside
        `left`.

    4.  Refuse if no rows remain.

8.  Add an `object` column numbering the rows if there is none. Refuse
    missing or duplicated `object` values.

A flatfile records a sample with no detections as a row with no
distance, so dropping such rows is expected. Every dropped row is
counted in the return value.

## What it refuses and why

In the order the checks run:

|  |  |
|----|----|
| Condition | Reason |
| Non-numeric distances | Text or factor codes would be compared to `truncation` as text or level numbers, keeping the wrong rows. |
| Negative distances | A perpendicular distance has no side. Use [`abs()`](https://rdrr.io/r/base/MathFun.html) if the sign records the side of the line. |
| No distances, or only one of `distbegin` and `distend` | There is nothing to fit. A binned distance needs both ends. |
| Exact and binned distances together | The two likelihoods differ, so their AICs cannot be compared in one sweep. Split the table on its distance-source column and sweep each part. |
| `distance_source == "break_off"` | A break-off distance runs from where the aircraft left the line to the logged position. It is not perpendicular to the line. |
| `distend` of `Inf` | An open top bin cannot be fitted. Drop those rows or close the bin. This applies even if truncation would drop the bin. |
| `distend` not greater than `distbegin` | An inverted or zero-width bin is a recording error. `mrds` fails on it with an unrelated message. |
| `truncation` or `left` strictly inside a recorded bin | The bin would be dropped whole, losing its detections while the fit still covered part of it. Truncate at a bin edge. |
| No rows left after truncation | There is nothing to fit. |
| Bins that do not tile (derived `breaks`) | Bins that leave gaps or overlap do not define one set of cutpoints. Supply `breaks`. |
| `breaks` not strictly increasing, or missing a recorded bin edge | Goodness of fit is computed over `breaks`, so `breaks` must be the survey's own cutpoints. |
| `breaks` running past `left` (or 0) to `truncation` | Cutpoints outside the fitted range describe effort that is not fitted. Keep only those inside it. |
| Highest break not equal to `truncation` | A binned fit integrates over the bins. A gap between the top bin and `truncation` is effort with no bin. |
| Lowest break not equal to `left` (or 0) | The same gap at the near end. Derived breaks give it when the innermost bin had no detections. Supply `breaks` to fix it. |
| Missing `object` | `mrds` identifies detections by `object`. Drop the column to have rows numbered. |
| Duplicated `object` | `mrds` identifies detections by `object`. |

## What it warns about

- `distance_source == "circling"`: the animal's position while the
  aircraft circled, projected onto the line. It is a perpendicular
  distance, but measured minutes after the detection.
  `distsamp::detection_data()` excludes these rows unless
  `include_circling = TRUE`. They are kept, and the warning gives their
  count.

- `breaks` supplied with exact distances: it is ignored.

## See also

[`sweep_models()`](https://camilleross.org/dsfit/reference/sweep_models.md)

## Examples

``` r
d <- data.frame(object = 1:5, distance = c(10, 50, 120, NA, 900))
prep <- prepare_distance_data(d, truncation = 400)
prep$n_dropped
#> [1] 2
prep$dropped
#>       no_distance beyond_truncation       inside_left 
#>                 1                 1                 0 
prep$data
#>   object distance
#> 1      1       10
#> 2      2       50
#> 3      3      120
```
