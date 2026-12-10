# Reconnect an `EZbakRArrowData` object to its on-disk Arrow dataset

After saving an `EZbakRArrowData` object with
[`saveRDS()`](https://rdrr.io/r/base/readRDS.html) and loading it in a
new R session with [`readRDS()`](https://rdrr.io/r/base/readRDS.html),
EZbakR automatically reconnects to the original Arrow dataset path if it
still exists on disk. If you moved the dataset directory (for example,
after transferring files from an HPC cluster to a local machine) or want
to attach a new
[`arrow::Dataset`](https://arrow.apache.org/docs/r/reference/Dataset.html)
/ `arrow_dplyr_query`, call `ReconnectArrow()` to re-bind the Arrow
backend while preserving all existing downstream tables (`fractions`,
`kinetics`, `averages`, `comparisons`, `dynamics`, `readcounts`, etc.).

## Usage

``` r
ReconnectArrow(
  obj,
  cBds = NULL,
  format = NULL,
  partitioning = NULL,
  hive_style = TRUE,
  validate = TRUE,
  ...
)
```

## Arguments

- obj:

  An `EZbakRArrowData` object.

- cBds:

  Optional new dataset path (directory or vector of files) or live
  [`arrow::Dataset`](https://arrow.apache.org/docs/r/reference/Dataset.html)
  / `arrow_dplyr_query`. If `NULL` (the default), attempts to reopen the
  path recorded in `obj$metadata$arrow_spec`.

- format:

  Optional file format passed to
  [`arrow::open_dataset()`](https://arrow.apache.org/docs/r/reference/open_dataset.html)
  when `cBds` is a character path.

- partitioning:

  Optional partitioning specification passed to
  [`arrow::open_dataset()`](https://arrow.apache.org/docs/r/reference/open_dataset.html)
  when `cBds` is a character path.

- hive_style:

  Logical passed to
  [`arrow::open_dataset()`](https://arrow.apache.org/docs/r/reference/open_dataset.html)
  (`TRUE` by default).

- validate:

  Logical; if `TRUE` (default), verify that required columns and
  `metadf$sample` entries exist in the reconnected dataset.

- ...:

  Additional arguments forwarded to
  [`arrow::open_dataset()`](https://arrow.apache.org/docs/r/reference/open_dataset.html)
  when `cBds` is a character path.

## Value

The input `obj` with a live `cBds` handle and updated
`metadata$arrow_spec`, with all existing analysis results intact.

## Examples

``` r
simdata <- EZSimulate(20)
ds_dir <- file.path(tempdir(), "ezbakr_reconnect_demo")
WriteCBArrow(simdata$cB, ds_dir, overwrite = TRUE)
ezbdo <- EZbakRArrowData(ds_dir, simdata$metadf)

rds_path <- tempfile(fileext = ".rds")
saveRDS(ezbdo, rds_path)
ezbdo_loaded <- readRDS(rds_path)
ezbdo_loaded <- ReconnectArrow(ezbdo_loaded, ds_dir)
```
