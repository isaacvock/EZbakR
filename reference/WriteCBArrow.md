# Write `cB` data to a `sample`-partitioned Parquet Arrow dataset

Convenience helper that writes an in-memory `cB` table, an `EZbakRData`
object, an
[`arrow::Dataset`](https://arrow.apache.org/docs/r/reference/Dataset.html),
or one or more `.csv` / `.csv.gz` / `.tsv` / `.tsv.gz` / `.parquet` `cB`
files (e.g., from `fastq2EZbakR`) to an on-disk Arrow dataset
partitioned by `sample`, automatically casting mutation counts,
nucleotide base counts, and `n` to compact integer types (`int32`, or
`int64` when values exceed 32-bit integer range).

## Usage

``` r
WriteCBArrow(
  cB,
  path,
  format = "parquet",
  partitioning = "sample",
  overwrite = FALSE,
  ...
)
```

## Arguments

- cB:

  An in-memory `data.frame` / `tibble` / `data.table`, an `EZbakRData`
  object, an
  [`arrow::Dataset`](https://arrow.apache.org/docs/r/reference/Dataset.html)
  / `arrow_dplyr_query`, or a character vector of existing `cB` file
  paths (`.csv`, `.csv.gz`, `.tsv`, `.tsv.gz`, `.parquet`, etc.).

- path:

  Target directory path where the partitioned Arrow dataset will be
  written.

- format:

  Output Arrow file format (`"parquet"` by default).

- partitioning:

  Character vector of columns to Hive-partition by (`"sample"` by
  default).

- overwrite:

  Logical; if `FALSE` (default) and `path` already exists and is
  non-empty, an error is thrown to prevent mixing shards from separate
  runs. If `TRUE`, existing contents of `path` are removed before
  writing.

- ...:

  Additional arguments passed to
  [`arrow::write_dataset()`](https://arrow.apache.org/docs/r/reference/write_dataset.html).

## Value

Invisibly returns the normalized `path` to the written dataset
directory, suitable for piping directly into
[`EZbakRArrowData`](https://isaacvock.github.io/EZbakR/reference/EZbakRArrowData.md).

## Examples

``` r
simdata <- EZSimulate(20)
out_dir <- file.path(tempdir(), "ezbakr_write_cb_demo")
WriteCBArrow(simdata$cB, out_dir, overwrite = TRUE)
ezbdo <- EZbakRArrowData(out_dir, simdata$metadf)
```
