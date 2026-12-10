# `EZbakRArrowData` object constructor for on-disk Arrow datasets

`EZbakRArrowData` creates an object of class `EZbakRArrowData` backed by
an on-disk Arrow dataset and validates the provided inputs. You may pass
either an open
[`arrow::Dataset`](https://arrow.apache.org/docs/r/reference/Dataset.html)
(or `arrow_dplyr_query`) OR a character path directly to a
Parquet/Feather/CSV/TSV dataset directory or vector of files.

## Usage

``` r
EZbakRArrowData(
  cBds,
  metadf,
  format = NULL,
  partitioning = NULL,
  hive_style = TRUE,
  ...
)
```

## Arguments

- cBds:

  Either a character path (directory path or vector of file paths) OR an
  [`arrow::Dataset`](https://arrow.apache.org/docs/r/reference/Dataset.html)
  / `arrow_dplyr_query` with the following fields:

  - sample: Name given to particular sample from which data was
    collected.

  - mutational counts: Integers corresponding to the number of a
    particular mutation seen in a sequencing read (`TC`, `GA`, `NtoA`,
    etc.).

  - base nucleotide count: Integers corresponding to the number of
    instances of a particular type of nucleotide (`nT`, `nG`, `nA`,
    `nC`, `nU`, `nN`).

  - features: One or more genomic feature columns (`XF`, `GF`, `TEC`,
    etc.).

  - n: Positive integer count of reads with identical values for all
    other columns.

- metadf:

  Data frame detailing various aspects of each of the samples included
  in `cBds` (`sample`, `tl` / `tl_<muttype>` / `tpulse` + `tchase`, and
  experimental covariates such as `treatment` or `batch`).

- format:

  Optional file format string passed to
  [`arrow::open_dataset()`](https://arrow.apache.org/docs/r/reference/open_dataset.html)
  when `cBds` is a character path (e.g., `"parquet"`, `"feather"`,
  `"csv"`, `"tsv"`). Inferred automatically from file extensions when
  `NULL` (default).

- partitioning:

  Optional partitioning specification passed to
  [`arrow::open_dataset()`](https://arrow.apache.org/docs/r/reference/open_dataset.html)
  when `cBds` is a character path. Leave `NULL` (default) to
  automatically detect Hive-style `sample=...` directory partitioning.

- hive_style:

  Logical passed to
  [`arrow::open_dataset()`](https://arrow.apache.org/docs/r/reference/open_dataset.html)
  when `cBds` is a character path (`TRUE` by default).

- ...:

  Additional arguments forwarded to
  [`arrow::open_dataset()`](https://arrow.apache.org/docs/r/reference/open_dataset.html)
  when `cBds` is a character path.

## Value

An `EZbakRArrowData` object containing `cBds`, `metadf`, and
serializable Arrow connection metadata under `metadata$arrow_spec`.

## Details

Objects created with `EZbakRArrowData()` record serializable dataset
metadata in `obj$metadata$arrow_spec` so that saving with
[`saveRDS()`](https://rdrr.io/r/base/readRDS.html) and reloading later
with [`readRDS()`](https://rdrr.io/r/base/readRDS.html) automatically
reconnects to the Arrow dataset when the files remain at the same path.
If the dataset folder has moved, use
[`ReconnectArrow`](https://isaacvock.github.io/EZbakR/reference/ReconnectArrow.md)
to point the object at the new location without losing any downstream
analyses.

## Examples

``` r
library(arrow)
#> 
#> Attaching package: ‘arrow’
#> The following object is masked from ‘package:utils’:
#> 
#>     timestamp
simdata <- EZSimulate(30)

dataset_dir <- file.path(tempdir(), "ezbakr_arrow_example")
WriteCBArrow(simdata$cB, path = dataset_dir, overwrite = TRUE)

# Pass the directory path directly (or pass open_dataset(dataset_dir))
ezbdo <- EZbakRArrowData(dataset_dir, simdata$metadf)
```
