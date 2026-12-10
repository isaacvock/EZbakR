# Materialize an `EZbakRArrowData` object (or filtered slice) into an in-memory `EZbakRData` object

Pulls read-level `cB` data from an on-disk `EZbakRArrowData` object into
a standard in-memory
[`EZbakRData`](https://isaacvock.github.io/EZbakR/reference/EZbakRData.md)
object, pushing optional `samples` and `features` filters down into
Arrow before collecting so you can inspect raw mutation counts or
likelihood curves for specific genes/samples without loading the entire
dataset into RAM.

## Usage

``` r
CollectArrow(
  obj,
  samples = NULL,
  features = NULL,
  feature_col = NULL,
  copy_analyses = TRUE
)
```

## Arguments

- obj:

  An `EZbakRArrowData` object.

- samples:

  Optional character vector of sample names to collect. Defaults to all
  samples in `obj$metadf$sample`.

- features:

  Optional character vector of feature IDs (e.g., gene symbols or
  transcript IDs) to filter to before collecting into R memory.

- feature_col:

  Optional name of the feature column in `cBds` to filter against when
  `features` is supplied. Required only if `cBds` contains multiple
  feature columns.

- copy_analyses:

  Logical; if `TRUE` (default), copy existing `fractions`, `kinetics`,
  `mutation_rates`, `readcounts`, and when unfiltered (`samples = NULL`
  and `features = NULL`) `averages`, `comparisons`, and `dynamics` slots
  onto the returned `EZbakRData` object.

## Value

An in-memory `EZbakRData` object.

## Examples

``` r
simdata <- EZSimulate(25)
ds_dir <- file.path(tempdir(), "ezbakr_collect_demo")
WriteCBArrow(simdata$cB, ds_dir, overwrite = TRUE)
ez_arrow <- EZbakRArrowData(ds_dir, simdata$metadf)

# Materialize two features for interactive inspection
ez_sub <- CollectArrow(ez_arrow, features = c("Gene1", "Gene2"))
```
