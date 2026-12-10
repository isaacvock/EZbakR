# Plot model-predicted trajectories or read-level mixture histograms for selected features

`EZFitPlot()` visualizes individual feature fits from
[`AssessGoF()`](https://isaacvock.github.io/EZbakR/reference/AssessGoF.md):

- **Mixture models (`source_type = "fractions"`)**: Plots each selected
  feature's observed read-level mutation-count distribution
  (`0, 1, ..., M+` mutations per read) as bars overlaid with the exact
  `nT`-conditioned Binomial component curves (`Old component`,
  `New component`, and `Total mixture`).

- **Kinetic & ODE models (`source_type = "averages"` or `"dynamics"`)**:
  Overlays smooth model-predicted `fraction_high<muttype>` trajectories
  (or categorical condition predictions) onto individual sample
  estimates and 95% profile-likelihood confidence intervals from
  [`EstimateFractions()`](https://isaacvock.github.io/EZbakR/reference/EstimateFractions.md).

## Usage

``` r
EZFitPlot(
  obj,
  features_to_plot = NULL,
  rank_by = c("worst_lof", "worst_wrmse", "worst_rep", "best_fit", "worst_gof",
    "worst_tvd"),
  top_n = 6,
  source_type = NULL,
  source_table = NULL,
  features = NULL,
  deconvolved = NULL,
  parameter = NULL,
  kstrat = NULL,
  graph = NULL,
  grouping_features = NULL,
  repeatID = NULL,
  exactMatch = FALSE,
  x_axis = c("auto", "time", "condition"),
  n_grid = 150,
  show_ci = TRUE,
  annotate_stats = TRUE,
  point_size = 2.2,
  line_width = 0.9,
  ncol = NULL,
  samples = NULL,
  max_mut_plot = 10
)
```

## Arguments

- obj:

  An `EZbakRData` (or `EZbakRArrowData`) object containing
  [`AssessGoF()`](https://isaacvock.github.io/EZbakR/reference/AssessGoF.md)
  output (or upstream
  [`EstimateFractions()`](https://isaacvock.github.io/EZbakR/reference/EstimateFractions.md)
  /
  [`EstimateIsoformFractions()`](https://isaacvock.github.io/EZbakR/reference/EstimateIsoformFractions.md)
  /
  [`DeconvolveFractions()`](https://isaacvock.github.io/EZbakR/reference/DeconvolveFractions.md)
  /
  [`AverageAndRegularize()`](https://isaacvock.github.io/EZbakR/reference/AverageAndRegularize.md)
  /
  [`EZDynamics()`](https://isaacvock.github.io/EZbakR/reference/EZDynamics.md)
  tables).

- features_to_plot:

  Optional character vector of feature names (when a single feature or
  grouping feature identifies genes) or data frame of feature columns to
  plot. If `NULL` (default), selects the top `top_n` features according
  to `rank_by`.

- rank_by:

  Automatic feature ranking criterion when `features_to_plot = NULL`:
  `"worst_lof"` / `"worst_gof"` (default; smallest lack-of-fit / mixture
  GoF p-value), `"worst_wrmse"` / `"worst_tvd"` (largest `wrmse_fn` or
  `mean_tvd`), `"worst_rep"` (smallest replicate dispersion or `-label`
  p-value), or `"best_fit"` (smallest error).

- top_n:

  Number of features to display when `features_to_plot = NULL` (default
  `6`).

- source_type:

  Optional filter (`"fractions"`, `"averages"`, or `"dynamics"`) passed
  to [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md).

- source_table:

  Optional upstream table name passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md).

- features:

  Optional feature vector passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md).

- deconvolved:

  Optional logical filter selecting deconvolved (`TRUE`) vs.
  non-deconvolved (`FALSE`) fraction GoF tables.

- parameter:

  Optional parameter name passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md).

- kstrat:

  Optional kinetic strategy passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md).

- graph:

  Optional `EZDynamics` graph matrix passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md).

- grouping_features:

  Optional `grouping_features` vector passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md).

- repeatID:

  Optional repeat ID passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md).

- exactMatch:

  Logical; passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md)
  (default `FALSE`).

- x_axis:

  Layout mode for kinetic/ODE models: `"auto"` (default), `"time"`
  (continuous label-time trajectory curves starting at `t = 0`), or
  `"condition"` (categorical condition comparison).

- n_grid:

  Number of time-grid evaluation points for smooth trajectory curves
  (default `150`).

- show_ci:

  Logical (default `TRUE`); if `TRUE`, draws 95% profile-likelihood
  confidence intervals on observed sample points in kinetic/ODE plots.

- annotate_stats:

  Logical (default `TRUE`); if `TRUE`, includes `wRMSE` (or `TVD` and
  `failure_mode` for mixture plots) in each facet strip header.

- point_size:

  Point size for observed sample fractions or histogram curve markers
  (default `2.2`).

- line_width:

  Line width for model curves (default `0.9`).

- ncol:

  Optional number of facet columns passed to `facet_wrap()`.

- samples:

  Optional character vector of sample names (or `"all"`) to display when
  `source_type = "fractions"`. When `NULL` (default), displays the
  single most informative representative sample per selected feature.

- max_mut_plot:

  Maximum mutation-count bin (`M+`) displayed on the X-axis when
  `source_type = "fractions"` (default `10`).

## Value

A `ggplot2` object.

## Details

Features can either be specified explicitly via `features_to_plot` or
automatically ranked via `rank_by` (`"worst_lof"`/`"worst_gof"`,
`"worst_wrmse"`/`"worst_tvd"`, `"worst_rep"`, or `"best_fit"`).

## Examples

``` r
simdata <- EZSimulate(30, nreps = 2)
ezbdo <- EZbakRData(simdata$cB, simdata$metadf)
ezbdo <- EstimateFractions(ezbdo)
#> Estimating mutation rates
#> Summarizing data for feature(s) of interest
#> Averaging out the nucleotide counts for improved efficiency
#> Estimating fractions
#> Processing output
ezbdo <- AssessGoF(ezbdo, type = "fractions")
EZFitPlot(ezbdo, top_n = 4)
```
