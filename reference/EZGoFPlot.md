# Visualize dataset-wide and sample-level goodness of fit

`EZGoFPlot()` provides four complementary diagnostic views of model
goodness of fit computed by
[`AssessGoF()`](https://isaacvock.github.io/EZbakR/reference/AssessGoF.md)
for either mixture models (`source_type = "fractions"`) or kinetic/ODE
models (`source_type = "averages"` or `"dynamics"`), running
[`AssessGoF()`](https://isaacvock.github.io/EZbakR/reference/AssessGoF.md)
automatically on the fly if needed:

- `"volcano"` (default): Feature-level triage plotting distributional or
  fraction error (`mean_tvd` for `"fractions"`; `wrmse_fn` or
  `mean_signed_resid_fn` for `"averages"`/`"dynamics"`) against
  `-log10(padj)`. For mixture GoF, poor fits are additionally colored by
  their mechanistic `dominant_failure_mode`.

- `"sample_qc"`: Per-sample boxplots of residuals or mixture divergence
  (`tvd`, normalized deviance `std_dev`, or `kl_div` for `"fractions"`;
  `obs_fn - pred_fn`, `std_resid`, or logit residuals for
  `"averages"`/`"dynamics"`).

- `"obs_vs_pred"`: Global parity scatter plot of observed vs.
  model-predicted fractions (or unpenalized MLE vs.
  [`EstimateFractions()`](https://isaacvock.github.io/EZbakR/reference/EstimateFractions.md)
  posterior estimates for `"fractions"`) against the `y = x` identity
  line.

- `"residual_trend"`: Median and interquartile ribbon of residuals
  across label time `tl` / predicted fraction (for
  `"averages"`/`"dynamics"`) or across binned `log10(n)` read coverage
  (for `"fractions"`).

## Usage

``` r
EZGoFPlot(
  obj,
  plot_type = c("volcano", "sample_qc", "obs_vs_pred", "residual_trend"),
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
  metric = c("auto", "lof", "joint", "rep", "gof", "nolabel"),
  FDR_cutoff = 0.05,
  rmse_cutoff = 0.05,
  signed = FALSE,
  size = NULL,
  features_to_highlight = NULL,
  highlight_shape = 21,
  highlight_size_diff = 1,
  highlight_stroke = 0.7,
  highlight_fill = NA,
  highlight_color = "black",
  residual_scale = c("fraction", "standardized", "logit"),
  facet_by = NULL
)
```

## Arguments

- obj:

  An `EZbakRData` (or `EZbakRArrowData`) object on which
  [`AssessGoF()`](https://isaacvock.github.io/EZbakR/reference/AssessGoF.md)
  has been run (or containing
  [`EstimateFractions()`](https://isaacvock.github.io/EZbakR/reference/EstimateFractions.md),
  [`EstimateIsoformFractions()`](https://isaacvock.github.io/EZbakR/reference/EstimateIsoformFractions.md),
  [`DeconvolveFractions()`](https://isaacvock.github.io/EZbakR/reference/DeconvolveFractions.md),
  [`AverageAndRegularize()`](https://isaacvock.github.io/EZbakR/reference/AverageAndRegularize.md),
  or
  [`EZDynamics()`](https://isaacvock.github.io/EZbakR/reference/EZDynamics.md)
  outputs).

- plot_type:

  Type of diagnostic plot: `"volcano"`, `"sample_qc"`, `"obs_vs_pred"`,
  or `"residual_trend"`.

- source_type:

  Optional filter (`"fractions"`, `"averages"`, or `"dynamics"`)
  selecting which GoF table to plot when multiple exist (or which model
  class to evaluate on the fly).

- source_table:

  Optional exact upstream table name passed to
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
  (default `FALSE` so partial queries match cleanly).

- metric:

  Which adjusted p-value to display on `"volcano"`: `"auto"` (default;
  selects `"gof"` for `"fractions"`, or prioritizes `"lof"`, `"joint"`,
  then `"rep"` for kinetic/ODE models), `"lof"`, `"joint"`, `"rep"`,
  `"gof"`, or `"nolabel"`.

- FDR_cutoff:

  Adjusted p-value threshold for highlighting poor fits on `"volcano"`
  (default `0.05`).

- rmse_cutoff:

  Effect-size threshold (`mean_tvd` for `"fractions"`, `wrmse_fn` or
  `|mean_signed_resid_fn|` for kinetic/ODE models) for highlighting poor
  fits on `"volcano"` (default `0.05`, i.e., 5% displaced reads or 5
  percentage points).

- signed:

  Logical (default `FALSE`); if `TRUE` on kinetic/ODE `"volcano"`, plots
  signed mean residual (`obs - pred`) on X instead of `wrmse_fn`.

- size:

  Optional point size for scatter plots.

- features_to_highlight:

  Optional vector of feature IDs (or data frame of feature key columns)
  to circle on `"volcano"`.

- highlight_shape:

  Shape of highlight overlay points (default `21`).

- highlight_size_diff:

  Size offset added to highlighted points (default `1`).

- highlight_stroke:

  Stroke width for highlighted points (default `0.7`).

- highlight_fill:

  Fill color for highlighted points (default `NA`).

- highlight_color:

  Border color for highlighted points (default `"black"`).

- residual_scale:

  Scale for diagnostics in `"sample_qc"`, `"obs_vs_pred"`, and
  `"residual_trend"`: `"fraction"` (default; `tvd` for mixture GoF,
  `resid_fn` for kinetic GoF), `"standardized"` (`std_dev` for mixture
  GoF, `std_resid` for kinetic GoF), or `"logit"` (`kl_div` / logit
  scale).

- facet_by:

  Optional column name(s) in `gof_residuals` to facet `"obs_vs_pred"` or
  `"residual_trend"` by.

## Value

A `ggplot2` object.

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
EZGoFPlot(ezbdo, plot_type = "volcano")

EZGoFPlot(ezbdo, plot_type = "sample_qc")
```
