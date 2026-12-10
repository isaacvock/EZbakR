# Assess goodness of fit of mixture, kinetic, or dynamical systems models

`AssessGoF()` evaluates goodness of fit at either the read-level
mutational mixture modeling stage (`type = "fractions"`, assessing
[`EstimateFractions()`](https://isaacvock.github.io/EZbakR/reference/EstimateFractions.md))
or the cross-sample kinetic / compartmental ODE modeling stage
(`type = "averages"` or `"dynamics"`, assessing
[`AverageAndRegularize()`](https://isaacvock.github.io/EZbakR/reference/AverageAndRegularize.md)
or
[`EZDynamics()`](https://isaacvock.github.io/EZbakR/reference/EZDynamics.md)):

- **Mixture model goodness of fit (`type = "fractions"`)**: Evaluates
  the goodness of the EZbakR mutational mixture model fit. More
  specifically, evaluates how well each feature's observed read-level
  mutational distribution agrees with the exact `nT`-conditioned
  Binomial mixture distribution implied by
  [`EstimateFractions()`](https://isaacvock.github.io/EZbakR/reference/EstimateFractions.md),
  [`EstimateIsoformFractions()`](https://isaacvock.github.io/EZbakR/reference/EstimateIsoformFractions.md),
  or
  [`DeconvolveFractions()`](https://isaacvock.github.io/EZbakR/reference/DeconvolveFractions.md)
  (supporting standard 2-component, hierarchical feature-specific
  `pnew`, general `>2`-component multi-label mixtures, deconvolved
  transcript-isoform / multi-feature mixtures, and `-label` background
  controls). Reports sample-size-invariant Total Variation Distance
  (`mean_tvd`, `max_tvd`, representing the fraction of reads displaced
  into the wrong mutational count bin),
  empirical-overdispersion-calibrated likelihood-ratio deviance
  (`chisq_gof`, `df_gof`, `pval_gof`, `padj_gof`), cross-sample failure
  frequency (`n_samples_flagged`, `frac_samples_flagged`), and
  mechanistic `dominant_failure_mode` tags (including
  `"deconvolution_mismatch"` when equivalence classes disagree with
  linear isoform deconvolution). Input filtering (`min_reads`,
  `min_samples`, `feature_sample_counts`) determines which features
  enter the `AssessGoF()` output tables without modifying
  `obj$fractions` or any other table.

- **Kinetic & ODE goodness of fit (`type = "averages"` or
  `"dynamics"`)**: Evaluates the goodness of the RNA-kinetics model fit.
  More specifically, evaluates how well model-predicted sample-by-sample
  fractions (`fraction_high<muttype>`) agree with
  [`EstimateFractions()`](https://isaacvock.github.io/EZbakR/reference/EstimateFractions.md)
  point estimates and 95% profile-likelihood confidence intervals,
  decomposing total discrepancy into **replicate overdispersion**
  (`chisq_rep`, `pval_rep`, `padj_rep`) and **structural model
  lack-of-fit** (`chisq_lof`, `pval_lof`, `padj_lof`), alongside
  probability-scale `wrmse_fn`.

## Usage

``` r
AssessGoF(
  obj,
  type = c("auto", "fractions", "averages", "dynamics"),
  features = NULL,
  parameter = NULL,
  formula_mean = NULL,
  sd_grouping_factors = NULL,
  fit_params = NULL,
  kstrat = NULL,
  populations = NULL,
  fraction_design = NULL,
  deconvolved = NULL,
  sub_features = NULL,
  grouping_features = NULL,
  sample_feature = NULL,
  modeled_to_measured = NULL,
  graph = NULL,
  dynamics_design_factors = NULL,
  scale_factors = NULL,
  feature_lengths = NULL,
  repeatID = NULL,
  fractions_repeatID = NULL,
  exactMatch = TRUE,
  fraction_col = NULL,
  min_reads = NULL,
  min_samples = 1,
  feature_sample_counts = NULL,
  min_bin_count = 5,
  sample_padj_cutoff = 0.05,
  sample_tvd_cutoff = 0.05,
  dispersion_mode = c("shrunk", "empirical", "global", "measurement_only", "nominal"),
  logit_sd_floor = 0.05,
  include_coverage_gof = TRUE,
  store_residuals = TRUE,
  character_limit = 20,
  overwrite = TRUE
)
```

## Arguments

- obj:

  An `EZbakRData` (or `EZbakRArrowData`) object containing output from
  [`EstimateFractions()`](https://isaacvock.github.io/EZbakR/reference/EstimateFractions.md)
  (and optionally
  [`AverageAndRegularize()`](https://isaacvock.github.io/EZbakR/reference/AverageAndRegularize.md)
  or
  [`EZDynamics()`](https://isaacvock.github.io/EZbakR/reference/EZDynamics.md)).

- type:

  Which model class to assess: `"auto"` (default; selects `"dynamics"`
  or `"averages"` when present and unambiguous, or `"fractions"` when
  only
  [`EstimateFractions()`](https://isaacvock.github.io/EZbakR/reference/EstimateFractions.md)
  has been run on a `cB`-backed object), `"fractions"`, `"averages"`, or
  `"dynamics"`.

- features:

  Optional feature column vector passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md) to
  select the upstream model table.

- parameter:

  Optional parameter name passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md)
  when `type = "averages"` or `"dynamics"`. When `type = "averages"` and
  `parameter = NULL`, `AssessGoF()` automatically prioritizes
  `"log_kdeg"` / `"logit_fraction_*"` tables so co-existing `"log_ksyn"`
  tables do not cause search ambiguity.

- formula_mean:

  Optional `formula_mean` query passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md) for
  `"averages"`.

- sd_grouping_factors:

  Optional `sd_grouping_factors` query passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md).

- fit_params:

  Optional `fit_params` query passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md).

- kstrat:

  Optional kinetic strategy (`"standard"`, `"shortfeed"`,
  `"pulse-chase"`) query passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md) for
  `"averages"`.

- populations:

  Optional mutational populations query passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md).

- fraction_design:

  Optional fraction design table passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md).

- deconvolved:

  Optional logical passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md)
  when selecting a
  [`DeconvolveFractions()`](https://isaacvock.github.io/EZbakR/reference/DeconvolveFractions.md)
  table (`TRUE` vs `NULL`).

- sub_features:

  Optional `sub_features` query passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md) for
  `"dynamics"`.

- grouping_features:

  Optional `grouping_features` query passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md) for
  `"dynamics"`.

- sample_feature:

  Optional `sample_feature` query passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md) for
  `"dynamics"`.

- modeled_to_measured:

  Optional `modeled_to_measured` query passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md) for
  `"dynamics"`.

- graph:

  Optional `graph` adjacency matrix query passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md) for
  `"dynamics"`.

- dynamics_design_factors:

  Optional `dynamics_design_factors` query passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md).

- scale_factors:

  Optional `scale_factors` query passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md) for
  `"dynamics"`.

- feature_lengths:

  Optional `feature_lengths` query passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md).

- repeatID:

  Optional numerical repeat ID of the upstream table.

- fractions_repeatID:

  Optional numerical repeat ID of the
  [`EstimateFractions()`](https://isaacvock.github.io/EZbakR/reference/EstimateFractions.md)
  table.

- exactMatch:

  Logical; passed to
  [`EZget()`](https://isaacvock.github.io/EZbakR/reference/EZget.md)
  (default `TRUE`).

- fraction_col:

  Optional name of the `fraction_high<muttype>` column in the
  `fractions` table to evaluate (auto-detected when a single
  high-mutation population exists).

- min_reads:

  Minimum read count (`n > min_reads`) required for a feature-sample
  observation to be included in `AssessGoF()`'s output table (without
  modifying any upstream tables). Defaults to `10` when
  `type = "fractions"` (matching
  [`AverageAndRegularize()`](https://isaacvock.github.io/EZbakR/reference/AverageAndRegularize.md))
  and `0` when `type = "averages"` or `"dynamics"`.

- min_samples:

  Minimum number of labeled samples with `n > min_reads` required for a
  feature to be included in `AssessGoF(..., type = "fractions")`.
  Defaults to `1` (any feature passing `min_reads` in at least one
  labeled sample is included). Set to `NULL` or `"all"` to require all
  labeled samples (matching
  [`AverageAndRegularize()`](https://isaacvock.github.io/EZbakR/reference/AverageAndRegularize.md)).

- feature_sample_counts:

  Optional data frame with `<feature columns>` and `nsamps` specifying
  feature-specific sample-count thresholds for `type = "fractions"`,
  matching the `feature_sample_counts` convention of
  [`AverageAndRegularize()`](https://isaacvock.github.io/EZbakR/reference/AverageAndRegularize.md).

- min_bin_count:

  Minimum expected read count per mutation-count bin before adaptive
  tail pooling in `type = "fractions"` (default `5`).

- sample_padj_cutoff:

  Per-sample BH-adjusted p-value threshold used to count
  `n_samples_flagged` in `type = "fractions"` (default `0.05`).

- sample_tvd_cutoff:

  Per-sample Total Variation Distance threshold used to count
  `n_samples_flagged` in `type = "fractions"` (default `0.05`, i.e., 5%
  displaced reads).

- dispersion_mode:

  How baseline biological dispersion is calibrated:

  - For `type = "averages"` / `"dynamics"`: `"shrunk"` / `"empirical"`
    (default; Empirical-Bayes trend-moderated replicate dispersion),
    `"global"`, or `"measurement_only"` / `"nominal"`.

  - For `type = "fractions"`: `"shrunk"` / `"empirical"` / `"global"`
    (default; calibrates deviance against each sample's median per-read
    divergence across features so ultra-deep housekeeping genes are not
    flagged for negligible `pnew` drift), or `"measurement_only"` /
    `"nominal"` (strict nominal Binomial mixture test).

- logit_sd_floor:

  Baseline technical standard deviation floor on the logit fraction
  scale for kinetic/ODE GoF (default `0.05`).

- include_coverage_gof:

  Logical (default `TRUE`); when assessing an
  [`EZDynamics()`](https://isaacvock.github.io/EZbakR/reference/EZDynamics.md)
  fit that used `use_coverage = TRUE`, also evaluate steady-state
  normalized read coverage goodness-of-fit (`wrmse_log10_cov`,
  `chisq_cov`, `pval_lof_joint`, `padj_lof_joint`).

- store_residuals:

  Logical (default `TRUE`); if `TRUE`, stores sample-by-sample
  diagnostics and residuals in `obj$gof_residuals[[output_name]]`
  (required for
  [`EZFitPlot()`](https://isaacvock.github.io/EZbakR/reference/EZFitPlot.md)
  and sample-level
  [`EZGoFPlot()`](https://isaacvock.github.io/EZbakR/reference/EZGoFPlot.md)
  modes).

- character_limit:

  Maximum length of automatically generated output table names.

- overwrite:

  Logical (default `TRUE`); whether to overwrite an existing GoF table
  with identical metadata.

## Value

Input `EZbakRData` object with class `"EZbakRGoF"` prepended, containing
feature-level goodness-of-fit metrics in `obj$gof` and (optionally)
sample-level diagnostics/residuals in `obj$gof_residuals`.

## Details

Summary statistics per feature are stored in `obj$gof[[output_name]]`
and sample-by-sample diagnostics/residuals are stored in
`obj$gof_residuals[[output_name]]` (when `store_residuals = TRUE`), both
accessible via `EZget(obj, type = "gof")` and
`EZget(obj, type = "gof_residuals")`.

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
ezbdo <- EstimateKinetics(ezbdo)
ezbdo <- AverageAndRegularize(ezbdo)
#> Fitting linear model
#> Estimating coverage vs. variance trend
#> Regularizing variance estimates
ezbdo <- AssessGoF(ezbdo, type = "averages")
```
