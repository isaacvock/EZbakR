# Changelog

## EZbakR 1.0.0

While technically backwards compatible, this release radically reworks
many of the internals of EZbakR to improve computational and statistical
performance, while also adding several pieces of brand new
functionality.

#### New features

- **Goodness-of-fit diagnostics
  ([`AssessGoF()`](https://isaacvock.github.io/EZbakR/reference/AssessGoF.md),
  [`EZGoFPlot()`](https://isaacvock.github.io/EZbakR/reference/EZGoFPlot.md),
  [`EZFitPlot()`](https://isaacvock.github.io/EZbakR/reference/EZFitPlot.md))**:
  - Evaluate how well your data fit EZbakR’s mutational mixture models
    ([`EstimateFractions()`](https://isaacvock.github.io/EZbakR/reference/EstimateFractions.md),
    [`EstimateIsoformFractions()`](https://isaacvock.github.io/EZbakR/reference/EstimateIsoformFractions.md),
    [`DeconvolveFractions()`](https://isaacvock.github.io/EZbakR/reference/DeconvolveFractions.md))
    and kinetic/ODE models
    ([`AverageAndRegularize()`](https://isaacvock.github.io/EZbakR/reference/AverageAndRegularize.md),
    [`EZDynamics()`](https://isaacvock.github.io/EZbakR/reference/EZDynamics.md)).
  - Flags common real-world issues like uncalled SNPs, cross-mapping
    paralog reads, mixed pre-mRNA/mRNA signals, outlier samples, and
    misspecified kinetic models.
  - Added
    [`EZGoFPlot()`](https://isaacvock.github.io/EZbakR/reference/EZGoFPlot.md)
    for dataset- and sample-wide QC plots,
    [`EZFitPlot()`](https://isaacvock.github.io/EZbakR/reference/EZFitPlot.md)
    for inspecting individual feature fits, and a new [Goodness of fit
    vignette](https://isaacvock.github.io/EZbakR/articles/AssessGoF.html).
- **Easier Apache Arrow workflows
  ([`WriteCBArrow()`](https://isaacvock.github.io/EZbakR/reference/WriteCBArrow.md),
  [`CollectArrow()`](https://isaacvock.github.io/EZbakR/reference/CollectArrow.md),
  [`ReconnectArrow()`](https://isaacvock.github.io/EZbakR/reference/ReconnectArrow.md))**:
  - [`EZbakRArrowData()`](https://isaacvock.github.io/EZbakR/reference/EZbakRArrowData.md)
    now accepts folder paths, Parquet file lists, and filtered Arrow
    queries directly, and handles saving/reloading `.rds` objects
    cleanly via
    [`ReconnectArrow()`](https://isaacvock.github.io/EZbakR/reference/ReconnectArrow.md).
  - Added
    [`WriteCBArrow()`](https://isaacvock.github.io/EZbakR/reference/WriteCBArrow.md)
    to convert `cB` tables or CSVs into partitioned Parquet datasets,
    and
    [`CollectArrow()`](https://isaacvock.github.io/EZbakR/reference/CollectArrow.md)
    to pull specific samples or features back into memory.
- **Multi-feature read filtering**: Added `remove_multi_features = TRUE`
  in
  [`EstimateFractions()`](https://isaacvock.github.io/EZbakR/reference/EstimateFractions.md)
  to optionally drop reads ambiguously assigned to multiple features.

#### Improvements & bug fixes

- **Faster runtimes across the board**: Substantially sped up
  [`EstimateFractions()`](https://isaacvock.github.io/EZbakR/reference/EstimateFractions.md)
  (standard, hierarchical, and multi-label models),
  [`EstimateIsoformFractions()`](https://isaacvock.github.io/EZbakR/reference/EstimateIsoformFractions.md),
  [`DeconvolveFractions()`](https://isaacvock.github.io/EZbakR/reference/DeconvolveFractions.md),
  [`AverageAndRegularize()`](https://isaacvock.github.io/EZbakR/reference/AverageAndRegularize.md),
  [`NormalizeForDropout()`](https://isaacvock.github.io/EZbakR/reference/NormalizeForDropout.md),
  and
  [`EZDynamics()`](https://isaacvock.github.io/EZbakR/reference/EZDynamics.md).
- **Progress updates for ODE fitting**:
  [`EZDynamics()`](https://isaacvock.github.io/EZbakR/reference/EZDynamics.md)
  now prints progress and estimated remaining runtime
  (`verbose = TRUE`).
- **More accurate fractions & uncertainties**:
  - [`EstimateFractions()`](https://isaacvock.github.io/EZbakR/reference/EstimateFractions.md)
    now adapts its prior automatically to your experiment’s overall
    labeling level (`EBayes = TRUE`, reducing bias at very short or long
    label times) and reports 95% confidence intervals (`ci_lower_*`,
    `ci_upper_*`).
  - Improved uncertainty propagation and extreme-value (`fn = 0` or `1`)
    handling across
    [`EstimateKinetics()`](https://isaacvock.github.io/EZbakR/reference/EstimateKinetics.md),
    [`AverageAndRegularize()`](https://isaacvock.github.io/EZbakR/reference/AverageAndRegularize.md),
    and
    [`CompareParameters()`](https://isaacvock.github.io/EZbakR/reference/CompareParameters.md).
- **Bug fixes & docs**: Improved numerical stability in
  [`CorrectDropout()`](https://isaacvock.github.io/EZbakR/reference/CorrectDropout.md),
  [`NormalizeForDropout()`](https://isaacvock.github.io/EZbakR/reference/NormalizeForDropout.md),
  and
  [`EZDynamics()`](https://isaacvock.github.io/EZbakR/reference/EZDynamics.md),
  and cleaned up typos and examples across all vignettes.

## EZbakR 0.2.2

CRAN release: 2026-10-13

- Patch to address CRAN comments as well as hierarchical fraction new
  modeling issue ([\#33](https://github.com/isaacvock/EZbakR/issues/33))

## EZbakR 0.2.1

- Patch to address reverse compatibility notes from new arrow release
  (25.0.0)

## EZbakR 0.2.0

- Implemented multi-label time simulations and documented these

## EZbakR 0.1.0

CRAN release: 2025-12-10

- Initial CRAN submission.

- EZbakR is on CRAN now.

- First fully stable release, though much of the functionality has been
  around for several months now.

- Blog post on release
  [here](https://isaacvock.github.io/posts/ezbakR_update/)
