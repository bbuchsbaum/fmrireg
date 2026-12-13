
# fmrireg

<!-- badges: start -->

[![R-CMD-check](https://github.com/bbuchsbaum/fmrireg/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/bbuchsbaum/fmrireg/actions/workflows/R-CMD-check.yaml)
[![Codecov test
coverage](https://codecov.io/gh/bbuchsbaum/fmrireg/branch/master/graph/badge.svg)](https://app.codecov.io/gh/bbuchsbaum/fmrireg?branch=master)
[![License:
MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/license/mit)
[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

[Documentation](https://bbuchsbaum.github.io/fmrireg/) · [Getting
started](https://bbuchsbaum.github.io/fmrireg/articles/fmrireg.html) ·
[API reference](https://bbuchsbaum.github.io/fmrireg/reference/) ·
[Changelog](NEWS.md)

**fmrireg** is an R package for specifying and fitting voxelwise fMRI
regression models from event tables and preprocessed time series. It
turns formulas such as `onset ~ hrf(condition)` into HRF-convolved
designs, estimates condition effects across voxels, and carries named
contrasts into group analysis.

> Version 0.3.0.9000 is experimental. Use R 4.3 or later for the current
> fmridataset dependency. APIs may change during development.

## Installation

The design and HRF packages are available on CRAN. Several fitting and
data packages still require GitHub. Install the development version with
its required dependencies.

``` r
install.packages("remotes")
remotes::install_github("bbuchsbaum/fmrireg")
```

For volume exports, pass `format = "nifti"` to `write_results()`. The
default HDF5 writer needs the legacy `write_labeled_vec()` API in the
fmristore revision listed in [DESCRIPTION](DESCRIPTION). The newer
fmristore 0.2.0 uses a different file interface.

## Quick start

This example simulates one region with a response of 1.5 to faces and
0.1 to scenes. It fits the two effects from a matrix and an event table.

``` r
library(fmrireg)

TR <- 2
n_timepoints <- 120
acquisition_time <- seq(TR / 2, by = TR, length.out = n_timepoints)
set.seed(42)
events <- data.frame(
  onset = cumsum(sample(c(6, 8, 10), 24, replace = TRUE)),
  condition = factor(sample(rep(c("faces", "scenes"), each = 12))),
  duration = 0,
  run = 1L
)

task_regressor <- function(condition) {
  fmrihrf::regressor(
    events$onset[events$condition == condition]
  ) |>
    fmrihrf::evaluate(acquisition_time) |>
    as.numeric()
}

faces <- task_regressor("faces")
scenes <- task_regressor("scenes")
bold <- cbind(
  face_roi = 100 + 1.5 * faces + 0.1 * scenes + rnorm(n_timepoints, sd = 0.04)
)

dataset <- matrix_frame(
  bold, TR = TR, run_length = n_timepoints,
  event_table = events
)
fit <- fmri_lm(
  onset ~ hrf(condition), block = ~ run, dataset = dataset
)

results <- subset(
  tidy(fit), term %in% levels(events$condition),
  select = c(voxel, term, estimate, std_error)
)
results$estimate <- round(results$estimate, 2)
results$std_error <- round(results$std_error, 2)
results
#> # A tibble: 2 × 4
#>   voxel term   estimate std_error
#>   <int> <chr>     <dbl>     <dbl>
#> 1     1 faces      1.4       0.09
#> 2     1 scenes     0.07      0.08
```

The estimates recover the stronger response to faces. For real analyses,
replace `bold` and `events` with a time-by-voxel matrix and its event
table. Set `TR` and `run_length` to match the acquisition.

## What it covers

- Build task and baseline models from formulas, including canonical,
  flexible, and custom hemodynamic response functions.
- Fit matrix-backed or imaging-backed datasets with ordinary, robust,
  and autoregressive regression paths.
- Define named t- and F-contrasts and export coefficient or statistic
  maps.
- Carry subject-level betas and standard errors—or t-statistics and
  degrees of freedom—into group analysis.
- Use controlled simulations, known-truth benchmark datasets, and
  explicit approximation diagnostics for accelerated methods.

## Fit and boundaries

fmrireg is the regression layer of an fMRI workflow. It expects
preprocessed time series and aligned event information. Complete motion
correction, anatomical registration and spatial normalization
separately. Matrix-backed examples are useful for regions of interest
and testing, while the dataset and export guides cover image- and
file-backed workflows.

The estimation method determines which noise models and standard errors
are available. For example, voxelwise autoregressive noise requires
runwise estimation with `estimation_spec("runwise_meta")` in the
built-in fitter.

## Documentation

- [Overview and
  workflow](https://bbuchsbaum.github.io/fmrireg/articles/fmrireg.html)
  — start with a complete fit, then unpack datasets, designs, and
  contrasts.
- [Dataset
  management](https://bbuchsbaum.github.io/fmrireg/articles/a_10_dataset.html),
  [simulation](https://bbuchsbaum.github.io/fmrireg/articles/a_08_simulation.html),
  [linear
  modeling](https://bbuchsbaum.github.io/fmrireg/articles/a_09_linear_model.html),
  and
  [contrasts](https://bbuchsbaum.github.io/fmrireg/articles/a_05_contrasts.html)
  — the core single-subject workflow.
- [Multi-subject
  fan-out](https://bbuchsbaum.github.io/fmrireg/articles/multisubject_fanout.html)
  and [group
  analysis](https://bbuchsbaum.github.io/fmrireg/articles/group_analysis.html)
  — move from subject fits to group inference.
- [Functional
  connectivity](https://bbuchsbaum.github.io/fmrireg/articles/functional_connectivity.html)
  — seed-regressor inference with autocorrelation and multiplicity
  control.
- [Sketched
  GLM](https://bbuchsbaum.github.io/fmrireg/articles/sketched-ar.html),
  [plugin
  development](https://bbuchsbaum.github.io/fmrireg/articles/plugin-development.html),
  and [benchmark
  datasets](https://bbuchsbaum.github.io/fmrireg/articles/benchmark_datasets.html)
  — advanced engines, extensions, and numerical oracles.
- [API reference](https://bbuchsbaum.github.io/fmrireg/reference/) —
  exported functions, arguments, and return values.

## Optional command-line wrapper

Install the wrapper into a directory on `PATH`.

``` r
fmrireg::install_cli("~/.local/bin", overwrite = TRUE)
```

Then inspect the commands and bundled benchmark datasets.

``` sh
fmrireg --help
fmrireg benchmark list
```

## Contributing

From the package root, run `devtools::test()` to exercise the test
suite. Report reproducible bugs through the [issue
tracker](https://github.com/bbuchsbaum/fmrireg/issues).

## Citation

Run `citation("fmrireg")` for the current package citation.

## License

fmrireg is licensed under the [MIT License](LICENSE).
