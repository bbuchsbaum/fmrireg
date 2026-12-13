# fmrireg release review, 12 December 2026

Hold submission. The review started at `4f721af6` and tested the changes in
`c887199a`. This is a development build of 0.3.0.9000. All experiments used
synthetic data or the package's benchmark fixtures.

## What still blocks a release

The [CRAN source index](https://cran.r-project.org/src/contrib/PACKAGES.gz)
and the package DESCRIPTION gave the following results on the review date.
Recheck the index when preparing the release.

| Package | Evidence | Release action |
| --- | --- | --- |
| fmridesign, fmrihrf | The released versions 0.7.0 and 0.5.0 passed the design and HRF tests. | The branch now uses these releases. |
| fmriAR | 0.3.2 lacks `acvf_bias_matrix()` used for automatic lag selection in `R/fmri_lm_variance.R`. The pinned 0.3.3 exports it. | Release a compatible version. Reducing the minimum would silently allow automatic lag selection to fall back to zero. |
| fmridataset | Missing from the index. Its [current DESCRIPTION](https://github.com/bbuchsbaum/fmridataset/blob/2325db7476f95c6a10acf805859a3d896d04f982/DESCRIPTION) requires R 4.3.0 and lists delarr under Suggests. | Release the frame API and align fmrireg's advertised R minimum with that release. |
| fmrigds | Missing from the index. `R/fmri_ttest_helpers.R` delegates ordinary OLS and Welch tests to its reducers. | Release the reducers, including packed covariance and feature-specific sample counts. |
| fmrilss | Missing from the index. Mixed and LSS estimates call it from `R/fmri_betas.R` and `R/mixed_solve.R`. | Release after fmriAR or make the two methods conditional with explicit entry checks and tests without fmrilss. |
| fmristore | Suggested but absent. HDF5 is the current export default. The [0.2.0 namespace](https://github.com/bbuchsbaum/fmristore/blob/748826e9b0167a68fcc5e3d5e1b0f1f9489bb90d/NAMESPACE) lacks both `read_labeled_vec` and `write_labeled_vec`. Installing 0.2.0 reproduced this incompatibility. | Retain the legacy pin for development. Use `format = "nifti"` for portable volume export. Decide the migration path for old HDF5 files before changing the default. |

Once these dependencies resolve from standard repositories, remove the
remaining GitHub overrides and set a release version. Build and check in a
fresh library on R release and devel, including Linux and Windows. Exercise
installation without optional packages, HDF5 migration, and the README
example. A full local library can mask missing imports and obsolete exports.

## Findings fixed in the reviewed branch

- For sandwich and HAC inference, scaling the response by 1e-7 had made
  entire covariance matrices zero. The projection now keeps every positive
  eigenvalue. Invalid residuals affect only their own voxel.
- A synthetic A minus B difference of -2.32 was reported as +1.16 with sum
  coding. Signed regression comparisons now require first-level treatment
  coding. A predictor such as `groupAge` keeps its own name and sign.
- Voxelwise covariate fits now use the remaining subjects at each incomplete
  feature and recenter the covariate there. The old path returned missing
  estimates with full-sample degrees of freedom. Scaling a covariate by
  1e-10 no longer causes spurious rank loss.
- Removing all subjects from one group had left a nominally successful
  meta-regression with a finite group coefficient. These features now
  return missing estimates. The unimplemented Student-t option raises an
  error. It previously labeled ordinary fits as robust.
- The five benchmark recipes recorded fmrihrf 0.4.0. Regeneration
  with 0.5.0 changed the noisy responses by at most 8.9e-16. The tests check
  provenance against the generation version and still check the reconstructed
  curves against the installed package at 4,001 grid points.

The regression cases are in `tests/testthat/test-inference-regressions.R`
and `tests/testthat/test_benchmark_datasets.R`. A separate comparison on
1,000 random feature fits against ordinary and weighted `lm()` gave maximum
absolute discrepancies below 1.1e-14 for coefficients and standard errors.
Run `Rscript --vanilla bench/inference_reference.R` against the installed
package to repeat it. For the fixed-effect comparison, the supplied
variances are known, so the reference uses the unscaled covariance from
weighted regression.

## Local performance

Median user CPU seconds from five timed calls after warmup with R 4.5.1
on Apple silicon, one OpenMP thread and identical dependency versions.
The machine was shared, so elapsed times are noisy. These are component
measurements. They do not predict the time for an entire scan analysis.
Run `bench/inference_benchmark.R` separately against each installed revision.

| Calculation | Baseline | Revised |
| --- | ---: | ---: |
| Sandwich covariance, 1,500 voxels | 0.732 | 0.036 |
| HAC covariance and window df, 1,500 voxels | 0.366 | 0.201 |
| Model Satterthwaite df, 80 voxels | 0.120 | 0.075 |
| Voxelwise OLS covariate, 20,000 features | 0.055 | 0.050 |
| Fixed-effect meta-regression, 20,000 features | 0.222 | 0.146 |

The largest saving comes from skipping the automatic lag search and two
eigendecompositions per voxel when computing lag-zero sandwich covariance.
HAC window degrees of freedom are computed once per design. The model-based
covariance projection now works separately on each run or uncensored segment.
The small OLS timing difference is insufficient to conclude a speedup.

## Verification

The local check used R 4.5.1 on arm64 macOS, Apple clang 21, CRAN
fmridesign 0.7.0 and fmrihrf 0.5.0, and fmrigds at `cb5f44be`. This
was a library overlay on a development machine. Other installed packages
included fmriAR 0.4.2, fmrilss 0.2.0, fmridataset 0.11.0.9000,
neuroim2 0.19.2.9000 and the legacy fmristore at `e7fbbfca`.
The revised run used `RGL_USE_NULL=TRUE` for headless graphics and
`OMP_NUM_THREADS=2`.

- The baseline `R CMD check --as-cran` finished with one error, two
  warnings and one note. All five failed expectations compared the
  stored HRF version to the installed one.
- The revised `R CMD check --as-cran` had zero errors, two warnings and
  one note. The test suite recorded 8,443 passes, 89 warnings, 35 skips
  and no failures. Of these skips, 33 were specific to CRAN mode, one
  required pryr and one needed a GDS group fixture. Tests took 221 CPU
  seconds (556 seconds elapsed). Standard and extended examples, rebuilt
  vignettes, compiled code checks and the PDF manual passed.
- The incoming warning covers the development version, the `Remotes`
  field and packages absent from mainstream repositories. The installation
  warning comes from R's `R_ext/Boolean.h:62`, where this clang does
  not recognize the diagnostic group `-Wfixed-enum-extension`. Check with
  a matching R and compiler before release. No warning flags were suppressed.
- The bundled system Tidy was too old to validate the HTML manual. A
  separate run of R's Rd-to-HTML validation with Tidy 5.8.0 reported
  no problems in all 199 help files.
- In a separate run with CRAN skips disabled, selected files including
  the normally skipped tests gave 1,111 passes, 14 warnings, one skip
  (no GDS group fixture) and no failures. With fmriAR 0.3.3 at `ca27f277`
  and fmridataset at `2325db74`, 346 targeted checks passed without warnings.
- With those versions plus CRAN neuroim2 0.19.2 and bidser 0.5.2, 611
  focused checks passed with two NIfTI deprecation warnings. The full
  development suite on that combination recorded 8,812 passes, 112
  warnings, two skips, one failure and one error. Both failures came
  from the same child process in `test-export-jobs.R`. The sandbox
  blocked the compiler from writing `RcppExports.o`, so no result file
  was produced. All 13 checks in that file passed both in a writable
  copy and in the audit worktree with compilation permitted. Only this
  file was rerun with write access.

### Remaining test quality work

The expanded run included 22 warnings about events outside the sampling
frame and 27 about dense inputs. Check the intended event coverage in
`tests/testthat/test_fmriglm.R` before relying on those examples for
numerical validation. The invalid regex, missing beta columns and
non-numeric contrast warnings came from deliberately malformed inputs.
Other warnings included design rank, missing covariance for contrasts,
unavailable cache writes, package build versions and worker counts.
The ten calls warning about `nifti_array_source()` should move to
`nifti_source()` in `R/fmri_frame_helpers.R` once the minimum supported
fmridataset exports it. Two builds of 0.11.0.9000 exposed different APIs.

In that same run, the biggest test costs by user CPU time were
`test_betas.R` (66.8 s), `test_write_results.R` (38.0 s) and
`test-simplify-2026-10-E.R` (32.0 s). Start with smaller deterministic
fixtures in those files while preserving the number of design conditions,
the rank checks and the actual file round trips. The helper in
`test_betas.R` currently overwrites its input dimension with 5.

### Build provenance

The runs overlap. The counts should be read separately. The README was
rendered with its example assertions enabled after the full check build.
A second build with the refreshed README had identical package code, tests,
data and manual sources. The other archive differences were the packaging
timestamp and a rendered plot in the linear model vignette. The checked
source archive's SHA-256 was
`603a7e2b920eb81b4c4e285d329cfa702308c71b824f247b7c72c458ce69b685`.
The documentation rebuild's SHA-256 was
`200bdecb29a6885b09b7e6e19dc3ee9edf7bd8a62560c6f135a7cbff51fd9ebb`.

This review did not establish clean installation from CRAN alone,
cross-platform results, or scientific performance on real fMRI data.
