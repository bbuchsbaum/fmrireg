# Run with Rscript --vanilla bench/inference_reference.R after installation.
# Check the optimized paths against independently fitted models with
# different sample sizes, missing responses and covariate centering.
suppressPackageStartupMessages(library(fmrireg))
set.seed(314159)
errors <- matrix(NA_real_, nrow = 1000, ncol = 4,
                 dimnames = list(NULL, c("beta", "se", "meta", "meta_se")))
for (i in seq_len(20)) {
  n <- sample(12:90, 1)
  k <- sample(1:6, 1)
  X <- cbind(1, matrix(rnorm(n * k), n))
  C <- matrix(rnorm(n * 50), n)
  Y <- matrix(rnorm(n * 50), n)
  Y[sample(length(Y), floor(length(Y) * 0.015))] <- NA
  V <- exp(matrix(rnorm(n * 50), n))
  center <- i %% 2 == 0
  fit <- fmri_ols_fit(Y, X, C, center_voxelwise = center)
  meta <- fmri_meta_fit(Y, V, X, method = "fe", n_threads = 1)
  for (j in seq_len(ncol(Y))) {
    keep <- is.finite(Y[, j])
    x <- X[keep, , drop = FALSE]
    z <- C[keep, j]
    if (center) z <- z - mean(z)
    y <- Y[keep, j]
    ols <- coef(summary(lm(y ~ x + z - 1)))
    wt <- lm(y ~ x - 1, weights = 1 / V[keep, j])
    # Fixed-effect meta-analysis treats the input variances as known.
    wt_se <- sqrt(diag(summary(wt)$cov.unscaled))
    errors[(i - 1) * ncol(Y) + j, ] <- c(
      max(abs(ols[, 1] - fit$beta[, j])),
      max(abs(ols[, 2] - fit$se[, j])),
      max(abs(coef(wt) - meta$beta[, j])),
      max(abs(wt_se - meta$se[, j]))
    )
  }
}
print(apply(errors, 2, max))
stopifnot(max(errors) < 1e-8)
