test_that("sandwich and HAC inference respect response units", {
  skip_if_not_installed("sandwich")
  set.seed(612)
  X <- cbind(intercept = 1, x = rnorm(80))
  y <- rnorm(80)
  fit <- lm(y ~ X - 1)
  for (lag in c(0L, 3L)) {
    ref <- if (lag == 0L) {
      sandwich::vcovHC(fit, type = "HC1")
    } else {
      # Parzen weights for lags 0:3 with bandwidth 4.
      sandwich::vcovHAC(fit, weights = c(1, 0.71875, 0.25, 0.03125),
                        prewhite = FALSE, adjust = TRUE)
    }
    tiny <- fmrireg:::.fmri_lm_score_covariance(
      X, residuals(fit) * 1e-7, list(seq_len(80)), max_lag = lag, taper = "parzen"
    )
    expect_equal(unname(tiny / 1e-14), unname(ref), tolerance = 1e-9)
  }
})

test_that("sandwich skips lag search and HAC window df is computed once", {
  set.seed(612)
  ctx <- list(X = cbind(1, rnorm(50)), residuals = matrix(rnorm(200), 50))
  calls <- 0L
  original <- fmrireg:::.fmri_lm_hac_df
  testthat::local_mocked_bindings(
    .fmri_lm_auto_max_lag = function(...) stop("unexpected lag search"),
    .fmri_lm_hac_df = function(...) {
      calls <<- calls + 1L
      original(...)
    }
  )
  hc <- fmrireg:::.fmri_lm_variance_from_context(ctx, variance_spec("sandwich"))
  expect_identical(hc$max_lag, 0L)
  hac <- fmrireg:::.fmri_lm_variance_from_context(
    ctx, variance_spec("hac", max_lag = 3, df = "satterthwaite")
  )
  expect_equal(calls, 1L)
  expect_length(hac$df, 4)
  expect_equal(length(unique(hac$df)), 1)
})

test_that("signed group effects follow the formula and reject ambiguous coding", {
  set.seed(612)
  d <- data.frame(group = factor(rep(c("A", "B"), each = 10)), groupAge = rnorm(20))
  Y <- matrix(rnorm(40), 20) + 2 * (d$group == "B")
  gd <- structure(list(blocks = list(list(Y = Y, covars = d))), class = "group_data")
  age <- fmri_ttest(gd, ~ groupAge, engine = "classic")
  expect_equal(unname(age$beta["groupAge", ]), unname(coef(lm(Y ~ groupAge, d))[2, ]))
  both <- fmri_ttest(gd, ~ group + groupAge, engine = "classic",
                     contrast = c(group = 2, group = -1))
  ref <- -unname(coef(lm(Y ~ group + groupAge, d))[2, ])
  expect_equal(unname(both$beta["group", ]), ref)
  expect_equal(unname(both$beta_contrast), ref)

  withr::local_options(contrasts = c("contr.sum", "contr.poly"))
  expect_error(fmri_ttest(gd, ~ group, engine = "classic"), "treatment coding")
  welch <- fmri_ttest(gd, ~ group, engine = "welch")
  expect_equal(unname(welch$beta["group", ]), colMeans(Y[1:10, ]) - colMeans(Y[11:20, ]))
})

test_that("voxel covariates match lm with missing subjects and changed units", {
  set.seed(612)
  X <- cbind(1, rnorm(20))
  Y <- matrix(rnorm(100), 20)
  C <- matrix(rnorm(100), 20)
  Y[1:2, 2] <- c(NA, Inf)
  Y[4:20, 3] <- NA
  C[1:10, 4] <- X[1:10, 2]
  Y[11:20, 4] <- NA
  out <- fmri_ols_fit(Y, X, C * 1e-10)
  expect_equal(rownames(out$beta), c("X1", "X2", "voxel_cov"))
  expect_equal(out$df, c(17, 15, NA, NA, 17))
  expect_true(all(is.na(out$beta[, 3:4])))
  for (j in c(1, 2, 5)) {
    keep <- is.finite(Y[, j])
    x <- X[keep, 2]
    z <- C[keep, j] - mean(C[keep, j])
    ref <- summary(lm(Y[keep, j] ~ x + z))$coefficients
    expect_equal(unname(out$beta[, j]) * c(1, 1, 1e-10), unname(ref[, 1]))
    expect_equal(unname(out$se[, j]) * c(1, 1, 1e-10), unname(ref[, 2]))
    expect_equal(unname(out$t[, j]), unname(ref[, 3]))
  }
})

test_that("legacy Welch accepts both documented group codings", {
  Y <- cbind(c(1, 4, 2, 6, 9, 5))
  g <- rep(0:1, each = 3)
  expect_warning(a <- welch_t_cpp(Y, g), "deprecated")
  expect_warning(b <- welch_t_cpp(Y, g + 1L), "deprecated")
  expect_equal(a, b)
  expect_equal(as.numeric(a$t), unname(t.test(Y[1:3], Y[4:6])$statistic))
  expect_error(suppressWarnings(welch_t_cpp(Y, c(0L, 1L, 2L, 1L, 1L, 2L))), "indicators")
})

test_that("meta-regression does not estimate a missing group by pseudo-inverse", {
  X <- cbind(1, rep(0:1, each = 6))
  Y <- cbind(1:12, 1:12, 1:12)
  V <- matrix(1, 12, 3)
  Y[7:12, 2] <- NA
  V[1:6, 3] <- NA
  for (method in c("fe", "pm", "dl")) {
    fit <- fmri_meta_fit(Y, V, X, method = method, n_threads = 1)
    expect_identical(fit$ok, c(TRUE, FALSE, FALSE))
    expect_equal(fit$beta[, 1], c(3.5, 6))
    expect_true(all(is.na(fit$beta[, 2:3])))
    expect_true(all(is.na(fit$se[, 2:3])))
  }
  cov <- matrix(sin(1:36), 12)
  cov[, 1] <- X[, 2]
  out <- fmri_meta_fit_extended(Y, V, X, voxelwise = cov, n_threads = 1)
  expect_true(all(!out$ok))
  expect_error(fmri_meta_fit(Y, V, cbind(X, X[, 2])), "full column rank")
  expect_error(fmri_meta_fit(Y, V, X, robust = "huber", robust_iter = 0), "robust_iter")
})

test_that("an unsupported robust fit cannot be reported as Student-t", {
  gd <- group_data(data.frame(
    subject = rep(paste0("s", 1:10), 2), sample = rep(c("a", "b"), each = 10),
    contrast = "c", beta = rep(c(1:9, 100), 2), se = 1
  ), format = "csv", effect_cols = c(beta = "beta", se = "se"))
  expect_error(fmri_meta(gd, method = "fe", robust = "t"), "not implemented")
  expect_equal(z_to_r(c(-400, 400)), c(-1, 1))
  expect_equal(r_to_z(1e-18, 30)$z / 1e-18, 1)
})

test_that("a bad voxel cannot invalidate other voxels' inference", {
  set.seed(612)
  X <- cbind(1, rnorm(50))
  E <- matrix(rnorm(150), 50)
  E[3, 2] <- NA
  E[25, 3] <- NA
  ctx <- list(X = X, residuals = E, runs = rep(1:2, each = 25), censor = 25L)
  for (method in c("model", "hac", "sandwich")) {
    spec <- variance_spec(method, max_lag = 3, df = "satterthwaite")
    out <- fmrireg:::.fmri_lm_variance_from_context(ctx, spec)
    expect_equal(is.finite(out$df), c(TRUE, FALSE, TRUE))
    if (method != "model") {
      expect_true(all(is.na(out$covariance[[2]])))
      expect_true(all(is.finite(out$covariance[[3]])))
    }
  }
  # Compare the blockwise projection with a dense reference projection.
  raw <- matrix(0, 50, 50)
  for (i in list(1:24, 26:50)) {
    a <- acf(E[i, 1], plot = FALSE, lag.max = 3, type = "covariance", demean = FALSE)
    gamma <- as.vector(a$acf) * length(i) / (length(i) - 0:3)
    raw[i, i] <- toeplitz(c(gamma, rep(0, length(i) - 4)))
  }
  eig <- eigen(raw, symmetric = TRUE)
  ref <- eig$vectors %*% diag(pmax(eig$values, 0)) %*% t(eig$vectors)
  got <- fmrireg:::.fmri_lm_residual_covariance(E[, 1], list(1:24, 26:50), 3)
  expect_equal(got, ref, tolerance = 1e-9)
})
