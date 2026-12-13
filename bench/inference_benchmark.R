# Run once for each installed revision, with the same R and libraries.
# OMP_NUM_THREADS=1 R_LIBS=/path/to/library Rscript --vanilla bench/inference_benchmark.R
suppressPackageStartupMessages(library(fmrireg))
cat(R.version.string, "\n", find.package("fmrireg"), "\n")
set.seed(324)
X <- cbind(1, matrix(rnorm(120 * 7), 120))
E <- matrix(rnorm(120 * 1500), 120)
ctx <- list(X = X, residuals = E, runs = rep(1:2, each = 60))
timing <- function(name, f) {
  invisible(f())
  tm <- replicate(5, {
    gc()
    system.time(f())[c("user.self", "elapsed")]
  })
  print(list(name = name, timing = tm, medians = apply(tm, 1, median)))
}
for (s in list(variance_spec("sandwich"),
               variance_spec("hac", max_lag = 4, taper = "parzen", df = "satterthwaite"),
               variance_spec("model", max_lag = 4, taper = "parzen", df = "satterthwaite"))) {
  if (s$method == "model") ctx$residuals <- E[, 1:80]
  timing(s$method, function() fmrireg:::.fmri_lm_variance_from_context(ctx, s))
}
Y <- matrix(rnorm(60 * 20000), 60)
C <- matrix(rnorm(length(Y)), 60)
X <- X[1:60, ]
colnames(X) <- paste0("x", seq_len(ncol(X)))
timing("ols", function() fmri_ols_fit(Y, X, C))
timing("meta-fe", function() fmri_meta_fit(Y, 1 + C^2, X, method = "fe", n_threads = 1))
