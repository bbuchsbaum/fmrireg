#' Helper Functions for fmri_ttest
#'
#' Support functions for paired differences, sign flipping, and wrapper functions
#' for OLS and meta-analysis with voxelwise covariates.

#' Compute Paired Within-Subject Differences
#'
#' Creates within-subject differences (A - B) for paired t-tests from two blocks
#' with identical subjects and features.
#'
#' @param blkA First group_data block
#' @param blkB Second group_data block
#' @param rho Optional within-subject correlation between A and B. Can be:
#'   \itemize{
#'     \item Scalar: Same correlation for all subjects and features
#'     \item Vector of length S: Per-subject correlations
#'     \item Vector of length P: Per-feature correlations
#'     \item Matrix (S x P): Subject-feature specific correlations
#'   }
#'   Default is 0 (independence).
#'
#' @return A new block with Y = Y_A - Y_B and propagated variance if available
#' @export
paired_diff_block <- function(blkA, blkB, rho = 0) {
  if (!is.matrix(blkA$Y) || !is.matrix(blkB$Y)) {
    stop("Both blocks must contain Y matrices", call. = FALSE)
  }
  
  if (!identical(dim(blkA$Y), dim(blkB$Y))) {
    stop("Blocks must have identical dimensions", call. = FALSE)
  }
  
  # Check subjects match if available
  if (!is.null(blkA$meta$subjects) && !is.null(blkB$meta$subjects)) {
    if (!identical(blkA$meta$subjects, blkB$meta$subjects)) {
      stop("paired_diff_block: subjects must match between blocks", call. = FALSE)
    }
  }
  
  # Compute difference
  Y <- blkA$Y - blkB$Y
  
  # Propagate variance if available
  V <- NULL
  if (!is.null(blkA$V) && !is.null(blkB$V)) {
    VA <- blkA$V
    VB <- blkB$V
    
    # Broadcast rho to S x P
    S <- nrow(Y)
    P <- ncol(Y)
    
    rho_mat <- if (length(rho) == 1L) {
      matrix(rho, nrow = S, ncol = P)
    } else if (is.vector(rho) && length(rho) == S) {
      matrix(rho, nrow = S, ncol = P)
    } else if (is.vector(rho) && length(rho) == P) {
      matrix(rho, nrow = S, ncol = P, byrow = TRUE)
    } else {
      as.matrix(rho)
    }
    
    # Var(A - B) = Var(A) + Var(B) - 2*rho*sqrt(Var(A)*Var(B))
    V <- VA + VB - 2 * rho_mat * sqrt(pmax(0, VA) * pmax(0, VB))
    V[!is.finite(V)] <- NA_real_
  }
  
  # Create output block
  result <- list(
    Y = Y,
    V = V,
    T = NULL,
    DF = NULL,
    index = blkA$index,
    meta = blkA$meta,
    covars = blkA$covars,
    feature = blkA$feature
  )
  
  # Update contrast name if available
  if (!is.null(result$meta$contrast)) {
    contrast_a <- result$meta$contrast
    contrast_b <- if (!is.null(blkB$meta$contrast)) blkB$meta$contrast else "B"
    result$meta$contrast <- paste0(contrast_a, "_minus_", contrast_b)
  }
  
  result
}

# Normalise any fmri_ttest() input. Returns the design X (from `formula`),
# the covariates used to build it, feature grouping and labels, and the effect
# matrices Y / V (subjects x features) when they are in memory. File-backed
# sources (gds, group_data_*) leave Y NULL: the meta engine hands them to
# fmri_meta(), other engines read them with .fmri_ttest_materialize_effects().
.fmri_ttest_input <- function(gd, formula, mask = NULL) {
  if (is.data.frame(gd)) {
    gd <- group_data(gd, mask = mask)
  } else if (!is.null(mask)) {
    stop("`mask` applies only when `gd` is a data frame; mask other group ",
         "data when building them.", call. = FALSE)
  }
  if (inherits(gd, c("gds", "group_data_gds"))) {
    covars <- tryCatch(as.data.frame(fmrigds::col_data(gd)), error = function(e) NULL)
    S <- length(fmrigds::subjects(gd))
    X <- .gds_safe_model_matrix(gd, formula, fallback_n = S)
    if (is.null(X)) {
      stop("Could not build the subject-level design for `formula` from the ",
           "group data's subject covariates.", call. = FALSE)
    }
    return(list(
      gd = gd, Y = NULL, V = NULL, X = .fmri_ttest_design(X), covars = covars,
      feature_group = .fmri_ttest_feature_group(gd, NULL),
      sample_labels = .fmri_ttest_sample_labels(gd, NULL)
    ))
  }
  if (!inherits(gd, "group_data")) {
    stop("gd must be a group_data object or data frame", call. = FALSE)
  }

  if (!is.null(gd$blocks)) {
    if (length(gd$blocks) != 1) {
      stop("fmri_ttest expects a single contrast block", call. = FALSE)
    }
    B <- gd$blocks[[1]]
    Y <- B$Y
    covars <- B$covars %||% data.frame(intercept = rep(1, nrow(Y)))
    feature_group <- .fmri_ttest_feature_group(gd, B)
    sample_labels <- .fmri_ttest_sample_labels(gd, B)
  } else {
    B <- NULL
    Y <- NULL
    covars <- gd$covariates %||% data.frame(intercept = rep(1, n_subjects(gd)))
    feature_group <- .fmri_ttest_feature_group(gd, NULL)
    sample_labels <- NULL
  }
  list(
    gd = gd, Y = Y, V = B$V, covars = covars,
    X = .fmri_ttest_design(stats::model.matrix(formula, data = covars)),
    feature_group = feature_group, sample_labels = sample_labels
  )
}

.fmri_ttest_design <- function(X) {
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  X
}

.fmri_ttest_materialize_effects <- function(gd, context = "analysis") {
  if (inherits(gd, c("gds", "gds_plan", "group_data_gds"))) {
    resolved <- if (inherits(gd, "gds_plan")) fmrigds::compute(gd) else gd
    beta <- .gds_safe_assay(resolved, "beta")
    if (is.null(beta)) {
      stop(
        sprintf("gds-backed group data are missing beta values for %s", context),
        call. = FALSE
      )
    }
    if (length(dim(beta)) == 3L) {
      if (dim(beta)[3L] != 1L) {
        con <- tryCatch(fmrigds::contrasts(resolved), error = function(e) NULL) %||%
          dimnames(beta)[[3L]]
        stop("fmri_ttest() tests one subject-level contrast; these data have ",
             dim(beta)[3L], " (", paste(con, collapse = ", "),
             "). Subset them to one contrast, or use fmri_meta(), which fits each.",
             call. = FALSE)
      }
      beta <- matrix(
        beta[, , 1L],
        nrow = dim(beta)[1L],
        ncol = dim(beta)[2L],
        dimnames = dimnames(beta)[1:2]
      )
    }
    return(t(as.matrix(beta)))
  }

  if (inherits(gd, "group_data_nifti")) {
    dat_full <- read_nifti_full(gd)
    if (is.null(dat_full$beta)) {
      stop(
        sprintf("group_data_nifti missing beta paths for %s", context),
        call. = FALSE
      )
    }
    return(dat_full$beta)
  }

  if (inherits(gd, "group_data_h5")) {
    arr <- read_h5_full(gd, stat = "beta")
    if (is.null(arr)) {
      stop(
        sprintf("group_data_h5 missing beta statistic for %s", context),
        call. = FALSE
      )
    }
    return(t(arr[, , which(dimnames(arr)$stat == "beta")]))
  }

  stop("This data source cannot be materialized into betas for fmri_ttest()", call. = FALSE)
}

.fmri_ttest_validate_weights_custom <- function(weights_custom, n_subjects, n_features) {
  if (is.null(weights_custom)) {
    stop("weights='custom' requires 'weights_custom'", call. = FALSE)
  }

  if (is.vector(weights_custom)) {
    if (length(weights_custom) != n_subjects) {
      stop("weights_custom must be length S or SxP to match data", call. = FALSE)
    }
    weights_custom <- as.numeric(weights_custom)
    if (any(!is.finite(weights_custom)) || any(weights_custom <= 0)) {
      stop("weights_custom must contain only finite positive values", call. = FALSE)
    }
    return(weights_custom)
  }

  if (is.matrix(weights_custom)) {
    if (!all(dim(weights_custom) == c(n_subjects, n_features))) {
      stop("weights_custom must be length S or SxP to match data", call. = FALSE)
    }
    if (any(!is.finite(weights_custom)) || any(weights_custom <= 0)) {
      stop("weights_custom must contain only finite positive values", call. = FALSE)
    }
    return(weights_custom)
  }

  stop("weights_custom must be length S or SxP to match data", call. = FALSE)
}

.fmri_ttest_group_term <- function(X, covars, formula = NULL, check_coding = TRUE) {
  has_group <- "group" %in% colnames(covars) &&
    is.factor(covars$group) &&
    nlevels(covars$group) == 2

  if (!has_group) {
    return(NULL)
  }

  # A prefix match also picks up unrelated predictors such as groupAge.
  # Use the formula term assignment where available. Some backends only
  # retain the column names, so check the actual encoding as well.
  if (!is.null(formula) && !is.null(attr(X, "assign"))) {
    labels <- attr(stats::terms(formula, data = covars), "term.labels")
    candidates <- colnames(X)[attr(X, "assign") %in% which(labels == "group")]
  } else {
    candidates <- intersect(colnames(X), paste0("group", levels(covars$group)[2L]))
  }
  if (length(candidates) != 1L) return(NULL)
  if (check_coding && (nrow(X) != length(covars$group) ||
                       !isTRUE(all(X[, candidates] == as.integer(covars$group) - 1L)))) {
    stop("Signed group differences require treatment coding with the first ",
         "level as reference. Use contr.treatment for group.", call. = FALSE)
  }

  list(
    raw_name = candidates[[1]],
    canonical_name = "group",
    levels = levels(covars$group),
    has_group = TRUE
  )
}

.fmri_ttest_rename_rows <- function(x, old, new) {
  if (is.null(x) || is.null(old) || is.null(rownames(x))) {
    return(x)
  }

  idx <- which(rownames(x) == old)
  if (length(idx) == 1L) {
    rownames(x)[idx] <- new
  }
  x
}

.fmri_ttest_normalize_group_rows <- function(res, group_info) {
  if (is.null(group_info)) {
    return(res)
  }

  for (nm in c("beta", "se", "t", "z", "p", "q", "df")) {
    res[[nm]] <- .fmri_ttest_rename_rows(
      res[[nm]],
      old = group_info$raw_name,
      new = group_info$canonical_name
    )
  }

  res
}

.fmri_ttest_canonical_coef_names <- function(coef_names, group_info) {
  if (is.null(group_info)) {
    return(coef_names)
  }

  coef_names[coef_names == group_info$raw_name] <- group_info$canonical_name
  coef_names
}

.fmri_ttest_apply_group_sign <- function(res, group_info, target_sign, source_sign) {
  if (is.null(group_info) || identical(target_sign, source_sign)) {
    return(res)
  }

  idx <- which(rownames(res$beta) == group_info$canonical_name)
  if (length(idx) != 1L) {
    return(res)
  }

  for (nm in c("beta", "t", "z")) {
    if (!is.null(res[[nm]])) {
      res[[nm]][idx, ] <- -res[[nm]][idx, ]
    }
  }

  # Contrast fields are already computed in the target convention (see
  # .fmri_ttest_target_single_coef_contrast and the raw contrast weights), so
  # they are not flipped here.
  res
}

.fmri_ttest_resolve_contrast <- function(contrast, coef_names, group_info = NULL) {
  if (is.null(contrast)) {
    return(NULL)
  }

  weights <- stats::setNames(rep(0, length(coef_names)), coef_names)

  if (is.null(names(contrast))) {
    if (length(contrast) != length(coef_names)) {
      stop("Unnamed contrast must have length equal to number of coefficients", call. = FALSE)
    }
    weights[] <- as.numeric(contrast)
    return(weights)
  }

  name_map <- stats::setNames(coef_names, coef_names)
  if (!is.null(group_info)) {
    name_map[[group_info$raw_name]] <- group_info$canonical_name
    name_map[[group_info$canonical_name]] <- group_info$canonical_name
  }

  unknown <- setdiff(names(contrast), names(name_map))
  if (length(unknown) > 0) {
    stop(
      sprintf(
        "Unknown contrast coefficient(s): %s",
        paste(unknown, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  for (i in seq_along(contrast)) {
    target <- name_map[[names(contrast)[i]]]
    weights[[target]] <- weights[[target]] + as.numeric(contrast[[i]])
  }

  weights
}

.fmri_ttest_raw_contrast_weights <- function(canonical_weights, coef_names, group_info, target_sign, source_sign) {
  raw_weights <- canonical_weights
  names(raw_weights) <- coef_names

  if (!is.null(group_info)) {
    raw_weights[[group_info$raw_name]] <- canonical_weights[[group_info$canonical_name]]
    raw_weights <- raw_weights[coef_names]
    if (!identical(target_sign, source_sign)) {
      raw_weights[[group_info$raw_name]] <- -raw_weights[[group_info$raw_name]]
    }
  }

  raw_weights
}

.fmri_ttest_single_coef_contrast <- function(res, weights) {
  nz <- which(abs(weights) > 0)
  if (length(nz) != 1L) {
    return(NULL)
  }

  idx <- nz[[1]]
  scale <- unname(weights[[idx]])
  coef_name <- names(weights)[[idx]]

  estimate <- scale * res$beta[coef_name, ]
  se <- if (!is.null(res$se)) abs(scale) * res$se[coef_name, ] else NULL
  t_stat <- if (!is.null(res$t)) sign(scale) * res$t[coef_name, ] else NULL
  z_stat <- if (!is.null(res$z)) sign(scale) * res$z[coef_name, ] else NULL
  p_val <- if (!is.null(res$p)) res$p[coef_name, ] else NULL
  df <- if (!is.null(res$df)) res$df[coef_name, ] else NULL

  list(
    estimate = estimate,
    se = se,
    t = t_stat,
    z = z_stat,
    p = p_val,
    df = df
  )
}

# Turn an OLS fit (beta/se/t with rownames, df scalar or per feature) into the
# beta/se/t/df/z/p matrices stored on an fmri_ttest_fit.
.fmri_ttest_ols_stats <- function(ols, P) {
  dn <- dimnames(ols$t)
  K <- nrow(ols$t)
  df_row <- rep_len(as.numeric(ols$df), P)
  df <- matrix(df_row, nrow = K, ncol = P, byrow = TRUE, dimnames = dn)
  p <- 2 * stats::pt(abs(ols$t), df = df, lower.tail = FALSE)
  z <- .t_to_z(ols$t, df)
  dimnames(p) <- dimnames(z) <- dn
  list(beta = ols$beta, se = ols$se, t = ols$t, df = df, z = z, p = p)
}

# Student t / ANCOVA across features with fmrigds's "ols:voxelwise" reducer.
# A subject with a non-finite outcome is dropped from that feature only, so df
# is per feature; cov_tri (packed Var(beta) per feature) gives exact
# contrasts on every feature, including those fitted on a subset of subjects.
.fmri_ttest_ols <- function(Y, X, return_cov = TRUE) {
  reducer <- fmrigds::get_reducer("ols:voxelwise")
  fit <- withCallingHandlers(
    reducer$fun(beta = Y, var = NULL, X = X, z = NULL, p = NULL, df = NULL,
                df1 = NULL, df2 = NULL, opts = list(return_cov = if (return_cov) "tri" else "none")),
    # fmrireg documents the per-feature deletion and reports it through df.
    warning = function(w) {
      if (startsWith(conditionMessage(w), "ols:voxelwise: ")) invokeRestart("muffleWarning")
    }
  )
  dn <- list(colnames(X), colnames(Y))
  list(
    beta = matrix(fit$coef, nrow = ncol(X), dimnames = dn),
    se = matrix(fit$se_coef, nrow = ncol(X), dimnames = dn),
    t = matrix(fit$coef / fit$se_coef, nrow = ncol(X), dimnames = dn),
    # A scalar when every feature uses all subjects, as fmri_ols_fit() documents.
    df = if (all(fit$n_obs == nrow(Y))) fit$df_res[[1]] else fit$df_res,
    n_obs = fit$n_obs,
    cov_tri = fit$cov_tri
  )
}

# Welch two-sample t test across features with fmrigds's "ttest:welch"
# reducer: the group row is mean(second level) - mean(first level) with its
# Welch standard error and df; the intercept row is the midpoint of the two
# group means. Non-finite subjects are dropped per feature.
.fmri_ttest_welch <- function(Y, group, coef_names) {
  reducer <- fmrigds::get_reducer("ttest:welch")
  w <- reducer$fun(beta = Y, var = NULL, X = NULL, z = NULL, p = NULL, df = NULL,
                   df1 = NULL, df2 = NULL, opts = list(group = group))
  ok <- is.finite(Y)
  Y0 <- Y
  Y0[!ok] <- 0
  in_b <- as.integer(group) == 2L
  mean_a <- colSums(Y0[!in_b, , drop = FALSE]) / colSums(ok[!in_b, , drop = FALSE])
  mean_b <- colSums(Y0[in_b, , drop = FALSE]) / colSums(ok[in_b, , drop = FALSE])
  P <- ncol(Y)
  na_row <- rep(NA_real_, P)
  t_g <- as.numeric(w$t_g)
  df_g <- as.numeric(w$df)
  rows <- function(intercept, group_row) {
    matrix(c(intercept, group_row), nrow = 2L, byrow = TRUE,
           dimnames = list(coef_names, colnames(Y)))
  }
  list(
    beta = rows((mean_a + mean_b) / 2, as.numeric(w$beta_g)),
    se = rows(na_row, as.numeric(w$se_g)),
    t = rows(na_row, t_g),
    df = rows(na_row, df_g),
    z = rows(na_row, .t_to_z(t_g, df_g)),
    p = rows(na_row, 2 * stats::pt(abs(t_g), df = df_g, lower.tail = FALSE))
  )
}

# Contrast statistics from an estimate and its standard error: t with `df`
# (OLS engines) or z (meta engine, df = Inf).
.fmri_ttest_t_contrast <- function(estimate, se, df) {
  estimate <- as.numeric(estimate)
  df <- rep_len(as.numeric(df), length(estimate))
  t_stat <- estimate / as.numeric(se)
  list(
    estimate = estimate,
    se = as.numeric(se),
    t = t_stat,
    z = .t_to_z(t_stat, df),
    p = 2 * stats::pt(abs(t_stat), df = df, lower.tail = FALSE),
    df = df
  )
}

.fmri_ttest_z_contrast <- function(estimate, se) {
  estimate <- as.numeric(estimate)
  z <- estimate / as.numeric(se)
  list(
    estimate = estimate,
    se = as.numeric(se),
    z = z,
    p = 2 * stats::pnorm(abs(z), lower.tail = FALSE),
    df = rep(Inf, length(estimate))
  )
}

.fmri_ttest_store_contrast <- function(res, contrast_stats) {
  if (is.null(contrast_stats)) {
    return(res)
  }

  res$beta_contrast <- contrast_stats$estimate
  res$se_contrast <- contrast_stats$se
  res$t_contrast <- contrast_stats$t
  res$z_contrast <- contrast_stats$z
  res$p_contrast <- contrast_stats$p
  res$df_contrast <- contrast_stats$df
  res
}

.fmri_ttest_feature_group <- function(gd, block = NULL) {
  if (!is.null(block) && !is.null(block$feature) && !is.null(block$feature$group)) {
    return(block$feature$group)
  }

  attr_group <- attr(gd, "fmrireg_feature_group", exact = TRUE)
  if (!is.null(attr_group)) {
    return(attr_group)
  }

  if (inherits(gd, c("gds", "gds_plan", "group_data_gds"))) {
    gd_resolved <- if (inherits(gd, "gds_plan")) {
      tryCatch(fmrigds::compute(gd), error = function(e) gd)
    } else {
      gd
    }
    rd <- tryCatch(fmrigds::row_data(gd_resolved), error = function(e) NULL)
    if (!is.null(rd)) {
      if ("feature_group" %in% names(rd)) {
        return(rd$feature_group)
      }
      if ("group" %in% names(rd)) {
        return(rd$group)
      }
    }
  }

  NULL
}

.fmri_ttest_sample_labels <- function(gd, block = NULL) {
  if (!is.null(block) && !is.null(block$feature) && !is.null(block$feature$label)) {
    return(block$feature$label)
  }

  attr_labels <- attr(gd, "fmrireg_sample_labels", exact = TRUE)
  if (!is.null(attr_labels)) {
    return(attr_labels)
  }

  if (inherits(gd, c("gds", "gds_plan", "group_data_gds"))) {
    gd_resolved <- if (inherits(gd, "gds_plan")) {
      tryCatch(fmrigds::compute(gd), error = function(e) gd)
    } else {
      gd
    }
    rd <- tryCatch(fmrigds::row_data(gd_resolved), error = function(e) NULL)
    if (!is.null(rd)) {
      if ("sample" %in% names(rd)) {
        return(as.character(rd$sample))
      }
      if (!is.null(rownames(rd))) {
        return(rownames(rd))
      }
    }
  }

  NULL
}

.fmri_ttest_apply_mc <- function(res, mc, alpha, feature_group) {
  if (is.null(mc)) {
    return(res)
  }

  if (identical(mc, "spatial_fdr") && is.null(feature_group)) {
    stop("mc='spatial_fdr' requires feature grouping metadata", call. = FALSE)
  }

  adjust_method <- switch(mc, bh = "BH", by = "BY", NULL)

  if (!is.null(res$z_contrast)) {
    if (!is.null(adjust_method)) {
      res$q_contrast <- stats::p.adjust(res$p_contrast, method = adjust_method)
    } else {
      out <- spatial_fdr(
        z = as.numeric(res$z_contrast),
        group = feature_group,
        alpha = alpha
      )
      res$q_contrast <- out$q
      res$reject_contrast <- out$reject
    }
    return(res)
  }

  corrs <- vector("list", nrow(res$z))
  rejects <- vector("list", nrow(res$z))
  for (i in seq_len(nrow(res$z))) {
    if (!is.null(adjust_method)) {
      corrs[[i]] <- stats::p.adjust(res$p[i, ], method = adjust_method)
    } else {
      out <- spatial_fdr(
        z = as.numeric(res$z[i, ]),
        group = feature_group,
        alpha = alpha
      )
      corrs[[i]] <- out$q
      rejects[[i]] <- out$reject
    }
  }

  res$q <- do.call(rbind, corrs)
  rownames(res$q) <- rownames(res$z)
  if (identical(mc, "spatial_fdr")) {
    res$reject <- do.call(rbind, rejects)
    rownames(res$reject) <- rownames(res$z)
  }
  res
}

#' Flip Sign of Coefficients
#'
#' Reverses the sign of coefficient-like outputs in a fit object.
#' Useful for switching between A-B and B-A conventions.
#'
#' @param fit An fmri_ttest_fit or similar object
#' @param coef Character vector of coefficient names to flip (default: all)
#'
#' @return Modified fit object with flipped signs
#'
#' @export
flip_sign <- function(fit, coef = NULL) {
  elements <- c("beta", "t", "z", "z_contrast", "t_contrast")
  
  for (nm in elements) {
    if (!is.null(fit[[nm]])) {
      if (is.null(coef)) {
        # Flip all
        fit[[nm]] <- -fit[[nm]]
      } else {
        # Flip specific coefficients
        if (is.matrix(fit[[nm]]) && !is.null(rownames(fit[[nm]]))) {
          idx <- which(rownames(fit[[nm]]) %in% coef)
          if (length(idx) > 0) {
            fit[[nm]][idx, ] <- -fit[[nm]][idx, ]
          }
        } else if (is.vector(fit[[nm]]) && nm %in% c("z_contrast", "t_contrast")) {
          fit[[nm]] <- -fit[[nm]]
        }
      }
    }
  }
  
  fit
}

#' Extended Meta-Analysis Fit with Voxelwise Covariate
#'
#' Wrapper for meta-analysis that supports an optional voxelwise covariate.
#' This extends the basic fmri_meta_fit to handle per-voxel covariates.
#'
#' @param Y Matrix of effect sizes (S x P)
#' @param V Matrix of variances (S x P)
#' @param X Design matrix (S x K)
#' @param method Meta-analysis method
#' @param robust Robust estimation method
#' @param huber_c Huber tuning constant
#' @param robust_iter Number of IRLS iterations
#' @param voxelwise Optional voxelwise covariate matrix (S x P)
#' @param center_voxelwise Logical; center voxelwise covariate per feature
#' @param voxel_name Name for voxelwise coefficient
#' @param n_threads Number of threads
#'
#' @return List with meta-analysis results
#'
#' @export
fmri_meta_fit_extended <- function(Y, V, X,
                                  method = c("pm", "dl", "fe", "reml"),
                                  robust = c("none", "huber"),
                                  huber_c = 1.345,
                                  robust_iter = 2,
                                  voxelwise = NULL,
                                  center_voxelwise = TRUE,
                                  voxel_name = "voxel_cov",
                                  n_threads = .fmrireg_num_threads()) {
  
  method <- .meta_resolve_method(match.arg(method))
  robust <- match.arg(robust)
  
  if (!is.matrix(Y)) Y <- as.matrix(Y)
  if (!is.matrix(V)) V <- as.matrix(V)
  if (!is.matrix(X)) X <- as.matrix(X)
  
  if (nrow(Y) != nrow(V) || ncol(Y) != ncol(V)) {
    stop("Y and V must have the same dimensions", call. = FALSE)
  }
  
  if (nrow(X) != nrow(Y)) {
    stop("X must have same number of rows as Y", call. = FALSE)
  }
  
  if (is.null(voxelwise)) {
    # Standard meta-analysis
    out <- fmri_meta_fit(
      Y = Y, V = V, X = X,
      method = method, robust = robust,
      huber_c = huber_c, robust_iter = robust_iter,
      n_threads = n_threads
    )
  } else {
    # Meta-analysis with voxelwise covariate
    C <- as.matrix(voxelwise)
    if (nrow(C) != nrow(Y) || ncol(C) != ncol(Y)) {
      stop("Voxelwise covariate must match Y dimensions", call. = FALSE)
    }
    
    if (isTRUE(center_voxelwise)) {
      C <- sweep(C, 2L, colMeans(C, na.rm = TRUE), FUN = "-")
    }
    
    out <- meta_fit_vcov_cpp(
      Y = Y, V = V, X = X, C = C,
      method = method, robust = robust,
      huber_c = huber_c, robust_iter = robust_iter,
      n_threads = as.integer(n_threads)
    )
    
    # Add row names
    rn <- c(colnames(X) %||% paste0("X", seq_len(ncol(X))), voxel_name)
    rownames(out$beta) <- rownames(out$se) <- rownames(out$z) <- rn
  }
  
  # Add method and robust info
  out$method <- method
  out$robust <- robust
  
  # Convert OK to logical
  out$ok <- as.logical(out$ok)
  
  out
}

#' OLS Fit with Optional Voxelwise Covariate
#'
#' Wrapper for OLS t-tests that supports an optional voxelwise covariate.
#'
#' @param Y Outcome matrix (S x P)
#' @param X Design matrix (S x K)
#' @param voxelwise Optional voxelwise covariate matrix (S x P)
#' @param center_voxelwise Logical; center voxelwise covariate per feature
#' @param voxel_name Name for voxelwise coefficient
#'
#' @return A list with coefficient, standard error and t-statistic matrices
#'   (`beta`, `se`, `t`) and residual degrees of freedom (`df`, a scalar for
#'   complete data or a vector by feature). Non-finite outcomes are omitted
#'   per feature. Voxelwise covariates must be finite and, when requested,
#'   are centered over the subjects retained for that feature. A feature
#'   with insufficient data or loss of rank after omission returns missing
#'   estimates.
#'
#' @export
fmri_ols_fit <- function(Y, X,
                        voxelwise = NULL,
                        center_voxelwise = TRUE,
                        voxel_name = "voxel_cov") {
  
  if (!is.matrix(Y)) Y <- as.matrix(Y)
  if (!is.matrix(X)) X <- as.matrix(X)
  
  if (nrow(Y) != nrow(X)) {
    stop("Y and X must have same number of rows", call. = FALSE)
  }

  if (any(!is.finite(X))) {
    stop("X must contain only finite values", call. = FALSE)
  }
  qx <- qr(X)
  rank_x <- qx$rank
  if (rank_x < ncol(X)) {
    stop(
      sprintf(
        "X must have full column rank; got rank %d for %d columns",
        rank_x, ncol(X)
      ),
      call. = FALSE
    )
  }
  extra_parameter <- as.integer(!is.null(voxelwise))
  if (nrow(X) - ncol(X) - extra_parameter <= 0L) {
    stop("Non-positive residual degrees of freedom", call. = FALSE)
  }
  
  if (is.null(voxelwise)) {
    # Standard OLS (fmrigds's "ols:voxelwise")
    ols <- .fmri_ttest_ols(Y, X)
  } else {
    # OLS with voxelwise covariate
    C <- as.matrix(voxelwise)
    if (nrow(C) != nrow(Y) || ncol(C) != ncol(Y)) {
      stop("Voxelwise covariate must match Y dimensions", call. = FALSE)
    }
    
    if (isTRUE(center_voxelwise)) {
      C <- sweep(C, 2L, colMeans(C, na.rm = TRUE), FUN = "-")
    }

    if (any(!is.finite(C))) {
      stop("Voxelwise covariate must contain only finite values", call. = FALSE)
    }

    C_resid <- qr.resid(qx, C)
    resid_norm <- sqrt(colSums(C_resid * C_resid))
    covariate_norm <- sqrt(colSums(C * C))
    unidentified <- which(
      resid_norm <= sqrt(.Machine$double.eps) * covariate_norm
    )
    if (length(unidentified) > 0L) {
      shown <- utils::head(unidentified, 5L)
      suffix <- if (length(unidentified) > length(shown)) ", ..." else ""
      stop(
        sprintf(
          "Voxelwise covariate is linearly dependent on X for feature(s): %s%s",
          paste(shown, collapse = ", "), suffix
        ),
        call. = FALSE
      )
    }
    
    ols <- ols_t_vcov_cpp(Y, X, C)
    # Only incomplete features need a different design. Recenter the
    # covariate over the subjects actually included in each fit.
    incomplete <- which(colSums(!is.finite(Y)) > 0L)
    if (length(incomplete)) {
      ols$df <- rep(ols$df, ncol(Y))
      for (j in incomplete) {
        keep <- is.finite(Y[, j])
        ols$beta[, j] <- ols$se[, j] <- ols$t[, j] <- ols$df[j] <- NA_real_
        if (sum(keep) <= ncol(X) + 1L) next
        cj <- C[keep, j]
        if (isTRUE(center_voxelwise)) cj <- cj - mean(cj)
        design <- cbind(X[keep, , drop = FALSE], cj)
        fit <- stats::lm.fit(design, Y[keep, j])
        if (fit$rank < ncol(design)) next
        ols$df[j] <- fit$df.residual
        ols$beta[, j] <- fit$coefficients
        s2 <- sum(fit$residuals^2) / fit$df.residual
        ols$se[, j] <- sqrt(s2 * diag(chol2inv(qr.R(fit$qr))))
        ols$t[, j] <- ols$beta[, j] / ols$se[, j]
      }
    }
    rn <- c(colnames(X) %||% paste0("X", seq_len(ncol(X))), voxel_name)
    rownames(ols$beta) <- rownames(ols$se) <- rownames(ols$t) <- rn
  }
  
  ols
}

#' Extract Coefficient Image from fmri_ttest_fit
#'
#' Creates a NeuroVol image from coefficients in an fmri_ttest_fit object.
#'
#' @param object An fmri_ttest_fit object
#' @param coef Character or integer; coefficient to extract
#' @param statistic Character string; type of statistic to extract:
#'   \itemize{
#'     \item "estimate": Coefficient estimates (beta values)
#'     \item "se": Standard errors (if available)
#'     \item "z": Z-scores
#'     \item "p": P-values
#'   }
#' @param ... Additional arguments (e.g., mask to apply)
#'
#' @return NeuroVol object or numeric vector
#'
#' @export
coef_image.fmri_ttest_fit <- function(object, coef = 1, 
                                      statistic = c("estimate", "se", "z", "p"),
                                      ...) {
  statistic <- match.arg(statistic)
  
  # Extract additional arguments
  dots <- list(...)
  mask <- dots$mask
  
  # Map statistic names to internal names used in fmri_ttest_fit
  type_map <- c(
    "estimate" = "beta",
    "se" = "se",
    "z" = "z", 
    "p" = "p"
  )
  
  type <- type_map[statistic]
  
  # Get the requested data
  data_mat <- object[[type]]
  if (is.null(data_mat)) {
    # If z-scores not precomputed, compute from t-statistics
    if (statistic == "z" && !is.null(object$t)) {
      data_mat <- object$t
      # Convert t to z (will be done below)
    } else if (statistic == "se" && is.null(object$se)) {
      stop("Standard errors not available in object", call. = FALSE)
    } else {
      stop(paste0("Statistic '", statistic, "' not available in object"), call. = FALSE)
    }
  }
  
  # Extract coefficient
  if (is.character(coef)) {
    if (!coef %in% rownames(data_mat)) {
      stop(paste0("Coefficient '", coef, "' not found"), call. = FALSE)
    }
    values <- data_mat[coef, ]
  } else {
    if (coef > nrow(data_mat)) {
      stop("Coefficient index out of bounds", call. = FALSE)
    }
    values <- data_mat[coef, ]
  }
  
  # Convert t to z if needed
  if (statistic == "z" && is.null(object$z) && !is.null(object$t)) {
    # Convert t-statistics to z-scores
    df <- object$df
    if (!is.null(df)) {
      if (is.matrix(df)) {
        if (is.character(coef)) {
          df <- df[coef, ]
        } else {
          df <- df[coef, ]
        }
      }
      values <- .t_to_z(values, df)
    } else {
      warning("No df available, treating t as z", call. = FALSE)
    }
  }
  
  # Apply mask if provided
  if (!is.null(mask)) {
    if (inherits(mask, "NeuroVol")) {
      vol_data <- array(NA_real_, dim = dim(mask))
      mask_indices <- which(mask > 0)
      vol_data[mask_indices] <- values
      return(neuroim2::NeuroVol(vol_data, space(mask)))
    }
  }
  
  values
}

#' Deprecated OLS and Welch t-test kernels
#'
#' `ols_t_cpp()` and `welch_t_cpp()` are deprecated and will be removed in the
#' next minor release. [fmri_ttest()] (`engine = "classic"` or `"welch"`) and
#' [fmri_ols_fit()] now use the fmrigds reducers `"ols:voxelwise"` and
#' `"ttest:welch"`, which also drop non-finite subjects per feature.
#'
#' @param Y S x P matrix (subjects x features).
#' @param X S x K design matrix.
#' @param g_in Length-S vector of group indicators (1/2 or 0/1).
#' @return `ols_t_cpp()`: list with beta, se, t (K x P), df, n_obs and ok.
#'   `welch_t_cpp()`: list with muA, muB, t, df (Welch), nA and nB.
#' @name ttest-kernels-deprecated
#' @keywords internal
NULL

#' @rdname ttest-kernels-deprecated
#' @export
ols_t_cpp <- function(Y, X) {
  .Deprecated("fmri_ols_fit", package = "fmrireg",
              msg = "ols_t_cpp() is deprecated; use fmri_ols_fit() or fmri_ttest(engine = \"classic\").")
  .ols_t_cpp_impl(Y, X)
}

#' @rdname ttest-kernels-deprecated
#' @export
welch_t_cpp <- function(Y, g_in) {
  .Deprecated("fmri_ttest", package = "fmrireg",
              msg = "welch_t_cpp() is deprecated; use fmri_ttest(engine = \"welch\").")
  .welch_t_cpp_impl(Y, g_in)
}
