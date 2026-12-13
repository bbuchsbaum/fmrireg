// OLS t-test and ANCOVA kernels for fmri_ttest
// Fast Student t-tests and Welch tests across features

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <algorithm>
using namespace Rcpp;
using namespace arma;

// Safe inverse of XtX (symmetric); pinv fallback
static inline bool inv_sympd_safe(mat& out, const mat& A) {
  try { 
    out = inv_sympd(A); 
    return true; 
  } catch (...) {
    try { 
      out = pinv(A); 
      return true; 
    } catch (...) { 
      return false; 
    }
  }
}

// Deprecated R entry point: ols_t_cpp() in R/fmri_ttest_helpers.R.
// [[Rcpp::export(.ols_t_cpp_impl)]]
List ols_t_cpp(const arma::mat& Y, const arma::mat& X) {
  const uword S = Y.n_rows, K = X.n_cols, P = Y.n_cols;

  if (X.n_rows != S) {
    stop("ols_t_cpp: nrow(X) must equal nrow(Y).");
  }

  mat XtX = X.t() * X;
  mat invXtX;

  if (!inv_sympd_safe(invXtX, XtX)) {
    stop("ols_t_cpp: design matrix not invertible.");
  }

  // Degrees of freedom
  double df = (double)S - (double)K;
  if (df <= 0) {
    stop("ols_t_cpp: non-positive residual degrees of freedom.");
  }

  mat B(K, P, fill::value(datum::nan));
  mat SE(K, P, fill::value(datum::nan));
  mat T(K, P, fill::value(datum::nan));
  vec DF(P); DF.fill(df);
  vec NOBS(P); NOBS.fill((double)S);

  // Split features into complete and incomplete columns
  std::vector<uword> complete_idx, incomplete_idx;
  complete_idx.reserve(P);
  for (uword j = 0; j < P; ++j) {
    if (Y.col(j).is_finite()) complete_idx.push_back(j);
    else incomplete_idx.push_back(j);
  }

  vec diagInv = invXtX.diag();  // K

  // Fast path: all subjects available
  if (!complete_idx.empty()) {
    uvec cidx = conv_to<uvec>::from(complete_idx);
    mat Yc = Y.cols(cidx);
    mat Bc = invXtX * (X.t() * Yc);           // K x Pc
    mat Rc = Yc - X * Bc;                     // S x Pc
    rowvec s2 = sum(square(Rc), 0) / df;      // 1 x Pc
    mat SEc = sqrt(diagInv * s2);             // K x Pc
    B.cols(cidx) = Bc;
    SE.cols(cidx) = SEc;
    T.cols(cidx) = Bc / SEc;
  }

  // Per-feature complete-case fits
  for (uword idx = 0; idx < incomplete_idx.size(); ++idx) {
    const uword j = incomplete_idx[idx];
    vec yj = Y.col(j);
    uvec keep = find_finite(yj);
    const uword m = keep.n_elem;
    NOBS(j) = (double)m;
    if (m <= K) { DF(j) = datum::nan; continue; }
    mat Xs = X.rows(keep);
    if (arma::rank(Xs) < K) { DF(j) = datum::nan; continue; }
    mat invs;
    if (!inv_sympd_safe(invs, Xs.t() * Xs)) { DF(j) = datum::nan; continue; }
    vec ys = yj.elem(keep);
    vec bj = invs * (Xs.t() * ys);
    vec r = ys - Xs * bj;
    double dfj = (double)m - (double)K;
    double s2j = dot(r, r) / dfj;
    vec sej = sqrt(s2j * invs.diag());
    B.col(j) = bj;
    SE.col(j) = sej;
    T.col(j) = bj / sej;
    DF(j) = dfj;
  }

  // Identify valid columns (finite t-values)
  uvec ok = conv_to<uvec>::from(find_finite(T.row(0).t()));

  SEXP df_out;
  if (incomplete_idx.empty()) {
    df_out = Rcpp::wrap(df);
  } else {
    df_out = Rcpp::NumericVector(DF.begin(), DF.end());
  }

  return List::create(
    Named("beta") = B,
    Named("se") = SE,
    Named("t") = T,
    Named("df") = df_out,
    Named("n_obs") = Rcpp::NumericVector(NOBS.begin(), NOBS.end()),
    Named("ok") = ok
  );
}

// Deprecated R entry point: welch_t_cpp() in R/fmri_ttest_helpers.R.
// [[Rcpp::export(.welch_t_cpp_impl)]]
List welch_t_cpp(const arma::mat& Y, const IntegerVector& g_in) {
  const uword S = Y.n_rows, P = Y.n_cols;
  
  if ((uword)g_in.size() != S) {
    stop("welch_t_cpp: group length must match nrow(Y).");
  }
  
  // Determine the coding for the vector as a whole; 1 has opposite
  // meanings in the two supported encodings.
  const int first = std::find(g_in.begin(), g_in.end(), 0) == g_in.end() ? 1 : 0;
  // Separate indices for each group
  std::vector<uword> ia, ib;
  ia.reserve(S); 
  ib.reserve(S);
  
  for (uword i = 0; i < S; ++i) {
    if (g_in[i] != first && g_in[i] != first + 1) {
      stop("welch_t_cpp: group indicators must be 0/1 or 1/2.");
    }
    if (g_in[i] == first) {
      ia.push_back(i);
    } else {
      ib.push_back(i);
    }
  }
  
  const uword nA = ia.size(), nB = ib.size();
  
  if (nA < 2 || nB < 2) {
    stop("welch_t_cpp: need at least 2 subjects per group.");
  }
  
  // Compute means
  rowvec muA(P, fill::zeros), muB(P, fill::zeros);
  
  for (uword j = 0; j < P; ++j) {
    double sA = 0, sB = 0;
    for (uword a = 0; a < nA; ++a) sA += Y(ia[a], j);
    for (uword b = 0; b < nB; ++b) sB += Y(ib[b], j);
    muA(j) = sA / (double)nA;
    muB(j) = sB / (double)nB;
  }
  
  // Compute variances
  rowvec vA(P, fill::zeros), vB(P, fill::zeros);
  
  for (uword j = 0; j < P; ++j) {
    double sA = 0, sB = 0;
    for (uword a = 0; a < nA; ++a) {
      double d = Y(ia[a], j) - muA(j);
      sA += d * d;
    }
    for (uword b = 0; b < nB; ++b) {
      double d = Y(ib[b], j) - muB(j);
      sB += d * d;
    }
    vA(j) = sA / (double)(nA - 1);
    vB(j) = sB / (double)(nB - 1);
  }
  
  // Standard error and t-statistic
  rowvec se2 = vA / (double)nA + vB / (double)nB;  // 1 x P
  rowvec t = (muA - muB) / sqrt(se2 + 1e-300);
  
  // Welch-Satterthwaite degrees of freedom
  rowvec num = square(se2);
  rowvec den = (square(vA) / ((double)nA * (double)nA * (double)(nA - 1))) +
               (square(vB) / ((double)nB * (double)nB * (double)(nB - 1)));
  rowvec df = num / (den + 1e-300);
  
  return List::create(
    Named("muA") = muA,
    Named("muB") = muB,
    Named("t") = t,
    Named("df") = df,
    Named("nA") = (int)nA,
    Named("nB") = (int)nB
  );
}

//' OLS with ONE voxelwise covariate
//' 
//' @param Y S x P matrix of outcomes
//' @param X S x K design matrix
//' @param C S x P matrix of voxelwise covariates
//' @return List with beta ((K+1) x P), se, t, df
//' @export
// [[Rcpp::export]]
List ols_t_vcov_cpp(const arma::mat& Y, const arma::mat& X, const arma::mat& C) {
  const uword S = Y.n_rows, P = Y.n_cols, K = X.n_cols;
  
  if (X.n_rows != S || C.n_rows != S || C.n_cols != P) {
    stop("ols_t_vcov_cpp: dimension mismatch.");
  }
  
  if (S <= (K + 1)) {
    stop("ols_t_vcov_cpp: not enough rows (subjects) for K+1 parameters.");
  }
  
  // Precompute X'X and its inverse
  mat Xt = X.t();
  mat XtX = Xt * X;
  mat Ainv;
  
  if (!inv_sympd_safe(Ainv, XtX)) {
    stop("ols_t_vcov_cpp: X'X not invertible.");
  }
  
  double df = (double)S - (double)(K + 1);
  mat B(K + 1, P, fill::value(datum::nan));
  mat SE(K + 1, P, fill::value(datum::nan));
  mat T(K + 1, P, fill::value(datum::nan));
  
  // Partial out X once per column. Only the inverse diagonal is needed
  // for standard errors. Avoid forming a (K+1)-square inverse per feature
  // and subtracting two nearly equal sums of squares for the last pivot.
  const mat projector = Ainv * Xt;
  const vec base_diag = Ainv.diag();
  for (uword j = 0; j < P; ++j) {
    const vec c = C.col(j);
    const vec y = Y.col(j);
    if (!y.is_finite() || !c.is_finite()) continue;
    const vec a = projector * c;
    const vec cr = c - X * a;
    const double ss = dot(cr, cr);
    if (ss <= datum::eps * dot(c, c)) continue;
    const vec b = projector * y;
    const vec yr = y - X * b;
    const double slope = dot(cr, yr) / ss;
    const vec r = yr - cr * slope;
    const double s2 = dot(r, r) / df;
    B.col(j).head(K) = b - a * slope;
    B(K, j) = slope;
    SE.col(j).head(K) = sqrt(s2 * (base_diag + square(a) / ss));
    SE(K, j) = std::sqrt(s2 / ss);
    T.col(j) = B.col(j) / SE.col(j);
  }

  return List::create(
    Named("beta") = B,
    Named("se") = SE,
    Named("t") = T,
    Named("df") = df
  );
}