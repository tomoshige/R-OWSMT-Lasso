// file: owsm_core_rcpp.cpp
// Rcpp-only implementation of the Gram/XTY-based OWSMT FISTA kernel.
// No RcppArmadillo and no OpenMP are used.
//
// Compile in R with:
//   Rcpp::sourceCpp("owsmt_core_rcpp.cpp")
//
// The R wrapper should compute
//   Gram = crossprod(W) / n
//   XTY  = crossprod(W, Ymat) / n
//   step = 0.99 / max(eigen(Gram, symmetric = TRUE, only.values = TRUE)$values)
// and pass these quantities to fit_owsmt_gram_cpp().

#include <Rcpp.h>
#include <cmath>
#include <algorithm>
#include <limits>

using namespace Rcpp;

namespace {

// inline double sqr(const double x) {
//   return x * x;
// }

inline double soft_one(const double z, const double t) {
  if (z > t) return z - t;
  if (z < -t) return z + t;
  return 0.0;
}

inline double mat_get(const NumericMatrix& A, const int i, const int j) {
  return A[i + A.nrow() * j];
}

inline void mat_set(NumericMatrix& A, const int i, const int j, const double v) {
  A[i + A.nrow() * j] = v;
}

// inline double vec_mat_get(const std::vector<double>& A, const int nrow, const int i, const int j) {
//   return A[i + nrow * j];
// }

// inline void vec_mat_set(std::vector<double>& A, const int nrow, const int i, const int j, const double v) {
//   A[i + nrow * j] = v;
// }

std::vector<double> prox_weighted_l2_vec(
    const std::vector<double>& z,
    const std::vector<double>& omega,
    const double tau,
    const double zero_tol
) {
  const int M = static_cast<int>(z.size());
  std::vector<double> out(M, 0.0);

  if (tau <= 0.0) return z;

  double dual2 = 0.0;
  for (int m = 0; m < M; ++m) {
    const double v = z[m] / omega[m];
    dual2 += v * v;
  }

  if (std::sqrt(dual2) <= tau * (1.0 + zero_tol)) {
    return out;
  }

  std::vector<double> w2(M);
  for (int m = 0; m < M; ++m) w2[m] = omega[m] * omega[m];

  auto f = [&](const double rho) {
    double s = 0.0;
    for (int m = 0; m < M; ++m) {
      const double den = rho + w2[m];
      s += w2[m] * z[m] * z[m] / (den * den);
    }
    return std::sqrt(s) - tau;
  };

  double lo = 0.0;
  double hi = 1.0;
  double f_hi = f(hi);

  int expand = 0;
  while (std::isfinite(f_hi) && f_hi > 0.0 && expand < 200) {
    hi *= 2.0;
    f_hi = f(hi);
    ++expand;
  }

  // If the bracket fails due to extreme numerical scaling, the prox is
  // practically equal to z in the rho parameterization.
  if (!std::isfinite(f_hi) || f_hi > 0.0) {
    for (int m = 0; m < M; ++m) out[m] = z[m];
    return out;
  }

  for (int it = 0; it < 80; ++it) {
    const double mid = 0.5 * (lo + hi);
    if (f(mid) > 0.0) lo = mid;
    else hi = mid;
  }

  const double rho = 0.5 * (lo + hi);
  for (int m = 0; m < M; ++m) {
    out[m] = z[m] * rho / (rho + w2[m]);
  }

  return out;
}

std::vector<double> prox_weighted_sparse_group_vec(
    const std::vector<double>& z,
    const std::vector<double>& omega,
    const double tau,
    const double eta,
    const double zero_tol
) {
  const int M = static_cast<int>(z.size());
  if (tau <= 0.0) return z;

  std::vector<double> z_soft(M, 0.0);
  bool all_zero = true;

  const double elem_tau = tau * eta;
  for (int m = 0; m < M; ++m) {
    z_soft[m] = soft_one(z[m], elem_tau * omega[m]);
    if (std::fabs(z_soft[m]) > std::numeric_limits<double>::epsilon()) {
      all_zero = false;
    }
  }

  if (all_zero) return std::vector<double>(M, 0.0);

  return prox_weighted_l2_vec(z_soft, omega, tau * (1.0 - eta), zero_tol);
}

double lambda_max_row_vec(
    const std::vector<double>& g,
    const std::vector<double>& omega,
    const double eta
) {
  const int M = static_cast<int>(g.size());
  double group2 = 0.0;
  double max_abs = 0.0;

  for (int m = 0; m < M; ++m) {
    const double v = std::fabs(g[m]) / omega[m];
    group2 += v * v;
    if (v > max_abs) max_abs = v;
  }

  const double group = std::sqrt(group2);
  if (group <= std::numeric_limits<double>::epsilon()) return 0.0;

  if (eta <= std::numeric_limits<double>::epsilon()) {
    return group;
  }

  if ((1.0 - eta) <= std::numeric_limits<double>::epsilon()) {
    return max_abs;
  }

  auto h = [&](const double lambda) {
    double s = 0.0;
    for (int m = 0; m < M; ++m) {
      const double z = std::fabs(g[m]) - lambda * eta * omega[m];
      if (z > 0.0) {
        const double v = z / omega[m];
        s += v * v;
      }
    }
    return std::sqrt(s) - lambda * (1.0 - eta);
  };

  double lo = 0.0;
  double hi = std::max(group / (1.0 - eta), max_abs / eta);
  if (!std::isfinite(hi) || hi <= 0.0) hi = 1e-12;

  int expand = 0;
  while (h(hi) > 0.0 && expand < 200) {
    hi *= 2.0;
    ++expand;
  }

  for (int it = 0; it < 80; ++it) {
    const double mid = 0.5 * (lo + hi);
    if (h(mid) > 0.0) lo = mid;
    else hi = mid;
  }

  return 0.5 * (lo + hi);
}

void validate_common_inputs(
    const NumericMatrix& Gram,
    const NumericMatrix& XTY,
    const NumericVector& omega,
    const double eta
) {
  if (Gram.nrow() != Gram.ncol()) {
    stop("Gram must be square.");
  }
  if (XTY.nrow() != Gram.nrow()) {
    stop("nrow(XTY) must equal nrow(Gram).");
  }
  if (omega.size() != XTY.ncol()) {
    stop("length(omega) must equal ncol(XTY).");
  }
  if (eta < 0.0 || eta > 1.0 || !std::isfinite(eta)) {
    stop("eta must be finite and contained in [0, 1].");
  }
  for (int m = 0; m < omega.size(); ++m) {
    if (!std::isfinite(omega[m]) || omega[m] <= 0.0) {
      stop("All entries of omega must be finite and positive.");
    }
  }
}

} // namespace


// [[Rcpp::export]]
Rcpp::List fit_owsmt_gram_cpp(
    const NumericMatrix& Gram,
    const NumericMatrix& XTY,
    const NumericVector& omega,
    const double lambda,
    const double eta = 0.5,
    const IntegerVector& penalty_rows = IntegerVector::create(),
    Nullable<NumericMatrix> B_init = R_NilValue,
    const double step = NA_REAL,
    const int max_iter = 1000,
    const double tol = 1e-6,
    const double zero_tol = 1e-10,
    const bool verbose = false
) {
  validate_common_inputs(Gram, XTY, omega, eta);

  if (!std::isfinite(lambda) || lambda < 0.0) stop("lambda must be finite and nonnegative.");
  if (!std::isfinite(step) || step <= 0.0) stop("step must be finite and positive.");
  if (max_iter <= 0) stop("max_iter must be positive.");
  if (!std::isfinite(tol) || tol <= 0.0) stop("tol must be finite and positive.");

  const int d = Gram.nrow();
  const int M = XTY.ncol();
  const int len = d * M;

  std::vector<double> om(M);
  for (int m = 0; m < M; ++m) om[m] = omega[m];

  std::vector<int> rows;
  rows.reserve(penalty_rows.size());
  for (int rr = 0; rr < penalty_rows.size(); ++rr) {
    const int j = penalty_rows[rr] - 1; // R 1-based to C++ 0-based
    if (j < 0 || j >= d) stop("penalty_rows contains an out-of-range index.");
    rows.push_back(j);
  }

  std::vector<double> B_old(len, 0.0);

  if (B_init.isNotNull()) {
    NumericMatrix B0(B_init);
    if (B0.nrow() != d || B0.ncol() != M) {
      stop("B_init has incompatible dimensions.");
    }
    for (int m = 0; m < M; ++m) {
      for (int i = 0; i < d; ++i) {
        B_old[i + d * m] = B0[i + B0.nrow() * m];
      }
    }
  } else {
    // For an intercept column W[,1] = 1, XTY[1, ] equals colMeans(Ymat).
    for (int m = 0; m < M; ++m) {
      B_old[0 + d * m] = mat_get(XTY, 0, m);
    }
  }

  std::vector<double> Y_acc = B_old;
  std::vector<double> Grad(len, 0.0);
  std::vector<double> Z(len, 0.0);
  std::vector<double> B_new(len, 0.0);
  std::vector<double> Y_next(len, 0.0);

  double t_old = 1.0;
  int iter = 0;

  for (iter = 1; iter <= max_iter; ++iter) {
    if (iter % 50 == 0) Rcpp::checkUserInterrupt();

    // Grad = Gram %*% Y_acc - XTY.
    for (int m = 0; m < M; ++m) {
      for (int i = 0; i < d; ++i) {
        double s = -mat_get(XTY, i, m);
        for (int k = 0; k < d; ++k) {
          s += mat_get(Gram, i, k) * Y_acc[k + d * m];
        }
        Grad[i + d * m] = s;
      }
    }

    for (int idx = 0; idx < len; ++idx) {
      Z[idx] = Y_acc[idx] - step * Grad[idx];
      B_new[idx] = Z[idx];
    }

    if (lambda > 0.0 && !rows.empty()) {
      const double tau = step * lambda;
      std::vector<double> zrow(M);

      for (std::size_t rr = 0; rr < rows.size(); ++rr) {
        const int j = rows[rr];
        for (int m = 0; m < M; ++m) {
          zrow[m] = Z[j + d * m];
        }

        std::vector<double> brow = prox_weighted_sparse_group_vec(
          zrow, om, tau, eta, zero_tol
        );

        for (int m = 0; m < M; ++m) {
          B_new[j + d * m] = brow[m];
        }
      }
    }

    const double t_new = 0.5 * (1.0 + std::sqrt(1.0 + 4.0 * t_old * t_old));
    const double accel = (t_old - 1.0) / t_new;

    double diff2 = 0.0;
    double old2 = 0.0;

    for (int idx = 0; idx < len; ++idx) {
      const double diff = B_new[idx] - B_old[idx];
      diff2 += diff * diff;
      old2 += B_old[idx] * B_old[idx];
      Y_next[idx] = B_new[idx] + accel * diff;
    }

    const double rel = std::sqrt(diff2) / std::max(1.0, std::sqrt(old2));

    if (verbose && iter % 50 == 0) {
      Rcout << "iter=" << iter << " rel=" << rel << "\n";
    }

    B_old.swap(B_new);
    Y_acc.swap(Y_next);
    t_old = t_new;

    if (rel < tol) break;
  }

  NumericMatrix Bout(d, M);
  for (int m = 0; m < M; ++m) {
    for (int i = 0; i < d; ++i) {
      mat_set(Bout, i, m, B_old[i + d * m]);
    }
  }

  return List::create(
    Named("B") = Bout,
    Named("lambda") = lambda,
    Named("eta") = eta,
    Named("n_iter") = iter,
    Named("step") = step
  );
}


// [[Rcpp::export]]
double lambda_max_owsmt_gram_cpp(
    const NumericMatrix& Gram,
    const NumericMatrix& XTY,
    const NumericVector& omega,
    const double eta = 0.5,
    const IntegerVector& penalty_rows = IntegerVector::create()
) {
  validate_common_inputs(Gram, XTY, omega, eta);

  const int d = Gram.nrow();
  const int M = XTY.ncol();

  std::vector<double> om(M);
  for (int m = 0; m < M; ++m) om[m] = omega[m];

  std::vector<int> rows;
  rows.reserve(penalty_rows.size());
  for (int rr = 0; rr < penalty_rows.size(); ++rr) {
    const int j = penalty_rows[rr] - 1; // R 1-based to C++ 0-based
    if (j < 0 || j >= d) stop("penalty_rows contains an out-of-range index.");
    rows.push_back(j);
  }

  if (rows.empty()) return 0.0;

  // B0 has only the intercept row nonzero: B0[1, ] = XTY[1, ].
  // Hence G = Gram %*% B0 - XTY has entries
  // G[j, m] = Gram[j, 1] * XTY[1, m] - XTY[j, m]
  // in R's 1-based notation.
  double out = 0.0;
  std::vector<double> grow(M);

  for (std::size_t rr = 0; rr < rows.size(); ++rr) {
    const int j = rows[rr];
    for (int m = 0; m < M; ++m) {
      grow[m] = mat_get(Gram, j, 0) * mat_get(XTY, 0, m) - mat_get(XTY, j, m);
    }
    const double val = lambda_max_row_vec(grow, om, eta);
    if (val > out) out = val;
  }

  return out;
}
