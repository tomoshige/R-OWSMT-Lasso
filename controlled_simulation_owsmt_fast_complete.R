###############################################################################
# Controlled simulation for direct residualized estimation of heterogeneous
# factorial effects in 2^K factorial experiments.
#
# Main estimators:
#   1. Proposed: residualized order-weighted sparse multi-task Lasso (OWSMT)
#   2. Ablation: no residualization
#   3. Ablation: group-only OWMT, corresponding to eta = 0
#   4. Ablation: no order-weighting
#   5. Ablation: elementwise order-weighted Lasso, corresponding to eta = 1
#   6. Separate Lasso for each factorial contrast (requires glmnet)
#   7. Estimate mu_a(x) separately and then take Walsh-Hadamard contrasts
#      (requires glmnet)
#
# The OWSMT solver is implemented from scratch by proximal gradient/FISTA.
# The row-wise proximal map first applies weighted soft-thresholding and then
# applies the weighted row-group proximal map.
###############################################################################

############################
# 1. Basic utilities
############################

enumerate_subsets <- function(K, max_order = K) {
  out <- list()
  idx <- 1L
  for (r in seq_len(max_order)) {
    cmb <- utils::combn(seq_len(K), r, simplify = FALSE)
    for (s in cmb) {
      out[[idx]] <- as.integer(s)
      idx <- idx + 1L
    }
  }
  out
}

subset_labels <- function(S_list) {
  vapply(S_list, function(s) paste0("{", paste(s, collapse = ","), "}"), character(1))
}

subset_orders <- function(S_list) {
  vapply(S_list, length, integer(1))
}

make_treatment_table <- function(K) {
  grids <- rep(list(c(-1L, 1L)), K)
  A <- as.matrix(do.call(expand.grid, grids))
  colnames(A) <- paste0("A", seq_len(K))
  A
}

make_phi_matrix <- function(A_table, S_list) {
  q <- nrow(A_table)
  M <- length(S_list)
  Phi <- matrix(NA_real_, nrow = q, ncol = M)
  for (ell in seq_len(M)) {
    s <- S_list[[ell]]
    if (length(s) == 1L) {
      Phi[, ell] <- A_table[, s]
    } else {
      Phi[, ell] <- apply(A_table[, s, drop = FALSE], 1L, prod)
    }
  }
  colnames(Phi) <- subset_labels(S_list)
  Phi
}

make_assignment_probs <- function(A_table, design = c("balanced", "unbalanced_exp"), gamma = 0.25) {
  design <- match.arg(design)
  q <- nrow(A_table)
  if (design == "balanced") {
    p <- rep(1 / q, q)
  } else {
    score <- gamma * rowSums(A_table)
    p <- exp(score - max(score))
    p <- p / sum(p)
  }
  p
}

sample_treatment_index <- function(n, p_vec) {
  sample.int(length(p_vec), size = n, replace = TRUE, prob = p_vec)
}

make_toeplitz_sigma <- function(p, rho) {
  idx <- seq_len(p)
  rho ^ abs(outer(idx, idx, "-"))
}

rmvnorm_chol <- function(n, Sigma) {
  p <- ncol(Sigma)
  Z <- matrix(stats::rnorm(n * p), nrow = n, ncol = p)
  C <- chol(Sigma)
  Z %*% C
}

standardize_train_test <- function(X_train, X_test = NULL) {
  mu <- colMeans(X_train)
  sdv <- apply(X_train, 2L, stats::sd)
  sdv[sdv == 0] <- 1
  Xs <- sweep(sweep(X_train, 2L, mu, "-"), 2L, sdv, "/")
  if (is.null(X_test)) {
    Xt <- NULL
  } else {
    Xt <- sweep(sweep(X_test, 2L, mu, "-"), 2L, sdv, "/")
  }
  list(X_train = Xs, X_test = Xt, center = mu, scale = sdv)
}

safe_divide <- function(num, den) {
  if (length(den) == 0L || is.na(den) || den == 0) return(NA_real_)
  num / den
}

############################
# 2. DGP
############################

find_subset_index <- function(S_list, target) {
  target <- sort(as.integer(target))
  for (ell in seq_along(S_list)) {
    if (identical(sort(S_list[[ell]]), target)) return(ell)
  }
  NA_integer_
}

make_feature_heredity_maximal_sets <- function(K) {
  # The recommended setting is K = 5.  For K < 5 we truncate the labels so that
  # the function remains usable for small smoke tests, but the main heredity
  # simulation in the paper should use K >= 5.
  base_sets <- list(
    c(1, 2, 3),
    c(1, 2, 4),
    c(1, 3, 5),
    c(2, 3, 4),
    c(2, 4, 5),
    c(1, 5),
    c(3, 4),
    c(5)
  )
  out <- lapply(base_sets, function(s) sort(unique(s[s <= K])))
  out <- out[vapply(out, length, integer(1)) > 0L]
  # Remove duplicate truncated sets while preserving order.
  keys <- vapply(out, paste, collapse = ",", FUN.VALUE = character(1))
  out[!duplicated(keys)]
}

coef_sign <- function(j, S) {
  # Deterministic alternating signs.  We avoid random signs so that the same
  # scenario has the same population target in every replicate.
  if (((7L * j + 11L * sum(S) + 13L * length(S)) %% 2L) == 0L) 1 else -1
}

make_true_B <- function(K, p, S_list, scenario = c(
  "main_only",
  "low_order_shared",
  "strong_baseline",
  "unbalanced",
  "feature_strong_heredity",
  "feature_weak_heredity",
  "approximate_heredity",
  "anti_hierarchical"
)) {
  scenario <- match.arg(scenario)
  M <- length(S_list)
  B <- matrix(0, nrow = p + 1L, ncol = M)
  colnames(B) <- subset_labels(S_list)
  rownames(B) <- c("intercept", paste0("X", seq_len(p)))

  put <- function(S, entries, intercept = 0) {
    ell <- find_subset_index(S_list, S)
    if (is.na(ell)) return(invisible(NULL))
    B[1L, ell] <<- intercept
    for (e in entries) {
      j <- e[1L]
      val <- e[2L]
      if (j <= p) B[j + 1L, ell] <<- val
    }
    invisible(NULL)
  }

  if (scenario == "main_only") {
    # Only first-order heterogeneous main effects.
    for (k in seq_len(K)) {
      j <- min(k, p)
      put(k, list(c(j, 0.8)))
    }
  }

  if (scenario %in% c("low_order_shared", "strong_baseline", "unbalanced")) {
    # Sparse low-order interactions sharing a small set of covariates.
    put(c(1),     list(c(1, 0.8), c(2, 0.5)))
    if (K >= 2L) put(c(2),     list(c(1, 0.7), c(3, 0.4)))
    if (K >= 2L) put(c(1, 2),  list(c(1, 0.5), c(2, 0.3)))
    if (K >= 3L) put(c(2, 3),  list(c(1, 0.4), c(3, 0.3)))
  }

  if (scenario %in% c("feature_strong_heredity", "approximate_heredity")) {
    # Feature-wise strong heredity DGP.
    # If a feature modifies a high-order factorial effect, the same feature also
    # modifies all lower-order ancestors of that effect.
    #
    # Recommended K = 5.  The maximal sets below generate the following active
    # task pattern when K = 5:
    #   order 1: 5 active tasks,
    #   order 2: 10 active tasks,
    #   order 3: 5 active tasks,
    #   order >=4: 0 active tasks.
    # Thus the target is row-sparse, moderately task-dense at low orders, and
    # exactly sparse at high orders.
    maximal_sets <- make_feature_heredity_maximal_sets(K)
    gamma_by_order <- c(0.70, 0.45, 0.30)
    n_active_features <- min(p, length(maximal_sets))

    for (j in seq_len(n_active_features)) {
      Smax <- maximal_sets[[j]]
      for (ell in seq_along(S_list)) {
        S <- S_list[[ell]]
        r <- length(S)
        if (r <= length(gamma_by_order) && all(S %in% Smax)) {
          # Slight feature-specific scaling prevents ties while keeping the
          # order-specific signal strength interpretable.
          scale_j <- 1 + 0.04 * ((j - 1L) %% 3L)
          B[j + 1L, ell] <- gamma_by_order[r] * scale_j * coef_sign(j, S)
        }
      }
    }

    if (scenario == "approximate_heredity") {
      # Add a small number of anti-hierarchical violations with weaker signals.
      # This allows a robustness check: the proposed method should remain useful
      # when heredity is mostly, but not exactly, correct.
      violation_features <- if (n_active_features < p) {
        seq.int(n_active_features + 1L, min(p, n_active_features + 2L))
      } else {
        integer(0L)
      }
      violation_sets <- list(c(1, 2, 5), c(3, 4, 5))
      eta <- 0.15
      for (h in seq_along(violation_features)) {
        j <- violation_features[h]
        S <- sort(unique(violation_sets[[h]][violation_sets[[h]] <= K]))
        if (length(S) >= 3L) {
          ell <- find_subset_index(S_list, S)
          if (!is.na(ell)) B[j + 1L, ell] <- eta * coef_sign(j, S)
        }
      }
    }
  }

  if (scenario == "feature_weak_heredity") {
    # Feature-wise weak heredity DGP.  A high-order effect can use a feature only
    # if at least one of its immediate lower-order parents also uses that feature.
    # We implement this as a chain within each maximal set, which is less dense
    # than the strong-heredity design.
    maximal_sets <- make_feature_heredity_maximal_sets(K)
    gamma_by_order <- c(0.70, 0.45, 0.30)
    n_active_features <- min(p, length(maximal_sets))
    for (j in seq_len(n_active_features)) {
      Smax <- maximal_sets[[j]]
      if (length(Smax) == 1L) {
        chain <- list(Smax)
      } else if (length(Smax) == 2L) {
        chain <- list(Smax[1L], Smax)
      } else {
        chain <- list(Smax[1L], Smax[1L:2L], Smax[1L:3L])
      }
      for (S in chain) {
        r <- length(S)
        ell <- find_subset_index(S_list, S)
        if (!is.na(ell) && r <= length(gamma_by_order)) {
          scale_j <- 1 + 0.04 * ((j - 1L) %% 3L)
          B[j + 1L, ell] <- gamma_by_order[r] * scale_j * coef_sign(j, S)
        }
      }
    }
  }

  if (scenario == "anti_hierarchical") {
    # A deliberately difficult case for order-weighting: a true third-order
    # interaction exists without its lower-order ancestors.
    if (K >= 3L) {
      put(c(1, 2, 3), list(c(1, 0.7), c(2, 0.4)))
    } else {
      put(c(1, 2), list(c(1, 0.7), c(2, 0.4)))
    }
  }

  B
}



describe_true_structure <- function(K = 5, p = 100, scenario = "feature_strong_heredity", task_threshold = 0.05) {
  # Utility for checking the population support pattern before running a full
  # simulation.  For the recommended feature_strong_heredity scenario with K = 5,
  # this should report 5 active main effects, 10 active two-way interactions,
  # 5 active three-way interactions, and no active higher-order interactions.
  S_list <- enumerate_subsets(K)
  orders <- subset_orders(S_list)
  B_true <- make_true_B(K, p, S_list, scenario = scenario)
  Bt <- B_true[-1L, , drop = FALSE]
  row_active <- sqrt(rowSums(Bt^2)) > task_threshold
  task_active <- sqrt(colSums(Bt^2)) > task_threshold
  by_order <- data.frame(
    order = sort(unique(orders)),
    n_tasks = as.integer(tapply(task_active, orders, length)),
    n_active_tasks = as.integer(tapply(task_active, orders, sum)),
    stringsAsFactors = FALSE
  )
  list(
    n_active_rows = sum(row_active),
    active_rows = which(row_active),
    by_order = by_order,
    B_true = B_true,
    subsets = S_list
  )
}

baseline_mu0 <- function(X, baseline_strength = 1) {
  p <- ncol(X)
  x1 <- X[, 1L]
  x2 <- if (p >= 2L) X[, 2L] else 0
  x3 <- if (p >= 3L) X[, 3L] else 0
  baseline_strength * (2 * x1 + x2 + x3)
}

compute_tau_matrix <- function(X, B_true) {
  W_raw <- cbind(1, X)
  W_raw %*% B_true
}

compute_mu_matrix <- function(X, B_true, Phi, baseline_strength = 1) {
  # Returns an n x 2^K matrix whose a-th column is mu_a(X_i).
  tau <- compute_tau_matrix(X, B_true)
  mu0 <- baseline_mu0(X, baseline_strength = baseline_strength)
  sweep(0.5 * tau %*% t(Phi), 1L, mu0, "+")
}

g_opt_oracle <- function(X, B_true, Phi, p_vec, baseline_strength = 1) {
  mu_mat <- compute_mu_matrix(X, B_true, Phi, baseline_strength)
  w <- 1 / p_vec
  as.numeric(mu_mat %*% w / sum(w))
}

generate_factorial_data <- function(
  n,
  K,
  p,
  S_list,
  A_table,
  Phi,
  p_vec,
  B_true,
  rho = 0.3,
  sigma = 1,
  baseline_strength = 1
) {
  Sigma <- make_toeplitz_sigma(p, rho)
  X <- rmvnorm_chol(n, Sigma)
  A_idx <- sample_treatment_index(n, p_vec)

  tau <- compute_tau_matrix(X, B_true)
  mu0 <- baseline_mu0(X, baseline_strength = baseline_strength)
  Phi_A <- Phi[A_idx, , drop = FALSE]
  mu_obs <- mu0 + 0.5 * rowSums(Phi_A * tau)
  Y <- mu_obs + stats::rnorm(n, mean = 0, sd = sigma)

  list(X = X, A_idx = A_idx, Y = Y, tau = tau, mu_obs = mu_obs)
}

make_modified_outcomes <- function(Y, A_idx, Phi, p_vec, g_hat = NULL, K) {
  if (is.null(g_hat)) g_hat <- rep(0, length(Y))
  n <- length(Y)
  M <- ncol(Phi)
  Phi_A <- Phi[A_idx, , drop = FALSE]
  scale <- 2 ^ (-(K - 1L))
  denom <- p_vec[A_idx]
  Psi <- scale * ((Y - g_hat) / denom) * Phi_A
  dim(Psi) <- c(n, M)
  colnames(Psi) <- colnames(Phi)
  Psi
}

############################
# 3. Cross-fitted baseline regression
############################

fit_ridge_predict <- function(X_train, y_train, X_pred, lambda = 1) {
  st <- standardize_train_test(X_train, X_pred)
  Ztr <- cbind(1, st$X_train)
  Zpr <- cbind(1, st$X_test)
  p1 <- ncol(Ztr)
  Pen <- diag(c(0, rep(lambda, p1 - 1L)), nrow = p1)
  beta <- tryCatch(
    solve(crossprod(Ztr) + Pen, crossprod(Ztr, y_train)),
    error = function(e) qr.solve(crossprod(Ztr) + Pen, crossprod(Ztr, y_train))
  )
  as.numeric(Zpr %*% beta)
}

crossfit_baseline_ridge <- function(X, Y, nfolds = 5, lambda = 1, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  n <- nrow(X)
  fold_id <- sample(rep(seq_len(nfolds), length.out = n))
  g_hat <- rep(NA_real_, n)
  for (f in seq_len(nfolds)) {
    idx_va <- which(fold_id == f)
    idx_tr <- setdiff(seq_len(n), idx_va)
    g_hat[idx_va] <- fit_ridge_predict(X[idx_tr, , drop = FALSE], Y[idx_tr], X[idx_va, , drop = FALSE], lambda)
  }
  g_hat
}

############################
# 4. Order-weighted sparse multi-task Lasso solver
############################

soft_threshold_weighted <- function(z, tau, omega) {
  # Weighted elementwise soft-thresholding:
  #   prox_{tau * sum_l omega_l |b_l|}(z).
  sign(z) * pmax(abs(z) - tau * omega, 0)
}

prox_weighted_l2 <- function(z, tau, omega, zero_tol = 1e-10) {
  # Computes prox_{tau * ||diag(omega) b||_2}(z).
  #
  # The zero condition is given by the dual norm
  #   ||diag(omega)^(-1) z||_2 <= tau.
  #
  # We solve the nonzero case in the rho = 1 / eta parameterization:
  #   sqrt(sum_l omega_l^2 z_l^2 / (rho + omega_l^2)^2) = tau,
  # and return b_l = z_l * rho / (rho + omega_l^2).
  # This parameterization is stable even when the prox is close to zero.
  if (tau <= 0) return(z)
  if (length(z) != length(omega)) stop("length(z) must equal length(omega).")
  if (any(!is.finite(z)) || any(!is.finite(omega)) || !is.finite(tau)) {
    stop("z, omega, and tau must be finite.")
  }
  if (any(omega <= 0)) stop("All entries of omega must be positive.")
  if (all(abs(z) <= .Machine$double.eps)) return(rep(0, length(z)))

  dual_norm <- sqrt(sum((z / omega)^2))
  if (dual_norm <= tau * (1 + zero_tol)) return(rep(0, length(z)))

  w2 <- omega^2
  f <- function(rho) {
    sqrt(sum(w2 * z^2 / (rho + w2)^2)) - tau
  }

  upper <- 1
  f_upper <- f(upper)
  n_expand <- 0L
  while (is.finite(f_upper) && f_upper > 0 && n_expand < 200L) {
    upper <- upper * 2
    f_upper <- f(upper)
    n_expand <- n_expand + 1L
  }

  if (!is.finite(f_upper) || f_upper > 0) {
    # Extremely small tau: the prox is practically equal to z.
    rho <- upper
  } else {
    rho <- stats::uniroot(f, lower = 0, upper = upper, tol = 1e-10)$root
  }

  z * rho / (rho + w2)
}

prox_weighted_sparse_group <- function(z, tau, omega, eta, zero_tol = 1e-10) {
  # Computes the row-wise proximal map for
  #   tau * [(1 - eta) ||diag(omega) b||_2
  #          + eta * sum_l omega_l |b_l|].
  #
  # This is the weighted sparse-group proximal map.  The elementwise component
  # first performs weighted soft-thresholding.  The group component then shrinks
  # the soft-thresholded vector by the weighted row norm.
  if (eta < 0 || eta > 1) stop("eta must be in [0, 1].")
  if (tau <= 0) return(z)
  if (length(z) != length(omega)) stop("length(z) must equal length(omega).")

  z_soft <- soft_threshold_weighted(z, tau = tau * eta, omega = omega)
  if (all(abs(z_soft) <= .Machine$double.eps)) return(rep(0, length(z)))
  prox_weighted_l2(z_soft, tau = tau * (1 - eta), omega = omega, zero_tol = zero_tol)
}

objective_owsmt <- function(W, Ymat, B, lambda, omega, eta, penalty_rows) {
  R <- Ymat - W %*% B
  loss <- sum(R^2) / (2 * nrow(W))
  pen <- 0
  if (length(penalty_rows) > 0L) {
    for (j in penalty_rows) {
      group_part <- sqrt(sum((omega * B[j, ])^2))
      elem_part <- sum(omega * abs(B[j, ]))
      pen <- pen + (1 - eta) * group_part + eta * elem_part
    }
  }
  loss + lambda * pen
}

fit_owsmt_lasso <- function(
  W,
  Ymat,
  omega,
  lambda,
  eta = 0.5,
  penalty_rows = 2:ncol(W),
  B_init = NULL,
  max_iter = 1000,
  tol = 1e-6,
  verbose = FALSE
) {
  # Order-weighted sparse multi-task Lasso:
  #
  #   min_B  (2n)^(-1) ||Y - W B||_F^2
  #          + lambda * [(1 - eta) sum_j ||B_j diag(omega)||_2
  #                      + eta sum_{j,l} omega_l |B_jl|].
  #
  # eta = 0 gives the order-weighted multi-task group Lasso used in the earlier
  # version of the code.  eta = 1 gives the order-weighted elementwise Lasso.
  if (eta < 0 || eta > 1) stop("eta must be in [0, 1].")
  n <- nrow(W)
  d <- ncol(W)
  M <- ncol(Ymat)
  if (length(omega) != M) stop("length(omega) must equal ncol(Ymat).")

  if (is.null(B_init)) {
    B <- matrix(0, nrow = d, ncol = M)
    if (all(abs(W[, 1L] - 1) < 1e-12)) B[1L, ] <- colMeans(Ymat)
  } else {
    B <- B_init
  }

  Gram <- crossprod(W) / n
  L <- max(eigen(Gram, symmetric = TRUE, only.values = TRUE)$values)
  if (!is.finite(L) || L <= 0) stop("The design matrix has a non-positive Lipschitz constant.")
  step <- 0.99 / L

  B_old <- B
  Y_acc <- B
  t_old <- 1

  for (iter in seq_len(max_iter)) {
    Grad <- crossprod(W, W %*% Y_acc - Ymat) / n
    Z <- Y_acc - step * Grad

    B_new <- Z
    if (length(penalty_rows) > 0L && lambda > 0) {
      for (j in penalty_rows) {
        B_new[j, ] <- prox_weighted_sparse_group(
          Z[j, ], tau = step * lambda, omega = omega, eta = eta
        )
      }
    }

    t_new <- (1 + sqrt(1 + 4 * t_old^2)) / 2
    Y_next <- B_new + ((t_old - 1) / t_new) * (B_new - B_old)

    rel <- norm(B_new - B_old, "F") / max(1, norm(B_old, "F"))
    if (verbose && iter %% 50 == 0) {
      obj_new <- objective_owsmt(W, Ymat, B_new, lambda, omega, eta, penalty_rows)
      message("iter=", iter, " obj=", signif(obj_new, 5), " rel=", signif(rel, 3))
    }

    B_old <- B_new
    Y_acc <- Y_next
    t_old <- t_new

    if (rel < tol) break
  }

  list(B = B_old, lambda = lambda, eta = eta, n_iter = iter)
}

lambda_max_row_owsmt <- function(g, omega, eta) {
  # Minimal lambda such that the row-wise sparse-group prox maps g to zero.
  # For eta in (0,1), lambda solves
  #   || soft(g, lambda * eta * omega) / omega ||_2
  #     <= lambda * (1 - eta).
  if (eta < 0 || eta > 1) stop("eta must be in [0, 1].")
  if (all(abs(g) <= .Machine$double.eps)) return(0)

  if (eta <= .Machine$double.eps) {
    return(sqrt(sum((g / omega)^2)))
  }

  if ((1 - eta) <= .Machine$double.eps) {
    return(max(abs(g) / omega))
  }

  h <- function(lambda) {
    z_soft <- pmax(abs(g) - lambda * eta * omega, 0)
    sqrt(sum((z_soft / omega)^2)) - lambda * (1 - eta)
  }

  lower <- 0
  upper <- max(
    sqrt(sum((g / omega)^2)) / (1 - eta),
    max(abs(g) / (eta * omega)),
    1e-12
  )

  # h(0) is positive unless g is zero.  At the second upper bound, the soft
  # thresholded vector is zero, so h(upper) <= 0.
  if (h(upper) > 0) {
    n_expand <- 0L
    while (h(upper) > 0 && n_expand < 100L) {
      upper <- upper * 2
      n_expand <- n_expand + 1L
    }
  }

  if (h(upper) > 0) return(upper)
  stats::uniroot(h, lower = lower, upper = upper, tol = 1e-10)$root
}

lambda_max_owsmt <- function(W, Ymat, omega, eta = 0.5, penalty_rows = 2:ncol(W)) {
  n <- nrow(W)
  B0 <- matrix(0, nrow = ncol(W), ncol = ncol(Ymat))
  if (all(abs(W[, 1L] - 1) < 1e-12)) B0[1L, ] <- colMeans(Ymat)
  R <- Ymat - W %*% B0
  G <- crossprod(W, -R) / n
  if (length(penalty_rows) == 0L) return(0)
  vals <- apply(G[penalty_rows, , drop = FALSE], 1L, lambda_max_row_owsmt, omega = omega, eta = eta)
  max(vals)
}

fit_owsmt_cv <- function(
  W,
  Ymat,
  omega,
  eta_grid = 0.5,
  nfolds = 5,
  nlambda = 25,
  lambda_grid = NULL,
  lambda_min_ratio = 0.03,
  seed = NULL,
  max_iter = 1000,
  tol = 1e-6,
  verbose = FALSE
) {
  if (!is.null(seed)) set.seed(seed)
  if (any(eta_grid < 0 | eta_grid > 1)) stop("eta_grid must be contained in [0, 1].")
  n <- nrow(W)
  fold_id <- sample(rep(seq_len(nfolds), length.out = n))

  eta_grid <- sort(unique(as.numeric(eta_grid)))
  cv_records <- list()
  best_cv <- Inf
  best_eta <- NA_real_
  best_lambda <- NA_real_
  best_lambda_grid <- NULL
  best_mean_cv <- NULL
  best_cv_err <- NULL

  for (eidx in seq_along(eta_grid)) {
    eta <- eta_grid[eidx]

    if (is.null(lambda_grid)) {
      lmax <- lambda_max_owsmt(W, Ymat, omega, eta = eta, penalty_rows = 2:ncol(W))
      if (!is.finite(lmax) || lmax <= 0) lmax <- 1
      lambda_grid_eta <- exp(seq(log(lmax), log(lmax * lambda_min_ratio), length.out = nlambda))
    } else if (is.list(lambda_grid)) {
      lambda_grid_eta <- lambda_grid[[eidx]]
    } else {
      lambda_grid_eta <- lambda_grid
    }

    cv_err <- matrix(NA_real_, nrow = nfolds, ncol = length(lambda_grid_eta))

    for (f in seq_len(nfolds)) {
      idx_va <- which(fold_id == f)
      idx_tr <- setdiff(seq_len(n), idx_va)
      Wtr <- W[idx_tr, , drop = FALSE]
      Ytr <- Ymat[idx_tr, , drop = FALSE]
      Wva <- W[idx_va, , drop = FALSE]
      Yva <- Ymat[idx_va, , drop = FALSE]

      B_init <- NULL
      for (l in seq_along(lambda_grid_eta)) {
        fit <- fit_owsmt_lasso(
          Wtr, Ytr, omega = omega, lambda = lambda_grid_eta[l], eta = eta,
          penalty_rows = 2:ncol(W), B_init = B_init,
          max_iter = max_iter, tol = tol, verbose = FALSE
        )
        B_init <- fit$B
        pred <- Wva %*% fit$B
        cv_err[f, l] <- mean((Yva - pred)^2)
      }
    }

    mean_cv <- colMeans(cv_err)
    for (l in seq_along(lambda_grid_eta)) {
      cv_records[[length(cv_records) + 1L]] <- data.frame(
        eta = eta,
        lambda = lambda_grid_eta[l],
        mean_cv = mean_cv[l],
        stringsAsFactors = FALSE
      )
    }

    idx_best_eta <- which.min(mean_cv)
    if (mean_cv[idx_best_eta] < best_cv) {
      best_cv <- mean_cv[idx_best_eta]
      best_eta <- eta
      best_lambda <- lambda_grid_eta[idx_best_eta]
      best_lambda_grid <- lambda_grid_eta
      best_mean_cv <- mean_cv
      best_cv_err <- cv_err
    }
  }

  fit_all <- fit_owsmt_lasso(
    W, Ymat, omega = omega, lambda = best_lambda, eta = best_eta,
    penalty_rows = 2:ncol(W), B_init = NULL,
    max_iter = max_iter, tol = tol, verbose = verbose
  )

  list(
    B = fit_all$B,
    lambda = best_lambda,
    eta = best_eta,
    eta_grid = eta_grid,
    lambda_grid = best_lambda_grid,
    cv_err = best_cv_err,
    mean_cv = best_mean_cv,
    cv_results = do.call(rbind, cv_records),
    best = which(best_lambda_grid == best_lambda)[1L]
  )
}

# Backward-compatible wrappers.  These keep old scripts usable, but the main
# simulation below uses fit_owsmt_cv directly.
fit_owmt_lasso <- function(W, Ymat, omega, lambda, penalty_rows = 2:ncol(W), B_init = NULL,
                           max_iter = 1000, tol = 1e-6, verbose = FALSE) {
  fit_owsmt_lasso(W, Ymat, omega, lambda, eta = 0, penalty_rows = penalty_rows,
                  B_init = B_init, max_iter = max_iter, tol = tol, verbose = verbose)
}

fit_owmt_cv <- function(W, Ymat, omega, nfolds = 5, nlambda = 25, lambda_grid = NULL,
                        lambda_min_ratio = 0.03, seed = NULL, max_iter = 1000,
                        tol = 1e-6, verbose = FALSE) {
  fit_owsmt_cv(W, Ymat, omega, eta_grid = 0, nfolds = nfolds, nlambda = nlambda,
               lambda_grid = lambda_grid, lambda_min_ratio = lambda_min_ratio,
               seed = seed, max_iter = max_iter, tol = tol, verbose = verbose)
}



############################
# 4b. Fast Rcpp-only Gram/XTY implementation
############################

# This block overwrites the original R implementations of
#   fit_owsmt_lasso(), lambda_max_owsmt(), fit_owsmt_cv(),
#   fit_owmt_lasso(), and fit_owmt_cv()
# by Gram/XTY-based Rcpp implementations.  The statistical target and tuning
# interface are unchanged; only the numerical kernel is replaced.
#
# Required companion file:
#   owsmt_core_rcpp.cpp
# Compile once per R session by sourceCpp.  The implementation uses Rcpp only:
# no RcppArmadillo, no OpenMP, and no parallelization.

.owsmt_script_dir <- function() {
  # Works for source("file.R") in most interactive sessions and for Rscript.
  for (i in rev(seq_along(sys.frames()))) {
    ofile <- sys.frames()[[i]]$ofile
    if (!is.null(ofile)) return(dirname(normalizePath(ofile, mustWork = FALSE)))
  }
  cmd <- commandArgs(trailingOnly = FALSE)
  file_arg <- "--file="
  hit <- grep(paste0("^", file_arg), cmd, value = TRUE)
  if (length(hit) > 0L) return(dirname(normalizePath(sub(file_arg, "", hit[1L]), mustWork = FALSE)))
  getwd()
}

.owsmt_source_cpp_core <- function(cpp_file = NULL) {
  if (exists("fit_owsmt_gram_cpp", mode = "function")) return(invisible(TRUE))
  if (!requireNamespace("Rcpp", quietly = TRUE)) {
    stop("Package 'Rcpp' is required. Please install it by install.packages('Rcpp').")
  }
  if (is.null(cpp_file)) {
    cpp_file <- file.path(.owsmt_script_dir(), "owsmt_core_rcpp.cpp")
    if (!file.exists(cpp_file)) cpp_file <- "owsmt_core_rcpp.cpp"
  }
  if (!file.exists(cpp_file)) {
    stop("Cannot find owsmt_core_rcpp.cpp. Put it in the same directory as this R script, or call Rcpp::sourceCpp() manually first.")
  }
  Rcpp::sourceCpp(cpp_file)
  invisible(TRUE)
}

.owsmt_source_cpp_core()

.owsmt_step_from_gram <- function(Gram) {
  L <- max(base::eigen(Gram, symmetric = TRUE, only.values = TRUE)$values)
  if (!is.finite(L) || L <= 0) {
    stop("The Gram matrix has a non-positive Lipschitz constant.")
  }
  0.99 / L
}

.owsmt_set_B_dimnames <- function(fit, W = NULL, Ymat = NULL) {
  if (!is.null(fit$B)) {
    dn <- dimnames(fit$B)
    if (!is.null(W) && !is.null(colnames(W))) dn[[1L]] <- colnames(W)
    if (!is.null(Ymat) && !is.null(colnames(Ymat))) dn[[2L]] <- colnames(Ymat)
    dimnames(fit$B) <- dn
  }
  fit
}

fit_owsmt_lasso_gram_fast <- function(
  Gram,
  XTY,
  omega,
  lambda,
  eta = 0.5,
  penalty_rows = seq.int(2L, nrow(Gram)),
  B_init = NULL,
  step = NULL,
  max_iter = 1000,
  tol = 1e-6,
  verbose = FALSE
) {
  .owsmt_source_cpp_core()
  if (is.null(step)) step <- .owsmt_step_from_gram(Gram)

  fit_owsmt_gram_cpp(
    Gram = Gram,
    XTY = XTY,
    omega = as.numeric(omega),
    lambda = lambda,
    eta = eta,
    penalty_rows = as.integer(penalty_rows),
    B_init = B_init,
    step = step,
    max_iter = max_iter,
    tol = tol,
    verbose = verbose
  )
}

fit_owsmt_lasso_fast <- function(
  W,
  Ymat,
  omega,
  lambda,
  eta = 0.5,
  penalty_rows = seq.int(2L, ncol(W)),
  B_init = NULL,
  max_iter = 1000,
  tol = 1e-6,
  verbose = FALSE
) {
  n <- nrow(W)
  Gram <- crossprod(W) / n
  XTY <- crossprod(W, Ymat) / n
  step <- .owsmt_step_from_gram(Gram)

  fit <- fit_owsmt_lasso_gram_fast(
    Gram = Gram,
    XTY = XTY,
    omega = omega,
    lambda = lambda,
    eta = eta,
    penalty_rows = penalty_rows,
    B_init = B_init,
    step = step,
    max_iter = max_iter,
    tol = tol,
    verbose = verbose
  )
  .owsmt_set_B_dimnames(fit, W = W, Ymat = Ymat)
}

lambda_max_owsmt_gram_fast <- function(
  Gram,
  XTY,
  omega,
  eta = 0.5,
  penalty_rows = seq.int(2L, nrow(Gram))
) {
  .owsmt_source_cpp_core()
  lambda_max_owsmt_gram_cpp(
    Gram = Gram,
    XTY = XTY,
    omega = as.numeric(omega),
    eta = eta,
    penalty_rows = as.integer(penalty_rows)
  )
}

lambda_max_owsmt_fast <- function(
  W,
  Ymat,
  omega,
  eta = 0.5,
  penalty_rows = seq.int(2L, ncol(W))
) {
  n <- nrow(W)
  Gram <- crossprod(W) / n
  XTY <- crossprod(W, Ymat) / n
  lambda_max_owsmt_gram_fast(
    Gram = Gram,
    XTY = XTY,
    omega = omega,
    eta = eta,
    penalty_rows = penalty_rows
  )
}

fit_owsmt_cv_fast <- function(
  W,
  Ymat,
  omega,
  eta_grid = 0.5,
  nfolds = 5,
  nlambda = 25,
  lambda_grid = NULL,
  lambda_min_ratio = 0.03,
  seed = NULL,
  fold_id = NULL,
  max_iter = 1000,
  tol = 1e-6,
  verbose = FALSE
) {
  .owsmt_source_cpp_core()
  if (!is.null(seed)) set.seed(seed)
  if (any(eta_grid < 0 | eta_grid > 1)) stop("eta_grid must be contained in [0, 1].")

  n <- nrow(W)
  d <- ncol(W)
  M <- ncol(Ymat)
  if (length(omega) != M) stop("length(omega) must equal ncol(Ymat).")

  if (is.null(fold_id)) {
    fold_id <- sample(rep(seq_len(nfolds), length.out = n))
  } else {
    if (length(fold_id) != n) stop("length(fold_id) must equal nrow(W).")
    nfolds <- length(sort(unique(fold_id)))
  }

  fold_levels <- sort(unique(fold_id))
  penalty_rows <- seq.int(2L, d)

  # Full-sample quantities are used for lambda_max and the final refit.
  Gram_full <- crossprod(W) / n
  XTY_full <- crossprod(W, Ymat) / n
  step_full <- .owsmt_step_from_gram(Gram_full)

  eta_grid <- sort(unique(as.numeric(eta_grid)))
  cv_records <- list()
  best_cv <- Inf
  best_eta <- NA_real_
  best_lambda <- NA_real_
  best_lambda_grid <- NULL
  best_mean_cv <- NULL
  best_cv_err <- NULL

  for (eidx in seq_along(eta_grid)) {
    eta <- eta_grid[eidx]

    if (is.null(lambda_grid)) {
      lmax <- lambda_max_owsmt_gram_fast(
        Gram = Gram_full,
        XTY = XTY_full,
        omega = omega,
        eta = eta,
        penalty_rows = penalty_rows
      )
      if (!is.finite(lmax) || lmax <= 0) lmax <- 1
      lambda_grid_eta <- exp(seq(log(lmax), log(lmax * lambda_min_ratio), length.out = nlambda))
    } else if (is.list(lambda_grid)) {
      lambda_grid_eta <- lambda_grid[[eidx]]
    } else {
      lambda_grid_eta <- lambda_grid
    }

    cv_err <- matrix(NA_real_, nrow = nfolds, ncol = length(lambda_grid_eta))

    for (ff in seq_along(fold_levels)) {
      f <- fold_levels[ff]
      idx_va <- which(fold_id == f)
      idx_tr <- which(fold_id != f)

      Wtr <- W[idx_tr, , drop = FALSE]
      Ytr <- Ymat[idx_tr, , drop = FALSE]
      Wva <- W[idx_va, , drop = FALSE]
      Yva <- Ymat[idx_va, , drop = FALSE]

      ntr <- nrow(Wtr)
      Gram_tr <- crossprod(Wtr) / ntr
      XTY_tr <- crossprod(Wtr, Ytr) / ntr
      step_tr <- .owsmt_step_from_gram(Gram_tr)

      B_init <- NULL
      for (l in seq_along(lambda_grid_eta)) {
        fit <- fit_owsmt_lasso_gram_fast(
          Gram = Gram_tr,
          XTY = XTY_tr,
          omega = omega,
          lambda = lambda_grid_eta[l],
          eta = eta,
          penalty_rows = penalty_rows,
          B_init = B_init,
          step = step_tr,
          max_iter = max_iter,
          tol = tol,
          verbose = FALSE
        )
        B_init <- fit$B
        pred <- Wva %*% fit$B
        cv_err[ff, l] <- mean((Yva - pred)^2)
      }
    }

    mean_cv <- colMeans(cv_err)
    for (l in seq_along(lambda_grid_eta)) {
      cv_records[[length(cv_records) + 1L]] <- data.frame(
        eta = eta,
        lambda = lambda_grid_eta[l],
        mean_cv = mean_cv[l],
        stringsAsFactors = FALSE
      )
    }

    idx_best_eta <- which.min(mean_cv)
    if (mean_cv[idx_best_eta] < best_cv) {
      best_cv <- mean_cv[idx_best_eta]
      best_eta <- eta
      best_lambda <- lambda_grid_eta[idx_best_eta]
      best_lambda_grid <- lambda_grid_eta
      best_mean_cv <- mean_cv
      best_cv_err <- cv_err
    }
  }

  fit_all <- fit_owsmt_lasso_gram_fast(
    Gram = Gram_full,
    XTY = XTY_full,
    omega = omega,
    lambda = best_lambda,
    eta = best_eta,
    penalty_rows = penalty_rows,
    B_init = NULL,
    step = step_full,
    max_iter = max_iter,
    tol = tol,
    verbose = verbose
  )
  fit_all <- .owsmt_set_B_dimnames(fit_all, W = W, Ymat = Ymat)

  list(
    B = fit_all$B,
    lambda = best_lambda,
    eta = best_eta,
    eta_grid = eta_grid,
    lambda_grid = best_lambda_grid,
    cv_err = best_cv_err,
    mean_cv = best_mean_cv,
    cv_results = do.call(rbind, cv_records),
    best = which(best_lambda_grid == best_lambda)[1L],
    fold_id = fold_id,
    n_iter_final = fit_all$n_iter
  )
}

fit_owmt_lasso_fast <- function(W, Ymat, omega, lambda, penalty_rows = seq.int(2L, ncol(W)),
                                B_init = NULL, max_iter = 1000, tol = 1e-6,
                                verbose = FALSE) {
  fit_owsmt_lasso_fast(W, Ymat, omega, lambda, eta = 0,
                       penalty_rows = penalty_rows, B_init = B_init,
                       max_iter = max_iter, tol = tol, verbose = verbose)
}

fit_owmt_cv_fast <- function(W, Ymat, omega, nfolds = 5, nlambda = 25,
                             lambda_grid = NULL, lambda_min_ratio = 0.03,
                             seed = NULL, fold_id = NULL, max_iter = 1000,
                             tol = 1e-6, verbose = FALSE) {
  fit_owsmt_cv_fast(W, Ymat, omega, eta_grid = 0,
                    nfolds = nfolds, nlambda = nlambda,
                    lambda_grid = lambda_grid,
                    lambda_min_ratio = lambda_min_ratio,
                    seed = seed, fold_id = fold_id,
                    max_iter = max_iter, tol = tol, verbose = verbose)
}

# Overwrite the original function names so that the rest of this script, including
# run_one_replicate() and run_controlled_simulation(), uses the fast backend.
fit_owsmt_lasso <- fit_owsmt_lasso_fast
lambda_max_owsmt <- lambda_max_owsmt_fast
fit_owsmt_cv <- fit_owsmt_cv_fast
fit_owmt_lasso <- fit_owmt_lasso_fast
fit_owmt_cv <- fit_owmt_cv_fast

############################
# 5. glmnet-based competitors
############################

fit_separate_lasso_cv <- function(X, Ymat, nfolds = 5, seed = NULL) {
  if (!requireNamespace("glmnet", quietly = TRUE)) {
    warning("glmnet is not installed; skipping separate Lasso.")
    return(NULL)
  }
  if (!is.null(seed)) set.seed(seed)
  p <- ncol(X)
  M <- ncol(Ymat)
  B <- matrix(0, nrow = p + 1L, ncol = M)
  colnames(B) <- colnames(Ymat)
  rownames(B) <- c("intercept", colnames(X))

  for (ell in seq_len(M)) {
    cvfit <- glmnet::cv.glmnet(
      x = X,
      y = Ymat[, ell],
      family = "gaussian",
      alpha = 1,
      nfolds = nfolds,
      intercept = TRUE,
      standardize = FALSE
    )
    cf <- as.numeric(stats::coef(cvfit, s = "lambda.min"))
    B[, ell] <- cf
  }
  list(B = B)
}

fit_mu_then_contrast_cv <- function(X, Y, A_idx, Phi, K, nfolds = 5, seed = NULL) {
  if (!requireNamespace("glmnet", quietly = TRUE)) {
    warning("glmnet is not installed; skipping mu-then-contrast baseline.")
    return(NULL)
  }
  if (!is.null(seed)) set.seed(seed)
  q <- nrow(Phi)
  p <- ncol(X)
  coef_mat <- matrix(0, nrow = p + 1L, ncol = q)

  for (a in seq_len(q)) {
    idx <- which(A_idx == a)
    if (length(idx) < max(10, nfolds + 2L)) {
      # If an arm has too few observations, use an intercept-only fallback.
      coef_mat[1L, a] <- if (length(idx) == 0L) mean(Y, na.rm = TRUE) else mean(Y[idx], na.rm = TRUE)
      coef_mat[-1L, a] <- 0
    } else {
      cvfit <- glmnet::cv.glmnet(
        x = X[idx, , drop = FALSE],
        y = Y[idx],
        family = "gaussian",
        alpha = 1,
        nfolds = min(nfolds, length(idx)),
        intercept = TRUE,
        standardize = FALSE
      )
      coef_mat[, a] <- as.numeric(stats::coef(cvfit, s = "lambda.min"))
    }
  }

  list(coef_mat = coef_mat, Phi = Phi, K = K)
}

predict_mu_then_contrast <- function(fit, Xtest) {
  q <- ncol(fit$coef_mat)
  X1 <- cbind(1, Xtest)
  mu_hat <- X1 %*% fit$coef_mat
  2 ^ (-(fit$K - 1L)) * mu_hat %*% fit$Phi
}

############################
# 6. Metrics
############################

mse_metrics <- function(pred_tau, true_tau, orders, method, rep_id) {
  out <- data.frame(
    rep = rep_id,
    method = method,
    metric = "MSE_overall",
    order = NA_integer_,
    value = mean((pred_tau - true_tau)^2),
    stringsAsFactors = FALSE
  )
  for (r in sort(unique(orders))) {
    idx <- which(orders == r)
    out <- rbind(out, data.frame(
      rep = rep_id,
      method = method,
      metric = "MSE_by_order",
      order = r,
      value = mean((pred_tau[, idx, drop = FALSE] - true_tau[, idx, drop = FALSE])^2),
      stringsAsFactors = FALSE
    ))
  }
  out
}


mse_active_null_metrics <- function(
  pred_tau,
  true_tau,
  Btrue,
  orders,
  method,
  rep_id,
  task_threshold = 0.05
) {
  # Separates estimation error on truly active and truly null factorial effects.
  # This is important because overall MSE can be dominated by null tasks when
  # the truth is extremely task-sparse.
  Bt <- Btrue[-1L, , drop = FALSE]
  task_true <- sqrt(colSums(Bt^2)) > task_threshold

  out <- data.frame(
    rep = rep_id,
    method = method,
    metric = c("MSE_active_tasks", "MSE_null_tasks"),
    order = NA_integer_,
    value = c(
      if (any(task_true)) mean((pred_tau[, task_true, drop = FALSE] - true_tau[, task_true, drop = FALSE])^2) else NA_real_,
      if (any(!task_true)) mean((pred_tau[, !task_true, drop = FALSE] - true_tau[, !task_true, drop = FALSE])^2) else NA_real_
    ),
    stringsAsFactors = FALSE
  )

  for (r in sort(unique(orders))) {
    idx <- which(orders == r)
    idx_active <- idx[task_true[idx]]
    idx_null <- idx[!task_true[idx]]
    out <- rbind(out, data.frame(
      rep = rep_id,
      method = method,
      metric = "MSE_active_by_order",
      order = r,
      value = if (length(idx_active) > 0L) {
        mean((pred_tau[, idx_active, drop = FALSE] - true_tau[, idx_active, drop = FALSE])^2)
      } else {
        NA_real_
      },
      stringsAsFactors = FALSE
    ))
    out <- rbind(out, data.frame(
      rep = rep_id,
      method = method,
      metric = "MSE_null_by_order",
      order = r,
      value = if (length(idx_null) > 0L) {
        mean((pred_tau[, idx_null, drop = FALSE] - true_tau[, idx_null, drop = FALSE])^2)
      } else {
        NA_real_
      },
      stringsAsFactors = FALSE
    ))
  }

  out
}

support_metrics <- function(
  Bhat,
  Btrue,
  orders,
  method,
  rep_id,
  row_threshold = 1e-6,
  task_threshold = 0.05,
  cell_threshold = 1e-6
) {
  # B matrices include intercept in the first row. Heterogeneity support is
  # evaluated using non-intercept rows only.
  #
  # The sparse multi-task penalty can induce both row-level sparsity and
  # within-row cell sparsity.  We therefore report row-, task-, and cell-level
  # recovery metrics.  Task-level support is still defined by thresholding the
  # Euclidean norm of each task-specific coefficient vector.
  Bh <- Bhat[-1L, , drop = FALSE]
  Bt <- Btrue[-1L, , drop = FALSE]

  row_true <- sqrt(rowSums(Bt^2)) > row_threshold
  row_sel <- sqrt(rowSums(Bh^2)) > row_threshold
  task_true <- sqrt(colSums(Bt^2)) > task_threshold
  task_sel <- sqrt(colSums(Bh^2)) > task_threshold
  cell_true <- abs(Bt) > cell_threshold
  cell_sel <- abs(Bh) > cell_threshold

  out <- data.frame(
    rep = rep_id,
    method = method,
    metric = c(
      "row_TPR", "row_FPR",
      "task_TPR", "task_FPR",
      "cell_TPR", "cell_FPR",
      "n_selected_tasks", "n_selected_cells"
    ),
    order = NA_integer_,
    value = c(
      safe_divide(sum(row_sel & row_true), sum(row_true)),
      safe_divide(sum(row_sel & !row_true), sum(!row_true)),
      safe_divide(sum(task_sel & task_true), sum(task_true)),
      safe_divide(sum(task_sel & !task_true), sum(!task_true)),
      safe_divide(sum(cell_sel & cell_true), sum(cell_true)),
      safe_divide(sum(cell_sel & !cell_true), sum(!cell_true)),
      sum(task_sel),
      sum(cell_sel)
    ),
    stringsAsFactors = FALSE
  )

  for (r in sort(unique(orders))) {
    idx <- which(orders == r)
    cell_true_r <- cell_true[, idx, drop = FALSE]
    cell_sel_r <- cell_sel[, idx, drop = FALSE]

    out <- rbind(out, data.frame(
      rep = rep_id,
      method = method,
      metric = "task_TPR_by_order",
      order = r,
      value = safe_divide(sum(task_sel[idx] & task_true[idx]), sum(task_true[idx])),
      stringsAsFactors = FALSE
    ))
    out <- rbind(out, data.frame(
      rep = rep_id,
      method = method,
      metric = "task_FPR_by_order",
      order = r,
      value = safe_divide(sum(task_sel[idx] & !task_true[idx]), sum(!task_true[idx])),
      stringsAsFactors = FALSE
    ))
    out <- rbind(out, data.frame(
      rep = rep_id,
      method = method,
      metric = "cell_TPR_by_order",
      order = r,
      value = safe_divide(sum(cell_sel_r & cell_true_r), sum(cell_true_r)),
      stringsAsFactors = FALSE
    ))
    out <- rbind(out, data.frame(
      rep = rep_id,
      method = method,
      metric = "cell_FPR_by_order",
      order = r,
      value = safe_divide(sum(cell_sel_r & !cell_true_r), sum(!cell_true_r)),
      stringsAsFactors = FALSE
    ))
    out <- rbind(out, data.frame(
      rep = rep_id,
      method = method,
      metric = "n_selected_tasks_by_order",
      order = r,
      value = sum(task_sel[idx]),
      stringsAsFactors = FALSE
    ))
    out <- rbind(out, data.frame(
      rep = rep_id,
      method = method,
      metric = "n_selected_cells_by_order",
      order = r,
      value = sum(cell_sel_r),
      stringsAsFactors = FALSE
    ))
  }
  out
}

summarize_metrics <- function(metrics_df) {
  df <- metrics_df
  df$order_label <- ifelse(is.na(df$order), "all", as.character(df$order))
  stats::aggregate(
    value ~ method + metric + order_label,
    data = df,
    FUN = function(x) c(mean = mean(x, na.rm = TRUE), se = stats::sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x))))
  )
}

############################
# 7. One replicate and full simulation
############################

append_fit_metrics <- function(metric_list, k, Bhat, pred_tau, tau_test, B_true, orders,
                               method, rep_id, row_threshold, task_threshold, cell_threshold) {
  metric_list[[k]] <- mse_metrics(pred_tau, tau_test, orders, method, rep_id); k <- k + 1L
  metric_list[[k]] <- mse_active_null_metrics(pred_tau, tau_test, B_true, orders, method, rep_id, task_threshold); k <- k + 1L
  metric_list[[k]] <- support_metrics(
    Bhat, B_true, orders, method, rep_id,
    row_threshold = row_threshold,
    task_threshold = task_threshold,
    cell_threshold = cell_threshold
  ); k <- k + 1L
  list(metric_list = metric_list, k = k)
}

run_one_replicate <- function(
  rep_id,
  K = 5,
  n = 800,
  p = 100,
  n_test = 2000,
  rho = 0.3,
  sigma = 1,
  scenario = c(
    "feature_strong_heredity",
    "feature_weak_heredity",
    "approximate_heredity",
    "low_order_shared",
    "main_only",
    "strong_baseline",
    "unbalanced",
    "anti_hierarchical"
  ),
  design = c("balanced", "unbalanced_exp"),
  gamma_unbalance = 0.25,
  baseline_strength = NULL,
  alpha_order = 1.5,
  eta_grid = c(0.25, 0.5, 0.75),
  nfolds = 5,
  nlambda = 25,
  seed = 1234,
  include_native_ablations = TRUE,
  include_elementwise_ablation = TRUE,
  include_glmnet_competitors = TRUE,
  max_iter = 1000,
  tol = 1e-6,
  row_threshold = 1e-6,
  task_threshold = 0.05,
  cell_threshold = 1e-6
) {
  scenario <- match.arg(scenario)
  design <- match.arg(design)
  set.seed(seed + rep_id)

  if (is.null(baseline_strength)) {
    baseline_strength <- ifelse(scenario == "strong_baseline", 4, 1)
  }

  S_list <- enumerate_subsets(K)
  orders <- subset_orders(S_list)
  A_table <- make_treatment_table(K)
  Phi <- make_phi_matrix(A_table, S_list)
  p_vec <- make_assignment_probs(A_table, design = design, gamma = gamma_unbalance)
  B_true <- make_true_B(K, p, S_list, scenario = scenario)

  train <- generate_factorial_data(
    n = n, K = K, p = p, S_list = S_list, A_table = A_table,
    Phi = Phi, p_vec = p_vec, B_true = B_true,
    rho = rho, sigma = sigma, baseline_strength = baseline_strength
  )

  Sigma <- make_toeplitz_sigma(p, rho)
  X_test <- rmvnorm_chol(n_test, Sigma)
  tau_test <- compute_tau_matrix(X_test, B_true)

  st <- standardize_train_test(train$X, X_test)
  Xs <- st$X_train
  Xs_test <- st$X_test
  colnames(Xs) <- paste0("X", seq_len(p))
  colnames(Xs_test) <- paste0("X", seq_len(p))
  W <- cbind(1, Xs)
  W_test <- cbind(1, Xs_test)

  # Baseline residualization.
  g_none <- rep(0, n)
  g_ridge_cf <- crossfit_baseline_ridge(train$X, train$Y, nfolds = nfolds, lambda = 1, seed = seed + 10000 + rep_id)
  g_oracle <- g_opt_oracle(train$X, B_true, Phi, p_vec, baseline_strength = baseline_strength)

  Psi_none <- make_modified_outcomes(train$Y, train$A_idx, Phi, p_vec, g_hat = g_none, K = K)
  Psi_resid <- make_modified_outcomes(train$Y, train$A_idx, Phi, p_vec, g_hat = g_ridge_cf, K = K)
  Psi_oracle <- make_modified_outcomes(train$Y, train$A_idx, Phi, p_vec, g_hat = g_oracle, K = K)

  omega_order <- alpha_order ^ (orders - 1L)
  omega_plain <- rep(1, length(orders))

  metric_list <- list()
  k <- 1L
  fits <- list()

  # Proposed estimator: order-weighted sparse multi-task Lasso.
  fit_prop <- fit_owsmt_cv(
    W, Psi_resid, omega = omega_order, eta_grid = eta_grid,
    nfolds = nfolds, nlambda = nlambda,
    seed = seed + 20000 + rep_id, max_iter = max_iter, tol = tol
  )
  pred_prop <- W_test %*% fit_prop$B
  tmp <- append_fit_metrics(
    metric_list, k, fit_prop$B, pred_prop, tau_test, B_true, orders,
    "OWSMT-residualized", rep_id, row_threshold, task_threshold, cell_threshold
  )
  metric_list <- tmp$metric_list; k <- tmp$k
  fits$proposed <- fit_prop

  if (include_native_ablations) {
    # Ablation: no residualization, same sparse multi-task penalty.
    fit_none <- fit_owsmt_cv(
      W, Psi_none, omega = omega_order, eta_grid = eta_grid,
      nfolds = nfolds, nlambda = nlambda,
      seed = seed + 30000 + rep_id, max_iter = max_iter, tol = tol
    )
    pred_none <- W_test %*% fit_none$B
    tmp <- append_fit_metrics(
      metric_list, k, fit_none$B, pred_none, tau_test, B_true, orders,
      "OWSMT-no-residualization", rep_id, row_threshold, task_threshold, cell_threshold
    )
    metric_list <- tmp$metric_list; k <- tmp$k
    fits$no_residualization <- fit_none

    # Ablation: oracle residualization, useful to show the upper bound of variance reduction.
    fit_oracle <- fit_owsmt_cv(
      W, Psi_oracle, omega = omega_order, eta_grid = eta_grid,
      nfolds = nfolds, nlambda = nlambda,
      seed = seed + 40000 + rep_id, max_iter = max_iter, tol = tol
    )
    pred_oracle <- W_test %*% fit_oracle$B
    tmp <- append_fit_metrics(
      metric_list, k, fit_oracle$B, pred_oracle, tau_test, B_true, orders,
      "OWSMT-oracle-residualized", rep_id, row_threshold, task_threshold, cell_threshold
    )
    metric_list <- tmp$metric_list; k <- tmp$k
    fits$oracle_residualized <- fit_oracle

    # Ablation: group-only order-weighted multi-task Lasso from the previous version.
    fit_group <- fit_owsmt_cv(
      W, Psi_resid, omega = omega_order, eta_grid = 0,
      nfolds = nfolds, nlambda = nlambda,
      seed = seed + 50000 + rep_id, max_iter = max_iter, tol = tol
    )
    pred_group <- W_test %*% fit_group$B
    tmp <- append_fit_metrics(
      metric_list, k, fit_group$B, pred_group, tau_test, B_true, orders,
      "OWMT-group-residualized", rep_id, row_threshold, task_threshold, cell_threshold
    )
    metric_list <- tmp$metric_list; k <- tmp$k
    fits$group_only <- fit_group

    # Ablation: no order-weighting, but still sparse multi-task.
    fit_no_order <- fit_owsmt_cv(
      W, Psi_resid, omega = omega_plain, eta_grid = eta_grid,
      nfolds = nfolds, nlambda = nlambda,
      seed = seed + 60000 + rep_id, max_iter = max_iter, tol = tol
    )
    pred_no_order <- W_test %*% fit_no_order$B
    tmp <- append_fit_metrics(
      metric_list, k, fit_no_order$B, pred_no_order, tau_test, B_true, orders,
      "Sparse-MTGL-residualized", rep_id, row_threshold, task_threshold, cell_threshold
    )
    metric_list <- tmp$metric_list; k <- tmp$k
    fits$no_order_weighting <- fit_no_order

    if (include_elementwise_ablation) {
      # Ablation: order-weighted elementwise Lasso with a common lambda across tasks.
      fit_elem <- fit_owsmt_cv(
        W, Psi_resid, omega = omega_order, eta_grid = 1,
        nfolds = nfolds, nlambda = nlambda,
        seed = seed + 65000 + rep_id, max_iter = max_iter, tol = tol
      )
      pred_elem <- W_test %*% fit_elem$B
      tmp <- append_fit_metrics(
        metric_list, k, fit_elem$B, pred_elem, tau_test, B_true, orders,
        "OWEL-residualized", rep_id, row_threshold, task_threshold, cell_threshold
      )
      metric_list <- tmp$metric_list; k <- tmp$k
      fits$elementwise_only <- fit_elem
    }
  }

  if (include_glmnet_competitors && requireNamespace("glmnet", quietly = TRUE)) {
    # Separate Lasso for each modified outcome.
    fit_sep <- fit_separate_lasso_cv(Xs, Psi_resid, nfolds = nfolds, seed = seed + 70000 + rep_id)
    pred_sep <- W_test %*% fit_sep$B
    tmp <- append_fit_metrics(
      metric_list, k, fit_sep$B, pred_sep, tau_test, B_true, orders,
      "Separate-Lasso", rep_id, row_threshold, task_threshold, cell_threshold
    )
    metric_list <- tmp$metric_list; k <- tmp$k
    fits$separate_lasso <- fit_sep

    # Estimate mu_a separately and then contrast.
    fit_mu <- fit_mu_then_contrast_cv(Xs, train$Y, train$A_idx, Phi, K, nfolds = nfolds, seed = seed + 80000 + rep_id)
    pred_mu <- predict_mu_then_contrast(fit_mu, Xs_test)
    colnames(pred_mu) <- colnames(Phi)
    metric_list[[k]] <- mse_metrics(pred_mu, tau_test, orders, "Mu-then-contrast", rep_id); k <- k + 1L
    metric_list[[k]] <- mse_active_null_metrics(pred_mu, tau_test, B_true, orders, "Mu-then-contrast", rep_id, task_threshold); k <- k + 1L
    fits$mu_then_contrast <- fit_mu
  } else if (include_glmnet_competitors) {
    warning("glmnet is not installed. Separate-Lasso and Mu-then-contrast were skipped.")
  }

  metrics <- do.call(rbind, metric_list)

  list(
    metrics = metrics,
    fits = fits,
    truth = list(B_true = B_true, orders = orders, S_list = S_list, p_vec = p_vec),
    data = train
  )
}

run_controlled_simulation <- function(
  nrep = 50,
  K = 5,
  n = 800,
  p = 100,
  n_test = 2000,
  rho = 0.3,
  sigma = 1,
  scenario = "feature_strong_heredity",
  design = "balanced",
  gamma_unbalance = 0.25,
  baseline_strength = NULL,
  alpha_order = 1.5,
  eta_grid = c(0.25, 0.5, 0.75),
  nfolds = 5,
  nlambda = 25,
  seed = 1234,
  include_native_ablations = TRUE,
  include_elementwise_ablation = TRUE,
  include_glmnet_competitors = TRUE,
  max_iter = 1000,
  tol = 1e-6,
  row_threshold = 1e-6,
  task_threshold = 0.05,
  cell_threshold = 1e-6,
  save_fits = FALSE
) {
  all_metrics <- vector("list", nrep)
  all_fits <- if (save_fits) vector("list", nrep) else NULL

  for (r in seq_len(nrep)) {
    message("Replicate ", r, " / ", nrep)
    out <- run_one_replicate(
      rep_id = r,
      K = K,
      n = n,
      p = p,
      n_test = n_test,
      rho = rho,
      sigma = sigma,
      scenario = scenario,
      design = design,
      gamma_unbalance = gamma_unbalance,
      baseline_strength = baseline_strength,
      alpha_order = alpha_order,
      eta_grid = eta_grid,
      nfolds = nfolds,
      nlambda = nlambda,
      seed = seed,
      include_native_ablations = include_native_ablations,
      include_elementwise_ablation = include_elementwise_ablation,
      include_glmnet_competitors = include_glmnet_competitors,
      max_iter = max_iter,
      tol = tol,
      row_threshold = row_threshold,
      task_threshold = task_threshold,
      cell_threshold = cell_threshold
    )
    all_metrics[[r]] <- out$metrics
    if (save_fits) all_fits[[r]] <- out$fits
  }

  metrics <- do.call(rbind, all_metrics)
  summary <- summarize_metrics(metrics)

  list(
    metrics = metrics,
    summary = summary,
    fits = all_fits,
    settings = list(
      nrep = nrep, K = K, n = n, p = p, n_test = n_test,
      rho = rho, sigma = sigma, scenario = scenario, design = design,
      gamma_unbalance = gamma_unbalance, baseline_strength = baseline_strength,
      alpha_order = alpha_order, eta_grid = eta_grid,
      nfolds = nfolds, nlambda = nlambda,
      seed = seed
    )
  )
}

############################
# 8. Convenience plotting helpers
############################

plot_mse_by_order <- function(metrics_df) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 is required for plotting.")
  }
  df <- metrics_df[metrics_df$metric == "MSE_by_order", , drop = FALSE]
  ggplot2::ggplot(df, ggplot2::aes(x = factor(order), y = value, color = method, group = method)) +
    ggplot2::stat_summary(fun = mean, geom = "point") +
    ggplot2::stat_summary(fun = mean, geom = "line") +
    ggplot2::stat_summary(fun.data = ggplot2::mean_se, geom = "errorbar", width = 0.15) +
    ggplot2::labs(x = "Interaction order |S|", y = "MSE", color = "Method") +
    ggplot2::theme_bw()
}

plot_active_null_mse <- function(metrics_df) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 is required for plotting.")
  }
  df <- metrics_df[metrics_df$metric %in% c("MSE_active_tasks", "MSE_null_tasks"), , drop = FALSE]
  ggplot2::ggplot(df, ggplot2::aes(x = metric, y = value, color = method, group = method)) +
    ggplot2::stat_summary(fun = mean, geom = "point", position = ggplot2::position_dodge(width = 0.4)) +
    ggplot2::stat_summary(fun.data = ggplot2::mean_se, geom = "errorbar", width = 0.15,
                          position = ggplot2::position_dodge(width = 0.4)) +
    ggplot2::labs(x = "Task type", y = "MSE", color = "Method") +
    ggplot2::theme_bw()
}

plot_task_fpr_by_order <- function(metrics_df) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 is required for plotting.")
  }
  df <- metrics_df[metrics_df$metric == "task_FPR_by_order", , drop = FALSE]
  ggplot2::ggplot(df, ggplot2::aes(x = factor(order), y = value, color = method, group = method)) +
    ggplot2::stat_summary(fun = mean, geom = "point") +
    ggplot2::stat_summary(fun = mean, geom = "line") +
    ggplot2::stat_summary(fun.data = ggplot2::mean_se, geom = "errorbar", width = 0.15) +
    ggplot2::labs(x = "Interaction order |S|", y = "Task-level false positive rate", color = "Method") +
    ggplot2::theme_bw()
}


plot_cell_fpr_by_order <- function(metrics_df) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 is required for plotting.")
  }
  df <- metrics_df[metrics_df$metric == "cell_FPR_by_order", , drop = FALSE]
  ggplot2::ggplot(df, ggplot2::aes(x = factor(order), y = value, color = method, group = method)) +
    ggplot2::stat_summary(fun = mean, geom = "point") +
    ggplot2::stat_summary(fun = mean, geom = "line") +
    ggplot2::stat_summary(fun.data = ggplot2::mean_se, geom = "errorbar", width = 0.15) +
    ggplot2::labs(x = "Interaction order |S|", y = "Cell-level false positive rate", color = "Method") +
    ggplot2::theme_bw()
}

############################
# 9. Example usage
############################

# This complete fast version intentionally does not run simulations when sourced.
# Uncomment and run the blocks below manually.

if (FALSE) {
  # Example 0: inspect the true heredity structure before running simulations.
  describe_true_structure(K = 5, p = 100, scenario = "feature_strong_heredity")$by_order

  # Example 1: quick smoke run without glmnet competitors.
  out <- run_controlled_simulation(
    nrep = 2,
    K = 5,
    n = 300,
    p = 20,
    scenario = "feature_strong_heredity",
    design = "balanced",
    eta_grid = 0.5,
    include_native_ablations = FALSE,
    include_glmnet_competitors = FALSE,
    nlambda = 10,
    max_iter = 300
  )
  print(out$summary)

  # Example 2: simulation with native ablations but without glmnet competitors.
  out <- run_controlled_simulation(
    nrep = 30,
    K = 5,
    n = 400,
    p = 20,
    rho = 0.3,
    sigma = 1,
    scenario = "feature_weak_heredity",
    design = "balanced",
    eta_grid = c(0.25, 0.5, 0.75),
    include_native_ablations = TRUE,
    include_glmnet_competitors = FALSE,
    nlambda = 25,
    max_iter = 1000
  )
  saveRDS(out, "simulation_feature_weak_heredity_K5_n400_p20_owsmt_fast.rds")
  print(out$summary)
  plot_mse_by_order(out$metrics)
  plot_active_null_mse(out$metrics)
  plot_task_fpr_by_order(out$metrics)
  plot_cell_fpr_by_order(out$metrics)
}
