# ==============================================================================
# MATRIX MF-TPRF
# Monte Carlo: Asymptotic Normality of Pass 2 and Pass 3
# ==============================================================================
#
# Theorem 2(ii): monthly targeted factor, at a fixed date t.
# Theorem 3(ii): U-MIDAS coefficients, for a fixed unit i.
#
# Complete monthly panel, known ranks (1,1) and (1,4), one quarterly proxy.
# The original Pass 1 Monte Carlo is left unchanged.
#
# Run from the replication root:
# source("scripts/02_monte_carlo/04_an_pass2_pass3.R")
#
# Optional: set MF_TPRF_AN_REPS = 100 for a pilot and
# MF_TPRF_AN_WORKERS = 8 for parallel computation.
# Pilot results are saved separately from the 2,000-replication results.
# ==============================================================================


# ==============================================================================
# 1. MONTE CARLO PARAMETERS
# ==============================================================================

library(ggplot2)

seed_population <- 1712
seed_mc <- 2912

B <- as.integer(Sys.getenv("MF_TPRF_AN_REPS", "2000"))
workers <- as.integer(Sys.getenv("MF_TPRF_AN_WORKERS", "8"))

Tq <- 200
T <- 3 * Tq
p1 <- 100
p2 <- 100

# This exercise specialises the estimators to the scalar predictive factor.
r1 <- 1
r2 <- 1
v1 <- 1
v2 <- 4

t_fixed <- 1
i_fixed <- 1

d <- 1.5                        # Variance of the monthly predictive factor
sigma_z <- 0.25
sigma_y <- sqrt(d)              # R^2 = 0.50 in the latent monthly target
delta_r <- 0.30
delta_c <- 0.30

stopifnot(
  !is.na(B), B >= 2L,
  !is.na(workers), workers >= 1L,
  r1 == 1, r2 == 1, v1 == 1, v2 == 4,
  p1 >= r1 + v1, p2 >= r2 + v2,
  t_fixed >= 1L, t_fixed <= T,
  i_fixed >= 1L, i_fixed <= p1
)

scenario_name <- paste0("T", Tq, "_p1", p1, "_p2", p2)
if (B != 2000L) {
  scenario_name <- paste0(scenario_name, "_B", B)
}

path_results_F <- file.path("results", "monte_carlo", "an_pass2",
                            scenario_name)
path_results_theta <- file.path("results", "monte_carlo", "an_pass3",
                                scenario_name)

dir.create(path_results_F, recursive = TRUE, showWarnings = FALSE)
dir.create(path_results_theta, recursive = TRUE, showWarnings = FALSE)


# ==============================================================================
# 2. FIXED POPULATION DESIGN
# ==============================================================================

# Same loading construction and covariance structure as in 03_an_pass1.R.

make_loading_matrix <- function(n, r) {

  A <- matrix(runif(n * r, min = -1, max = 1), nrow = n, ncol = r)
  sqrt(n) * qr.Q(qr(A))[, seq_len(r), drop = FALSE]
}

orthogonalize_loading_matrix <- function(A, B) {

  B_perp <- B - A %*% solve(crossprod(A), crossprod(A, B))
  stopifnot(qr(B_perp)$rank == ncol(B))

  sqrt(nrow(B)) * qr.Q(qr(B_perp))[, seq_len(ncol(B)), drop = FALSE]
}

make_covariance_matrix <- function(n, delta) {

  Sigma <- diag(1, n)
  for (j in seq_len(n - 1L)) {
    Sigma[j, j + 1L] <- delta
    Sigma[j + 1L, j] <- delta
  }

  Sigma
}

set.seed(seed_population)

R0 <- make_loading_matrix(p1, r1)
C0 <- make_loading_matrix(p2, r2)

# A common sign convention for the scalar row and column loadings.
if (R0[1, 1] < 0) R0 <- -R0
if (C0[1, 1] < 0) C0 <- -C0

R0_g <- orthogonalize_loading_matrix(R0, make_loading_matrix(p1, v1))
C0_g <- orthogonalize_loading_matrix(C0, make_loading_matrix(p2, v2))

stopifnot(
  max(abs(crossprod(R0) / p1 - 1)) < 1e-8,
  max(abs(crossprod(C0) / p2 - 1)) < 1e-8,
  max(abs(crossprod(R0_g) / p1 - diag(v1))) < 1e-8,
  max(abs(crossprod(C0_g) / p2 - diag(v2))) < 1e-8,
  max(abs(crossprod(R0, R0_g))) < 1e-8,
  max(abs(crossprod(C0, C0_g))) < 1e-8
)

Sigma_row <- make_covariance_matrix(p1, delta_r)
Sigma_col <- make_covariance_matrix(p2, delta_c)

L_Xi_row <- t(chol(Sigma_row))
L_Xi_col <- t(chol(Sigma_col))


# ==============================================================================
# 3. TRUE COEFFICIENTS AND THEORETICAL ASYMPTOTIC VARIANCES
# ==============================================================================

# Theorem 2(ii)
#
# Omega_F is the variance of R0' Xi_t C0 / sqrt(p1*p2).
# The idiosyncratic covariance is Sigma_col (x) Sigma_row.
# For scalar factors the limiting rotations are signs, so they do not
# change this variance.

Omega_F <- as.numeric(
  (crossprod(R0, Sigma_row %*% R0) / p1) *
  (crossprod(C0, Sigma_col %*% C0) / p2)
)

# Theorem 3(ii)
#
# The latent monthly target is y_it = f_t + sigma_y * eta_it.
# As in the forecasting Monte Carlo, the quarterly target is obtained
# with the Mariano-Murasawa weights (1,2,3,2,1)/3, in reverse time order.
#
# Under serial independence of f_t, the projection on M1, M2 and M3
# has coefficients (1, 2/3, 1/3).
#
# The two factors from the previous quarter remain in the regression
# error. The monthly target innovations also overlap across quarters.

theta0 <- c(intercept = 0, beta1 = 1, beta2 = 2/3, beta3 = 1/3)

# Regressor second moment for w_tau = (1, f_M1, f_M2, f_M3)'.
Q0 <- diag(c(1, d, d, d))

# Population regression error:
# u_i,tau = (2*f_{3tau-3} + f_{3tau-4})/3
#         + sigma_y*(eta_{3tau} + 2*eta_{3tau-1} + 3*eta_{3tau-2}
#                    + 2*eta_{3tau-3} + eta_{3tau-4})/3.
#
# Its variance and lag-one autocovariance follow from the known DGP.
var_u <- (5 * d + 19 * sigma_y^2) / 9
cov_u_lag1 <- 4 * sigma_y^2 / 9

# Long-run covariance of w_tau*u_i,tau.
# The intercept score has a lag-one autocovariance. The slope scores
# have zero lagged covariances under the independent, centred Gaussian
# monthly DGP. Contemporaneous off-diagonal terms are also zero.
Omega_i <- diag(c(var_u + 2 * cov_u_lag1, rep(d * var_u, 3)))

# H0 = diag(1, sign_R*sign_C, sign_R*sign_C, sign_R*sign_C).
# Since Q0 and Omega_i are diagonal, H0 does not change V_theta.
V_theta <- solve(Q0) %*% Omega_i %*% solve(Q0)

stopifnot(Omega_F > 0, all(diag(V_theta) > 0))

design <- list(
  T = T, Tq = Tq, p1 = p1, p2 = p2,
  t_fixed = t_fixed, i_fixed = i_fixed,
  d = d, sigma_y = sigma_y, sigma_z = sigma_z,
  R0 = R0, C0 = C0, R0_g = R0_g, C0_g = C0_g,
  L_Xi_row = L_Xi_row, L_Xi_col = L_Xi_col,
  theta0 = theta0, Omega_F = Omega_F, V_theta = V_theta
)


# ==============================================================================
# 4. ONE MONTE CARLO REPLICATION
# ==============================================================================

run_one_replication <- function(seed, design) {

  set.seed(seed)

  T <- design$T
  Tq <- design$Tq
  p1 <- design$p1
  p2 <- design$p2

  R0 <- design$R0
  C0 <- design$C0
  R0_g <- design$R0_g
  C0_g <- design$C0_g

  # ---------------------------------------------------------------------------
  # 4.1 Monthly factors, quarterly targets and proxy
  # ---------------------------------------------------------------------------

  # Two presample months are needed for the first quarterly target.
  f_all <- stats::rnorm(T + 2L, sd = sqrt(design$d))
  f0 <- f_all[3:(T + 2L)]

  # As in the original AN experiment, irrelevant factors are iid N(0,1).
  G0 <- matrix(stats::rnorm(T * ncol(C0_g)), nrow = T)

  y_month <- matrix(f_all, nrow = T + 2L, ncol = p1) +
    design$sigma_y * matrix(stats::rnorm((T + 2L) * p1),
                            nrow = T + 2L, ncol = p1)

  q_end <- 3L * seq_len(Tq) + 2L

  y <- (y_month[q_end, , drop = FALSE] +
        2 * y_month[q_end - 1L, , drop = FALSE] +
        3 * y_month[q_end - 2L, , drop = FALSE] +
        2 * y_month[q_end - 3L, , drop = FALSE] +
        y_month[q_end - 4L, , drop = FALSE]) / 3

  # Noisy aggregate of country-specific quarterly targets.
  z <- rowMeans(y) + stats::rnorm(Tq, sd = design$sigma_z)

  # ---------------------------------------------------------------------------
  # 4.2 Complete monthly predictor panel
  # ---------------------------------------------------------------------------

  # Each column of X contains vec(X_t), in column-wise order.
  # The matrix structure is restored explicitly when forming the moments.
  X <- matrix(0, nrow = p1 * p2, ncol = T)

  lambda_f <- as.vector(R0 %*% t(C0))
  lambda_g <- kronecker(C0_g, R0_g)

  Lr <- design$L_Xi_row
  Lc <- design$L_Xi_col

  # The Cholesky factors of the tridiagonal covariance matrices are
  # lower bidiagonal. Use their two nonzero diagonals to compute
  # Xi_t = Lr %*% E_t %*% t(Lc) without dense matrix multiplications.
  dr <- diag(Lr)
  dc <- diag(Lc)
  sr <- Lr[cbind(2:p1, seq_len(p1 - 1L))]
  sc <- Lc[cbind(2:p2, seq_len(p2 - 1L))]

  for (t in seq_len(T)) {

    E_t <- matrix(stats::rnorm(p1 * p2), nrow = p1, ncol = p2)

    Xi_left <- dr * E_t
    Xi_left[2:p1, ] <- Xi_left[2:p1, , drop = FALSE] +
      sr * E_t[seq_len(p1 - 1L), , drop = FALSE]

    Xi_t <- sweep(Xi_left, 2L, dc, "*")
    Xi_t[, 2:p2] <- Xi_t[, 2:p2, drop = FALSE] +
      sweep(Xi_left[, seq_len(p2 - 1L), drop = FALSE], 2L, sc, "*")

    X[, t] <- lambda_f * f0[t] +
      as.vector(lambda_g %*% G0[t, ]) + as.vector(Xi_t)
  }

  # ---------------------------------------------------------------------------
  # 4.3 Pass 1: estimate the relevant row and column loading spaces
  # ---------------------------------------------------------------------------

  # Use a common three-month average for all predictors so that the
  # quarterly representation has exactly the same population loadings.
  # M = (1/Tq) sum_tau z_tau * X_quarterly,tau.
  weights <- rep(z / (3 * Tq), each = 3L)
  M <- matrix(X %*% weights, nrow = p1, ncol = p2)

  # The one-proxy, rank-(1,1) case of the original projected estimator.
  S_R_0 <- tcrossprod(M)
  S_C_0 <- crossprod(M)

  R_hat_0 <- sqrt(p1) * eigen(S_R_0, symmetric = TRUE)$vectors[, 1L]
  C_hat_0 <- sqrt(p2) * eigen(S_C_0, symmetric = TRUE)$vectors[, 1L]

  P_C_0 <- tcrossprod(C_hat_0) / p2
  S_R_1 <- M %*% P_C_0 %*% t(M)
  eig_R_1 <- eigen(S_R_1, symmetric = TRUE)
  R_hat_1 <- sqrt(p1) * eig_R_1$vectors[, 1L]

  P_R_1 <- tcrossprod(R_hat_1) / p1
  S_C_1 <- t(M) %*% P_R_1 %*% M
  eig_C_1 <- eigen(S_C_1, symmetric = TRUE)
  C_hat_1 <- sqrt(p2) * eig_C_1$vectors[, 1L]

  # Use the same fixed sign convention for the estimated loadings.
  if (R_hat_1[1L] < 0) R_hat_1 <- -R_hat_1
  if (C_hat_1[1L] < 0) C_hat_1 <- -C_hat_1

  # ---------------------------------------------------------------------------
  # 4.4 The theorem-defined rotations (not least-squares rotations)
  # ---------------------------------------------------------------------------

  # Scalar versions of compute_H_R_theory and compute_H_C_theory
  # in 03_an_pass1.R.
  f_quarterly <- rowMeans(matrix(f0, ncol = 3L, byrow = TRUE))
  A_hat <- mean(z * f_quarterly)

  C_overlap_0 <- sum(C0 * C_hat_0) / p2
  R_overlap_1 <- sum(R0 * R_hat_1) / p1
  C_overlap_1 <- sum(C0 * C_hat_1) / p2

  D_R <- eig_R_1$values[1L] / (p1 * p2)
  D_C <- eig_C_1$values[1L] / (p1 * p2)

  H_R <- A_hat^2 * C_overlap_0^2 * R_overlap_1 / D_R
  H_C <- A_hat^2 * R_overlap_1^2 * C_overlap_1 / D_C

  stopifnot(
    is.finite(H_R), is.finite(H_C),
    D_R > 0, D_C > 0,
    abs(H_R) > 1e-8, abs(H_C) > 1e-8
  )

  # ---------------------------------------------------------------------------
  # 4.5 Pass 2: monthly targeted factors and Theorem 2(ii)
  # ---------------------------------------------------------------------------

  # Bilinear projection R_hat_1' X_t C_hat_1 / (p1*p2).
  loading_hat <- as.vector(outer(R_hat_1, C_hat_1))
  f_hat <- as.vector(crossprod(loading_hat, X)) / (p1 * p2)

  t_fixed <- design$t_fixed
  f_rotated <- f0[t_fixed] / (H_R * H_C)

  error_F <- sqrt(p1 * p2) * (f_hat[t_fixed] - f_rotated)
  Z_F <- error_F / sqrt(design$Omega_F)

  # ---------------------------------------------------------------------------
  # 4.6 Pass 3: U-MIDAS and Theorem 3(ii)
  # ---------------------------------------------------------------------------

  # One row per quarter, with an intercept and the three monthly factors.
  W_hat <- cbind(1, matrix(f_hat, ncol = 3L, byrow = TRUE))
  W0 <- cbind(1, matrix(f0, ncol = 3L, byrow = TRUE))
  y_i <- y[, design$i_fixed]

  fit <- stats::lm.fit(W_hat, y_i)
  fit_oracle <- stats::lm.fit(W0, y_i)

  stopifnot(fit$rank == 4L, fit_oracle$rank == 4L)

  theta_hat <- as.numeric(fit$coefficients)
  theta_oracle <- as.numeric(fit_oracle$coefficients)

  # Equation (17): intercept unchanged, slopes multiplied by H_R*H_C.
  rotation <- c(1, rep(H_R * H_C, 3L))
  theta_dagger <- rotation * design$theta0

  error_theta <- sqrt(Tq) * (theta_hat - theta_dagger)
  Z_theta <- error_theta / sqrt(diag(design$V_theta))

  # Infeasible estimator using the true factors, for comparison only.
  # This is not used to centre the feasible estimator.
  oracle_gap <- sqrt(Tq) * (theta_hat - rotation * theta_oracle)

  result <- c(
    factor = Z_F,
    intercept = unname(Z_theta[1L]),
    beta1 = unname(Z_theta[2L]),
    beta2 = unname(Z_theta[3L]),
    beta3 = unname(Z_theta[4L]),
    H_R = H_R,
    H_C = H_C,
    gap_intercept = unname(oracle_gap[1L]),
    gap_beta1 = unname(oracle_gap[2L]),
    gap_beta2 = unname(oracle_gap[3L]),
    gap_beta3 = unname(oracle_gap[4L])
  )

  stopifnot(all(is.finite(result)))
  result
}

# The replication function uses only base R and stats, and all its
# inputs are in 'design'. This also makes it portable to Windows workers.
environment(run_one_replication) <- baseenv()


# ==============================================================================
# 5. MONTE CARLO LOOP
# ==============================================================================

# Fix the seeds before parallelisation, so the results do not depend
# on the number of workers.
set.seed(seed_mc)
seeds <- sample.int(.Machine$integer.max, B)

run_monte_carlo <- function(seeds, design, workers) {

  workers <- min(workers, length(seeds))
  out <- vector("list", length(seeds))

  if (workers > 1L) {

    cl <- parallel::makeCluster(workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)

  }

  # Process small batches to report progress and avoid large transfers.
  batches <- split(seq_along(seeds),
                   ceiling(seq_along(seeds) / max(10L, workers)))

  for (idx in batches) {

    if (workers == 1L) {
      out[idx] <- lapply(seeds[idx], run_one_replication, design = design)
    } else {
      out[idx] <- parallel::parLapply(cl, seeds[idx], run_one_replication,
                                      design = design)
    }

    message("AN Pass 2 and 3: ", max(idx), " / ", length(seeds))
  }

  do.call(rbind, out)
}

message("Monthly observations: ", T, " | Quarterly observations: ", Tq)
message("Replications: ", B, " | Workers: ", min(B, workers))

results_mc <- run_monte_carlo(seeds, design, workers)

Z_F <- results_mc[, "factor"]
Z_theta <- results_mc[, c("intercept", "beta1", "beta2", "beta3"),
                      drop = FALSE]

# Standardisation uses the theoretical variances above, not the
# empirical mean or variance of the Monte Carlo draws.
Z_all <- cbind(factor = Z_F, Z_theta)

summary_mc <- data.frame(
  parameter = colnames(Z_all),
  mean = colMeans(Z_all),
  sd = apply(Z_all, 2L, sd),
  q025 = apply(Z_all, 2L, quantile, probs = 0.025),
  q975 = apply(Z_all, 2L, quantile, probs = 0.975),
  coverage_95 = colMeans(abs(Z_all) <= qnorm(0.975)),
  row.names = NULL
)

print(summary_mc, digits = 4)

write.csv(summary_mc[1L, , drop = FALSE],
          file.path(path_results_F, "summary.csv"), row.names = FALSE)
write.csv(summary_mc[-1L, , drop = FALSE],
          file.path(path_results_theta, "summary.csv"), row.names = FALSE)

saveRDS(list(Z = Z_F, design = design, seeds = seeds, B = B,
             rotations = results_mc[, c("H_R", "H_C"), drop = FALSE]),
        file.path(path_results_F, "monte_carlo.rds"))

saveRDS(list(Z = Z_theta, design = design, Q0 = Q0, Omega_i = Omega_i,
             seeds = seeds, B = B,
             oracle_gap = results_mc[, 8:11, drop = FALSE],
             rotations = results_mc[, c("H_R", "H_C"), drop = FALSE]),
        file.path(path_results_theta, "monte_carlo.rds"))


# ==============================================================================
# 6. HISTOGRAMS AND NORMAL Q-Q PLOTS
# ==============================================================================

save_an_figures <- function(Z, path_results) {

  dir.create(path_results, recursive = TRUE, showWarnings = FALSE)

  plot_data <- data.frame(Z = as.numeric(Z))

  theme_mc <- theme_minimal(base_size = 13) +
    theme(
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10.5),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey90", linewidth = 0.35)
    )

  p_hist <- ggplot(plot_data, aes(x = Z)) +
    geom_histogram(aes(y = after_stat(density)),
                   bins = min(100L, max(10L, ceiling(sqrt(length(Z))))),
                   fill = "#B8C4CE", colour = "white", linewidth = 0.35) +
    stat_function(fun = dnorm, colour = "#17365D", linewidth = 1.15) +
    geom_vline(xintercept = 0, colour = "grey45", linewidth = 0.45) +
    geom_vline(xintercept = qnorm(c(0.025, 0.975)),
               colour = "#A63D40", linetype = "dashed", linewidth = 0.75) +
    labs(x = "Standardized estimation error", y = "Density") +
    theme_mc

  p_qq <- ggplot(plot_data, aes(sample = Z)) +
    stat_qq(colour = "#394B59", size = 1.5, alpha = 0.70) +
    # Fixed N(0,1) reference line, not a line fitted to the simulated draws.
    geom_abline(intercept = 0, slope = 1,
                colour = "#A63D40", linewidth = 0.95) +
    labs(x = "Theoretical normal quantiles", y = "Monte Carlo quantiles") +
    theme_mc

  for (ext in c("png", "pdf")) {

    ggsave(file.path(path_results,
                     paste0("histogram_standardized_error.", ext)),
           plot = p_hist, width = 8, height = 5.5, dpi = 320, bg = "white")

    ggsave(file.path(path_results,
                     paste0("qqplot_standardized_error.", ext)),
           plot = p_qq, width = 8, height = 5.5, dpi = 320, bg = "white")
  }
}

save_an_figures(Z_F, file.path(path_results_F, "targeted_factor"))

for (parameter in colnames(Z_theta)) {
  save_an_figures(Z_theta[, parameter],
                  file.path(path_results_theta, parameter))
}

message("AN Pass 2 results: ", path_results_F)
message("AN Pass 3 results: ", path_results_theta)
