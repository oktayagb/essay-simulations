###############################################################################
#  Stratified Knot Boulevard for Cubic Smoothing Splines
#  Numerical experiments for Cambridge Part III essay #63
#
#  Run with:
#     Rscript run_all_experiments.R
#
#  Place this script in the same folder as honestRpart.R from
#     https://github.com/siriuz42/boulevard
#  (or set BOULEVARD_REPO_DIR below to its location).
#
#  Required packages:
#     splines (base R)         Matrix (base R)
#     rpart, treeClust, plotrix    (for tree Boulevard, Exp 2 only)
#     randomForest                  (for RF baseline, Exp 2 only)
#  Install:  install.packages(c("rpart","treeClust","plotrix","randomForest"))
#
#  Outputs (in current working directory):
#     exp1_clt_results.rds          fig_exp1_kde.pdf  fig_exp1_qq.pdf
#     exp2_comparison_results.rds   fig_exp2_mse.pdf
#     exp3_noise_results.rds        fig_exp3_noise.pdf
#     exp4_rate_results.rds         fig_exp4_rate.pdf
#     summary_tables.txt            (LaTeX-ready tables)
###############################################################################

# -- USER CONFIG --------------------------------------------------------------
# Auto-detect: if launched from SLIP/, look in boulevard/; if from boulevard/, look in .
BOULEVARD_REPO_DIR <- {
  if (file.exists("honestRpart.R")) "."
  else if (file.exists("boulevard/honestRpart.R")) "boulevard"
  else "."  # will trigger the warning below
}
RUN_EXP1 <- FALSE                   # CLT + coverage (no extra deps)
RUN_EXP2 <- TRUE                    # Spline vs Tree vs RF (needs honestRpart.R)
RUN_EXP3 <- TRUE                    # Noise robustness (no extra deps)
RUN_EXP4 <- TRUE                    # Rate sensitivity (no extra deps)
GLOBAL_SEED <- 63                  # essay number
# -----------------------------------------------------------------------------

suppressMessages({
  library(splines)
  library(Matrix)
})

# Load tree Boulevard if available and Exp 2 is requested.
HAS_TREE_BLV <- FALSE
HAS_RF <- FALSE
if (RUN_EXP2) {
  honest_path <- file.path(BOULEVARD_REPO_DIR, "honestRpart.R")
  tree_ok <- tryCatch({
    suppressMessages({
      library(rpart)
      library(treeClust)
      library(plotrix)
    })
    if (!file.exists(honest_path)) stop("honestRpart.R not found at ", honest_path)
    source(honest_path)
    TRUE
  }, error = function(e) {
    cat("WARNING: could not load tree Boulevard:", conditionMessage(e), "\n")
    cat("         Exp 2 will skip the tree comparison.\n")
    FALSE
  })
  HAS_TREE_BLV <- tree_ok

  rf_ok <- tryCatch({
    suppressMessages(library(randomForest))
    TRUE
  }, error = function(e) {
    cat("WARNING: randomForest not available, Exp 2 will skip the RF baseline.\n")
    FALSE
  })
  HAS_RF <- rf_ok
}

###############################################################################
#  Cubic Spline Boulevard (the algorithm of the essay)
###############################################################################

build_design <- function(x, K) {
  bs(x, knots = K, degree = 3, intercept = TRUE, Boundary.knots = c(0, 1))
}

build_penalty <- function(K) {
  full_knots    <- c(0, 0, 0, 0, K, 1, 1, 1, 1)
  p             <- length(K) + 4
  unique_breaks <- sort(unique(c(0, K, 1)))
  n_seg         <- length(unique_breaks) - 1
  Omega         <- matrix(0, p, p)
  gl_nodes      <- c(-0.9061798459, -0.5384693101, 0, 0.5384693101, 0.9061798459)
  gl_weights    <- c(0.2369268851,  0.4786286705,  0.5688888889,
                     0.4786286705,  0.2369268851)
  for (s in 1:n_seg) {
    a <- unique_breaks[s]; b <- unique_breaks[s + 1]
    t_pts <- 0.5 * (b - a) * gl_nodes   + 0.5 * (a + b)
    w_pts <- 0.5 * (b - a) * gl_weights
    Bpp <- splineDesign(knots = full_knots, x = t_pts, ord = 4,
                        derivs = rep(2, length(t_pts)))
    Omega <- Omega + t(Bpp) %*% (w_pts * Bpp)
  }
  Omega
}

sample_stratified_knots <- function(k_n) {
  # Essay Sec 4.1: draw xi_j ~ Uniform(I_j^o), with I_j^o = [(3j-2)/(3 k_n), (3j-1)/(3 k_n)]
  # the middle third of I_j = [(j-1)/k_n, j/k_n].  This gives Delta_min >= 2/(3 k_n)
  # and Delta_max <= 4/(3 k_n) deterministically, so mesh-ratio <= 2 a.s.
  strata_left <- (0:(k_n - 1)) / k_n
  knots <- strata_left + (1 + runif(k_n)) / (3 * k_n)
  knots <- pmin(pmax(knots, 1e-6), 1 - 1e-6)
  sort(knots)
}

solve_robust <- function(M, ridge_rel = 1e-10) {
  diag_max <- max(abs(diag(M)))
  out <- tryCatch(solve(M + ridge_rel * diag_max * diag(nrow(M))),
                  error = function(e) NULL)
  if (is.null(out)) {
    out <- tryCatch(solve(M + 1e-6 * diag_max * diag(nrow(M))),
                    error = function(e) NULL)
  }
  if (is.null(out)) {
    out <- tryCatch(solve(M + 1e-3 * diag_max * diag(nrow(M))),
                    error = function(e) MASS::ginv(M))
  }
  out
}

# Main routine.  When compute_var=TRUE, also accumulates S_hat (n x n) and
# k_hat (ntest x n) for variance estimation.  When track_test_mse=TRUE,
# computes test MSE at each iteration b (against the rescaled prediction).
sk_boulevard <- function(x, y, k_n, mu, lambda, B, x_test,
                         y_test = NULL,
                         compute_var = FALSE,
                         track_test_mse = FALSE) {

  n     <- length(y)
  ntest <- length(x_test)
  Y_hat <- rep(0, n)
  f_test <- rep(0, ntest)
  test_mse <- if (track_test_mse) numeric(B) else NULL
  S_hat_sum <- if (compute_var) matrix(0, n, n) else NULL
  k_hat_sum <- if (compute_var) matrix(0, ntest, n) else NULL

  for (b in 1:B) {
    K_b <- sample_stratified_knots(k_n)
    X_K <- build_design(x, K_b)
    Omega_K <- build_penalty(K_b)
    M <- crossprod(X_K) + mu * Omega_K
    M_inv <- solve_robust(M)
    X_test_design <- build_design(x_test, K_b)

    z <- y - Y_hat
    Minv_XtZ <- as.vector(M_inv %*% (t(X_K) %*% z))
    t_b_train <- as.vector(X_K %*% Minv_XtZ)
    t_b_test  <- as.vector(X_test_design %*% Minv_XtZ)

    Y_hat  <- (1 - 1/b) * Y_hat  + (lambda / b) * t_b_train
    f_test <- (1 - 1/b) * f_test + (lambda / b) * t_b_test

    if (compute_var) {
      XK_Minv     <- X_K %*% M_inv
      Xtest_Minv  <- X_test_design %*% M_inv
      S_hat_sum   <- S_hat_sum + tcrossprod(XK_Minv, X_K)
      k_hat_sum   <- k_hat_sum + tcrossprod(Xtest_Minv, X_K)
    }

    if (track_test_mse) {
      rescaled <- (1 + lambda) / lambda * f_test
      test_mse[b] <- mean((rescaled - y_test)^2)
    }
  }

  out <- list(f_test = f_test, Y_hat = Y_hat,
              test_mse = test_mse, n = n, lambda = lambda)
  if (compute_var) {
    out$S_hat <- S_hat_sum / B
    out$k_hat <- k_hat_sum / B
  }
  out
}

estimate_variance <- function(blv) {
  n <- blv$n; lambda <- blv$lambda
  R <- solve_robust(diag(n) / lambda + blv$S_hat)
  r_n_mat <- blv$k_hat %*% R
  list(r_norms = sqrt(rowSums(r_n_mat^2)),
       df      = sum(diag(blv$S_hat %*% R)))
}

estimate_sigma2 <- function(y, f_train_rescaled, df_eff) {
  # Essay Sec 5.7: sigma_eps^2 = (1/(n - df^dagger)) * sum_i (y_i - (1+lambda)/lambda * f_dagger(x_i))^2.
  # Pass the *rescaled* training prediction (1+lambda)/lambda * Y_hat, which is consistent for f.
  sum((y - f_train_rescaled)^2) / (length(y) - df_eff)
}

###############################################################################
#  Experiment 1: CLT verification + coverage
###############################################################################

run_experiment_1 <- function() {
  cat("\n##########################################################\n")
  cat("# Experiment 1: CLT verification and coverage\n")
  cat("##########################################################\n\n")

  set.seed(GLOBAL_SEED)

  n         <- 1000
  k_n       <- ceiling(n^(2/5))
  mu        <- n^(-4/5)
  lambda    <- 0.8
  B         <- 1000
  M_reps    <- 500
  sigma_eps <- 1.0
  f         <- function(x) sin(2 * pi * x) + 0.3 * x^2
  # Dense boundary probe (26 pts): 5 near 0, 19 interior (0.05-step grid), 4 near 1.
  # Goal: empirically detect whether coverage actually degrades near 0/1
  # or whether the theoretical interior restriction x in [c, 1-c] is conservative.
  x_test <- c(0.001, 0.005, 0.01, 0.02, 0.05,
              seq(0.10, 0.90, by = 0.05),
              0.95, 0.98, 0.99, 0.995)
  x_test <- sort(unique(x_test))
  ntest  <- length(x_test)

  cat("Config: n=", n, " k_n=", k_n, " mu=", round(mu, 5),
      " lambda=", lambda, " B=", B, " reps=", M_reps, "\n\n", sep="")

  # ----- pilot for theoretical variance -----
  cat("Pilot run (B=2000) for variance estimation...\n")
  x_pilot <- runif(n)
  y_pilot <- f(x_pilot) + rnorm(n, sd = sigma_eps)
  t1 <- Sys.time()
  blv_pilot <- sk_boulevard(x_pilot, y_pilot, k_n, mu, lambda, B = 2000,
                            x_test, compute_var = TRUE)
  varest <- estimate_variance(blv_pilot)
  r_norms <- varest$r_norms
  df_eff  <- varest$df
  # Use the rescaled training prediction (1+lambda)/lambda * Y_hat as f_dagger estimate (essay Sec 5.7).
  pilot_train_rescaled <- (1+lambda)/lambda * blv_pilot$Y_hat
  sigma2_hat <- estimate_sigma2(y_pilot, pilot_train_rescaled, df_eff)
  # CI use sqrt(sigma2_hat) (data-driven), as would happen on real data.
  theo_sd <- (1+lambda)/lambda * sqrt(sigma2_hat) * r_norms
  cat(sprintf("  Pilot done in %.1f s\n",
              as.numeric(difftime(Sys.time(), t1, units = "secs"))))
  cat("  ||r_n||_2 :", round(r_norms, 5), "\n")
  cat("  df_eff   :", round(df_eff, 2), "\n")
  cat("  sigma2_hat:", round(sigma2_hat, 4), " (true ", sigma_eps^2, ")\n")
  cat("  theo SD  :", round(theo_sd, 5), "\n\n")

  # ----- M repetitions -----
  cat("Running", M_reps, "reps...\n")
  f_hat_mat <- matrix(0, M_reps, ntest)
  t_start <- Sys.time()
  for (m in 1:M_reps) {
    if (m %% 50 == 0) {
      elapsed <- as.numeric(difftime(Sys.time(), t_start, units="secs"))
      eta     <- elapsed * (M_reps - m) / m
      cat(sprintf("  rep %d/%d  (elapsed %.0f s, ETA %.0f s)\n",
                  m, M_reps, elapsed, eta))
    }
    x_m <- runif(n)
    y_m <- f(x_m) + rnorm(n, sd = sigma_eps)
    blv_m <- sk_boulevard(x_m, y_m, k_n, mu, lambda, B, x_test,
                          compute_var = FALSE)
    f_hat_mat[m, ] <- blv_m$f_test
  }
  t_total <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))
  cat(sprintf("Total: %.1f s (%.1f min)\n\n", t_total, t_total/60))

  # ----- analysis -----
  f_rescaled_mat <- (1+lambda)/lambda * f_hat_mat

  results_table <- data.frame(
    x              = x_test,
    true_f         = f(x_test),
    mean_rescaled  = colMeans(f_rescaled_mat),
    sd_empirical   = apply(f_rescaled_mat, 2, sd),
    sd_theoretical = theo_sd
  )
  cat("Empirical vs theoretical:\n"); print(round(results_table, 5))

  ks_results <- data.frame(x = x_test, ks_stat = NA, p_value = NA)
  for (j in 1:ntest) {
    std_preds <- (f_hat_mat[, j] - mean(f_hat_mat[, j])) / sd(f_hat_mat[, j])
    kt <- suppressWarnings(ks.test(std_preds, "pnorm"))
    ks_results$ks_stat[j] <- kt$statistic
    ks_results$p_value[j] <- kt$p.value
  }
  cat("\nKS tests vs N(0,1):\n"); print(round(ks_results, 4))

  cov_results <- data.frame(x = x_test, coverage = NA)
  for (j in 1:ntest) {
    ci_half <- 1.96 * theo_sd[j]
    centers <- (1+lambda)/lambda * f_hat_mat[, j]
    cov_results$coverage[j] <- mean(abs(centers - f(x_test[j])) <= ci_half)
  }
  cat("\n95% CI coverage:\n"); print(round(cov_results, 4))

  # ----- save -----
  saveRDS(list(
    f_hat_mat      = f_hat_mat,
    f_rescaled_mat = f_rescaled_mat,
    results_table  = results_table,
    ks_results     = ks_results,
    cov_results    = cov_results,
    theo_sd        = theo_sd, r_norms = r_norms,
    sigma2_hat     = sigma2_hat, df_eff = df_eff,
    config = list(n = n, k_n = k_n, mu = mu, lambda = lambda,
                  B = B, M_reps = M_reps,
                  f_form = "sin(2*pi*x)+0.3*x^2",
                  sigma_eps = sigma_eps, x_test = x_test)
  ), file = "exp1_clt_results.rds")
  cat("\nSaved exp1_clt_results.rds\n")

  # ----- plots -----
  # KDE: pick 5 representative points (2 left-boundary, 1 center, 2 right-boundary).
  pdf("fig_exp1_kde.pdf", width = 8, height = 5)
  xx <- seq(-4, 4, length.out = 500)
  kde_idx <- match(c(0.005, 0.10, 0.50, 0.90, 0.995), x_test)
  kde_idx <- kde_idx[!is.na(kde_idx)]
  kde_cols <- c("red", "orange", "darkgreen", "blue", "purple")[seq_along(kde_idx)]
  plot(xx, dnorm(xx), type = "l", lwd = 2.5, col = "black",
       xlab = "Standardized prediction", ylab = "Density",
       main = sprintf("Exp 1: empirical density (n=%d, B=%d, M=%d)",
                      n, B, M_reps),
       ylim = c(0, 0.5))
  for (k in seq_along(kde_idx)) {
    j <- kde_idx[k]
    std_preds <- (f_hat_mat[, j] - mean(f_hat_mat[, j])) / sd(f_hat_mat[, j])
    lines(density(std_preds, bw = 0.2), col = kde_cols[k], lwd = 1.8)
  }
  legend("topright",
         legend = c("N(0,1)", sprintf("x = %.2f", x_test[kde_idx])),
         col    = c("black", kde_cols),
         lwd    = c(2.5, rep(1.8, length(kde_idx))), bty = "n")
  dev.off()

  # QQ: auto grid for variable ntest (26 -> 5x6, 13 -> 3x5).
  qq_ncol <- ceiling(sqrt(ntest * 6/5))
  qq_nrow <- ceiling(ntest / qq_ncol)
  pdf("fig_exp1_qq.pdf", width = 2.4 * qq_ncol, height = 2.0 * qq_nrow)
  par(mfrow = c(qq_nrow, qq_ncol), mar = c(3.5, 3.5, 2, 1))
  for (j in 1:ntest) {
    std_preds <- (f_hat_mat[, j] - mean(f_hat_mat[, j])) / sd(f_hat_mat[, j])
    qqnorm(std_preds, main = sprintf("x = %.3f", x_test[j]),
           pch = 20, cex = 0.5)
    qqline(std_preds, col = "red", lwd = 1.5)
  }
  dev.off()

  # Boundary diagnostic: 3 panels.
  #   (a) coverage and KS p-value vs x (linear scale)
  #   (b) SD theo vs x (exposes the boundary inflation directly)
  #   (c) coverage zoom on [0, 0.1] and [0.9, 1] using log of distance-to-boundary
  pdf("fig_exp1_boundary.pdf", width = 12, height = 8)
  par(mfrow = c(2, 2), mar = c(4, 4, 3, 4))

  # Panel (a): coverage + KS p-value vs x, full range
  plot(x_test, cov_results$coverage, type = "b", pch = 19, col = "blue",
       ylim = c(0.80, 1.0), xlab = "Test point x", ylab = "Coverage (95% nominal)",
       main = sprintf("Coverage + KS vs x  (n=%d, M=%d)", n, M_reps))
  abline(h = 0.95, lty = 2, col = "gray")
  par(new = TRUE)
  plot(x_test, ks_results$p_value, type = "b", pch = 17, col = "red",
       ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
  axis(side = 4, col = "red", col.axis = "red")
  mtext("KS p-value", side = 4, line = 2.5, col = "red")
  legend("bottomright", legend = c("Coverage", "KS p-value", "Nominal 0.95"),
         col = c("blue", "red", "gray"), pch = c(19, 17, NA),
         lty = c(1, 1, 2), bty = "n", cex = 0.85)

  # Panel (b): SD theo vs x, full range
  plot(x_test, results_table$sd_theoretical, type = "b", pch = 19, col = "darkgreen",
       xlab = "Test point x", ylab = "Theoretical SD",
       main = "Theoretical SD vs x  (boundary inflation)")
  points(x_test, results_table$sd_empirical, pch = 4, col = "purple")
  legend("top", legend = c("SD theo", "SD emp"),
         col = c("darkgreen", "purple"), pch = c(19, 4), bty = "n", cex = 0.85)

  # Panel (c): coverage zoom near left boundary, log scale on x
  left_idx  <- which(x_test <= 0.10)
  if (length(left_idx) >= 3) {
    plot(x_test[left_idx], cov_results$coverage[left_idx], type = "b",
         pch = 19, col = "blue", log = "x",
         ylim = c(0.80, 1.0), xlab = "x (log scale)", ylab = "Coverage",
         main = "Left boundary zoom  (x in [0, 0.1])")
    abline(h = 0.95, lty = 2, col = "gray")
  } else { plot.new(); title("(too few left-boundary points)") }

  # Panel (d): coverage zoom near right boundary, log of (1 - x)
  right_idx <- which(x_test >= 0.90)
  if (length(right_idx) >= 3) {
    plot(1 - x_test[right_idx], cov_results$coverage[right_idx], type = "b",
         pch = 19, col = "blue", log = "x",
         ylim = c(0.80, 1.0), xlab = "1 - x (log scale)", ylab = "Coverage",
         main = "Right boundary zoom  (x in [0.9, 1])")
    abline(h = 0.95, lty = 2, col = "gray")
  } else { plot.new(); title("(too few right-boundary points)") }

  dev.off()

  cat("Saved fig_exp1_kde.pdf, fig_exp1_qq.pdf, fig_exp1_boundary.pdf\n")

  invisible(list(results_table = results_table,
                 ks_results = ks_results,
                 cov_results = cov_results))
}

###############################################################################
#  Experiment 2: SK Boulevard vs Tree Boulevard vs Random Forest
###############################################################################

run_experiment_2 <- function() {
  cat("\n##########################################################\n")
  cat("# Experiment 2: Method comparison (Spline vs Tree vs RF)\n")
  cat("##########################################################\n\n")

  if (!HAS_TREE_BLV && !HAS_RF) {
    cat("Neither tree Boulevard nor RF is available; skipping Exp 2.\n")
    return(invisible(NULL))
  }

  set.seed(GLOBAL_SEED + 1)

  n      <- 500
  n_test <- 200
  M_reps <- 50
  B      <- 500
  lambda <- 0.8

  # spline params
  k_n <- ceiling(n^(2/5))
  mu  <- n^(-4/5)

  cat("Config: n_train=", n, " n_test=", n_test, " M=", M_reps,
      " B=", B, " lambda=", lambda, "\n",
      "Spline: k_n=", k_n, " mu=", round(mu, 5), "\n\n", sep="")

  # Four regularity regimes:
  #   smooth   : C^infty, oscillatory  (favors splines)
  #   c2       : C^infty, no oscillation, shallow (intermediate)
  #   singular : Lipschitz with kink at 0.5 (intermediate, fragile for trees)
  #   step     : discontinuous (favors trees)
  f_smooth   <- function(x) sin(2 * pi * x) + 0.3 * x^2
  f_c2       <- function(x) (x - 0.5)^3
  f_singular <- function(x) abs(x - 0.5)^1.5
  f_step     <- function(x) as.numeric(x > 0.4) + 0.5 * as.numeric(x > 0.7)

  functions <- list(
    smooth   = list(f = f_smooth,   name = "f_smooth: sin(2 pi x) + 0.3 x^2"),
    c2       = list(f = f_c2,       name = "f_c2: (x-0.5)^3"),
    singular = list(f = f_singular, name = "f_singular: |x-0.5|^{1.5}"),
    step     = list(f = f_step,     name = "f_step: 1{x>0.4}+0.5*1{x>0.7}")
  )

  methods <- c()
  if (TRUE)         methods <- c(methods, "spline")
  if (HAS_TREE_BLV) methods <- c(methods, "tree")
  if (HAS_RF)       methods <- c(methods, "rf")

  n_func   <- length(functions)
  n_method <- length(methods)
  results  <- array(NA, dim = c(n_func, n_method, M_reps, B))
  dimnames(results) <- list(names(functions), methods, NULL, NULL)

  for (fi in seq_along(functions)) {
    fname <- names(functions)[fi]
    f     <- functions[[fi]]$f
    cat("=== Function:", functions[[fi]]$name, "===\n")

    for (m in 1:M_reps) {
      verbose_rep <- (m %% 10 == 0) || (m == 1)
      if (verbose_rep) cat(sprintf("  rep %d/%d ", m, M_reps))
      x      <- runif(n)
      y      <- f(x) + rnorm(n)
      x_test <- runif(n_test)
      y_test <- f(x_test) + rnorm(n_test)

      # SK Boulevard ------
      t1 <- Sys.time()
      sp <- sk_boulevard(x, y, k_n, mu, lambda, B, x_test,
                         y_test = y_test,
                         compute_var = FALSE,
                         track_test_mse = TRUE)
      results[fi, "spline", m, ] <- sp$test_mse
      if (verbose_rep) cat(sprintf("[sp %.1fs] ",
                  as.numeric(difftime(Sys.time(), t1, units="secs"))))

      # Tree Boulevard ------
      if (HAS_TREE_BLV) {
        t1 <- Sys.time()
        tr <- tryCatch({
          X1 <- matrix(x, ncol = 1)
          X1t <- matrix(x_test, ncol = 1)
          # ZH's boulevard prints "Training Iteration:" every 50; suppress.
          out <- capture.output(
            blv <- boulevard(X1, y, ntree = B, lambda = lambda,
                             subsample = 0.8, leaf.size = 5,
                             xtest = X1t, ytest = y_test,
                             method = "random")
          )
          # blv$testmse is already rescaled MSE per iteration
          blv$testmse
        }, error = function(e) {
          cat("[tree FAILED]")
          rep(NA_real_, B)
        })
        if (length(tr) >= B) results[fi, "tree", m, ] <- tr[1:B]
        else if (length(tr) > 0) results[fi, "tree", m, 1:length(tr)] <- tr
        if (verbose_rep) cat(sprintf("[tr %.1fs] ",
                    as.numeric(difftime(Sys.time(), t1, units="secs"))))
      }

      # Random Forest ------
      if (HAS_RF) {
        t1 <- Sys.time()
        rf_out <- tryCatch({
          X1 <- data.frame(x = x)
          X1t <- data.frame(x = x_test)
          rf <- randomForest(x = X1, y = y, xtest = X1t, ytest = y_test,
                             ntree = B)
          # rf$test$mse is per ntree; recompute carefully.
          # randomForest returns mse per tree count (length=ntree).
          rf$test$mse
        }, error = function(e) {
          cat("[rf FAILED]")
          rep(NA_real_, B)
        })
        if (length(rf_out) >= B) results[fi, "rf", m, ] <- rf_out[1:B]
        else if (length(rf_out) > 0) results[fi, "rf", m, 1:length(rf_out)] <- rf_out
        if (verbose_rep) cat(sprintf("[rf %.1fs]",
                    as.numeric(difftime(Sys.time(), t1, units="secs"))))
      }

      if (verbose_rep) cat("\n")
    }
  }

  # Pairwise Wilcoxon signed-rank tests on final test MSE.
  # results[fi, mth, m, B] is the test MSE at iteration B for rep m.
  cat("\nPairwise Wilcoxon signed-rank tests on test MSE at b = B:\n")
  wilcox_pvals <- list()
  for (fi in seq_along(functions)) {
    fname <- names(functions)[fi]
    method_pairs <- combn(methods, 2, simplify = FALSE)
    pvals_fn <- list()
    for (pair in method_pairs) {
      a <- results[fi, pair[1], , B]
      b <- results[fi, pair[2], , B]
      a <- a[is.finite(a)]; b <- b[is.finite(b)]
      pkey <- paste(pair, collapse = "_vs_")
      if (length(a) >= 5 && length(b) >= 5) {
        # paired test (each rep gives both methods)
        valid <- is.finite(results[fi, pair[1], , B]) & is.finite(results[fi, pair[2], , B])
        a_p <- results[fi, pair[1], valid, B]
        b_p <- results[fi, pair[2], valid, B]
        wt <- suppressWarnings(wilcox.test(a_p, b_p, paired = TRUE))
        med_diff <- median(a_p - b_p)
        pvals_fn[[pkey]] <- list(p = wt$p.value, median_diff = med_diff,
                                 mean_a = mean(a_p), mean_b = mean(b_p),
                                 n = length(a_p))
        cat(sprintf("  %-20s %s : p=%.4f, median(a-b)=%+.4f, mean(a)=%.4f, mean(b)=%.4f\n",
                    fname, pkey, wt$p.value, med_diff, mean(a_p), mean(b_p)))
      } else {
        pvals_fn[[pkey]] <- NULL
      }
    }
    wilcox_pvals[[fname]] <- pvals_fn
  }

  # Save
  saveRDS(list(
    results = results, methods = methods,
    functions = sapply(functions, function(x) x$name),
    wilcox_pvals = wilcox_pvals,
    config = list(n = n, n_test = n_test, M_reps = M_reps, B = B,
                  lambda = lambda, k_n = k_n, mu = mu)
  ), file = "exp2_comparison_results.rds")
  cat("\nSaved exp2_comparison_results.rds\n")

  # Plots: auto-grid for n_func panels
  plot_ncol <- min(n_func, 2)
  plot_nrow <- ceiling(n_func / plot_ncol)
  pdf("fig_exp2_mse.pdf", width = 6 * plot_ncol, height = 4.0 * plot_nrow)
  par(mfrow = c(plot_nrow, plot_ncol), mar = c(4, 4, 3, 1))
  cols <- c(spline = "red", tree = "blue", rf = "darkgreen")
  ltys <- c(spline = 1,     tree = 2,      rf = 3)

  for (fi in seq_along(functions)) {
    mse_curves <- apply(results[fi, , , , drop = FALSE], c(2, 4),
                        function(z) mean(z, na.rm = TRUE))
    valid_b <- 50:B
    yvals <- as.vector(mse_curves[, valid_b])
    yvals <- yvals[is.finite(yvals)]
    if (length(yvals) == 0) next
    ymin <- min(yvals) * 0.9
    ymax <- quantile(yvals, 0.95) * 1.1
    plot(NA, xlim = c(50, B), ylim = c(ymin, ymax),
         xlab = "Ensemble size b", ylab = "Test MSE",
         main = functions[[fi]]$name, cex.main = 0.9)
    for (mth in methods) {
      lines(1:B, mse_curves[mth, ], col = cols[mth], lty = ltys[mth], lwd = 2)
    }
    legend("topright", legend = methods,
           col = cols[methods], lty = ltys[methods], lwd = 2, bty = "n")
  }
  dev.off()
  cat("Saved fig_exp2_mse.pdf\n")

  # Final MSE table at b = B
  final_mse <- apply(results[, , , B, drop = FALSE], c(1, 2),
                     function(z) mean(z, na.rm = TRUE))
  final_sd  <- apply(results[, , , B, drop = FALSE], c(1, 2),
                     function(z) sd(z, na.rm = TRUE))
  cat("\nFinal Test MSE at b=", B, " (mean over reps):\n", sep="")
  print(round(final_mse, 4))
  cat("\nSDs:\n"); print(round(final_sd, 4))

  invisible(list(final_mse = final_mse, final_sd = final_sd))
}

###############################################################################
#  Experiment 3: Robustness of CLT to noise distribution
###############################################################################

run_experiment_3 <- function() {
  cat("\n##########################################################\n")
  cat("# Experiment 3: Noise robustness (different error distributions)\n")
  cat("##########################################################\n\n")

  set.seed(GLOBAL_SEED + 2)

  n         <- 500
  k_n       <- ceiling(n^(2/5))
  mu        <- n^(-4/5)
  lambda    <- 0.8
  B         <- 500
  M_reps    <- 200
  f         <- function(x) sin(2 * pi * x) + 0.3 * x^2
  # 5 test points: 1 left-boundary, 3 interior, 1 right-boundary.
  # Lets us verify CLT robustness at boundary points under non-Gaussian noise.
  x_test    <- c(0.05, 0.25, 0.50, 0.75, 0.95)
  ntest     <- length(x_test)

  noise_distributions <- list(
    gaussian = list(name = "N(0,1)",
                    sampler = function(n) rnorm(n),
                    sigma2 = 1),
    uniform  = list(name = "Unif[-sqrt(3), sqrt(3)]",
                    sampler = function(n) runif(n, -sqrt(3), sqrt(3)),
                    sigma2 = 1),
    bimodal  = list(name = "+/- 1",
                    sampler = function(n) sample(c(-1, 1), n, replace = TRUE),
                    sigma2 = 1),
    mixture  = list(name = "Mixture (-1 or Unif[0,2])",
                    sampler = function(n) {
                      out <- numeric(n)
                      mask <- runif(n) < 0.5
                      out[mask]  <- -1
                      out[!mask] <- runif(sum(!mask), 0, 2)
                      out
                    },
                    sigma2 = 1)
  )

  cat("Config: n=", n, " k_n=", k_n, " M=", M_reps, " B=", B,
      " test points: ", paste(x_test, collapse=", "), "\n\n", sep="")

  results <- list()

  for (nname in names(noise_distributions)) {
    nd <- noise_distributions[[nname]]
    cat("Noise:", nd$name, "\n")
    f_hat_mat <- matrix(0, M_reps, ntest)
    t_start <- Sys.time()
    for (m in 1:M_reps) {
      if (m %% 50 == 0) cat(sprintf("  rep %d/%d\n", m, M_reps))
      x <- runif(n)
      y <- f(x) + nd$sampler(n)
      blv <- sk_boulevard(x, y, k_n, mu, lambda, B, x_test,
                          compute_var = FALSE)
      f_hat_mat[m, ] <- blv$f_test
    }
    cat(sprintf("  done in %.1f s\n",
                as.numeric(difftime(Sys.time(), t_start, units="secs"))))

    # Per-test-point standardized predictions, KS, and summaries.
    std_preds_mat <- scale(f_hat_mat)  # column-centered/scaled
    ks_stats <- numeric(ntest); ks_ps <- numeric(ntest)
    for (j in 1:ntest) {
      kt <- suppressWarnings(ks.test(std_preds_mat[, j], "pnorm"))
      ks_stats[j] <- kt$statistic; ks_ps[j] <- kt$p.value
    }
    results[[nname]] <- list(
      f_hat_mat     = f_hat_mat,
      std_preds_mat = std_preds_mat,
      mean_rescaled = (1+lambda)/lambda * colMeans(f_hat_mat),
      sd_empirical  = (1+lambda)/lambda * apply(f_hat_mat, 2, sd),
      ks_stat       = ks_stats,
      ks_p          = ks_ps,
      noise_name    = nd$name
    )
  }

  cat("\nSummary (KS p-values per test point per noise):\n")
  ks_table <- sapply(results, function(r) r$ks_p)
  rownames(ks_table) <- sprintf("x=%.2f", x_test)
  print(round(ks_table, 4))

  cat("\nSummary (rescaled SD per test point per noise; should be ~uniform):\n")
  sd_table <- sapply(results, function(r) r$sd_empirical)
  rownames(sd_table) <- sprintf("x=%.2f", x_test)
  print(round(sd_table, 4))

  saveRDS(list(
    results = results, ks_table = ks_table, sd_table = sd_table,
    config = list(n = n, k_n = k_n, mu = mu, lambda = lambda,
                  B = B, M_reps = M_reps, x_test = x_test,
                  f_form = "sin(2*pi*x)+0.3*x^2",
                  true_f_at_x = f(x_test))
  ), file = "exp3_noise_results.rds")
  cat("\nSaved exp3_noise_results.rds\n")

  # KDE: one panel per noise, one curve per test point + N(0,1).
  pdf("fig_exp3_noise.pdf", width = 12, height = 8)
  par(mfrow = c(2, 2))
  curve_cols <- rainbow(ntest, start = 0, end = 0.7)
  for (nname in names(results)) {
    r <- results[[nname]]
    xx <- seq(-4, 4, length.out = 300)
    plot(xx, dnorm(xx), type = "l", lwd = 2.5, col = "black",
         xlab = "Standardized prediction", ylab = "Density",
         main = paste("Noise:", r$noise_name),
         ylim = c(0, 0.55))
    for (j in 1:ntest) {
      lines(density(r$std_preds_mat[, j], bw = 0.25),
            col = curve_cols[j], lwd = 1.5)
    }
    legend("topright",
           legend = c("N(0,1)", sprintf("x=%.2f (p=%.2f)", x_test, r$ks_p)),
           col = c("black", curve_cols), lwd = c(2.5, rep(1.5, ntest)),
           bty = "n", cex = 0.7)
  }
  dev.off()
  cat("Saved fig_exp3_noise.pdf\n")

  invisible(list(ks_table = ks_table, sd_table = sd_table))
}

###############################################################################
#  Experiment 4: Rate sensitivity (justifies undersmoothing R5)
###############################################################################

run_experiment_4 <- function() {
  cat("\n##########################################################\n")
  cat("# Experiment 4: Rate sensitivity (under/over-smoothing)\n")
  cat("##########################################################\n\n")

  set.seed(GLOBAL_SEED + 3)

  n         <- 500
  lambda    <- 0.8
  B         <- 500
  M_reps    <- 200
  sigma_eps <- 1
  f         <- function(x) sin(2 * pi * x) + 0.3 * x^2
  # 13 test points covering boundary + interior, to see whether the rate-induced
  # coverage collapse at k_n ~ n^(1/5) is uniform or worsens at the boundary.
  x_test    <- c(0.02, 0.05, 0.10, 0.15, 0.25, 0.35, 0.50,
                 0.65, 0.75, 0.85, 0.90, 0.95, 0.98)
  ntest     <- length(x_test)

  rate_configs <- list(
    "n^(1/5)" = list(k_n = max(3, ceiling(n^(1/5))), mu = n^(-2/5),
                     name = "k_n ~ n^(1/5)  (MSE-optimal, undersmoothing fails)"),
    "n^(1/3)" = list(k_n = ceiling(n^(1/3)),         mu = n^(-2/3),
                     name = "k_n ~ n^(1/3)  (borderline R5)"),
    "n^(2/5)" = list(k_n = ceiling(n^(2/5)),         mu = n^(-4/5),
                     name = "k_n ~ n^(2/5)  (recommended)")
  )

  cat("Config: n=", n, " M=", M_reps, " B=", B, " lambda=", lambda, "\n\n",
      sep="")

  results <- list()

  for (rname in names(rate_configs)) {
    rc <- rate_configs[[rname]]
    cat("Rate:", rc$name, "\n  k_n =", rc$k_n, " mu =", round(rc$mu, 5), "\n")

    # ----- pilot for theoretical variance -----
    x_pilot <- runif(n)
    y_pilot <- f(x_pilot) + rnorm(n, sd = sigma_eps)
    blv_pilot <- sk_boulevard(x_pilot, y_pilot, rc$k_n, rc$mu, lambda,
                              B = 1000, x_test, compute_var = TRUE)
    varest <- estimate_variance(blv_pilot)
    theo_sd <- (1+lambda)/lambda * sigma_eps * varest$r_norms
    cat("  ||r_n||_2 :", round(varest$r_norms, 5), "\n")
    cat("  theo SD  :", round(theo_sd, 5), "\n")

    # ----- M reps -----
    f_hat_mat <- matrix(0, M_reps, ntest)
    t_start <- Sys.time()
    for (m in 1:M_reps) {
      if (m %% 50 == 0) cat(sprintf("    rep %d/%d\n", m, M_reps))
      x_m <- runif(n)
      y_m <- f(x_m) + rnorm(n, sd = sigma_eps)
      blv_m <- sk_boulevard(x_m, y_m, rc$k_n, rc$mu, lambda, B, x_test,
                            compute_var = FALSE)
      f_hat_mat[m, ] <- blv_m$f_test
    }
    cat(sprintf("  Total: %.1f s\n",
                as.numeric(difftime(Sys.time(), t_start, units="secs"))))

    f_rescaled <- (1+lambda)/lambda * f_hat_mat
    bias <- colMeans(f_rescaled) - f(x_test)
    sd_emp <- apply(f_rescaled, 2, sd)

    cov_res <- numeric(ntest)
    for (j in 1:ntest) {
      ci_half <- 1.96 * theo_sd[j]
      cov_res[j] <- mean(abs(f_rescaled[, j] - f(x_test[j])) <= ci_half)
    }

    ks_stats <- numeric(ntest); ks_ps <- numeric(ntest)
    for (j in 1:ntest) {
      sp <- (f_hat_mat[, j] - mean(f_hat_mat[, j])) / sd(f_hat_mat[, j])
      kt <- suppressWarnings(ks.test(sp, "pnorm"))
      ks_stats[j] <- kt$statistic; ks_ps[j] <- kt$p.value
    }

    results[[rname]] <- list(
      f_hat_mat = f_hat_mat, f_rescaled = f_rescaled,
      bias = bias, sd_empirical = sd_emp, sd_theoretical = theo_sd,
      coverage = cov_res, ks_stat = ks_stats, ks_p = ks_ps,
      r_norms = varest$r_norms, k_n = rc$k_n, mu = rc$mu,
      name = rc$name
    )
  }

  saveRDS(list(
    results = results, rate_configs = rate_configs,
    config = list(n = n, lambda = lambda, B = B, M_reps = M_reps,
                  x_test = x_test,
                  f_form = "sin(2*pi*x)+0.3*x^2",
                  sigma_eps = sigma_eps)
  ), file = "exp4_rate_results.rds")
  cat("\nSaved exp4_rate_results.rds\n\n")

  cat("\nSummary table (per rate, averaged over test points):\n")
  for (rname in names(results)) {
    r <- results[[rname]]
    cat(sprintf("  %-12s | bias=%6.3f | sd_emp=%5.3f | sd_theo=%5.3f | cov=%4.3f | KS_p=%4.3f\n",
                rname, mean(abs(r$bias)), mean(r$sd_empirical),
                mean(r$sd_theoretical), mean(r$coverage), mean(r$ks_p)))
  }

  # Per-x coverage table for the boundary-aware analysis
  cat("\nCoverage table per test point per rate:\n")
  cov_table <- sapply(results, function(r) r$coverage)
  rownames(cov_table) <- sprintf("x=%.2f", x_test)
  print(round(cov_table, 3))

  # Plot 1: coverage as a function of x, one curve per rate
  rate_names <- names(results)
  cov_mat  <- sapply(results, function(r) r$coverage)
  bias_mat <- sapply(results, function(r) abs(r$bias))
  rate_cols <- c("red", "orange", "darkgreen")[seq_along(rate_names)]

  pdf("fig_exp4_rate.pdf", width = 11, height = 4.5)
  par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))

  # Panel (a): coverage vs x
  plot(NA, xlim = c(0, 1), ylim = c(0.4, 1.0),
       xlab = "Test point x", ylab = "Coverage (95% nominal)",
       main = sprintf("Coverage vs x  (n=%d, M=%d)", n, M_reps))
  abline(h = 0.95, lty = 2, col = "gray")
  for (k in seq_along(rate_names)) {
    lines(x_test, cov_mat[, k], col = rate_cols[k], lwd = 2)
    points(x_test, cov_mat[, k], col = rate_cols[k], pch = 19, cex = 0.8)
  }
  legend("bottomleft", legend = c(rate_names, "nominal 0.95"),
         col = c(rate_cols, "gray"), lty = c(rep(1, length(rate_names)), 2),
         lwd = 2, bty = "n", cex = 0.85)

  # Panel (b): |bias| vs x
  plot(NA, xlim = c(0, 1), ylim = c(0, max(bias_mat) * 1.1),
       xlab = "Test point x", ylab = "|bias|",
       main = sprintf("|bias| vs x"))
  for (k in seq_along(rate_names)) {
    lines(x_test, bias_mat[, k], col = rate_cols[k], lwd = 2)
    points(x_test, bias_mat[, k], col = rate_cols[k], pch = 19, cex = 0.8)
  }
  legend("topright", legend = rate_names,
         col = rate_cols, lty = 1, lwd = 2, bty = "n", cex = 0.85)

  dev.off()
  cat("Saved fig_exp4_rate.pdf\n")

  invisible(results)
}

###############################################################################
#  Run everything
###############################################################################

cat("###############################################################\n")
cat("# Boulevard Cubic Splines: numerical experiments\n")
cat("# Essay #63 — Cambridge Part III\n")
cat("###############################################################\n")

if (RUN_EXP1) exp1_out <- run_experiment_1()
if (RUN_EXP2) exp2_out <- run_experiment_2()
if (RUN_EXP3) exp3_out <- run_experiment_3()
if (RUN_EXP4) exp4_out <- run_experiment_4()

# Final LaTeX summary file
sink("summary_tables.txt")
cat("LaTeX-ready summary tables for essay #63\n")
cat("Generated by run_all_experiments.R\n\n")

if (RUN_EXP1 && exists("exp1_out")) {
  cat("##### Experiment 1: CLT verification #####\n\n")
  cat("\\begin{tabular}{cccccccc}\n\\hline\n")
  cat("$x$ & $f(x)$ & mean & SD emp & SD theo & KS stat & KS $p$ & Coverage \\\\\n\\hline\n")
  tab <- merge(exp1_out$results_table, exp1_out$ks_results, by="x")
  tab <- merge(tab, exp1_out$cov_results, by="x")
  for (i in 1:nrow(tab)) {
    cat(sprintf("%.2f & %.3f & %.3f & %.4f & %.4f & %.4f & %.3f & %.3f \\\\\n",
                tab$x[i], tab$true_f[i], tab$mean_rescaled[i],
                tab$sd_empirical[i], tab$sd_theoretical[i],
                tab$ks_stat[i], tab$p_value[i], tab$coverage[i]))
  }
  cat("\\hline\n\\end{tabular}\n\n")
}

if (RUN_EXP2 && exists("exp2_out") && !is.null(exp2_out)) {
  cat("\n##### Experiment 2: Method comparison #####\n\n")
  cat("\\begin{tabular}{l", paste(rep("c", ncol(exp2_out$final_mse)), collapse=""),
      "}\n\\hline\n", sep="")
  cat("Function & ", paste(colnames(exp2_out$final_mse), collapse=" & "),
      " \\\\\n\\hline\n", sep="")
  for (i in 1:nrow(exp2_out$final_mse)) {
    cat(rownames(exp2_out$final_mse)[i])
    for (j in 1:ncol(exp2_out$final_mse)) {
      cat(sprintf(" & %.3f (%.3f)",
                  exp2_out$final_mse[i, j], exp2_out$final_sd[i, j]))
    }
    cat(" \\\\\n")
  }
  cat("\\hline\n\\end{tabular}\n\n")
}

if (RUN_EXP3 && exists("exp3_out")) {
  cat("\n##### Experiment 3: Noise robustness #####\n\n")
  cat("\\begin{tabular}{lcccc}\n\\hline\n")
  cat("Noise & mean & SD emp & KS stat & KS $p$ \\\\\n\\hline\n")
  for (i in 1:nrow(exp3_out)) {
    cat(sprintf("%s & %.3f & %.4f & %.4f & %.3f \\\\\n",
                exp3_out$noise[i], exp3_out$mean_rescaled[i],
                exp3_out$sd_empirical[i], exp3_out$ks_stat[i],
                exp3_out$ks_p[i]))
  }
  cat("\\hline\n\\end{tabular}\n\n")
}

if (RUN_EXP4 && exists("exp4_out")) {
  cat("\n##### Experiment 4: Rate sensitivity #####\n\n")
  cat("\\begin{tabular}{lccccc}\n\\hline\n")
  cat("Rate & $k_n$ & |bias| & SD emp & SD theo & Coverage \\\\\n\\hline\n")
  for (rname in names(exp4_out)) {
    r <- exp4_out[[rname]]
    cat(sprintf("%s & %d & %.4f & %.4f & %.4f & %.3f \\\\\n",
                rname, r$k_n, mean(abs(r$bias)),
                mean(r$sd_empirical), mean(r$sd_theoretical),
                mean(r$coverage)))
  }
  cat("\\hline\n\\end{tabular}\n\n")
}
sink()
cat("\nWrote LaTeX summary to summary_tables.txt\n")
cat("\nAll done.\n")
