###############################################################################
# Experiment 5 — stress test of SK-BLV against Tree-BLV / RF on
# anti-spline targets (high-frequency, multi-jump, Weierstrass).
# Goal: identify regimes where Tree-BLV or RF beats SK-BLV.
#
# Design choices (vs Exp 2):
#   * larger n  (2000 vs 500)         -> more signal to expose spline bias
#   * smaller sigma (0.3 vs 1)        -> bias dominates noise
#   * 4 anti-spline targets           -> capacity-bound or jump-dense
#   * report MSE global, near-jump, far-from-jump separately
###############################################################################

setwd("/Users/oktayagbulut/SLIP")

suppressMessages({
  library(splines); library(Matrix)
  library(rpart);   library(treeClust); library(plotrix)
  library(randomForest)
})
source("boulevard/honestRpart.R")   # Tree-BLV (with d=1 fix applied)

# ---- copy SK-BLV machinery from run_all_experiments.R ---------------------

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
  strata_left <- (0:(k_n - 1)) / k_n
  knots <- strata_left + (1 + runif(k_n)) / (3 * k_n)   # middle third
  knots <- pmin(pmax(knots, 1e-6), 1 - 1e-6)
  sort(knots)
}

solve_robust <- function(M, ridge_rel = 1e-10) {
  diag_max <- max(abs(diag(M)))
  out <- tryCatch(solve(M + ridge_rel * diag_max * diag(nrow(M))),
                  error = function(e) NULL)
  if (is.null(out))
    out <- tryCatch(solve(M + 1e-6 * diag_max * diag(nrow(M))),
                    error = function(e) NULL)
  if (is.null(out))
    out <- tryCatch(solve(M + 1e-3 * diag_max * diag(nrow(M))),
                    error = function(e) MASS::ginv(M))
  out
}

sk_boulevard <- function(x, y, k_n, mu, lambda, B, x_test) {
  n     <- length(y)
  ntest <- length(x_test)
  Y_hat <- rep(0, n)
  f_test <- rep(0, ntest)
  for (b in 1:B) {
    K_b <- sample_stratified_knots(k_n)
    X_K <- build_design(x, K_b)
    Omega_K <- build_penalty(K_b)
    M <- crossprod(X_K) + mu * Omega_K
    M_inv <- solve_robust(M)
    X_test_design <- build_design(x_test, K_b)
    z <- y - Y_hat
    Minv_XtZ <- as.vector(M_inv %*% (t(X_K) %*% z))
    Y_hat  <- (1 - 1/b) * Y_hat  + (lambda / b) * as.vector(X_K %*% Minv_XtZ)
    f_test <- (1 - 1/b) * f_test + (lambda / b) * as.vector(X_test_design %*% Minv_XtZ)
  }
  list(f_test = (1 + lambda)/lambda * f_test,        # already rescaled
       Y_hat  = (1 + lambda)/lambda * Y_hat)
}

# ---- targets --------------------------------------------------------------

f_jumps5 <- function(x) {
  out <- numeric(length(x))
  for (t in c(0.15, 0.35, 0.55, 0.75, 0.9)) out <- out + as.numeric(x > t)
  out
}

# Random jumps (positions and amplitudes fixed by seed)
set.seed(1234)
JR_pos <- sort(runif(10, 0.05, 0.95))
JR_amp <- sample(c(-1, 1), 10, replace = TRUE)

f_jumps_rand <- function(x) {
  out <- numeric(length(x))
  for (j in seq_along(JR_pos)) out <- out + JR_amp[j] * as.numeric(x > JR_pos[j])
  out
}

f_high_freq <- function(x) sin(2*pi*x) + 0.5*sin(8*pi*x) + 0.25*sin(16*pi*x)

f_weier <- function(x) {
  out <- numeric(length(x))
  for (k in 0:6) out <- out + 0.7^k * cos(3^k * pi * x)
  out
}

functions <- list(
  jumps5     = list(f = f_jumps5,     name = "5 fixed unit jumps",
                    jumps = c(0.15, 0.35, 0.55, 0.75, 0.9)),
  jumps_rand = list(f = f_jumps_rand, name = "10 random signed jumps",
                    jumps = JR_pos),
  high_freq  = list(f = f_high_freq,  name = "sin(2pi)+0.5sin(8pi)+0.25sin(16pi)",
                    jumps = NULL),
  weier      = list(f = f_weier,      name = "Weierstrass truncated (k<=6)",
                    jumps = NULL)
)

# ---- config ---------------------------------------------------------------

GLOBAL_SEED <- 63 + 5
n           <- 2000
sigma_eps   <- 0.3
lambda      <- 0.8
B           <- 500
M_reps      <- 30
n_test      <- 200
k_n         <- ceiling(n^(2/5))
mu          <- n^(-4/5)
window      <- 0.03

cat("Exp 5 stress test config:\n")
cat("  n=", n, " sigma=", sigma_eps, " B=", B, " M=", M_reps,
    " k_n=", k_n, " mu=", round(mu, 5), "\n", sep = "")
cat("  Targets: ", paste(names(functions), collapse = ", "), "\n", sep = "")
cat("  Random jump positions:", paste(round(JR_pos, 3), collapse = ", "), "\n")
cat("  Random jump amplitudes:", paste(JR_amp, collapse = ", "), "\n\n")

# ---- metric helper --------------------------------------------------------

compute_mses <- function(pred, true_y, x_test, jumps, window = 0.03) {
  mse_global <- mean((pred - true_y)^2)
  if (!is.null(jumps)) {
    near_idx <- which(sapply(x_test,
                             function(x) any(abs(x - jumps) < window)))
    far_idx  <- setdiff(seq_along(x_test), near_idx)
    mse_near <- if (length(near_idx) > 0)
                  mean((pred[near_idx] - true_y[near_idx])^2) else NA
    mse_far  <- if (length(far_idx)  > 0)
                  mean((pred[far_idx]  - true_y[far_idx])^2)  else NA
  } else {
    near_idx <- integer(0); far_idx <- seq_along(x_test)
    mse_near <- NA; mse_far <- mse_global
  }
  list(global = mse_global, near = mse_near, far = mse_far,
       n_near = length(near_idx), n_far = length(far_idx))
}

# ---- main loop ------------------------------------------------------------

set.seed(GLOBAL_SEED)
methods <- c("spline", "tree", "rf")
metrics <- c("global", "near", "far")
n_func  <- length(functions)
results <- array(NA, dim = c(n_func, length(methods), M_reps, length(metrics)),
                 dimnames = list(names(functions), methods, NULL, metrics))

# also store one full prediction trace per target for the visualization
viz_data <- list()

for (fi in seq_along(functions)) {
  fname <- names(functions)[fi]
  fn    <- functions[[fi]]
  cat("=== Function:", fn$name, "===\n")
  for (m in 1:M_reps) {
    verbose <- (m %% 10 == 0) || (m == 1)
    if (verbose) cat(sprintf("  rep %d/%d ", m, M_reps))
    x      <- runif(n)
    y      <- fn$f(x) + rnorm(n, sd = sigma_eps)
    x_test <- runif(n_test)
    y_true <- fn$f(x_test)

    # ---- SK-BLV ----
    t1 <- Sys.time()
    sp_pred <- sk_boulevard(x, y, k_n, mu, lambda, B, x_test)$f_test
    sp_mse  <- compute_mses(sp_pred, y_true, x_test, fn$jumps, window)
    if (verbose) cat(sprintf("[sp %.1fs] ",
                             as.numeric(difftime(Sys.time(), t1, units = "secs"))))
    results[fi, "spline", m, "global"] <- sp_mse$global
    results[fi, "spline", m, "near"]   <- sp_mse$near
    results[fi, "spline", m, "far"]    <- sp_mse$far

    # ---- Tree-BLV ----
    t1 <- Sys.time()
    tr_pred <- tryCatch({
      X1 <- matrix(x, ncol = 1); X1t <- matrix(x_test, ncol = 1)
      tmp <- capture.output(
        blv <- boulevard(X1, y, ntree = B, lambda = lambda,
                         subsample = 0.8, leaf.size = 5,
                         xtest = X1t, ytest = y_true,
                         method = "random")
      )
      predict.boulevard(blv, X1t)
    }, error = function(e) { cat("[tree FAILED]"); rep(NA_real_, n_test) })
    if (all(is.finite(tr_pred))) {
      tr_mse <- compute_mses(tr_pred, y_true, x_test, fn$jumps, window)
      results[fi, "tree", m, "global"] <- tr_mse$global
      results[fi, "tree", m, "near"]   <- tr_mse$near
      results[fi, "tree", m, "far"]    <- tr_mse$far
    }
    if (verbose) cat(sprintf("[tr %.1fs] ",
                             as.numeric(difftime(Sys.time(), t1, units = "secs"))))

    # ---- Random Forest ----
    t1 <- Sys.time()
    rf_pred <- tryCatch({
      X1 <- data.frame(x = x); X1t <- data.frame(x = x_test)
      rf <- randomForest(x = X1, y = y, xtest = X1t, ntree = B)
      rf$test$predicted
    }, error = function(e) { cat("[rf FAILED]"); rep(NA_real_, n_test) })
    if (all(is.finite(rf_pred))) {
      rf_mse <- compute_mses(rf_pred, y_true, x_test, fn$jumps, window)
      results[fi, "rf", m, "global"] <- rf_mse$global
      results[fi, "rf", m, "near"]   <- rf_mse$near
      results[fi, "rf", m, "far"]    <- rf_mse$far
    }
    if (verbose) cat(sprintf("[rf %.1fs]\n",
                             as.numeric(difftime(Sys.time(), t1, units = "secs"))))

    # ---- Save the first rep for visualization ----
    if (m == 1) {
      x_grid <- seq(0, 1, length.out = 400)
      sp_grid <- sk_boulevard(x, y, k_n, mu, lambda, B, x_grid)$f_test
      tr_grid <- tryCatch({
        X1 <- matrix(x, ncol = 1); Xg <- matrix(x_grid, ncol = 1)
        tmp2 <- capture.output(
          blv <- boulevard(X1, y, ntree = B, lambda = lambda,
                           subsample = 0.8, leaf.size = 5,
                           xtest = Xg, ytest = fn$f(x_grid),
                           method = "random")
        )
        predict.boulevard(blv, Xg)
      }, error = function(e) rep(NA_real_, length(x_grid)))
      rf_grid <- tryCatch({
        rf <- randomForest(x = data.frame(x = x), y = y,
                           xtest = data.frame(x = x_grid), ntree = B)
        rf$test$predicted
      }, error = function(e) rep(NA_real_, length(x_grid)))
      viz_data[[fname]] <- list(
        x_train = x, y_train = y,
        x_grid  = x_grid, f_true = fn$f(x_grid),
        sp = sp_grid, tr = tr_grid, rf = rf_grid,
        jumps = fn$jumps, name = fn$name
      )
    }
  }
  cat("\n")
}

# ---- Wilcoxon tests on global / near / far ---------------------------------

cat("Pairwise Wilcoxon signed-rank (paired) on each metric:\n")
wilcox <- list()
for (fname in names(functions)) {
  wilcox[[fname]] <- list()
  for (metric in metrics) {
    tab <- list()
    for (pair in list(c("spline","tree"), c("spline","rf"), c("tree","rf"))) {
      a <- results[fname, pair[1], , metric]
      b <- results[fname, pair[2], , metric]
      ok <- is.finite(a) & is.finite(b)
      if (sum(ok) >= 5) {
        wt <- suppressWarnings(wilcox.test(a[ok], b[ok], paired = TRUE))
        tab[[paste(pair, collapse="_vs_")]] <- list(
          p = wt$p.value, median_diff = median(a[ok] - b[ok]),
          mean_a = mean(a[ok]), mean_b = mean(b[ok]), n = sum(ok))
        cat(sprintf("  %-10s %-5s %s : p=%.4f median(a-b)=%+.4f mean(a)=%.4f mean(b)=%.4f\n",
                    fname, metric, paste(pair, collapse="_vs_"),
                    wt$p.value, median(a[ok]-b[ok]),
                    mean(a[ok]), mean(b[ok])))
      }
    }
    wilcox[[fname]][[metric]] <- tab
  }
}

# ---- save -----------------------------------------------------------------

saveRDS(list(
  results = results, wilcox = wilcox,
  functions = sapply(functions, function(x) x$name),
  jumps_data = list(positions = JR_pos, amplitudes = JR_amp),
  viz_data = viz_data,
  config = list(n = n, n_test = n_test, sigma_eps = sigma_eps,
                lambda = lambda, B = B, M_reps = M_reps, k_n = k_n, mu = mu,
                window = window)
), file = "exp5_stress_results.rds")
cat("\nSaved exp5_stress_results.rds\n")

# ---- summary tables -------------------------------------------------------

cat("\nMean test MSE (global / near-jump / far-from-jump) over reps:\n")
for (metric in metrics) {
  cat(sprintf("\n  %s:\n", metric))
  m <- apply(results[, , , metric, drop = FALSE], c(1, 2),
             function(z) mean(z, na.rm = TRUE))
  print(round(m, 4))
}

# ---- figures --------------------------------------------------------------

pdf("fig_exp5_predictions.pdf", width = 12, height = 10)
par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
for (fname in names(viz_data)) {
  d <- viz_data[[fname]]
  ylim <- range(c(d$f_true, d$sp, d$tr, d$rf, d$y_train), na.rm = TRUE)
  plot(d$x_train, d$y_train, pch = 20, col = adjustcolor("gray60", 0.4),
       cex = 0.4, xlim = c(0, 1), ylim = ylim,
       xlab = "x", ylab = "y / f(x)",
       main = paste(fname, ":", d$name), cex.main = 0.9)
  if (!is.null(d$jumps)) {
    abline(v = d$jumps, col = adjustcolor("red", 0.3), lty = 3)
  }
  lines(d$x_grid, d$f_true, col = "black",     lwd = 2.5)
  lines(d$x_grid, d$sp,     col = "red",       lwd = 1.8)
  lines(d$x_grid, d$tr,     col = "blue",      lwd = 1.8)
  lines(d$x_grid, d$rf,     col = "darkgreen", lwd = 1.8, lty = 2)
  legend("topright",
         legend = c("data", "true f", "SK-BLV", "Tree-BLV", "RF"),
         col = c("gray60", "black", "red", "blue", "darkgreen"),
         lty = c(NA, 1, 1, 1, 2), pch = c(20, NA, NA, NA, NA),
         lwd = c(NA, 2.5, 1.8, 1.8, 1.8), bty = "n", cex = 0.8)
}
dev.off()
cat("Saved fig_exp5_predictions.pdf\n")

# Boxplots of MSE per method per target per metric
pdf("fig_exp5_mse.pdf", width = 12, height = 10)
par(mfrow = c(3, 4), mar = c(4, 4, 3, 1))
for (metric in metrics) {
  for (fname in names(functions)) {
    has_local <- !is.null(functions[[fname]]$jumps)
    if (metric == "near" && !has_local) {
      plot.new(); title(paste(fname, "near (N/A)"), cex.main = 0.85); next
    }
    if (metric == "far" && !has_local) {
      plot.new(); title(paste(fname, "far (=global)"), cex.main = 0.85); next
    }
    df_long <- data.frame(
      method = rep(methods, each = M_reps),
      mse    = c(results[fname, "spline", , metric],
                 results[fname, "tree",   , metric],
                 results[fname, "rf",     , metric])
    )
    boxplot(mse ~ method, data = df_long,
            main = paste(fname, "/", metric),
            ylab = "Test MSE", xlab = "", cex.main = 0.9,
            col = c("red", "blue", "darkgreen"))
  }
}
dev.off()
cat("Saved fig_exp5_mse.pdf\n")
cat("\nAll done.\n")
