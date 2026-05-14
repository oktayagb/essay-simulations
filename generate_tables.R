###############################################################################
# Post-hoc generation of LaTeX tables from .rds outputs.
# Now also covers Exp 5 (stress test). Output: summary_tables.txt
###############################################################################

setwd("/Users/oktayagbulut/SLIP")

sink("summary_tables.txt")
cat("LaTeX-ready summary tables (post-hoc, regenerated)\n")
cat("Source: exp{1..5}_*_results.rds\n\n")

# ============================================================================
# Experiment 1 — full (26 points, for the appendix)
# ============================================================================
exp1_path <- "exp1_clt_results.rds"
if (file.exists(exp1_path)) {
  e1 <- readRDS(exp1_path)
  rt <- e1$results_table
  ks <- e1$ks_results
  cv <- e1$cov_results

  # ---- subset for the body of the paper: 9 points, boundary + interior ----
  subset_x <- c(0.005, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.995)
  idx <- match(subset_x, rt$x)
  cat("##### Table 1 (body): Experiment 1 — 9 representative points #####\n\n")
  cat("\\begin{tabular}{cccccccc}\n\\hline\n")
  cat("$x$ & $f(x)$ & mean & SD emp & SD theo & KS stat & KS $p$ & Coverage \\\\\n\\hline\n")
  for (i in idx) {
    cat(sprintf("%.3f & %.3f & %.3f & %.4f & %.4f & %.4f & %.3f & %.3f \\\\\n",
                rt$x[i], rt$true_f[i], rt$mean_rescaled[i],
                rt$sd_empirical[i], rt$sd_theoretical[i],
                ks$ks_stat[i], ks$p_value[i], cv$coverage[i]))
  }
  cat("\\hline\n\\end{tabular}\n\n")

  # ---- full (appendix) ----
  cat("##### Table A1 (appendix): Experiment 1 — full 26 points #####\n\n")
  cat("\\begin{tabular}{cccccccc}\n\\hline\n")
  cat("$x$ & $f(x)$ & mean & SD emp & SD theo & KS stat & KS $p$ & Coverage \\\\\n\\hline\n")
  for (i in 1:nrow(rt)) {
    cat(sprintf("%.3f & %.3f & %.3f & %.4f & %.4f & %.4f & %.3f & %.3f \\\\\n",
                rt$x[i], rt$true_f[i], rt$mean_rescaled[i],
                rt$sd_empirical[i], rt$sd_theoretical[i],
                ks$ks_stat[i], ks$p_value[i], cv$coverage[i]))
  }
  cat("\\hline\n\\end{tabular}\n\n")
}

# ============================================================================
# Experiment 2
# ============================================================================
exp2_path <- "exp2_comparison_results.rds"
if (file.exists(exp2_path)) {
  e2 <- readRDS(exp2_path)
  res <- e2$results
  cfg <- e2$config
  B   <- cfg$B
  fns <- dimnames(res)[[1]]
  mts <- dimnames(res)[[2]]

  final_mse <- apply(res[, , , B, drop = FALSE], c(1, 2),
                     function(z) mean(z, na.rm = TRUE))
  final_sd  <- apply(res[, , , B, drop = FALSE], c(1, 2),
                     function(z) sd(z, na.rm = TRUE))

  cat("##### Table 2a: Experiment 2 — Final test MSE (mean (SD)) #####\n\n")
  cat("\\begin{tabular}{l", paste(rep("c", length(mts)), collapse = ""),
      "}\n\\hline\n", sep = "")
  cat("Function & ", paste(mts, collapse = " & "), " \\\\\n\\hline\n", sep = "")
  for (i in seq_along(fns)) {
    cat(fns[i])
    for (j in seq_along(mts)) cat(sprintf(" & %.3f (%.3f)", final_mse[i, j], final_sd[i, j]))
    cat(" \\\\\n")
  }
  cat("\\hline\n\\end{tabular}\n\n")

  cat("##### Table 2b: Experiment 2 — Pairwise Wilcoxon p-values #####\n\n")
  wp <- e2$wilcox_pvals
  pair_keys <- names(wp[[1]])
  cat("\\begin{tabular}{l", paste(rep("c", length(pair_keys)), collapse = ""),
      "}\n\\hline\n", sep = "")
  cat("Function & ", paste(gsub("_", " ", pair_keys), collapse = " & "),
      " \\\\\n\\hline\n", sep = "")
  for (fn in fns) {
    cat(fn)
    for (pk in pair_keys) {
      p <- wp[[fn]][[pk]]$p
      str_p <- if (is.null(p)) "—"
              else if (p < 1e-4) "$<10^{-4}$"
              else sprintf("%.4f", p)
      cat(" & ", str_p)
    }
    cat(" \\\\\n")
  }
  cat("\\hline\n\\end{tabular}\n\n")
}

# ============================================================================
# Experiment 3
# ============================================================================
exp3_path <- "exp3_noise_results.rds"
if (file.exists(exp3_path)) {
  e3 <- readRDS(exp3_path)
  ks_tab <- e3$ks_table
  sd_tab <- e3$sd_table

  cat("##### Table 3a: Experiment 3 — KS p-values per (noise, test point) #####\n\n")
  cat("\\begin{tabular}{l", paste(rep("c", nrow(ks_tab)), collapse = ""),
      "}\n\\hline\n", sep = "")
  cat("Noise & ", paste(rownames(ks_tab), collapse = " & "), " \\\\\n\\hline\n", sep = "")
  for (j in 1:ncol(ks_tab)) {
    cat(colnames(ks_tab)[j])
    for (i in 1:nrow(ks_tab)) cat(sprintf(" & %.3f", ks_tab[i, j]))
    cat(" \\\\\n")
  }
  cat("\\hline\n\\end{tabular}\n\n")

  cat("##### Table 3b: Experiment 3 — Empirical rescaled SD #####\n\n")
  cat("\\begin{tabular}{l", paste(rep("c", nrow(sd_tab)), collapse = ""),
      "}\n\\hline\n", sep = "")
  cat("Noise & ", paste(rownames(sd_tab), collapse = " & "), " \\\\\n\\hline\n", sep = "")
  for (j in 1:ncol(sd_tab)) {
    cat(colnames(sd_tab)[j])
    for (i in 1:nrow(sd_tab)) cat(sprintf(" & %.4f", sd_tab[i, j]))
    cat(" \\\\\n")
  }
  cat("\\hline\n\\end{tabular}\n\n")
}

# ============================================================================
# Experiment 4
# ============================================================================
exp4_path <- "exp4_rate_results.rds"
if (file.exists(exp4_path)) {
  e4 <- readRDS(exp4_path)
  res <- e4$results
  rate_names <- names(res)
  x_test <- e4$config$x_test

  cat("##### Table 4a: Experiment 4 — Aggregate (avg over test points) #####\n\n")
  cat("\\begin{tabular}{lccccc}\n\\hline\n")
  cat("Rate & $k_n$ & $|\\mathrm{bias}|$ & SD emp & SD theo & Coverage \\\\\n\\hline\n")
  for (rn in rate_names) {
    r <- res[[rn]]
    cat(sprintf("%s & %d & %.4f & %.4f & %.4f & %.3f \\\\\n",
                rn, r$k_n, mean(abs(r$bias)),
                mean(r$sd_empirical), mean(r$sd_theoretical),
                mean(r$coverage)))
  }
  cat("\\hline\n\\end{tabular}\n\n")

  cat("##### Table 4b: Experiment 4 — Coverage per (test point, rate) #####\n\n")
  cov_mat <- sapply(res, function(r) r$coverage)
  cat("\\begin{tabular}{c", paste(rep("c", length(rate_names)), collapse = ""),
      "}\n\\hline\n", sep = "")
  cat("$x$ & ", paste(rate_names, collapse = " & "), " \\\\\n\\hline\n", sep = "")
  for (i in seq_along(x_test)) {
    cat(sprintf("%.2f", x_test[i]))
    for (j in seq_along(rate_names)) {
      v <- cov_mat[i, j]
      str_v <- if (v < 0.85) sprintf("\\textbf{%.3f}", v) else sprintf("%.3f", v)
      cat(" & ", str_v)
    }
    cat(" \\\\\n")
  }
  cat("\\hline\n\\end{tabular}\n\n")
}

# ============================================================================
# Experiment 5 — stress test (NEW)
# ============================================================================
exp5_path <- "exp5_stress_results.rds"
if (file.exists(exp5_path)) {
  e5 <- readRDS(exp5_path)
  res <- e5$results          # [func, method, rep, metric]
  wx  <- e5$wilcox

  fns <- dimnames(res)[[1]]
  mts <- dimnames(res)[[2]]

  # --- Table 5a: MSE per (target, method, region) ---
  cat("##### Table 5a: Experiment 5 — Mean test MSE per region #####\n\n")
  cat("\\begin{tabular}{ll", paste(rep("c", length(mts)), collapse = ""),
      "}\n\\hline\n", sep = "")
  cat("Target & Region & ", paste(mts, collapse = " & "), " \\\\\n\\hline\n", sep = "")
  has_jumps <- list(jumps5 = TRUE, jumps_rand = TRUE,
                    high_freq = FALSE, weier = FALSE)
  for (fn in fns) {
    regions <- if (has_jumps[[fn]]) c("global", "near", "far") else c("global")
    for (k in seq_along(regions)) {
      reg <- regions[k]
      cat(if (k == 1) fn else "")
      cat(" & ", reg)
      for (mt in mts) {
        v <- mean(res[fn, mt, , reg], na.rm = TRUE)
        # bold the smallest in row
        row_vals <- sapply(mts, function(m) mean(res[fn, m, , reg], na.rm = TRUE))
        is_min <- (mt == names(row_vals)[which.min(row_vals)])
        str_v <- if (is_min) sprintf("\\textbf{%.4f}", v) else sprintf("%.4f", v)
        cat(" & ", str_v)
      }
      cat(" \\\\\n")
    }
    cat("\\hline\n")
  }
  cat("\\end{tabular}\n\n")

  # --- Table 5b: Wilcoxon p-values for the global metric ---
  cat("##### Table 5b: Experiment 5 — Wilcoxon p-values (global MSE) #####\n\n")
  pair_keys <- names(wx[[1]][["global"]])
  cat("\\begin{tabular}{l", paste(rep("c", length(pair_keys)), collapse = ""),
      "}\n\\hline\n", sep = "")
  cat("Target & ", paste(gsub("_", " ", pair_keys), collapse = " & "),
      " \\\\\n\\hline\n", sep = "")
  for (fn in fns) {
    cat(fn)
    for (pk in pair_keys) {
      p <- wx[[fn]][["global"]][[pk]]$p
      str_p <- if (is.null(p)) "—"
              else if (p < 1e-4) "$<10^{-4}$"
              else sprintf("%.4f", p)
      cat(" & ", str_p)
    }
    cat(" \\\\\n")
  }
  cat("\\hline\n\\end{tabular}\n\n")

  # --- Table 5c: Wilcoxon p-values for near and far (jumps targets only) ---
  cat("##### Table 5c: Experiment 5 — Wilcoxon p-values (near / far, jump targets) #####\n\n")
  cat("\\begin{tabular}{lll", paste(rep("c", length(pair_keys)), collapse = ""),
      "}\n\\hline\n", sep = "")
  cat("Target & Region & ", paste(gsub("_", " ", pair_keys), collapse = " & "),
      " \\\\\n\\hline\n", sep = "")
  for (fn in c("jumps5", "jumps_rand")) {
    for (reg in c("near", "far")) {
      cat(fn, " & ", reg)
      for (pk in pair_keys) {
        p <- wx[[fn]][[reg]][[pk]]$p
        str_p <- if (is.null(p)) "—"
                else if (p < 1e-4) "$<10^{-4}$"
                else sprintf("%.4f", p)
        cat(" & ", str_p)
      }
      cat(" \\\\\n")
    }
    cat("\\hline\n")
  }
  cat("\\end{tabular}\n\n")
}

sink()
cat("Generated summary_tables.txt\n")
