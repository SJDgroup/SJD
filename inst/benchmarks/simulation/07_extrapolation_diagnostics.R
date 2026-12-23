# =====================================================================
# 07_extrapolation_diagnostics.R
#
# Fit-quality diagnostics for the scaling models used in
# 06_extrapolate_large_runs.R. Answers the reviewer's implicit question:
# "why should we believe the extrapolated numbers?"
#
# Produces, per method, for BOTH the time model (log-log power law) and the
# memory model (linear in data size):
#   1. R^2 and adjusted R^2        -- how much variance the model explains
#      (adjusted matters: ~17 points, 4 predictors -> plain R^2 is optimistic)
#   2. RMSE on the fitting scale   -- for time this is LOG-RMSE, reportable as a
#      multiplicative "typical fold-error" (x1.2 etc.), the honest units for
#      extrapolation uncertainty
#   3. Shapiro-Wilk p on residuals -- one number summarising the Q-Q plot; the
#      prediction intervals assume normal residuals, so this validates them
#   4. Q-Q and residuals-vs-fitted plots (PDF) -- the residuals-vs-fitted plot
#      catches CURVATURE (a bent power law fit by a straight line), which is the
#      real extrapolation risk
#   5. LEAVE-HIGHEST-OUT per axis  -- the key test: drop each axis's largest
#      measured value, refit, predict it from the smaller points. Small fold-
#      error = the power law genuinely extrapolates on that axis. This is
#      stronger evidence than R^2 for whether the BIG estimates are trustworthy.
#
# Run:  source("07_extrapolation_diagnostics.R")
# =====================================================================

# ======================= CONFIG =====================================
INFILE   <- "scalability_raw.csv"
METHODS  <- NULL                      # NULL = all methods in the file
PLOT_DIR <- "."                       # where diagnostic PDFs are written
# ====================================================================

stopifnot(file.exists(INFILE))
bench <- read.csv(INFILE, stringsAsFactors = FALSE)
if (is.null(METHODS)) METHODS <- sort(unique(bench$method))

# Fit the two models (same forms as 06_extrapolate_large_runs.R).
fit_time <- function(df) lm(log(elapsed_s) ~ log(K) + log(p) + log(n) + log(d), data = df)
fit_mem  <- function(df) { df$datasize <- df$K * df$p * df$n
                           lm(peak_mb ~ datasize + d, data = df) }

# R^2, adjusted R^2, RMSE (on the model's own scale), Shapiro-Wilk p.
quality <- function(fit, scale_label) {
  s <- summary(fit)
  resid <- residuals(fit)
  rmse <- sqrt(mean(resid^2))
  sw <- tryCatch(shapiro.test(resid)$p.value, error = function(e) NA_real_)
  list(r2 = s$r.squared, adj = s$adj.r.squared, rmse = rmse,
       shapiro_p = sw, scale = scale_label, n = length(resid),
       k = length(coef(fit)) - 1)
}

# Leave-highest-out per axis: drop each axis's max value, refit, predict it.
loo_per_axis <- function(df, fit_fun, response_is_log) {
  axes <- c("K", "p", "n", "d")
  rows <- list()
  for (ax in axes) {
    mx <- max(df[[ax]])
    test <- df[[ax]] == mx
    if (sum(test) == 0 || sum(!test) < 6) next
    fit <- fit_fun(df[!test, , drop = FALSE])
    newd <- df[test, , drop = FALSE]; newd$datasize <- newd$K * newd$p * newd$n
    pred <- predict(fit, newd)
    actual <- if (response_is_log) log(newd$elapsed_s) else newd$peak_mb
    fold <- if (response_is_log) exp(abs(pred - actual))
            else pmax(pred, actual) / pmax(pmin(pred, actual), 1e-9)
    rows[[ax]] <- data.frame(axis = ax, max_value = mx,
                             mean_fold_error = round(mean(fold), 2),
                             worst_fold_error = round(max(fold), 2))
  }
  do.call(rbind, rows)
}

cat("Extrapolation fit diagnostics from", INFILE, "\n")

for (m in METHODS) {
  df <- bench[bench$method == m, ]
  df <- df[is.finite(df$elapsed_s) & is.finite(df$peak_mb) &
           df$elapsed_s > 0 & df$peak_mb > 0, ]
  if (nrow(df) < 6) { message(m, ": too few rows"); next }

  cat("\n============================================================\n")
  cat("METHOD:", m, " (", nrow(df), "benchmark runs )\n")
  cat("============================================================\n")

  tf <- fit_time(df); mf <- fit_mem(df)
  qt <- quality(tf, "log-time"); qm <- quality(mf, "memory-MB")

  cat("\n-- TIME model (log-log power law) --\n")
  cat(sprintf("  R^2 = %.4f   adj R^2 = %.4f\n", qt$r2, qt$adj))
  cat(sprintf("  log-RMSE = %.3f  -> typical fold-error x%.2f\n",
              qt$rmse, exp(qt$rmse)))
  cat(sprintf("  Shapiro-Wilk p (residual normality) = %.3f  %s\n",
              qt$shapiro_p,
              if (is.na(qt$shapiro_p)) "" else
              if (qt$shapiro_p > 0.05) "(normal -> prediction intervals valid)"
              else "(non-normal -> treat intervals with caution)"))

  cat("\n-- MEMORY model (linear in K*p*n) --\n")
  cat(sprintf("  R^2 = %.4f   adj R^2 = %.4f\n", qm$r2, qm$adj))
  cat(sprintf("  RMSE = %.1f MB  (relative to typical peak)\n", qm$rmse))
  cat(sprintf("  Shapiro-Wilk p = %.3f\n", qm$shapiro_p))

  cat("\n-- LEAVE-HIGHEST-OUT per axis (predict each axis's largest from the rest) --\n")
  cat("   TIME:\n")
  lt <- loo_per_axis(df, fit_time, response_is_log = TRUE)
  if (!is.null(lt)) print(lt, row.names = FALSE)
  cat("   MEMORY:\n")
  lm_ <- loo_per_axis(df, fit_mem, response_is_log = FALSE)
  if (!is.null(lm_)) print(lm_, row.names = FALSE)
  cat("   (fold-error near 1.0 => the model extrapolates reliably on that axis)\n")

  # Diagnostic plots: Q-Q + residuals-vs-fitted, for both models.
  pdf(file.path(PLOT_DIR, sprintf("diag_%s.pdf", m)), width = 9, height = 7)
  op <- par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
  plot(fitted(tf), residuals(tf), main = paste(m, "TIME: resid vs fitted"),
       xlab = "fitted log-time", ylab = "residual"); abline(h = 0, lty = 3)
  qqnorm(residuals(tf), main = paste(m, "TIME: Q-Q")); qqline(residuals(tf))
  plot(fitted(mf), residuals(mf), main = paste(m, "MEM: resid vs fitted"),
       xlab = "fitted MB", ylab = "residual"); abline(h = 0, lty = 3)
  qqnorm(residuals(mf), main = paste(m, "MEM: Q-Q")); qqline(residuals(mf))
  par(op); dev.off()
  cat(sprintf("\n  wrote diag_%s.pdf (Q-Q + residuals-vs-fitted)\n", m))
}

cat("\n============================================================\n")
cat("How to read these:\n")
cat(" * High R^2 (>0.95) justifies extrapolating the fitted law.\n")
cat(" * log-RMSE fold-error is the typical multiplicative error on TIME.\n")
cat(" * Shapiro p > 0.05 => residuals normal => the 95% prediction intervals\n")
cat("   in 06_extrapolate_large_runs.R are well-calibrated.\n")
cat(" * A BEND in residuals-vs-fitted => the power law is curved; extrapolation\n")
cat("   would then be biased -- watch for this.\n")
cat(" * Leave-highest-out fold-errors near 1.0 are the strongest evidence that\n")
cat("   predicting BEYOND the data (the whole point) is trustworthy.\n")
