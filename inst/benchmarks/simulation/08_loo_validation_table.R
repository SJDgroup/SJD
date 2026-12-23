# =====================================================================
# 08_loo_validation_table.R
#
# Produces an ACTUAL vs PREDICTED table for the leave-highest-out check:
# for each axis, drop its largest measured value, refit on the rest, predict
# the held-out point, and show the real measurement next to the prediction.
#
# This is the evidence that the extrapolation MECHANISM works -- the model is
# asked to reach past its data to a point we actually measured, so we can grade
# it. (The main table in large_run_estimates.csv is the full-data extrapolation
# to the un-measurable big targets; THIS table validates that we should trust
# it.)
#
# Run:  source("08_loo_validation_table.R")
# =====================================================================

INFILE  <- "scalability_raw.csv"
OUTFILE <- "loo_validation_table.csv"
METHODS <- NULL                       # NULL = all methods in the file

stopifnot(file.exists(INFILE))
bench <- read.csv(INFILE, stringsAsFactors = FALSE)
if (is.null(METHODS)) METHODS <- sort(unique(bench$method))

fit_time <- function(df) lm(log(elapsed_s) ~ log(K) + log(p) + log(n) + log(d), data = df)
fit_mem  <- function(df) { df$datasize <- df$K * df$p * df$n
                           lm(peak_mb ~ datasize + d, data = df) }

rows <- list(); ri <- 0
for (m in METHODS) {
  df <- bench[bench$method == m, ]
  df <- df[is.finite(df$elapsed_s) & is.finite(df$peak_mb) &
           df$elapsed_s > 0 & df$peak_mb > 0, ]
  if (nrow(df) < 7) { message(m, ": too few rows"); next }

  for (ax in c("K", "p", "n", "d")) {
    mx   <- max(df[[ax]])
    test <- df[[ax]] == mx
    if (sum(test) == 0 || sum(!test) < 6) next
    train <- df[!test, , drop = FALSE]
    held  <- df[test, , drop = FALSE][1, , drop = FALSE]   # the held-out point
    held$datasize <- held$K * held$p * held$n

    # TIME: fit on smaller points, predict the held-out largest
    tf <- fit_time(train)
    t_pred <- exp(predict(tf, held))
    t_act  <- held$elapsed_s

    # MEMORY
    mf <- fit_mem(train)
    m_pred <- predict(mf, held)
    m_act  <- held$peak_mb

    ri <- ri + 1
    rows[[ri]] <- data.frame(
      method = m, axis_held_out = ax, held_value = mx,
      time_actual_s = round(t_act, 3),
      time_pred_s   = round(t_pred, 3),
      time_fold_err = round(max(t_pred / t_act, t_act / t_pred), 2),
      mem_actual_MB = round(m_act, 1),
      mem_pred_MB   = round(m_pred, 1),
      mem_fold_err  = round(max(m_pred / m_act, m_act / m_pred), 2),
      stringsAsFactors = FALSE
    )
  }
}
tab <- do.call(rbind, rows)
write.csv(tab, OUTFILE, row.names = FALSE)

cat("=== Leave-highest-out validation: actual vs predicted ===\n")
cat("(each axis's LARGEST measured point, predicted from the smaller ones)\n\n")
print(tab, row.names = FALSE)

cat("\nfold_err = max(pred/actual, actual/pred); 1.00 = perfect.\n")
cat("Small fold-errors here = the model reaches past its data accurately,\n")
cat("which is what licenses trusting the big extrapolations.\n")
cat("\nWrote", OUTFILE, "\n")
