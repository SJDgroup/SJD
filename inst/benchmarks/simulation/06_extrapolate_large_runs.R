# =====================================================================
# 06_extrapolate_large_runs.R
#
# Estimates wall-clock time and peak memory for "big on everything" runs
# that are too large to actually execute (Carlo, 08-05): large genes AND
# large cells AND several matrices in one run. Instead of running them, we
# fit models to the measured benchmark surface and EXTRAPOLATE -- Brian's
# "treat it as a machine-learning problem, put the settings in as predictors,
# extrapolate out."
#
# IMPORTANT MODELING CHOICE (validated before writing this):
#   * TIME   -> log-log power law: log t = b0 + bK logK + bp logp + bn logn + bd logd.
#               Matrix ops have power-law complexity; the measured scaling plots
#               were already near-linear on log-log. This form EXTRAPOLATES,
#               which tree/CART models cannot do (they return a flat nearest-leaf
#               value outside the training range).
#   * MEMORY -> linear in DATA SIZE (K*p*n): peak memory is fundamentally bytes
#               held in RAM, so it must scale ~linearly with the number of matrix
#               elements. A free power law fit to one-axis-at-a-time sweeps badly
#               UNDER-estimates it (it cannot see the joint K*p*n growth). We fit
#               mem = a + b*(K*p*n) instead, which is physically correct and whose
#               slope b is interpretable as bytes-per-element.
#
# Everything the user changes is in the CONFIG block. Reusable for the NMF
# paper: point INFILE at the NMF benchmark CSV and it just works.
#
# Run:  source("06_extrapolate_large_runs.R")
# =====================================================================

# ======================= CONFIG (edit here) ==========================
INFILE  <- "scalability_raw.csv"     # benchmark results to learn from
OUTFILE <- "large_run_estimates.csv" # where predictions are written

# Which methods to model (one model set per method). NULL = all in the file.
METHODS <- NULL                       # e.g. c("twoStageLCA", "jointPCA")

# Practical thresholds for the verdict column.
RAM_LIMIT_GB    <- 1000               # Carlo's cluster max (~1 TB)
TIME_LIMIT_HOURS <- 24 * 30           # ~1 month patience

# The big target points to estimate. Add/remove rows freely; each needs
# K (matrices), p (genes), n (cells), d (components).
TARGETS <- data.frame(
  label = c("2 mat, 100k x 500k, d10",
            "4 mat, 100k x 500k, d10"),
  K = c(2, 4),
  p = c(100000, 100000),
  n = c(500000, 500000),
  d = c(10, 10),
  stringsAsFactors = FALSE
)
# =====================================================================

stopifnot(file.exists(INFILE))
bench <- read.csv(INFILE, stringsAsFactors = FALSE)
need <- c("K", "p", "n", "d", "method", "elapsed_s", "peak_mb")
miss <- setdiff(need, names(bench))
if (length(miss)) stop("INFILE missing columns: ", paste(miss, collapse = ", "))

if (is.null(METHODS)) METHODS <- sort(unique(bench$method))

# ---- Fit the two models for one method ------------------------------
fit_models <- function(df) {
  df <- df[is.finite(df$elapsed_s) & is.finite(df$peak_mb) &
           df$elapsed_s > 0 & df$peak_mb > 0, ]
  if (nrow(df) < 6)
    stop("need >= 6 benchmark rows to fit; have ", nrow(df))

  # TIME: log-log power law
  time_fit <- lm(log(elapsed_s) ~ log(K) + log(p) + log(n) + log(d), data = df)

  # MEMORY: linear in data size (K*p*n). Keep d as a tiny extra term in case
  # component count adds a little (it barely did in the measurements).
  df$datasize <- with(df, K * p * n)
  mem_fit <- lm(peak_mb ~ datasize + d, data = df)

  list(time = time_fit, mem = mem_fit, n_obs = nrow(df),
       # measured ranges, to flag how far each target extrapolates
       range = lapply(df[c("K","p","n","d")], range))
}

# ---- Predict at a target, with interval + extrapolation flag --------
predict_target <- function(models, tg) {
  newd <- data.frame(K = tg$K, p = tg$p, n = tg$n, d = tg$d)
  newd$datasize <- newd$K * newd$p * newd$n

  # time: predict on log scale, back-transform, with prediction interval
  tp <- predict(models$time, newd, interval = "prediction", level = 0.95)
  t_s  <- exp(tp[, "fit"]); t_lo <- exp(tp[, "lwr"]); t_hi <- exp(tp[, "upr"])

  # memory: linear scale directly
  mp <- predict(models$mem, newd, interval = "prediction", level = 0.95)
  m_mb <- mp[, "fit"]; m_lo <- mp[, "lwr"]; m_hi <- mp[, "upr"]

  # how far outside the measured box is this target? (max fold beyond max)
  fold <- max(
    tg$K / models$range$K[2], tg$p / models$range$p[2],
    tg$n / models$range$n[2], tg$d / models$range$d[2]
  )

  data.frame(
    time_hours   = round(t_s / 3600, 2),
    time_lo_h    = round(pmax(t_lo, 0) / 3600, 2),
    time_hi_h    = round(t_hi / 3600, 2),
    mem_GB       = round(m_mb / 1000, 1),
    mem_lo_GB    = round(pmax(m_lo, 0) / 1000, 1),
    mem_hi_GB    = round(m_hi / 1000, 1),
    raw_data_GB  = round(tg$K * tg$p * tg$n * 8 / 1e9, 0),
    extrapolation_fold = round(fold, 1)
  )
}

# ---- Run for every method x target ----------------------------------
cat("Fitting scaling models from", INFILE, "\n\n")
out <- list(); oi <- 0
for (m in METHODS) {
  dfm <- bench[bench$method == m, ]
  models <- tryCatch(fit_models(dfm),
                     error = function(e) { message(m, ": ", conditionMessage(e)); NULL })
  if (is.null(models)) next

  # report the fitted scaling exponents (the interpretable summary)
  te <- coef(models$time)
  cat(sprintf("[%s]  time ~ K^%.2f p^%.2f n^%.2f d^%.2f   (from %d runs)\n",
              m, te["log(K)"], te["log(p)"], te["log(n)"], te["log(d)"], models$n_obs))
  mb <- coef(models$mem)
  cat(sprintf("        memory ~ %.0f MB + %.2e MB per (K*p*n element)  [%.1f bytes/elem]\n",
              mb["(Intercept)"], mb["datasize"], mb["datasize"] * 1e6))

  for (r in seq_len(nrow(TARGETS))) {
    est <- predict_target(models, TARGETS[r, ])
    est$method <- m
    est$target <- TARGETS$label[r]
    est$fits_RAM   <- ifelse(est$mem_GB   <= RAM_LIMIT_GB,     "yes", "NO")
    est$fits_time  <- ifelse(est$time_hours <= TIME_LIMIT_HOURS, "yes", "NO")
    oi <- oi + 1
    out[[oi]] <- est
  }
}
res <- do.call(rbind, out)
res <- res[, c("method","target","time_hours","time_lo_h","time_hi_h",
               "mem_GB","mem_lo_GB","mem_hi_GB","raw_data_GB",
               "extrapolation_fold","fits_RAM","fits_time")]
write.csv(res, OUTFILE, row.names = FALSE)

cat("\n=== Extrapolated large-run estimates ===\n")
cat("(intervals are 95% prediction intervals; extrapolation_fold = how many x\n",
    " beyond the largest measured value on the most-stretched axis)\n\n")
print(res, row.names = FALSE)

cat(sprintf("\nThresholds: RAM <= %d GB, time <= %.0f h (~%.0f days).\n",
            RAM_LIMIT_GB, TIME_LIMIT_HOURS, TIME_LIMIT_HOURS / 24))
cat("\nHONEST FRAMING for the paper:\n")
cat(" * These are EXTRAPOLATIONS beyond the measured range, specific to the\n",
    "  current SJD implementation (no chunking / parallelization / sampling).\n")
cat(" * Time is a power-law fit; memory is modeled as linear in data size\n",
    "  (K*p*n), since peak memory is fundamentally the array held in RAM.\n")
cat(" * Wide intervals at large extrapolation_fold are the honest uncertainty.\n")
cat("\nWrote", OUTFILE, "\n")
