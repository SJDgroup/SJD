# =====================================================================
# 03_experiment_scalability_model.R   (REVIEWER 2, POINT 4)
#
# "Scalability is asserted, not shown." -> a benchmark table of WALL-CLOCK
# and PEAK MEMORY vs. matrix count / dimension / component number,
# two-stage vs joint (plus concat & sep for context).
#
# Uses simulate_general() so we can vary the number of matrices K, and takes
# p (genes) and n (cells) as inputs so the simulated data can be sized to
# REAL RNA-seq scale (e.g. p=20000, n=2000). Memory is measured NATIVELY in R
# (gc peak) so numbers are clean -- not through a Python bridge.
#
# Run:  source("03_experiment_scalability_model.R")
# =====================================================================

suppressMessages(library(SJD))
source("00_simulate_model.R")

# ---- Clean peak-memory reader (native R). --------------------------
# gc(reset=TRUE) zeroes the peak counters; after the fit, the "max used (Mb)"
# columns give peak megabytes for Ncells + Vcells. Sum = peak R heap for the fit.
peak_mem_mb <- function() {
  g <- gc(full = TRUE)
  mb_cols <- grep("Mb", colnames(g))
  sum(g[, mb_cols[length(mb_cols)]])      # last "Mb" column = max used (Mb)
}

# ---- Time + peak memory for one fit. -------------------------------
run_one <- function(method, data, group, comp_num) {
  # Two full passes: the first collects garbage left by the previous fit, the
  # second runs on an already-clean heap and zeroes the peak counters from a
  # settled state. R's GC is nondeterministic, so a single reset can leave the
  # heap in a different condition run-to-run -- the main source of peak-memory
  # jitter, most visible on the `d` sweep where the real effect is small.
  invisible(gc(reset = TRUE, full = TRUE))
  invisible(gc(reset = TRUE, full = TRUE))
  t0 <- proc.time()["elapsed"]
  r  <- switch(method,
    twoStageLCA = twoStageLCA(data, group, comp_num),
    jointPCA    = jointPCA(data, group, comp_num),
    concatPCA   = concatPCA(data, group, comp_num),
    sepPCA      = sepPCA(data, comp_num),          # no group arg
    stop("unknown method"))
  el <- as.numeric(proc.time()["elapsed"] - t0)
  list(elapsed = el, peak_mb = peak_mem_mb())
}

# Build inputs for a given (K, p, n, d); sepPCA needs a per-dataset comp_num.
build_inputs <- function(K, p, n, d) {
  sim <- simulate_general(K = K, p = p, n = n, d = d, SNR = 1, seed = 42)
  list(sim = sim, comp_sep = rep(d, K))
}

fit_dispatch <- function(method, inp) {
  cn <- if (method == "sepPCA") inp$comp_sep else inp$sim$comp_num
  run_one(method, inp$sim$data, inp$sim$group, cn)
}

methods <- c("twoStageLCA", "jointPCA", "concatPCA", "sepPCA")
reps    <- 10       # repeats per config; median + spread reported.
                    # 10 suppresses GC jitter in peak memory. Lower to 3 for a
                    # quick pass, raise for the final paper-scale numbers.

# =====================================================================
# BASELINE + SWEEP GRID.
# Edit `baseline` to your real RNA-seq scale, then each grid varies ONE axis.
# Defaults are modest so a first run is quick; bump for paper-scale numbers.
# =====================================================================
baseline <- list(K = 4, p = 2000, n = 500, d = 2)

# ---- Sweep grids: ranges requested by Carlo (07-23) ------------------
# "K is fine up to 16." "For p, a max of 100 grand [100,000]." "For n... a
# minimum of something like 200,000 or 300,000, maybe even half a million."
# "Components maybe up to 50." And on resolution: "you can make big steps...
# I don't think we'll need high resolution."
#
# One axis moves at a time around `baseline`, which is what keeps this
# tractable: p=100k with n=500 is ~1.6 GB of data, but p=100k AND n=200k
# together would be ~640 GB. Never raise two axes at once here.
grids <- list(
  K = c(2, 4, 8, 16),                                  # matrix COUNT (unchanged)
  p = c(1000, 5000, 20000, 50000, 100000),             # genes, up to 100k
  n = c(500, 5000, 50000, 200000, 500000),             # cells, up to 500k
  d = c(2, 5, 10, 20, 50)                              # components, up to 50
)

# ---- Memory feasibility guard ---------------------------------------
# Raw data alone is K * p * n * 8 bytes; SJD then allocates more on top. Rather
# than dying mid-sweep on the largest configs, estimate first and skip with a
# clear message. Raise MAX_DATA_GB if you run this on a big-memory machine.
MAX_DATA_GB <- 14

data_gb <- function(K, p, n) K * p * n * 8 / 1e9

feasible <- function(cfg) {
  gbytes <- data_gb(cfg$K, cfg$p, cfg$n)
  need_cols <- (cfg$K + 1) * cfg$d          # Stiefel: needs <= p orthonormal cols
  if (need_cols > cfg$p) {
    return(list(ok = FALSE, why = sprintf("needs %d orthonormal cols > p=%d",
                                          need_cols, cfg$p)))
  }
  if (gbytes > MAX_DATA_GB) {
    return(list(ok = FALSE, why = sprintf("raw data %.1f GB > MAX_DATA_GB=%.1f",
                                          gbytes, MAX_DATA_GB)))
  }
  list(ok = TRUE, why = sprintf("%.2f GB", gbytes))
}

# Show the plan (and what will be skipped) before spending hours on it.
cat("=== Sweep plan: raw-data size per config ===\n")
for (axis in names(grids)) {
  for (val in grids[[axis]]) {
    cfg <- modifyList(baseline, setNames(list(val), axis))
    f <- feasible(cfg)
    cat(sprintf("  %s=%-7s K=%-3d p=%-7d n=%-7d d=%-3d  %s%s\n",
                axis, val, cfg$K, cfg$p, cfg$n, cfg$d,
                if (f$ok) "" else "SKIP: ", f$why))
  }
}
cat("\n")

# ---- PREFLIGHT: cheap config, every method must run -----------------
{
  cat("Preflight (small):\n")
  inp <- build_inputs(K = 3, p = 500, n = 200, d = 2)
  for (m in methods) {
    r <- tryCatch(fit_dispatch(m, inp),
                  error = function(e) stop(sprintf("PREFLIGHT FAILED %s: %s", m, conditionMessage(e))))
    cat(sprintf("  %-12s OK  %.3fs  %.1f MB\n", m, r$elapsed, r$peak_mb))
  }
  cat("Preflight passed.\n\n")
}

# ---- Run the full grid ----------------------------------------------
bench <- list(); bi <- 0
for (axis in names(grids)) {
  cat("== sweeping", axis, "==\n")
  for (val in grids[[axis]]) {
    cfg <- modifyList(baseline, setNames(list(val), axis))
    f <- feasible(cfg)
    if (!f$ok) { cat(sprintf("   %s=%s SKIPPED (%s)\n", axis, val, f$why)); next }
    inp <- tryCatch(build_inputs(cfg$K, cfg$p, cfg$n, cfg$d),
                    error = function(e) { message("build ", axis, "=", val, ": ", conditionMessage(e)); NULL })
    if (is.null(inp)) next
    for (m in methods) {
      ts <- numeric(reps); ps <- numeric(reps); ok <- TRUE
      for (r in seq_len(reps)) {
        res <- tryCatch(fit_dispatch(m, inp),
                        error = function(e) { message(m, " ", axis, "=", val, ": ", conditionMessage(e)); NULL })
        if (is.null(res)) { ok <- FALSE; break }
        ts[r] <- res$elapsed; ps[r] <- res$peak_mb
      }
      if (!ok) next
      bi <- bi + 1
      bench[[bi]] <- data.frame(
        axis = axis, value = val, method = m,
        K = cfg$K, p = cfg$p, n = cfg$n, d = cfg$d,
        # central value = median (robust to a single slow/heavy run)
        elapsed_s     = median(ts),
        peak_mb       = median(ps),
        # spread, for error bars and for reporting honest variability
        # NB: names must be <yvar>_min / <yvar>_max so plot_scaling's
        # paste0(yvar, "_min") lookup resolves for BOTH elapsed_s and peak_mb.
        elapsed_s_sd  = stats::sd(ts),
        elapsed_s_min = min(ts),
        elapsed_s_max = max(ts),
        peak_mb_sd    = stats::sd(ps),
        peak_mb_min   = min(ps),
        peak_mb_max   = max(ps),
        reps          = reps,
        stringsAsFactors = FALSE)
    }
    # Release this config's matrices before building the next one. At the
    # extended ranges a single config can hold GBs; leaving it resident would
    # inflate the NEXT config's peak-memory reading and can exhaust RAM.
    rm(inp); invisible(gc(full = TRUE))
    cat(sprintf("   %s=%s done  (%s)\n", axis, val, f$why))
  }
}
bench_df <- do.call(rbind, bench)
stopifnot(nrow(bench_df) > 0)
write.csv(bench_df, "scalability_raw.csv", row.names = FALSE)

# ---- The benchmark TABLE the reviewer asked for (two-stage vs joint) ----
# Wide table: for each axis value, time (s) and mem (MB) per method.
make_table <- function(df, axis) {
  sub <- df[df$axis == axis, ]
  t_wide <- reshape(sub[, c("value", "method", "elapsed_s")],
                    idvar = "value", timevar = "method", direction = "wide")
  m_wide <- reshape(sub[, c("value", "method", "peak_mb")],
                    idvar = "value", timevar = "method", direction = "wide")
  list(time = t_wide, mem = m_wide)
}
for (axis in names(grids)) {
  cat(sprintf("\n=== Wall-clock seconds vs %s ===\n", axis))
  print(make_table(bench_df, axis)$time, row.names = FALSE)
  cat(sprintf("=== Peak memory (MB) vs %s ===\n", axis))
  print(make_table(bench_df, axis)$mem, row.names = FALSE)
}
write.csv(bench_df[, c("axis","value","method","K","p","n","d",
                       "elapsed_s","elapsed_s_sd","elapsed_s_min","elapsed_s_max",
                       "peak_mb","peak_mb_sd","peak_mb_min","peak_mb_max","reps")],
          "scalability_table.csv", row.names = FALSE)

# ---- Measurement-stability summary ----------------------------------
# Peak memory is the noisy quantity (nondeterministic GC). This prints how
# variable each axis actually was, so you can state it rather than be asked.
cat("\n=== Measurement stability: mean relative spread (max-min)/median ===\n")
stab <- do.call(rbind, lapply(names(grids), function(ax) {
  s <- bench_df[bench_df$axis == ax, ]
  data.frame(axis = ax,
             time_spread_pct = round(100 * mean((s$elapsed_s_max - s$elapsed_s_min) /
                                                pmax(s$elapsed_s, 1e-9)), 1),
             mem_spread_pct  = round(100 * mean((s$peak_mb_max - s$peak_mb_min) /
                                                pmax(s$peak_mb, 1e-9)), 1))
}))
print(stab, row.names = FALSE)
cat("Large mem_spread_pct on an axis => apparent trend there is partly GC jitter.\n")

# ---- Scaling plots (log-log; slope ~ empirical complexity exponent) ----
#   yvar   : "elapsed_s" or "peak_mb" (the median column)
#   lo/hi  : matching min/max columns, drawn as error bars across `reps` runs.
# Error bars are min-max over repeats, which is the honest thing to show for
# peak memory: R's GC is nondeterministic, so a single number would overstate
# precision. On the `d` sweep especially, the bars make clear how much of any
# apparent trend is real versus measurement jitter.
plot_scaling <- function(df, axis, yvar, ylab, file) {
  d <- df[df$axis == axis, ]
  lo_var <- paste0(yvar, "_min"); hi_var <- paste0(yvar, "_max")
  have_bars <- all(c(lo_var, hi_var) %in% names(d))
  cols <- c(twoStageLCA="#1b7837", jointPCA="#762a83", concatPCA="#b35806", sepPCA="#2166ac")
  floor_ <- 1e-3
  # y-range must span the error bars, not just the medians
  yall <- pmax(c(d[[yvar]], if (have_bars) c(d[[lo_var]], d[[hi_var]])), floor_)
  pdf(file, width = 6.5, height = 5)
  plot(NA, xlim = range(d$value), ylim = range(yall), log = "xy",
       xlab = axis, ylab = ylab, main = sprintf("%s vs %s", ylab, axis))
  for (m in names(cols)) {
    dd <- d[d$method == m, ]; dd <- dd[order(dd$value), ]
    if (nrow(dd) < 1) next
    yv <- pmax(dd[[yvar]], floor_)
    if (have_bars) {
      lo <- pmax(dd[[lo_var]], floor_); hi <- pmax(dd[[hi_var]], floor_)
      # only draw a bar where there is actual spread
      keep <- which(hi > lo)
      if (length(keep)) {
        arrows(dd$value[keep], lo[keep], dd$value[keep], hi[keep],
               col = cols[m], angle = 90, code = 3, length = 0.03)
      }
    }
    lines(dd$value, yv, col = cols[m], lwd = 2, type = "b", pch = 19)
    if (nrow(dd) >= 2) {
      sl <- coef(lm(log10(yv) ~ log10(dd$value)))[2]
      # relative spread tells you how trustworthy that exponent is
      rel <- if (have_bars) mean((pmax(dd[[hi_var]],floor_) - pmax(dd[[lo_var]],floor_)) / yv) else NA
      cat(sprintf("  %-12s %s-scaling exponent in %s: %6.2f   (mean rel. spread %.1f%%)\n",
                  m, yvar, axis, sl, 100 * ifelse(is.na(rel), 0, rel)))
    }
  }
  legend("topleft", legend = names(cols), col = cols, lwd = 2, pch = 19, bty = "n")
  dev.off(); cat("wrote", file, "\n")
}
cat("\nEmpirical scaling exponents:\n")
for (axis in names(grids)) {
  plot_scaling(bench_df, axis, "elapsed_s", "wall-clock (s)", sprintf("scaling_time_%s.pdf", axis))
  plot_scaling(bench_df, axis, "peak_mb",   "peak mem (MB)",  sprintf("scaling_mem_%s.pdf",  axis))
}

cat("\nExperiment (Point 4) complete.\n")
cat("  table: scalability_table.csv ; raw: scalability_raw.csv\n")
cat("  figures: scaling_time_*.pdf, scaling_mem_*.pdf\n")
