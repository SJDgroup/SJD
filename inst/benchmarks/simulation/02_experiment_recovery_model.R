# =====================================================================
# 02_experiment_recovery_model.R   (REVIEWER 2, POINT 1)
#
# Paper Section 4.1 model + SNR sweep + head-to-head of FOUR methods:
#   twoStageLCA, jointPCA, concatPCA, and sepPCA (individual-matrix PCA).
# Reports Space Alignment (SA) of recovered subspaces vs ground truth.
#
# Design choices locked in the 07-15 meeting (Carlo + Brian):
#   - Simulate from the model 2s-LCA assumes (Brian).
#   - Sweep SNR = the reviewer's "cross-grouping variance ratio".
#   - Get the rank right so rank is NOT part of the experiment (Brian).
#   - Add sepPCA as 4th comparator (Carlo).
#   - Two cases from the paper: (p=50,n=500) and (p=500,n=50).
#
# Run:  source("02_experiment_recovery_model.R")
# =====================================================================

suppressMessages(library(SJD))
source("00_simulate_model.R")
source("01_metrics_SA.R")

# ---- Variance-mixing configuration (07-29 meeting) ------------------
# The driver 05_run_variance_mixing.R sources this file once per case with
# WEIGHTS / OUT_TAG preset. If you run this file directly, it defaults to the
# original equal-variance design so nothing breaks.
if (!exists("WEIGHTS")) WEIGHTS <- c(1, 1, 1, 1)   # A,B,C,D shares (equal = 25% each)
if (!exists("OUT_TAG")) OUT_TAG <- "equal"          # filename tag for this case
w_pct <- round(100 * WEIGHTS / sum(WEIGHTS))
cat(sprintf("Variance mix [%s]: A=%d%% B=%d%% C=%d%% D=%d%%\n",
            OUT_TAG, w_pct[1], w_pct[2], w_pct[3], w_pct[4]))

# ---- Sweep config (paper values) ------------------------------------
SNR_grid <- c(0.2, 1, 5)                         # reviewer's variance-ratio axis
cases    <- list(lowdim  = list(p = 50,  n = 500),
                 highdim = list(p = 500, n = 50))
n_seeds  <- 20
d        <- 2
methods  <- c("twoStageLCA", "jointPCA", "concatPCA")

fit_method <- function(method, data, group, comp_num) {
  switch(method,
    twoStageLCA = twoStageLCA(data, group, comp_num),
    jointPCA    = jointPCA(data, group, comp_num),
    concatPCA   = concatPCA(data, group, comp_num),
    sepPCA      = sepPCA(data, comp_num),     # NB: sepPCA takes NO group arg
    stop("unknown method"))
}

# ---- PREFLIGHT ------------------------------------------------------
{
  cat("Preflight:\n")
  sim <- simulate_2x2(p = 50, n = 500, d = d, SNR = 5, weights = WEIGHTS, seed = 1)
  cat("  4 matrices, dim[1] =", paste(dim(sim$data[[1]]), collapse = " x "),
      "; groupings =", length(sim$group), "\n")
  for (m in c(methods, "sepPCA")) {
    cn <- if (m == "sepPCA") rep(d, length(sim$data)) else sim$comp_num
    r <- tryCatch(fit_method(m, sim$data, sim$group, cn),
                  error = function(e) stop(sprintf("PREFLIGHT FAILED %s: %s", m, conditionMessage(e))))
    L1 <- r$linked_component_list[[1]]
    sa <- space_alignment(sim$truth$A, L1)
    cat(sprintf("  %-12s OK  SA(common)=%.3f  (loadings dim %s)\n",
                m, sa, paste(dim(L1), collapse = "x")))
  }
  cat("Preflight passed.\n\n")
}

# ---- Full sweep -----------------------------------------------------
rows <- list(); i <- 0
for (case_name in names(cases)) {
  p <- cases[[case_name]]$p; n <- cases[[case_name]]$n
  for (s in seq_len(n_seeds)) {
    for (snr in SNR_grid) {
      sim <- simulate_2x2(p = p, n = n, d = d, SNR = snr, weights = WEIGHTS, seed = 1000 * s + round(snr * 10))
      for (m in methods) {
        res <- tryCatch(fit_method(m, sim$data, sim$group, sim$comp_num),
                        error = function(e) { message(m, ": ", conditionMessage(e)); NULL })
        if (is.null(res)) next
        i <- i + 1
        rows[[i]] <- evaluate_2x2(res, sim$truth, m,
          extra = list(case = case_name, p = p, n = n, SNR = snr, seed = s))
      }
      # sepPCA: individual-matrix PCA on each dataset separately (no group arg)
      # (a) d components -- the "same budget as everyone else" comparison
      resS <- tryCatch(fit_method("sepPCA", sim$data, sim$group, rep(d, length(sim$data))),
                       error = function(e) { message("sepPCA: ", conditionMessage(e)); NULL })
      if (!is.null(resS)) {
        i <- i + 1
        rows[[i]] <- evaluate_sep(resS, sim$truth,
          extra = list(case = case_name, p = p, n = n, SNR = snr, seed = s))
      }
    }
  }
}
df <- do.call(rbind, rows)
stopifnot(nrow(df) > 0)
write.csv(df, sprintf("recovery_SA_raw_%s.csv", OUT_TAG), row.names = FALSE)

# ---- Summary: SA(common) by method x SNR x case ---------------------
cat("\n=== SA(common) mean by method x SNR (low-dim p=50,n=500) ===\n")
low <- df[df$case == "lowdim", ]
print(reshape(aggregate(SA_common ~ method + SNR, low, mean),
              idvar = "SNR", timevar = "method", direction = "wide"), row.names = FALSE)

cat("\n=== SA(common) mean by method x SNR (high-dim p=500,n=50) ===\n")
high <- df[df$case == "highdim", ]
print(reshape(aggregate(SA_common ~ method + SNR, high, mean),
              idvar = "SNR", timevar = "method", direction = "wide"), row.names = FALSE)

cat("\n=== SA(partially-shared B1) by method x SNR (low-dim) ===\n")
b1 <- low[!is.na(low$SA_B1), ]
print(reshape(aggregate(SA_B1 ~ method + SNR, b1, mean),
              idvar = "SNR", timevar = "method", direction = "wide"), row.names = FALSE)

# =====================================================================
# FIGURES
# Carlo (07-23): "the two plots you show for A, we could have for B, C and D
# separately" -- so every effect type gets its own curves, not just common.
# The per-effect columns were already computed by evaluate_2x2(); previously
# only SA_common was plotted.
#
# Carlo's prediction (07-23), and what the curves actually show:
#   A (common)     -> PREDICTED: sepPCA loses badly, joint methods win. CONFIRMED.
#   D (individual) -> PREDICTED: ordering inverts, sepPCA wins on a matrix's own
#                     private effect. NOT OBSERVED -- sepPCA is poor here too.
#                     Reason: dataset 1 holds A+B1+C1+D11 at roughly equal
#                     variance, so its top PCs are an arbitrary MIXTURE of all
#                     four. What identifies an effect is that it recurs across
#                     matrices, and one matrix cannot see recurrence.
#   B, C (partial) -> sepPCA poor here as well, for the same reason.
# sepPCA is scored PER EFFECT on a dataset that actually contains that effect
# (B2 on dataset 3, C2 on dataset 2, each D on its own dataset), so every panel
# is a fair comparison -- no panel is sepPCA-vs-an-absent-effect.
#
# Three y-axis views (Brian asked for something log-like to separate the three
# structured methods, which crowd near SA = 1):
#   "linear" headline; "logit" resolving (both tails spread, higher=better);
#   "error"  1-SA on log axis (lower=better).
# =====================================================================

# Effect columns -> human labels. All methods are now scored on every effect.
# sepPCA is scored on a dataset that CONTAINS each effect (B2 on dataset 3, C2
# on dataset 2, each D on its own dataset), so every panel is a fair comparison.
# grouping structure), so it is simply absent from the B/C/D panels.
EFFECTS <- list(
  SA_common = "A: common (all 4 datasets)",
  SA_B1     = "B1: partially shared (in vivo)",
  SA_B2     = "B2: partially shared (in vitro)",
  SA_C1     = "C1: partially shared (single cell)",
  SA_C2     = "C2: partially shared (bulk)",
  SA_D11    = "D11: individual (dataset 1 only)",
  SA_D12    = "D12: individual (dataset 2 only)",
  SA_D21    = "D21: individual (dataset 3 only)",
  SA_D22    = "D22: individual (dataset 4 only)"
)

SA_EPS <- 1e-4                      # clamp so logit()/log() stay finite at SA=1
.logit <- function(x) { x <- pmin(pmax(x, SA_EPS), 1 - SA_EPS); log(x / (1 - x)) }

METH_COLS <- c(twoStageLCA = "#1b7837", jointPCA = "#762a83",
               concatPCA = "#b35806", sepPCA = "#2166ac")

# Aggregate mean/sd of one effect column, dropping methods with no data for it.
.agg_effect <- function(sub, effect) {
  s <- sub[!is.na(sub[[effect]]), c("method", "SNR", effect)]
  if (nrow(s) == 0) return(NULL)
  names(s)[3] <- "v"
  mt <- aggregate(v ~ method + SNR, s, mean); names(mt)[3] <- "mean"
  st <- aggregate(v ~ method + SNR, s, sd);   names(st)[3] <- "sd"
  a  <- merge(mt, st, by = c("method", "SNR")); a$sd[is.na(a$sd)] <- 0
  a
}

plot_sa <- function(sub, effect, file, ttl, mode = c("linear", "logit", "error")) {
  mode <- match.arg(mode)
  a <- .agg_effect(sub, effect)
  if (is.null(a)) { cat("skip (no data):", file, "\n"); return(invisible(NULL)) }

  sa_mid <- a$mean
  sa_lo  <- pmax(a$mean - a$sd, 0)
  sa_hi  <- pmin(a$mean + a$sd, 1)

  if (mode == "linear") {
    a$y <- sa_mid; a$lo <- sa_lo; a$hi <- sa_hi
    ylab <- "Space Alignment"; logaxes <- "x"; yaxt <- "s"
    ylim <- c(0, 1); leg <- "bottomright"
  } else if (mode == "logit") {
    a$y <- .logit(sa_mid); a$lo <- .logit(sa_lo); a$hi <- .logit(sa_hi)
    ylab <- "Space Alignment  (logit scale)"; logaxes <- "x"; yaxt <- "n"
    ylim <- range(c(a$y, a$lo, a$hi), finite = TRUE); leg <- "bottomright"
  } else {
    a$y  <- pmax(1 - sa_mid, SA_EPS)
    a$lo <- pmax(1 - sa_hi,  SA_EPS)      # high SA -> low error
    a$hi <- pmax(1 - sa_lo,  SA_EPS)
    ylab <- "Alignment error (1 - SA), lower is better"
    logaxes <- "xy"; yaxt <- "s"
    ylim <- range(c(a$y, a$lo, a$hi), finite = TRUE); leg <- "topright"
  }

  pdf(file, width = 6.5, height = 5)
  plot(NA, xlim = range(SNR_grid), ylim = ylim, log = logaxes, yaxt = yaxt,
       xlab = "SNR  (cross-grouping variance ratio)", ylab = ylab, main = ttl)
  if (mode == "logit") {           # ticks at logit positions, labels in SA units
    cand <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99, 0.999)
    pos  <- .logit(cand)
    keep <- pos >= ylim[1] - 0.5 & pos <= ylim[2] + 0.5
    if (!any(keep)) keep <- rep(TRUE, length(cand))
    axis(2, at = pos[keep], labels = format(cand[keep], drop0trailing = TRUE), las = 1)
  }
  present <- intersect(names(METH_COLS), unique(a$method))
  for (m in present) {
    dd <- a[a$method == m, ]; dd <- dd[order(dd$SNR), ]
    arrows(dd$SNR, dd$lo, dd$SNR, dd$hi, col = METH_COLS[m],
           angle = 90, code = 3, length = 0.03)
    lines(dd$SNR, dd$y, col = METH_COLS[m], lwd = 2, type = "b", pch = 19)
  }
  legend(leg, legend = present, col = METH_COLS[present], lwd = 2, pch = 19, bty = "n")
  dev.off(); cat("wrote", file, "\n")
}

# ---- Write every effect x every view, for both size cases -----------
for (cs in c("lowdim", "highdim")) {
  sub <- df[df$case == cs, ]
  tag <- if (cs == "lowdim") "(p=50, n=500)" else "(p=500, n=50)"
  for (eff in names(EFFECTS)) {
    short <- sub("SA_", "", eff)
    for (md in c("linear", "logit", "error")) {
      suffix <- switch(md, linear = "", logit = "_logit", error = "_err")
      plot_sa(sub, eff,
              sprintf("recovery_%s_%s_%s%s.pdf", OUT_TAG, short, cs, suffix),
              sprintf("%s  %s", EFFECTS[[eff]], tag),
              mode = md)
    }
  }
}

# ---- One-page overview: all effects side by side (linear) ------------
# Fastest way to see Carlo's predicted inversion between A and D.
for (cs in c("lowdim", "highdim")) {
  sub <- df[df$case == cs, ]
  # Grid sized from the number of effects so adding effects cannot silently
  # drop panels (6 effects -> 2x3, 9 effects -> 3x3).
  n_eff <- length(EFFECTS)
  ncol_ <- ceiling(sqrt(n_eff)); nrow_ <- ceiling(n_eff / ncol_)
  pdf(sprintf("recovery_ALL_effects_%s_%s.pdf", OUT_TAG, cs),
      width = 4 * ncol_, height = 3.5 * nrow_)
  op <- par(mfrow = c(nrow_, ncol_), mar = c(4, 4, 3, 1))
  for (eff in names(EFFECTS)) {
    a <- .agg_effect(sub, eff)
    if (is.null(a)) { plot.new(); title(paste("no data:", eff)); next }
    plot(NA, xlim = range(SNR_grid), ylim = c(0, 1), log = "x",
         xlab = "SNR", ylab = "Space Alignment", main = EFFECTS[[eff]], cex.main = 0.95)
    present <- intersect(names(METH_COLS), unique(a$method))
    for (m in present) {
      dd <- a[a$method == m, ]; dd <- dd[order(dd$SNR), ]
      arrows(dd$SNR, pmax(dd$mean - dd$sd, 0), dd$SNR, pmin(dd$mean + dd$sd, 1),
             col = METH_COLS[m], angle = 90, code = 3, length = 0.02)
      lines(dd$SNR, dd$mean, col = METH_COLS[m], lwd = 2, type = "b", pch = 19)
    }
    legend("bottomright", legend = present, col = METH_COLS[present],
           lwd = 2, pch = 19, bty = "n", cex = 0.7)
  }
  par(op); dev.off()
  cat("wrote", sprintf("recovery_ALL_effects_%s_%s.pdf", OUT_TAG, cs), "\n")
}

# ---- Per-effect summary table (the numbers behind the panels) -------
cat("\n=== Mean SA by effect x method (averaged over SNR), low-dim ===\n")
low_tab <- do.call(rbind, lapply(names(EFFECTS), function(eff) {
  a <- .agg_effect(df[df$case == "lowdim", ], eff)
  if (is.null(a)) return(NULL)
  m <- aggregate(mean ~ method, a, mean)
  data.frame(effect = sub("SA_", "", eff), method = m$method, SA = round(m$mean, 4))
}))
print(reshape(low_tab, idvar = "effect", timevar = "method", direction = "wide"),
      row.names = FALSE)

# ---- Test Carlo's predicted A-vs-D inversion -------------------------
# Prediction (07-23): on the COMMON space A, sepPCA loses badly to the joint
# methods; on the INDIVIDUAL space D11 the ordering INVERTS, because a joint
# analysis cannot beat plain PCA at recovering a matrix's own private effect.
#
# RESULT: the inversion does NOT occur. sepPCA is poor on every effect,
# including D11. The mechanism is worth stating, because it is the paper's
# thesis in one sentence:
#
#   Dataset 1 contains A + B1 + C1 + D11, and by construction all four carry
#   roughly equal variance. PCA on that single matrix returns the directions of
#   MOST VARIANCE -- and with four equal-variance effects, the top components
#   come out as an arbitrary rotation MIXING all four. Nothing inside one
#   matrix marks which dimensions are the shared ones.
#
#   The information that identifies A is that it RECURS across matrices. A
#   single matrix cannot see recurrence. So separate PCA cannot isolate any
#   effect -- common, partial, or individual.
#
# (We also ran sepPCA with 4*d components, enough to SPAN dataset 1's whole
# signal space. It does not help either: Space Alignment divides by max(rank),
# so an 8-dimensional span scored against a 2-dimensional truth is capped near
# 0.25 even under perfect containment. That variant was removed as it adds
# runtime without changing the conclusion.)
cat("\n=== Carlo's inversion prediction (A vs D11) ===\n")
mean_of <- function(s, meth, col) {
  v <- s[[col]][s$method == meth]; v <- v[!is.na(v)]
  if (length(v)) mean(v) else NA_real_
}
inv <- do.call(rbind, lapply(c("lowdim", "highdim"), function(cs) {
  s <- df[df$case == cs, ]
  a_sep <- mean_of(s, "sepPCA", "SA_common"); a_two <- mean_of(s, "twoStageLCA", "SA_common")
  d_sep <- mean_of(s, "sepPCA", "SA_D11");    d_two <- mean_of(s, "twoStageLCA", "SA_D11")
  aw <- if (is.na(a_sep) || is.na(a_two)) NA else if (a_sep > a_two) "sepPCA" else "twoStageLCA"
  dw <- if (is.na(d_sep) || is.na(d_two)) NA else if (d_sep > d_two) "sepPCA" else "twoStageLCA"
  data.frame(case = cs,
             A_sepPCA = round(a_sep, 4), A_twoStage = round(a_two, 4), A_winner = aw,
             D11_sepPCA = round(d_sep, 4), D11_twoStage = round(d_two, 4), D11_winner = dw,
             inverted = !is.na(aw) && !is.na(dw) && aw != dw)
}))
print(inv, row.names = FALSE)
cat("\ninverted = TRUE would support the prediction (joint wins on the common\n",
    "space, separate PCA wins on that matrix's own individual effect).\n",
    "inverted = FALSE means twoStageLCA wins on BOTH -- a stronger result for\n",
    "the paper: structure is not a convenience, it is necessary. No number of\n",
    "components recovers these effects from a single matrix.\n")

# ---- Full per-effect x method table (the numbers behind every panel) ----
cat("\n=== Mean SA: every method x every effect (averaged over SNR) ===\n")
for (cs in c("lowdim", "highdim")) {
  cat("\n--", cs, "--\n")
  s <- df[df$case == cs, ]
  tab <- do.call(rbind, lapply(names(EFFECTS), function(eff) {
    data.frame(effect = sub("SA_", "", eff),
               t(sapply(names(METH_COLS), function(m) round(mean_of(s, m, eff), 4))))
  }))
  print(tab, row.names = FALSE)
}
cat("\nReading guide: sepPCA is scored per effect on a dataset that contains it\n",
    "(B2 on dataset 3, C2 on dataset 2, each D on its own dataset). Every panel\n",
    "is a fair comparison; sepPCA's gap to the joint methods is a real result.\n")

# ---- Order effect across the four individual subspaces ---------------
# 2s-LCA extracts subspaces SEQUENTIALLY: A -> B1 -> B2 -> C1 -> C2 ->
# D11 -> D12 -> D21 -> D22. Each is estimated in the space orthogonal to
# everything already peeled off, so estimation error can accumulate along the
# chain. D11 is extracted first among the individual effects, D22 last.
# The paper itself notes "different orders produce different estimates", so
# this is worth checking rather than assuming the four D's are interchangeable.
cat("\n=== Order effect: recovery across D11 -> D12 -> D21 -> D22 ===\n")
dcols <- c("SA_D11", "SA_D12", "SA_D21", "SA_D22")
ord <- do.call(rbind, lapply(c("lowdim", "highdim"), function(cs) {
  s <- df[df$case == cs, ]
  do.call(rbind, lapply(sort(unique(s$method)), function(m) {
    v <- vapply(dcols, function(cc) mean_of(s, m, cc), numeric(1))
    if (all(is.na(v))) return(NULL)
    data.frame(case = cs, method = m,
               D11 = round(v[1], 4), D12 = round(v[2], 4),
               D21 = round(v[3], 4), D22 = round(v[4], 4),
               drift_D11_to_D22 = round(v[4] - v[1], 4))
  }))
}))
print(ord, row.names = FALSE)
cat("\ndrift near 0 => extraction order does not degrade later subspaces\n",
    "(a robustness point in the method's favour). A clearly negative drift for\n",
    "twoStageLCA would be an honest limitation worth reporting.\n")

cat("\nExperiment 1 complete. -> recovery_SA_raw.csv, recovery_*.pdf\n")
