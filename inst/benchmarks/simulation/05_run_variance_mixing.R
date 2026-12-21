# =====================================================================
# 05_run_variance_mixing.R
#
# Runs the full Point-1 recovery experiment once per variance-mixing case
# decided in the 07-29 meeting (Carlo + Brian). Each case is a different
# split of a dataset's signal variance across the four effect TYPES:
#
#   equal    A25 B25 C25 D25   (the original design; already done)
#   D_dom    A10 B10 C10 D70   individual-dominant  -> Brian: sepPCA may win
#   D_pur    A10 B10 C10 D70   individual-pure      -> Brian: sepPCA may win
#   A_dom    A70 B10 C10 D10   common-dominant      -> easy for structured
#   BC_dom   A10 B40 C40 D10   partial-dominant     -> tests the partial tier
#
# Every case reruns the ENTIRE existing analysis (all effects, both size
# cases, all methods, all three plot views, the tables). Outputs are tagged
# by case so nothing overwrites. This reuses 02_experiment_recovery_model.R
# unchanged except for the WEIGHTS/OUT_TAG it reads.
#
# Run:  source("05_run_variance_mixing.R")
# =====================================================================

mixing_cases <- list(
  equal  = c(1, 1, 1, 1),   # 25/25/25/25
  D_dom  = c(1, 1, 1, 7),   # 10/10/10/70
  D_pur  = c(1, 1, 1, 100), # 1/1/1/100
  A_dom  = c(7, 1, 1, 1),   # 70/10/10/10
  BC_dom = c(1, 4, 4, 1)    # 10/40/40/10
)

for (tag in names(mixing_cases)) {
  cat("\n########################################################\n")
  cat("## VARIANCE MIX:", tag, "\n")
  cat("########################################################\n")
  # Run each case in its OWN child environment so its objects can't leak into
  # the next case and can't clobber the loop variables. WEIGHTS/OUT_TAG are set
  # inside that environment; the experiment script reads them via exists().
  case_env <- new.env(parent = globalenv())
  assign("WEIGHTS", mixing_cases[[tag]], envir = case_env)
  assign("OUT_TAG", tag,                 envir = case_env)
  sys.source("02_experiment_recovery_model.R", envir = case_env)
  rm(case_env); invisible(gc())
}

cat("\nAll variance-mixing cases complete.\n")
cat("Outputs per case: recovery_SA_raw_<tag>.csv, recovery_<tag>_*.pdf,\n")
cat("recovery_ALL_effects_<tag>_*.pdf  for tag in equal / D_dom / A_dom / BC_dom.\n")
