# SJD simulation & scalability benchmark — run guide

Two independent pipelines:

1. **Recovery benchmark**: simulate data from the 2s-LCA model (Chen et al. 2022, *Biostatistics*, Section 4.1), fit each method, score how well it recovers the planted common / partially-shared / individual subspaces.
2. **Scalability benchmark**: wall-clock time and peak memory vs. number of matrices (K), genes (p), cells (n), and components (d), plus extrapolation to runs too large to execute.

`Explanation.md` walks through the simulation design in plain language. Read it first.

---

## 1. Setup (one time)

Install SJD from its current GitHub repository, if it is not already installed. The benchmark scripts use R's native pipe and require R >= 4.1.

```r
install.packages("remotes")
remotes::install_github("SJDgroup/SJD")
library(SJD)
```

The scripts are distributed in `inst/benchmarks/simulation` in the source repository. In an installed package they can be located with `system.file("benchmarks", "simulation", package = "SJD")`. Copy all files together to a new, writable working directory before running them; the scripts use relative paths and create output files in that directory. See the Simulation and benchmarking vignette for copy commands.

The results reported in the manuscript were obtained before the subsequent PCA/ICA package revisions. The supplied computational scripts are preserved as originally provided. To reproduce the reported numerical results exactly, use the original package revision, software environment and configuration. New runs with the revised package may differ. The archive does not include the original benchmark output CSVs; an existing `scalability_raw.csv` can be used directly for the extrapolation and diagnostic scripts.

## 2. Files

| File | Role | Run directly? |
|---|---|---|
| `00_simulate_model.R` | Data generators. `simulate_2x2()` = 2×2 factorial design (A, B_i, C_j, D_ij), with `weights` controlling each effect's variance share. `simulate_general()` = K datasets, one common + one unique subspace each (used for scaling). | No (sourced) |
| `01_metrics_SA.R` | Space Alignment metric (`SA = ‖V̂ᵀV‖_* / max rank`, 1 = identical, 0 = orthogonal) using orthonormal bases, and per-effect scoring for each method. | No (sourced) |
| `02_experiment_recovery_model.R` | Recovery experiment for **one** variance mix. SNR ∈ {0.2, 1, 5}, two size cases (p=50,n=500 and p=500,n=50), 20 seeds, 4 methods. | Yes (equal-variance case) |
| `05_run_variance_mixing.R` | Driver: runs `02` once per variance mix (equal, D-dominant, nearly D-pure, A-dominant, B/C-dominant). | **Yes — main entry point for recovery** |
| `03_experiment_scalability_model.R` | Time + peak memory, sweeping one axis at a time around a baseline. | **Yes — main entry point for scaling** |
| `06_extrapolate_large_runs.R` | Fits time (log-log power law) and memory (linear in K·p·n) to `03`'s output; predicts big targets. | Yes, after `03` |
| `07_extrapolation_diagnostics.R` | Fit quality: R², log-RMSE, Shapiro-Wilk, Q-Q / residual plots, leave-highest-out per axis. | Yes, after `03` |
| `08_loo_validation_table.R` | Actual-vs-predicted table for each axis's largest measured point. | Yes, after `03` |



## 3. Run order

### Recovery benchmark

```r
source("05_run_variance_mixing.R")     # all five variance mixes
# or, equal-variance only:
source("02_experiment_recovery_model.R")
```

Each run starts with a **preflight** that fits every method once on a small problem and stops loudly if anything is broken. If preflight passes, the sweep will run.

**Outputs, per mix tag** (`equal`, `D_dom`, `D_pur`, `A_dom`, `BC_dom`):

- `recovery_SA_raw_<tag>.csv`: one row per method × seed × SNR × size case, SA for every effect
- `recovery_ALL_effects_<tag>_<lowdim|highdim>.pdf`: one-page overview, all 9 effects. **Start here.**
- `recovery_<tag>_<effect>_<case>[_logit|_err].pdf`: per-effect plots in three views (linear, logit, 1−SA on log axis)
- Console tables: mean SA by effect × method, the A-vs-D "inversion" check, and the order-effect check (D11 → D22)

Five mixes produce ~280 PDFs. Run in a dedicated folder.

### Scalability benchmark

```r
source("03_experiment_scalability_model.R")   # writes scalability_raw.csv and scalability_table.csv
source("06_extrapolate_large_runs.R")         # -> large_run_estimates.csv
source("07_extrapolation_diagnostics.R")      # -> diag_<method>.pdf + console stats
source("08_loo_validation_table.R")           # -> loo_validation_table.csv
```

`06`–`08` only read `scalability_raw.csv`, so they run in seconds and can be re-run freely once `03` is done.

## 4. Settings to check before a long run

| Where | Setting | Default | Note |
|---|---|---|---|
| `03` | `MAX_DATA_GB` | 14 | Configs whose raw data exceeds this are skipped. This is a raw input size guard, not a bound on peak R memory. Set a conservative value for the available memory; decomposition may require substantially more memory than the input matrices alone. |
| `03` | `reps` | 10 | Repeats per config (median reported). Use 3 for a first pass; 10 is for final numbers. |
| `03` | `baseline`, `grids` | K=4, p=2000, n=500, d=2 | Only one axis moves at a time. Never raise two axes together. |
| `02` | `n_seeds` | 20 | Lower to 3 for a smoke test. |
| `06` | `TARGETS`, `RAM_LIMIT_GB`, `TIME_LIMIT_HOURS` | 100k genes × 500k cells; 1000 GB; 30 days | Edit the target rows to whatever sizes you want estimated. |

The full sweeps can be computationally demanding, especially the large-p and large-n configurations. Review the settings and planned matrix sizes before running them.

## 5. Adapting to a different method

**Scalability (`03`, `06`–`08`): method-agnostic.** Add your function to the `switch()` in `run_one()` in `03` and to the `methods` vector. Only timing and memory are recorded, so any function that takes the data list works. `06`–`08` pick up new methods automatically from the CSV.

**Recovery (`02`): does not port directly to NMF.** Two reasons:

- The generator builds ground truth from orthonormal (Stiefel) bases, which have negative entries. That is not valid NMF ground truth.
- Space Alignment is rotation-invariant: it scores the subspace, not the individual factors. Two NMF solutions with different factors spanning the same space score identically.

An NMF version needs a nonnegative generator and a matched-factor metric (Hungarian matching on cosine similarity). The structure of `02` (sweep loop, per-effect scoring, plotting) can be reused as a template.

For any new SJD-style method, `01_metrics_SA.R::get_loadings()` expects loadings in `res$linked_component_list[[g]]` as a genes × components matrix, indexed in the same order as `group`. If your method returns something else, adapt that one function.

## 6. Implementation notes

- Matrices are **genes in rows, cells in columns** (R/SJD convention). Python tools typically transpose this.
- SJD needs shared row names across matrices; the generators set them (`gene1`, `gene2`, …).
- `sepPCA(data, comp_num)` takes neither a grouping nor a dataset weighting argument; supply one component count per dataset. The other three methods take a component count per matrix grouping. The simulation variance-mix weights in `05` are generator parameters, not SJD dataset weights.
- `sepPCA` is scored per effect on a dataset that actually contains that effect (B2 on dataset 3, C2 on dataset 2, each D on its own dataset).
- Peak memory comes from R's `gc()` and is somewhat noisy. That is why `03` uses medians over repeats and reports min–max spread.
- `evaluate_sep_full()` in `01` is unused (kept for reference).
