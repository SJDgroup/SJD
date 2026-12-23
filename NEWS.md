# SJD (development)

* `sepNMF()` gains `method = c("hals", "brunet")`, `max_ite` and `tol`. The default `"hals"` uses the same solver as the first stage of `twoStageNMF()`; `method = "brunet"` reproduces the previous behaviour.

# SJD 1.1.0

* `sepPCA()` and `sepICA()` no longer have a `weighting` argument,
  since datasets are decomposed independently and weights have no
  meaning there. Calls that supply weights now fail with an error.
  
* Projection datasets are now matched to the component genes by row
  name in the PCA, ICA and LCA functions. Row order no longer
  matters and a projection dataset may contain a subset of the
  genes; duplicated row names are an error. Datasets without row
  names are matched by position, with a warning, and must have the
  same number of rows.
  
* `projectiLCA()` and `twoStageiLCA()` were rewritten so that new
  data can be projected from the stored `projection_component_list`
  without refitting. The earlier `list_component` and `ica_score`
  inputs are still accepted but are now legacy.
  
* `getMatch()`, and therefore `sjdWrap()` and `sjdWrapProjection()`,
  now uses `remart` (Ensembl REST API) instead of `biomaRt`.
  Lookups within human, mouse or rat use the `org.*.eg.db` 
  Bioconductor packages.
  
* `sjdWrap()` and `sjdWrapProjection()` now select gene columns by
  name instead of position, which fixes `undefined columns
  selected` with the new `getMatch()` output.

* Fixed errors in several functions when a grouping has a single
  component (`comp_num = 1`).

# SJD 1.0.2

* Corrected the forwarding of normalization and gene-screening
  arguments from ICA-based decomposition functions to their
  corresponding PCA-based functions.

* Added safeguards against zero or non-finite column sums and
  standard deviations during data normalization, with informative
  error messages.
  
* Dataset weighting now uses the square root of user-specified
  weights internally, so that relative weights correspond directly
  to coefficients in squared-norm objectives. Weights must be
  positive and finite. Default unweighted analyses are unaffected.
  To reproduce previous analyses that applied nonuniform positive
  weights, square the previously specified weights before supplying
  them to the updated functions.

* Differential dataset weighting is now implemented in
  twoStageLCA.rank() and twoStageiLCA.rank(). Rank estimation
  is performed independently of weighting. Following rank
  estimation, the second stage of the decomposition is repeated
  using the weighted initial PCA subspaces and fixed estimated
  ranks. Existing eigenvalue thresholds retain their original
  interpretation.

# SJD 1.0.1

* `sjdWrap()` gains a new `useNewestVersion` argument, passed through to `getMatch()`, to control whether the newest Ensembl version is used for gene matching. Default is `FALSE`, matching previous behavior.
* Changed the default Ensembl version used in `getMatch()` from Aug 2020 (discontinued) to May 2025.

# SJD 1.0

Launch of the SJD package!

