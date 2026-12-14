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

