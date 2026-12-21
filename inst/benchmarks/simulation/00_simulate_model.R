# =====================================================================
# 00_simulate_model.R   (Point 1 - matches 2s-LCA paper Section 4.1 EXACTLY)
#
# Per Brian's steer (07-15 meeting): simulate directly from the model the
# two-stage LCA assumes, rather than from a biological simulator. This is
# the model in Chen et al. 2022 (Biostatistics), eq. (2.1) / Section 4.1.
#
# Two-way (2x2) factorial design, 4 datasets:
#   y_ijk = A f + B_i g + C_j h + D_ij e + noise
#   A     : common components (all 4 datasets)          -- "X shared by all"
#   B_i   : partially shared, in-vivo vs in-vitro axis  -- "0 shared by two"
#   C_j   : partially shared, single-cell vs bulk axis
#   D_ij  : individual, unique to each dataset
# All subspaces dimension d (=2, as in the paper and the SJD figure).
# A, B_i, C_j, D_ij are MUTUALLY ORTHOGONAL (identifiability).
#
# Sweep axis = SNR (signal-to-noise ratio) = the reviewer's
# "cross-grouping variance ratio". Paper uses SNR in {0.2, 1, 5}.
#
# Genes in rows, samples in cols (R/SJD convention).
# =====================================================================

set.seed(1)

# Sample several orthonormal matrices that are ALSO mutually orthogonal.
#
# Stiefel note: QR of an i.i.d. Gaussian matrix yields columns that are
# Haar-uniform on the Stiefel manifold V_k(R^p) -- i.e. this IS "sampling
# from a Stiefel manifold" as the paper states (Section 4.1). We go one step
# further than the paper's wording and make the separate bricks MUTUALLY
# orthogonal (required by the model's identifiability condition, Section 2.1:
# "A, B_i, C_j, D_ij are mutually orthogonal") by slicing a single large
# orthonormal basis. Each slice is itself Stiefel-uniform.
.mutually_orthogonal <- function(p, blocks) {
  total <- sum(blocks)
  if (total > p) stop(sprintf("need %d orthonormal cols but p=%d; increase p", total, p))
  Qbig  <- qr.Q(qr(matrix(rnorm(p * total), p, total)))[, seq_len(total), drop = FALSE]
  out <- list(); off <- 0
  for (b in blocks) { out[[length(out) + 1]] <- Qbig[, (off + 1):(off + b), drop = FALSE]; off <- off + b }
  out
}

# ---------------------------------------------------------------------
# simulate_2x2()
#   p      : number of genes (rows)
#   n      : samples per dataset (cols); same for all 4 (paper sets n_ij = n)
#   d      : dimension of every subspace (paper: 2)
#   SNR    : signal-to-noise ratio (paper: 0.2, 1, or 5)
#   sigma2 : noise variance (paper: 1)
#   weights: c(A, B, C, D) relative variance shares of the four effect TYPES.
#            Because all signal is rescaled to hit SNR afterwards, these become
#            the EXACT proportion of each dataset's signal variance carried by
#            common (A), the two partial effects (B, C) and the individual
#            effect (D). Default c(1,1,1,1) = 25% each (the original design).
#            Examples requested by Carlo/Brian (07-29):
#              individual-dominant : c(1, 1, 1, 7)  -> A10 B10 C10 D70
#              common-dominant     : c(7, 1, 1, 1)  -> A70 B10 C10 D10
#              partial-dominant    : c(1, 4, 4, 1)  -> A10 B40 C40 D10
#            (The vector need not sum to anything; it is normalised internally.)
# Returns list(data, truth, group, comp_num) ready for SJD.
# ---------------------------------------------------------------------
simulate_2x2 <- function(p = 500, n = 500, d = 2, SNR = 1.0, sigma2 = 1.0,
                         weights = c(1, 1, 1, 1), seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  stopifnot(length(weights) == 4, all(weights >= 0), sum(weights) > 0)
  w <- weights / sum(weights)          # -> proportions that sum to 1

  # 9 mutually-orthogonal bricks: A, B1,B2, C1,C2, D11,D12,D21,D22
  br <- .mutually_orthogonal(p, rep(d, 9))
  A  <- br[[1]]
  B  <- list(`1` = br[[2]], `2` = br[[3]])
  C  <- list(`1` = br[[4]], `2` = br[[5]])
  D  <- list(`1,1` = br[[6]], `1,2` = br[[7]], `2,1` = br[[8]], `2,2` = br[[9]])

  # score covariance: diagonals ~ U[1,2] * p, scaled so realized SNR matches target.
  diag_cov <- function(d) diag(runif(d, 1, 2) * p, nrow = d)

  # dataset order: (i,j) = (1,1),(1,2),(2,1),(2,2)
  design <- list(c(1,1), c(1,2), c(2,1), c(2,2))
  data <- vector("list", 4)
  for (m in seq_along(design)) {
    i <- design[[m]][1]; j <- design[[m]][2]
    U_A <- A; U_B <- B[[as.character(i)]]; U_C <- C[[as.character(j)]]
    U_D <- D[[paste(i, j, sep = ",")]]

    # Per-effect variance shares: multiply each effect's covariance by its
    # weight, THEN rescale the whole set to hit SNR. Net effect: effect k
    # carries exactly w[k] of the dataset's signal variance.
    base <- list(w[1] * diag_cov(d), w[2] * diag_cov(d),
                 w[3] * diag_cov(d), w[4] * diag_cov(d))
    tr_unscaled <- sum(vapply(base, function(x) sum(diag(x)), numeric(1)))
    scale <- (SNR * p * sigma2) / tr_unscaled       # hit target SNR
    covs  <- lapply(base, function(x) scale * x)

    # scores: d x n from N(0, cov)
    rmv <- function(cov, n) t(MASS_mvrnorm(n, rep(0, nrow(cov)), cov))
    sA <- rmv(covs[[1]], n); sB <- rmv(covs[[2]], n)
    sC <- rmv(covs[[3]], n); sD <- rmv(covs[[4]], n)

    Y <- U_A %*% sA + U_B %*% sB + U_C %*% sC + U_D %*% sD
    Y <- Y + sqrt(sigma2) * matrix(rnorm(p * n), p, n)
    rownames(Y) <- paste0("gene", seq_len(p))
    colnames(Y) <- sprintf("d%d_c%d", m, seq_len(n))
    data[[m]] <- Y
  }

  truth <- list(A = A, B = B, C = C, D = D, d = d, design = design)

  # SJD grouping matching the design:
  #   common (all 4) | in-vivo pair | in-vitro pair | sc pair | bulk pair | each unique
  # i=cell system (1,2 map to datasets {1,2} and {3,4}); j=tech ({1,3} and {2,4})
  group <- list(
    c(1, 2, 3, 4),   # A  common
    c(1, 2),         # B_1 (i=1)
    c(3, 4),         # B_2 (i=2)
    c(1, 3),         # C_1 (j=1)
    c(2, 4),         # C_2 (j=2)
    1, 2, 3, 4       # D_ij individual
  )
  comp_num <- rep(d, length(group))   # get the rank right (Brian: don't make rank the experiment)

  list(data = data, truth = truth, group = group, comp_num = comp_num,
       meta = list(p = p, n = n, d = d, SNR = SNR, weights = w))
}

# Minimal multivariate normal sampler (avoids depending on MASS at load time).
MASS_mvrnorm <- function(n, mu, Sigma) {
  p <- length(mu)
  L <- chol(Sigma)                     # Sigma = L^T L
  Z <- matrix(rnorm(n * p), n, p)
  sweep(Z %*% L, 2, mu, "+")
}

# =====================================================================
# simulate_general()  -- paper's GENERAL design, eq. (2.2)
#
# For the scalability benchmark we need to vary the NUMBER of datasets K,
# which the fixed 2x2 model can't do. This builds K datasets sharing:
#   - one common subspace (all K)         : the "X shared by all" brick
#   - one unique subspace per dataset      : the D_i bricks
# (partially-shared bricks optional; omitted here to keep the size/time
#  benchmark clean and controlled). Every subspace has dimension d.
#
# Inputs are exactly the knobs the reviewer named:
#   K   = number of matrices
#   p   = number of genes (rows)      -> match real RNA-seq (e.g. 20000)
#   n   = samples per matrix (cols)   -> match real scale   (e.g. 2000)
#   d   = components per subspace     -> "component number" axis
# so you can dial the simulated data to real single-cell dimensions.
# =====================================================================
simulate_general <- function(K = 4, p = 500, n = 500, d = 2,
                             SNR = 1.0, sigma2 = 1.0, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  # bricks: 1 common + K unique, all mutually orthogonal, each dim d
  br <- .mutually_orthogonal(p, rep(d, K + 1))
  Vcommon <- br[[1]]
  Vuniq   <- br[-1]

  diag_cov <- function(d) diag(runif(d, 1, 2) * p, nrow = d)
  data <- vector("list", K)
  for (k in seq_len(K)) {
    base <- list(diag_cov(d), diag_cov(d))               # common + unique
    tr_u <- sum(vapply(base, function(x) sum(diag(x)), numeric(1)))
    scale <- (SNR * p * sigma2) / tr_u
    covs  <- lapply(base, function(x) scale * x)
    sC <- t(MASS_mvrnorm(n, rep(0, d), covs[[1]]))
    sU <- t(MASS_mvrnorm(n, rep(0, d), covs[[2]]))
    Y  <- Vcommon %*% sC + Vuniq[[k]] %*% sU
    Y  <- Y + sqrt(sigma2) * matrix(rnorm(p * n), p, n)
    rownames(Y) <- paste0("gene", seq_len(p))
    colnames(Y) <- sprintf("d%d_c%d", k, seq_len(n))
    data[[k]] <- Y
  }
  # grouping: common (all K) + each unique
  group    <- c(list(seq_len(K)), lapply(seq_len(K), function(k) k))
  comp_num <- rep(d, length(group))
  truth    <- list(common = Vcommon, unique = Vuniq, d = d, K = K)
  list(data = data, truth = truth, group = group, comp_num = comp_num,
       meta = list(K = K, p = p, n = n, d = d, SNR = SNR))
}
