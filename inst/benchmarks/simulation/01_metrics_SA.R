# =====================================================================
# 01_metrics_SA.R   (Space Alignment metric, per paper Section 4.1)
#
# SA(V, Vhat) = ||Vhat^T V||_* / max(rank(V), rank(Vhat))
#   ||.||_* = nuclear norm (sum of singular values), rotation-invariant.
#   SA in [0,1]: 1 = identical spaces, 0 = orthogonal.
# This is the paper's own metric; we report it (optionally alongside
# principal angles, which carry the same information).
# =====================================================================

.as_basis <- function(M) {
  if (is.null(M)) return(NULL)
  if (is.null(dim(M))) return(matrix(M, ncol = 1))
  M
}

# Space Alignment (nuclear-norm form from the paper).
space_alignment <- function(V, Vhat) {
  V <- .as_basis(V); Vhat <- .as_basis(Vhat)
  if (is.null(Vhat) || ncol(Vhat) == 0) return(NA_real_)
  Qv <- qr.Q(qr(V))[, seq_len(ncol(V)), drop = FALSE]
  Qh <- qr.Q(qr(Vhat))[, seq_len(ncol(Vhat)), drop = FALSE]
  s  <- svd(t(Qh) %*% Qv)$d
  sum(s) / max(ncol(V), ncol(Vhat))
}

# Also expose principal-angle alignment (min cos) for cross-checking.
principal_angle_align <- function(V, Vhat) {
  V <- .as_basis(V); Vhat <- .as_basis(Vhat)
  if (is.null(Vhat) || ncol(Vhat) == 0) return(NA_real_)
  Qv <- qr.Q(qr(V))[, seq_len(ncol(V)), drop = FALSE]
  Qh <- qr.Q(qr(Vhat))[, seq_len(ncol(Vhat)), drop = FALSE]
  s  <- pmin(pmax(svd(t(Qv) %*% Qh)$d, -1), 1)
  min(s)                               # min cos(principal angle)
}

# Extract recovered loadings for a grouping from an SJD result.
get_loadings <- function(res, grouping_idx, method = "") {
  L <- res$linked_component_list
  if (is.null(L) || length(L) < grouping_idx)
    stop(sprintf("grouping %d missing in %s output", grouping_idx, method))
  M <- L[[grouping_idx]]
  if (!is.matrix(M)) stop(sprintf("grouping %d in %s not a matrix", grouping_idx, method))
  M
}

# Evaluate one SJD fit against the 2x2 ground truth. Groupings (from
# simulate_2x2): 1=common A, 2=B1, 3=B2, 4=C1, 5=C2, 6..9 = D_ij.
evaluate_2x2 <- function(res, truth, method, extra = list()) {
  sa <- function(V, gi) space_alignment(V, get_loadings(res, gi, method))
  # Grouping order set by simulate_2x2():
  #   1=A(all)  2=B1  3=B2  4=C1  5=C2  6..9 = each dataset's individual effect.
  # Dataset order is design = (1,1),(1,2),(2,1),(2,2), so grouping 6->D11,
  # 7->D12, 8->D21, 9->D22.
  # All four D's are scored (not just D11) because 2s-LCA peels subspaces
  # SEQUENTIALLY -- each is estimated in the space orthogonal to everything
  # already extracted, so any error accumulation shows up in the LAST ones.
  # D22 is extracted last; comparing D11 vs D22 tests for that order effect.
  data.frame(
    method    = method,
    SA_common = sa(truth$A,          1),
    SA_B1     = sa(truth$B[["1"]],   2),
    SA_B2     = sa(truth$B[["2"]],   3),
    SA_C1     = sa(truth$C[["1"]],   4),
    SA_C2     = sa(truth$C[["2"]],   5),
    SA_D11    = sa(truth$D[["1,1"]], 6),
    SA_D12    = sa(truth$D[["1,2"]], 7),
    SA_D21    = sa(truth$D[["2,1"]], 8),
    SA_D22    = sa(truth$D[["2,2"]], 9),
    stringsAsFactors = FALSE
  ) |> cbind(as.data.frame(extra))
}

# For individual-matrix PCA (sepPCA): there is no grouping structure; we
# score how well dataset 1's OWN top-2 PCs recover the COMMON space A
# (individual PCA cannot separate common from unique -- expected to do
# worse on the common space, which is the point of including it).
evaluate_sep <- function(res, truth, extra = list()) {
  L <- res$linked_component_list          # one entry per dataset (its own PCs)
  # sepPCA has no grouping structure: each dataset's own PCs are all we get.
  #
  # FAIR RULE: score every effect against a dataset that ACTUALLY CONTAINS it.
  # Design (from simulate_2x2): dataset k has (i,j) =
  #   1:(1,1)  2:(1,2)  3:(2,1)  4:(2,2)
  # so each effect lives in these datasets:
  #   A   (common)      -> all of 1,2,3,4      -> use dataset 1
  #   B1  (i=1)         -> datasets 1,2        -> use dataset 1
  #   B2  (i=2)         -> datasets 3,4        -> use dataset 3   (NOT dataset 1)
  #   C1  (j=1)         -> datasets 1,3        -> use dataset 1
  #   C2  (j=2)         -> datasets 2,4        -> use dataset 2   (NOT dataset 1)
  #   D_ij (individual) -> its own dataset     -> use that dataset
  # Previously B2 and C2 were scored on dataset 1, which does not contain them,
  # so they read ~0 -- an artefact of asking the wrong dataset, not a failure.
  # This is the point of the paper: even given a dataset that DOES contain the
  # shared effect, plain per-dataset PCA cannot cleanly isolate it, because its
  # top PCs mix every effect present in that matrix.
  sa_on <- function(V, k) {
    if (length(L) < k || is.null(L[[k]])) return(NA_real_)
    space_alignment(V, L[[k]])            # true subspace V vs dataset k's PCs
  }
  data.frame(
    method    = "sepPCA",
    SA_common = sa_on(truth$A,          1),
    SA_B1     = sa_on(truth$B[["1"]],   1),
    SA_B2     = sa_on(truth$B[["2"]],   3),   # B2 lives in datasets 3,4
    SA_C1     = sa_on(truth$C[["1"]],   1),
    SA_C2     = sa_on(truth$C[["2"]],   2),   # C2 lives in datasets 2,4
    SA_D11    = sa_on(truth$D[["1,1"]], 1),
    SA_D12    = sa_on(truth$D[["1,2"]], 2),
    SA_D21    = sa_on(truth$D[["2,1"]], 3),
    SA_D22    = sa_on(truth$D[["2,2"]], 4),
    stringsAsFactors = FALSE
  ) |> cbind(as.data.frame(extra))
}

# ---------------------------------------------------------------------
# evaluate_sep_full()
#
# The FAIR test of Carlo's 07-23 prediction ("a joint analysis can never beat
# plain PCA on a single matrix at recovering that matrix's own effect").
#
# That argument holds only if sepPCA is allowed to span the matrix's whole
# signal space. Dataset 1 contains A + B1 + C1 + D11 = 4 subspaces of dim d,
# i.e. 4*d dimensions. Asking sepPCA for only d components gives the top-d
# variance directions, which are a MIXTURE of the four effects -- so a low
# score there reflects an unfair question, not a real deficiency.
#
# Here sepPCA is run with 4*d components and we ask whether each true subspace
# lies WITHIN that span. This is the "PCA on one matrix captures everything in
# that matrix" claim, tested properly. Expect high SA for A, B1, C1, D11 and
# low for B2, C2 (which are absent from dataset 1).
# ---------------------------------------------------------------------
evaluate_sep_full <- function(res, truth, extra = list()) {
  L1 <- res$linked_component_list[[1]]
  sa <- function(V) space_alignment(V, L1)
  data.frame(
    method    = "sepPCA_full",
    SA_common = sa(truth$A),
    SA_B1     = sa(truth$B[["1"]]),
    SA_B2     = sa(truth$B[["2"]]),
    SA_C1     = sa(truth$C[["1"]]),
    SA_C2     = sa(truth$C[["2"]]),
    SA_D11    = sa(truth$D[["1,1"]]),
    stringsAsFactors = FALSE
  ) |> cbind(as.data.frame(extra))
}
