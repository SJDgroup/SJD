# Shared test data. Everything is deterministic given the seed.

# One exactly rank-k nonnegative matrix: genes x samples, with dimnames.
make_lowrank <- function(genes = 30, samples = 20, k = 3, W = NULL, prefix = "s") {
    if (is.null(W)) W <- matrix(runif(genes * k), genes, k)
    H <- matrix(runif(ncol(W) * samples), ncol(W), samples)
    X <- W %*% H
    dimnames(X) <- list(paste0("gene", seq_len(nrow(W))),
                        paste0(prefix, seq_len(samples)))
    X
}

# Datasets that share the same k gene components, with a different number of
# samples in each dataset.
make_shared_lowrank <- function(genes = 30, samples = c(15, 12), k = 2) {
    W <- matrix(runif(genes * k), genes, k)
    lapply(seq_along(samples), function(i) {
        make_lowrank(samples = samples[i], W = W, prefix = letters[i])
    })
}

# Relative Frobenius reconstruction error ||X - G S|| / ||X||.
rel_error <- function(X, G, S) norm(X - G %*% S, "F") / norm(X, "F")
