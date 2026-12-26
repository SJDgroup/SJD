test_that("sepNMF reconstructs exactly low-rank data (hals and brunet)", {
    set.seed(101)
    X <- make_lowrank(genes = 30, samples = 20, k = 3)

    for (m in c("hals", "brunet")) {
        fit <- sepNMF(list(X), comp_num = 3, enable_normalization = FALSE, method = m)
        G <- fit$linked_component_list[[1]]
        S <- fit$score_list[[1]]

        expect_equal(dim(G), c(30, 3), info = m)
        expect_equal(dim(S), c(3, 20), info = m)
        expect_true(all(G >= 0) && all(S >= 0), info = m)
        expect_lt(rel_error(X, G, S), 0.02)
    }
})

test_that("sepNMF reconstructs each dataset when fitted separately", {
    set.seed(102)
    ds <- list(make_lowrank(samples = 20, k = 3, prefix = "a"),
               make_lowrank(samples = 15, k = 2, prefix = "b"))
    fit <- sepNMF(ds, comp_num = c(3, 2), enable_normalization = FALSE)

    for (i in 1:2) {
        expect_lt(rel_error(ds[[i]], fit$linked_component_list[[i]], fit$score_list[[i]]), 0.02)
    }
})

test_that("joint, concat and two-stage NMF reconstruct datasets sharing k components", {
    skip_on_cran()
    set.seed(103)
    ds <- make_shared_lowrank(genes = 30, samples = c(15, 12), k = 2)
    group <- list(c(1, 2))

    fits <- list(
        jointNMF = jointNMF(ds, group, comp_num = 2, enable_normalization = FALSE,
                            max_ite = 2000, max_err = 1e-8),
        concatNMF = concatNMF(ds, group, comp_num = 2, enable_normalization = FALSE,
                              max_ite = 2000, max_err = 1e-8),
        twoStageNMF = twoStageNMF(ds, group, comp_num = 2, comp_num_first_stage = 2,
                                  enable_normalization = FALSE, max_ite = 500,
                                  max_err = 1e-8)
    )

    for (nm in names(fits)) {
        G <- fits[[nm]]$linked_component_list[[1]]
        expect_equal(dim(G), c(30, 2), info = nm)
        expect_true(all(G >= 0), info = nm)
        for (i in 1:2) {
            S <- fits[[nm]]$score_list[[i]][[1]]
            expect_true(all(S >= 0), info = nm)
            expect_lt(rel_error(ds[[i]], G, S), 0.02)
        }
    }
})
