#' Two-staged LCA and automatic rank selection
#'
#' Two-stage linked component analysis with initial PCA ranks estimated by BEMA or specified by the user, followed by group-specific rank selection.
#'
#' @param dataset A list of matrices or data frames with common rows in the same order.
#' @param group A list of integer vectors specifying the datasets in each grouping.
#' @param weighting A numeric vector of positive, finite relative weights,
#' with one weight per dataset in the order supplied in dataset.
#' Rank estimation is performed independently of these weights.
#' Following rank estimation, weights are applied to the initial
#' PCA subspaces using their square roots, and the second stage
#' of the decomposition is repeated with the estimated ranks fixed.
#' The default is NULL, indicating no differential weighting.
#' @param threshold A numeric vector of squared singular-value thresholds,
#' one per grouping, used to select ranks in the second stage.
#' @param backup A nonnegative integer specifying additional initial PCA dimensions.
#' The default is zero.
#' @param total_number An integer vector specifying initial PCA ranks for each dataset.
#' If NULL (default), these ranks are estimated using BEMA.
#' @param plotting If TRUE, display scree plots. The default is FALSE.
#' @param proj_dataset An optional list of matrices or data frames to project.
#' Use meaningful, unique gene row names to match genes.
#' @param proj_group A list of logical vectors, one per projection dataset,
#' with one logical value per grouping.
#' @param enable_normalization If TRUE (default), apply normalization.
#' If FALSE, apply row centering only.
#' @param column_sum_normalization If TRUE, apply column-sum normalization
#' when enable_normalization is TRUE. The default is FALSE.
#' @param screen_prob A vector of gene-screening quantile thresholds,
#' one per dataset. Only genes retained in all datasets are used.
#' The default is NULL (no screening).
#'
#' @importFrom RSpectra svds
#'
#' @return A list containing linked_component_list (gene loadings),
#' score_list (fitted sample scores), and proj_score_list (projected scores).
#'
#' @details Projection aligns shared genes before normalization.
#' Use the same normalization settings for decomposition and projection.
#' Scores represent relative sample embeddings within each dataset and
#' are not necessarily calibrated to a common scale across datasets.
#' If BEMA estimates zero initial dimensions and backup is zero,
#' the first principal component is retained with a warning.
#' Initial ranks exceeding the available SVD dimensions are capped
#' with a warning. Individual groupings may still have rank zero.
#'
#' @keywords two-staged, rank, LCA
#'
#' @examples
#' dataset = list(matrix(runif(5000, 1, 2), nrow = 100, ncol = 50),
#' matrix(runif(5000, 1, 2), nrow = 100, ncol = 50),
#' matrix(runif(5000, 1, 2), nrow = 100, ncol = 50),
#' matrix(runif(5000, 1, 2), nrow = 100, ncol = 50))
#' group = list(c(1, 2, 3, 4), c(1, 2), c(3, 4), c(1, 3), c(2, 4), c(1), c(2), c(3), c(4))
#' threshold = c(3, 1.5, 1.5, 1.5, 1.5, 0.5, 0.5, 0.5, 0.5)
#' res_twoStageLCA.rank = twoStageLCA.rank(
#' dataset,
#' group,
#' threshold = threshold)
#' 
#'
#' @export

twoStageLCA.rank <- function(dataset, group, weighting = NULL, total_number = NULL, threshold, backup = 0, plotting = FALSE, proj_dataset = NULL, proj_group = NULL, enable_normalization = TRUE, column_sum_normalization = FALSE, screen_prob = NULL){

    ## Obtain names for dataset, gene and samples
    dataset_name = datasetNameExtractor(dataset)
    ###gene_name = geneNameExtractor(dataset)
    sample_name = sampleNameExtractor(dataset)
    group_name = groupNameExtractor(group)

    dataset = frameToMatrix(dataset)
    if(!is.null(screen_prob)){
        dataset = geneScreen(dataset, screen_prob)
    }

    gene_name = geneNameExtractor(dataset)###

    dataset = normalizeData(dataset, enable_normalization, column_sum_normalization)

    ## Parameters to be initialized
    N = length(dataset)
    K = length(group)
    p = nrow(dataset[[1]])
    N_dataset = unlist(lapply(dataset, ncol))

    ## Determine the number of components

    ## compute the component for each dataset
    data_comp_total = list()

    ## compute the total number of component each dataset has
    data_comp_num = rep(0, N)

for(i in seq_len(N)){###

    svd_temp = svd(dataset[[i]])

    if(is.null(total_number)){

        data_comp_num[i] = BEMA(
            svd_temp$d^2 / ncol(dataset[[i]]),
            p = nrow(dataset[[i]]),
            n = ncol(dataset[[i]])
        ) + backup

        ## Retain at least one initial component
        if(isTRUE(data_comp_num[i] == 0)){

            warning(
                paste0(
                    "BEMA estimated zero signal components for dataset ",
                    i,
                    ". Retaining the first principal component ",
                    "as the initial subspace."
                ),
                call. = FALSE
            )

            data_comp_num[i] = 1
        }

    }else{

        data_comp_num[i] = total_number[i] + backup
    }

### Validate initial subspace rank
if(!is.finite(data_comp_num[i]) ||
   data_comp_num[i] < 1 ||
   data_comp_num[i] != floor(data_comp_num[i])){

    stop(
        paste0(
            "Invalid initial subspace rank for dataset ",
            i,
            ". Rank must be a positive finite integer."
        ),
        call. = FALSE
    )
}

## Cap initial rank at available SVD dimensions
if(data_comp_num[i] > ncol(svd_temp$u)){

    warning(
        paste0(
            "Requested initial subspace rank of ",
            data_comp_num[i],
            " for dataset ",
            i,
            " exceeds the available SVD dimensions. ",
            "Reducing initial rank to ",
            ncol(svd_temp$u),
            "."
        ),
        call. = FALSE
    )

    data_comp_num[i] = ncol(svd_temp$u)
}###

    ## Preserve matrix dimensions, including rank one
    data_comp_total[[i]] = svd_temp$u[
        , seq_len(data_comp_num[i]), drop = FALSE
    ]
}###

    ### Preserve initial subspaces for weighted decomposition
    if(!is.null(weighting)){
        data_comp_initial = data_comp_total
    }
    
    ## Record the estimated rank of each grouping
    comp_num = rep(0, K)
    
    ## Output the component and scores
    list_component = list()
    list_score = list()
    for(j in 1 : N){
        list_score[[j]] = list()
    }

    for(i in 1 : K){
        list_component[[i]] = matrix(0, nrow = p, ncol = 1)
        for(j in 1 : N){
            list_score[[j]][[i]] = matrix(0, nrow = 1, ncol = N_dataset[j])
        }
    }

    ## compute the components sequentially
    for(i in 1 : K){
        temp_comp = c()
        for(j in group[[i]]){
            temp_comp = cbind(temp_comp, data_comp_total[[j]])
        }

        ## Orthogonalize the component
        if(i >= 2){
            for(j in 1 : (i - 1)){
                temp_comp = temp_comp - list_component[[j]] %*% (t(list_component[[j]]) %*% temp_comp)
            }
        }

        temp_comp_svd = svd(temp_comp)
        if(plotting){
            plot(temp_comp_svd$d^2, xlab = "index of eigenvalue", ylab = "eigenvalue", main = paste0("Group of Dataset: ", toString(group[[i]])), type = "o")
        }
        index = which(temp_comp_svd$d^2 > threshold[i])###
        comp_num[i] = length(index)
        if(length(index) > 0){
            list_component[[i]] = matrix(temp_comp_svd$u[, 1 : length(index)], nrow = p)
            for(j in 1 : N){
                data_comp_total[[j]] = data_comp_total[[j]] - list_component[[i]] %*% (t(list_component[[i]]) %*% data_comp_total[[j]])
                # data_comp_total[[j]] = svd(data_comp_total[[j]])$u[, 1 : (ncol(data_comp_total[[j]]) - comp_num[i])]
            }
        }
    }

### Repeat Stage 2 with weighting and fixed ranks
if(!is.null(weighting)){

    data_comp_total = weightData(data_comp_initial, weighting)

    for(i in seq_len(K)){

        if(comp_num[i] == 0){
            next
        }

        temp_comp = c()
        for(j in group[[i]]){
            temp_comp = cbind(temp_comp, data_comp_total[[j]])
        }

        ### Orthogonalize against previously identified components
        if(i >= 2){
            for(j in seq_len(i - 1)){
                temp_comp = temp_comp -
                    list_component[[j]] %*%
                    (t(list_component[[j]]) %*% temp_comp)
            }
        }

        temp_comp_svd = svd(temp_comp)

        list_component[[i]] = matrix(
            temp_comp_svd$u[, seq_len(comp_num[i]), drop = FALSE],
            nrow = p
        )

        ### Remove identified components from all subspaces
        for(j in seq_len(N)){
            data_comp_total[[j]] = data_comp_total[[j]] -
                list_component[[i]] %*%
                (t(list_component[[i]]) %*% data_comp_total[[j]])
        }
    }
}
###
    ## compute the score for each dataset
    for(i in 1 : K){
        for(j in 1 : N){
            if (j %in% group[[i]]){
                list_score[[j]][[i]] = t(list_component[[i]]) %*% dataset[[j]]
            }
        }
    }

    ## Assign name for components
    list_component = compNameAssign(list_component, group_name)
    list_component = geneNameAssign(list_component, gene_name)
    list_score = scoreNameAssign(list_score, dataset_name, group_name)
    list_score = sampleNameAssign(list_score, sample_name)
    list_score = filterNAValue(list_score, dataset, group)

    ### Calculate PVE for each linked component
    list_score = pveMultiple(
        dataset,
        group,
        comp_num,
        list_score,
        list_component
    )
    
    ## Project score
    proj_list_score = list()

    if(!is.null(proj_dataset)){

        proj_sample_name = sampleNameExtractor(proj_dataset)
        proj_dataset_name = datasetNameExtractor(proj_dataset)

        proj_dataset = frameToMatrix(proj_dataset)

        for(i in seq_along(proj_dataset)){

            ## Align genes before normalization
            aligned = alignProjectionGenes(
                proj_dataset[[i]],
                list_component
            )

            proj_data_temp = normalizeData(
                list(aligned$dataset),
                enable_normalization,
                column_sum_normalization
            )[[1]]

            proj_component_temp = aligned$component

            proj_list_score[[i]] = list()

            for(j in seq_along(proj_group[[i]])){

                if(proj_group[[i]][j]){

                    proj_list_score[[i]][[j]] =
                        crossprod(
                            proj_component_temp[[j]],
                            proj_data_temp
                        )

                }else{
                    proj_list_score[[i]][[j]] = NA
                }
            }
        }

        proj_list_score = scoreNameAssign(
            proj_list_score, proj_dataset_name, group_name
        )

        proj_list_score = sampleNameAssign(
            proj_list_score, proj_sample_name
        )
    }


    return(list(linked_component_list = list_component, score_list = list_score, proj_score_list = proj_list_score))
}
