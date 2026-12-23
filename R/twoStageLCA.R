#' Two-staged Linked Component Analysis
#'
#' Two-staged Linked Component Analysis
#'
#' @param dataset A list of matrices or data frames with common rows in the same order.
#' @param group A list of integer vectors specifying the datasets in each grouping.
#' @param comp_num An integer vector specifying the number of components per grouping.
#' @param weighting A numeric vector of positive, finite relative weights,
#' with one weight per dataset in the order supplied in dataset.
#' Weights are applied internally using their square roots so that the
#' specified weights correspond to relative coefficients in squared-norm
#' objectives. For example, c(1, 1, 1, 3) assigns the fourth dataset
#' a nominal weight equal to the combined weights of the first three.
#' The default is NULL, indicating no differential weighting.
#' @param backup A nonnegative integer specifying additional initial PCA dimensions.
#' The default is zero.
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
#'
#' @keywords two-staged, LCA
#'
#' @examples
#' dataset = list(matrix(runif(5000, 1, 2), nrow = 100, ncol = 50),
#' matrix(runif(5000, 1, 2), nrow = 100, ncol = 50),
#' matrix(runif(5000, 1, 2), nrow = 100, ncol = 50),
#' matrix(runif(5000, 1, 2), nrow = 100, ncol = 50))
#' dataset = lapply(dataset, function(x){
#'     rownames(x) = paste0("gene", seq_len(nrow(x)))
#'     x
#' })
#' group = list(c(1,2,3,4), c(1,2), c(3,4), c(1,3), c(2,4), c(1), c(2), c(3), c(4))
#' comp_num = c(2,2,2,2,2,2,2,2,2)
#' proj_dataset = list(matrix(runif(5000, 1, 2), nrow = 100, ncol = 50))
#' rownames(proj_dataset[[1]]) = rownames(dataset[[1]])
#' proj_group = list(c(TRUE, TRUE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE))
#' res_twoStageLCA = twoStageLCA(
#' dataset,
#' group,
#' comp_num,
#' proj_dataset = proj_dataset,
#' proj_group = proj_group)
#' @export

twoStageLCA <- function(dataset, group, comp_num, weighting = NULL, backup = 0, plotting = FALSE, proj_dataset = NULL, proj_group = NULL, enable_normalization = TRUE, column_sum_normalization = FALSE, screen_prob = NULL){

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
    M = sum(comp_num)
    p = nrow(dataset[[1]])
    N_dataset = unlist(lapply(dataset, ncol))

    ## Output the component and scores
    list_component = list()
    list_score = list()
    for(j in 1 : N){
        list_score[[j]] = list()
    }

    for(i in 1 : K){
        list_component[[i]] = matrix(0, nrow = p, ncol = comp_num[i])
        for(j in 1 : N){
            list_score[[j]][[i]] = matrix(0, nrow = comp_num[i], ncol = N_dataset[j])
        }
    }

    ## compute the total number of component each dataset has
    data_comp_num = rep(0, N)
    for(i in 1 : K){
        for(j in group[[i]]){
            data_comp_num[j] = data_comp_num[j] + comp_num[i] + backup
        }
    }

    ## compute the component for each dataset
    data_comp_total = list()
    for(i in 1 : N){
        data_comp_total[[i]] = svds(dataset[[i]], data_comp_num[i])$u
    }

    data_comp_total = weightData(data_comp_total, weighting)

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

        temp_comp_svd = svds(temp_comp, comp_num[i])
        # print(svd(temp_comp)$d^2)
        if(plotting){
            plot(svd(temp_comp)$d^2, xlab = "index of eigenvalue", ylab = "eigenvalue", main = paste0("Group of Dataset: ", toString(group[[i]])), type = "o")
        }
        list_component[[i]] = temp_comp_svd$u

        # ## Orthogonalize the component
        # if(i >= 2){
        #     for(j in 1 : (i - 1)){
        #         list_component[[i]] = list_component[[i]] - list_component[[j]] %*% (t(list_component[[j]]) %*% list_component[[i]])
        #     }
        # }

        ## Project the extracted space onto orthogonal space
        # for(j in group[[i]]){
        for(j in 1 : N){
            data_comp_total[[j]] = data_comp_total[[j]] - list_component[[i]] %*% (t(list_component[[i]]) %*% data_comp_total[[j]])
            # data_comp_total[[j]] = svd(data_comp_total[[j]])$u[, 1 : (ncol(data_comp_total[[j]]) - comp_num[i])]
        }
    }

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
    list_score = pveMultiple(dataset, group, comp_num, list_score, list_component)

    ### Project score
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
