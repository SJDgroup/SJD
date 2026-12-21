#' Two-staged Independent Linked Component Analysis
#'
#' Two-staged Independent Linked Component Analysis, a generalization based on the Two-staged Independent Linked Component Analysis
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
#' A single projection matrix and logical vector are also supported.
#' @param enable_normalization If TRUE (default), apply normalization.
#' If FALSE, apply row centering only.
#' @param column_sum_normalization If TRUE, apply column-sum normalization
#' when enable_normalization is TRUE. The default is FALSE.
#' @param screen_prob A vector of gene-screening quantile thresholds,
#' one per dataset. Only genes retained in all datasets are used.
#' The default is NULL (no screening).
#'
#' @importFrom RSpectra svds
#' @importFrom fastICA fastICA
#'
#' @return A list containing linked_component_list (ICA gene loadings),
#' score_list (fitted sample scores), proj_score_list (projected scores),
#' pca_component_list (initial PCA loadings), projection_component_list
#' (ICA projection matrices), and ica_score (fitted ICA models).
#' Rank-one and zero-component groupings do not require an ICA model.
#'
#' @details Projection aligns shared genes before normalization.
#' Use the same normalization settings for decomposition and projection.
#' Scores represent relative sample embeddings within each dataset and
#' are not necessarily calibrated to a common scale across datasets.
#'
#' @keywords two-staged, independent LCA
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
#' res_twoStageiLCA = twoStageiLCA(
#' dataset,
#' group,
#' comp_num,
#' proj_dataset = proj_dataset,
#' proj_group = proj_group)
#'
#'
#' @export

twoStageiLCA <- function(dataset, group, comp_num, weighting = NULL, backup = 0, plotting = FALSE, proj_dataset = NULL, proj_group = NULL, enable_normalization = TRUE, column_sum_normalization = FALSE, screen_prob = NULL){
#    twoStageLCA_out = twoStageLCA(dataset, group, comp_num, weighting, backup)
twoStageLCA_out = twoStageLCA(
    dataset, group, comp_num, weighting, backup,
    plotting = plotting,###
    enable_normalization = enable_normalization,
    column_sum_normalization = column_sum_normalization,
    screen_prob = screen_prob
)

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


    ## Conduct ICA on the extracted Scores
 #   ica_score = list()
 #   for(i in 1 : K){
 #       list_component[[i]] = twoStageLCA_out$linked_component_list[[i]]
 #       score_concat  = c()
 #       for(j in 1 : N){
 #         if(j %in% group[[i]] & nrow(list_score[[j]][[i]]) >= 2){
 #           score_concat = cbind(score_concat, twoStageLCA_out$score_list[[j]][[i]])
            # print(dim(twoStageLCA_out$score_list[[j]][[i]]))
            # ica_temp = fastICA(t(twoStageLCA_out$score_list[[j]][[i]]), n.comp = nrow(twoStageLCA_out$score_list[[j]][[i]]))
            # list_score[[j]][[i]] = t(ica_temp$S)
 #         }
 #       }
        # SCORES ENTER ICA?? WHY DO WE WANT TO DECOMPOSE THE SCORES from LCA?
        # The fundamental goal of ICA is to uncover hidden source signals that are mixed in the observed data.
#        ica_temp = fastICA(t(score_concat), n.comp = nrow(score_concat))
#        ica_score[[i]] = ica_temp
#        start_index = 0

#        for(j in 1 : N){
#            if(j %in% group[[i]] & nrow(list_score[[j]][[i]]) >= 2){#
#
#              # NEW SCORES (SAMPLE SCORES) ARE ESTIMATED SOURCE MATRICES X = AS
#              list_score[[j]][[i]] = t(ica_temp$S[(start_index + 1) : (start_index + N_dataset[j]), ]) #slice ica result
#              start_index = start_index + N_dataset[j]
#            }
#        }
#    }


    ### Conduct ICA on the extracted scores
    pca_component_list = twoStageLCA_out$linked_component_list
    projection_component_list = vector("list", K)
    ica_score = vector("list", K)

    for(i in seq_len(K)){

        group_members = group[[i]]

        ## Extract original PCA scores
        group_pca_scores = lapply(group_members, function(j){
            twoStageLCA_out$score_list[[j]][[i]]
        })

        ## Extract weights for this grouping
        group_weighting = NULL

        if(!is.null(weighting)){
            group_weighting = weighting[group_members]
        }

        ## Estimate a common ICA transformation
        ica_res = fitGroupICA(
            pca_component = pca_component_list[[i]],
            pca_scores = group_pca_scores,
            weighting = group_weighting
        )

        ## Store ICA loadings and projection matrices
        list_component[[i]] = ica_res$component
        projection_component_list[[i]] = ica_res$projection

        ## Retain fitted ICA model
        ica_score[i] = list(ica_res$ica_model)

        ## Store ICA sample scores
        for(j in seq_along(group_members)){

            list_score[[group_members[j]]][[i]] =
                ica_res$score[[j]]
        }
    }


    ## Assign name for components
#    list_component = compNameAssign(list_component, group_name)
#    list_component = geneNameAssign(list_component, gene_name)
#    list_score = scoreNameAssign(list_score, dataset_name, group_name)
#    list_score = sampleNameAssign(list_score, sample_name)
#    list_score = filterNAValue(list_score, dataset, group)
#    list_score = pveMultiple(dataset, group, comp_num, list_score, list_component)

    ### Assign name for components
    list_component = compNameAssign(list_component, group_name)
    list_component = geneNameAssign(list_component, gene_name)

    projection_component_list = compNameAssign(
        projection_component_list, group_name
    )

    projection_component_list = geneNameAssign(
        projection_component_list, gene_name
    )

    names(ica_score) = names(list_component)

    list_score = scoreNameAssign(
        list_score, dataset_name, group_name
    )

    list_score = sampleNameAssign(
        list_score, sample_name
    )

    list_score = filterNAValue(
        list_score, dataset, group
    )

    list_score = pveMultiple(
        dataset, group, comp_num,
        list_score, list_component
    )
    
    ### Project score
#    proj_list_score = list()
#    if(!is.null(proj_dataset)){
#        proj_sample_name = sampleNameExtractor(proj_dataset)
#        group_name = names(list_component)
#        proj_dataset = normalizeData(proj_dataset, enable_normalization, column_sum_normalization)

#        for(j in 1 : length(proj_group)){
#            if(proj_group[[j]]){
#                proj_list_score[[j]] = t(t((t(list_component[[j]]) %*% proj_dataset)) %*% ica_score[[j]]$K %*% ica_score[[j]]$W)
#            }else{
#                proj_list_score[[j]] = NA
#            }
#        }

 #       proj_list_score = scoreNameAssignProj(proj_list_score, group_name)
 #       proj_list_score = sampleNameAssignProj(proj_list_score, proj_sample_name)
 #   }

    ### Project score
    proj_list_score = list()

    if(!is.null(proj_dataset)){

        ## Support the original single-matrix interface
        single_projection =
            is.matrix(proj_dataset) ||
            is.data.frame(proj_dataset)

        if(single_projection){

            proj_dataset = list(proj_dataset)

            if(is.logical(proj_group)){
                proj_group = list(proj_group)
            }
        }

        ## Validate projection groupings
        if(!is.list(proj_dataset) ||
           !is.list(proj_group) ||
           length(proj_dataset) != length(proj_group)){

            stop(
                "proj_dataset and proj_group must have matching lengths.",
                call. = FALSE
            )
        }

        for(i in seq_along(proj_group)){

            if(!is.logical(proj_group[[i]]) ||
               length(proj_group[[i]]) != K ||
               anyNA(proj_group[[i]])){

                stop(
                    "Each projection grouping must contain one logical value per grouping.",
                    call. = FALSE
                )
            }
        }

        proj_sample_name = sampleNameExtractor(proj_dataset)

        proj_dataset = frameToMatrix(proj_dataset)

        for(i in seq_along(proj_dataset)){

            ## Align genes before normalization
            aligned = alignProjectionGenes(
                proj_dataset[[i]],
                projection_component_list
            )

            proj_data_temp = normalizeData(
                list(aligned$dataset),
                enable_normalization,
                column_sum_normalization
            )[[1]]

            proj_component_temp = aligned$component

            proj_list_score[[i]] = list()

            for(j in seq_len(K)){

                if(proj_group[[i]][j]){

                    proj_list_score[[i]][[j]] =
                        crossprod(
                            proj_component_temp[[j]],
                            proj_data_temp
                        )

                    rownames(proj_list_score[[i]][[j]]) =
                        colnames(proj_component_temp[[j]])

                    colnames(proj_list_score[[i]][[j]]) =
                        proj_sample_name[[i]]

                }else{

                    proj_list_score[[i]][[j]] = NA
                }
            }
        }

        ## Preserve the original single-matrix output structure
        if(single_projection){
            proj_list_score = proj_list_score[[1]]
        }
    }

    ###return(list(linked_component_list = list_component, score_list = list_score, proj_score_list = proj_list_score, ica_score = ica_score))

    return(list(
        linked_component_list = list_component,
        score_list = list_score,
        proj_score_list = proj_list_score,
        pca_component_list = pca_component_list,
        projection_component_list = projection_component_list,
        ica_score = ica_score
    ))

}
