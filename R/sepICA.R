#' Single Data Set Decomposition with Independent Component Analysis
#'
#' Apply ICA (Independent Component Analysis) to a single data set
#'
#' @param dataset A list of matrices or data frames to be decomposed independently.
#' @param comp_num An integer vector specifying the number of components
#' to extract from each dataset.
#' @param enable_normalization If TRUE (default), apply normalization
#' as described in normalizeData(). If FALSE, apply row centering only.
#' @param column_sum_normalization If TRUE, use column-sum normalization
#' when enable_normalization is TRUE. The default is FALSE.
#' @param screen_prob A vector of gene-screening quantile thresholds,
#' one per dataset. Only genes retained in all datasets are used.
#' The default is NULL (no screening).
#'
#' @importFrom fastICA fastICA
#'
#' @return A list containing linked_component_list (ICA gene loadings),
#' score_list (ICA sample scores), pca_component_list (initial PCA loadings),
#' projection_component_list (ICA projection matrices), and ica_score
#' (fitted ICA models). For rank-one decompositions, the ICA model is NULL
#' and the PCA loadings and scores are retained.
#'
#' @keywords separate analysis, ICA
#'
#' @examples
#' dataset = list(matrix(runif(5000, 1, 2), nrow = 100, ncol = 50))
#' comp_num = 2
#' res_sepICA = sepICA(dataset, comp_num)
#'
#' @export

sepICA <- function(dataset, comp_num, enable_normalization = TRUE, column_sum_normalization = FALSE, screen_prob = NULL){

    sepPCA_res = sepPCA(
        dataset = dataset,
        comp_num = comp_num,
        enable_normalization = enable_normalization,
        column_sum_normalization = column_sum_normalization,
        screen_prob = screen_prob
    )

    ## Obtain names for dataset, gene and samples
    dataset_name = datasetNameExtractor(dataset)
    ###gene_name = geneNameExtractor(dataset)
    sample_name = sampleNameExtractor(dataset)

    dataset = frameToMatrix(dataset)

    if(!is.null(screen_prob)){
        dataset = geneScreen(dataset, screen_prob)
    }

    gene_name = geneNameExtractor(dataset)###

    dataset = normalizeData(dataset, enable_normalization, column_sum_normalization)

    N = length(dataset)

    list_component = vector("list", N)
    list_score = vector("list", N)
    projection_component_list = vector("list", N)
    ica_score = vector("list", N)

    ### Independently estimate ICA components for each dataset
    for(i in seq_len(N)){

        ica_res = fitGroupICA(
            pca_component = sepPCA_res$linked_component_list[[i]],
            pca_scores = list(sepPCA_res$score_list[[i]]),
            weighting = NULL,
            balance = FALSE
        )

        list_component[[i]] = ica_res$component
        projection_component_list[[i]] = ica_res$projection
        list_score[[i]] = ica_res$score[[1]]
        ica_score[i] = list(ica_res$ica_model)
    }

    ## Assign name for components
    list_component = compNameAssignSep(list_component, dataset_name)
    list_component = geneNameAssign(list_component, gene_name)

    projection_component_list = compNameAssignSep(
        projection_component_list, dataset_name
    )
    projection_component_list = geneNameAssign(
        projection_component_list, gene_name
    )

    names(ica_score) = names(list_component)

    list_score = scoreNameAssignSep(list_score, dataset_name)
    list_score = sampleNameAssignSep(list_score, sample_name)
    list_score = pveSep(dataset, list_score, list_component)

        return(list(
        linked_component_list = list_component,
        score_list = list_score,
        pca_component_list = sepPCA_res$linked_component_list,
        projection_component_list = projection_component_list,
        ica_score = ica_score
    ))
}
