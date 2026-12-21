#' Single Data Set Decomposition with Principal Component Analysis
#'
#' Apply PCA (Principal Component Analysis) to a single data set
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
#' @importFrom RSpectra svds
#'
#' @return A list containing linked_component_list (gene loadings)
#' and score_list (sample scores), with one matrix per dataset.
#'
#' @keywords separate analysis, PCA
#'
#' @examples
#' dataset = list(matrix(runif(5000, 1, 2), nrow = 100, ncol = 50))
#' comp_num = 2
#' res_sepPCA = sepPCA(dataset, comp_num)
#'
#' @export

sepPCA <- function(dataset, comp_num, enable_normalization = TRUE, column_sum_normalization = FALSE, screen_prob = NULL){

    ## Obtain names for dataset, gene and samples
    dataset_name = datasetNameExtractor(dataset)
    ###gene_name = geneNameExtractor(dataset)
    sample_name = sampleNameExtractor(dataset)

    ## Prepare dataset
    dataset = frameToMatrix(dataset)
    if(!is.null(screen_prob)){
        dataset = geneScreen(dataset, screen_prob)
    }

    gene_name = geneNameExtractor(dataset)###
    
    dataset = normalizeData(dataset, enable_normalization, column_sum_normalization)

    N = length(dataset)

    list_component = list()
    list_score = list()

    ### Independently decompose each normalized dataset
    for(i in seq_len(N)){
        svd_temp = svds(dataset[[i]], comp_num[i])
        component = svd_temp$u
        score = crossprod(component, dataset[[i]])
        list_component[[i]] = component
        list_score[[i]] = score
    }
    
    ## Assign name for components
    list_component = compNameAssignSep(list_component, dataset_name)
    list_component = geneNameAssign(list_component, gene_name)
    list_score = scoreNameAssignSep(list_score, dataset_name)
    list_score = sampleNameAssignSep(list_score, sample_name)
    list_score = pveSep(dataset, list_score, list_component)

    return(list(linked_component_list = list_component, score_list = list_score))
}
