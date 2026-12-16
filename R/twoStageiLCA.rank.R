#' Two-staged Independent LCA and automatic rank selection
#'
#' Two-staged decomposition of several matrices with Independent LCA,
#' twoStageLCA is first performed on the data,
#' the rank selection procedure is automatic based on BEMA.
#' Then, fastICA is implemented on the score to extract the independent
#' components.
#'
#' @param dataset A list of dataset to be analyzed
#' @param group A list of grouping of the datasets, indicating the relationship between datasets
#' @param weighting A numeric vector of positive, finite relative weights,
#' with one weight per dataset in the order supplied in dataset.
#' Rank estimation is performed independently of these weights.
#' Following rank estimation, weights are applied to the initial
#' PCA subspaces using their square roots, and the second stage
#' of the decomposition is repeated with the estimated ranks fixed.
#' ICA is subsequently performed on the resulting scores.
#' The default is NULL, indicating no differential weighting.
#' @param threshold The threshold used to cutoff the eigenvalues
#' @param backup A backup variable, which permits the overselection of the components by BEMA
#' @param total_number Total number of components will be extracted, if default value is set to NA, then BEMA will be used.
#' @param plotting A boolean value to determine whether to plot the scree plot or not, default to be False
#' @param proj_dataset The dataset(s) to be projected on. 
#' @param proj_group A listed of boolean combinations indicating which groupings should be used for each projected dataset.The length of proj_group should match the length of proj_dataset, and the length of each concatenated boolean combination should match the length of the parameter group.
#' @param enable_normalization An argument to decide whether to use normalizaiton or not,  default is TRUE
#' @param column_sum_normalization An argument to decide whether to use column sum normalization or not, default it FALSE
#' @param screen_prob A vector of probabilies for genes to be chosen
#'
#' @importFrom RSpectra svds
#' @importFrom fastICA fastICA
#'
#' @return A list contains the component and the score of each dataset on every component after twoStageiLCA.rank algorithm
#'
#' @keywords two-staged, rank, indepentdent, LCA
#'
#' @examples
#' dataset = list(matrix(runif(5000, 1, 2), nrow = 100, ncol = 50),
#' matrix(runif(5000, 1, 2), nrow = 100, ncol = 50),
#' matrix(runif(5000, 1, 2), nrow = 100, ncol = 50),
#' matrix(runif(5000, 1, 2), nrow = 100, ncol = 50))
#' group = list(c(1, 2, 3, 4), c(1, 2), c(3, 4), c(1, 3), c(2, 4), c(1), c(2), c(3), c(4))
#' threshold = c(3, 1.5, 1.5, 1.5, 1.5, 0.5, 0.5, 0.5, 0.5)
#' res_twoStageiLCA.rank = twoStageiLCA.rank(
#' dataset,
#' group,
#' threshold = threshold)
#'
#' @export

twoStageiLCA.rank <- function(
    dataset,
    group,
    weighting = NULL,
    total_number = NULL,
    threshold,
    backup = 0,
    plotting = FALSE,
    proj_dataset = NULL,
    proj_group = NULL,
    enable_normalization = TRUE,
    column_sum_normalization = FALSE,
    screen_prob = NULL
){

    ## Perform two-stage PCA with automatic rank selection
    twoStageLCA_out = twoStageLCA.rank(
        dataset = dataset,
        group = group,
        weighting = weighting,
        total_number = total_number,
        threshold = threshold,
        backup = backup,
        plotting = plotting,
        enable_normalization = enable_normalization,
        column_sum_normalization = column_sum_normalization,
        screen_prob = screen_prob
    )

    ## Extract PCA loadings and scores
    pca_component_list = twoStageLCA_out$linked_component_list
    list_score = twoStageLCA_out$score_list

    ## Initialize ICA outputs
    K = length(group)

    list_component = vector("list", K)
    projection_component_list = vector("list", K)
    ica_score = vector("list", K)

    ## Conduct pooled ICA within each grouping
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

        projection_component_list[[i]] =
            ica_res$projection

        ## Retain fitted ICA model
        ica_score[i] = list(ica_res$ica_model)

        ## Store ICA sample scores
        for(j in seq_along(group_members)){

            list_score[[group_members[j]]][[i]] =
                ica_res$score[[j]]

        }
    }

    ## Assign names to ICA components
    group_name = names(pca_component_list)

    gene_name = rownames(pca_component_list[[1]])

    dataset_name = datasetNameExtractor(dataset)

    sample_name = sampleNameExtractor(dataset)

    list_component = compNameAssign(
        list_component, group_name
    )

    list_component = geneNameAssign(
        list_component, gene_name
    )

    projection_component_list = compNameAssign(
        projection_component_list, group_name
    )

    projection_component_list = geneNameAssign(
        projection_component_list, gene_name
    )

    names(ica_score) = names(list_component)

    ## Assign names to ICA scores
    list_score = scoreNameAssign(
        list_score, dataset_name, group_name
    )

    list_score = sampleNameAssign(
        list_score, sample_name
    )

    list_score = filterNAValue(
        list_score, dataset, group
    )


### Prepare datasets for PVE calculation
dataset_pve = frameToMatrix(dataset)

if(!is.null(screen_prob)){
    dataset_pve = geneScreen(
        dataset_pve,
        screen_prob
    )
}

dataset_pve = normalizeData(
    dataset_pve,
    enable_normalization,
    column_sum_normalization
)

## Obtain estimated grouping ranks
comp_num = vapply(
    pca_component_list,
    function(x){
        if(all(x == 0)){
            return(0L)
        }
        ncol(x)
    },
    integer(1)
)

## Calculate PVE using final ICA loadings
list_score = pveMultiple(
    dataset_pve,
    group,
    comp_num,
    list_score,
    list_component
)

    ## Project score
    proj_list_score = list()

    if(!is.null(proj_dataset)){

        ## Validate projection groupings
        if(!is.list(proj_dataset) ||
           is.data.frame(proj_dataset) ||
           !is.list(proj_group) ||
           length(proj_dataset) != length(proj_group)){

            stop(
                "proj_dataset and proj_group must be lists with matching lengths.",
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

        proj_sample_name = sampleNameExtractor(
            proj_dataset
        )

        proj_dataset_name = datasetNameExtractor(
            proj_dataset
        )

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

                }else{

                    proj_list_score[[i]][[j]] = NA

                }
            }
        }

        proj_list_score = scoreNameAssign(
            proj_list_score,
            proj_dataset_name,
            group_name
        )

        proj_list_score = sampleNameAssign(
            proj_list_score,
            proj_sample_name
        )
    }

    ## Return standardized ICA output
    return(list(
        linked_component_list = list_component,
        score_list = list_score,
        proj_score_list = proj_list_score,
        pca_component_list = pca_component_list,
        projection_component_list = projection_component_list,
        ica_score = ica_score
    ))
}
