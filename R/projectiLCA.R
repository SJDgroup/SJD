#' Function to estimate sample embeddings for one dataset from a gene loading matrix derived from an iLCA analysis of another dataset.
#' 
#' projectiLCA estimates the embeddings for samples in a new dataset when given a gene loading matrix from an iLCA analysis result of another single matrix, 
#' or set of matrices (e.g. the "list_component" from a twoStageiLCA output object)
#'
#' PLEASE MAKE SURE YOUR proj_dataset AND list_component ELEMENTS HAVE MEANINGFUL ROW(GENE) NAMES - they are matched across matrices for the projection. 
#' 
#' @param proj_dataset The dataset(s) to be projected on. 
#' @param proj_group A logical vector indicating which groupings, i. e. which elements of list_component should be used for each projected dataset. The length of proj_group should match the length of list_component.
#' @param list_component a single matrix of gene loadings as a list element, or a list_component produced from a twoStageiLCA() decomposition.
#' @param ica_score ice_score produced from a twoStageiLCA() decomposition.
#' @param max_ite The maximum number of iterations for the twoStageiLCA algorithms to run, default value is set to 1000
#' @param max_err The maximum error of loss between two iterations, or the program will terminate and return, default value is set to be 0.0001
#' @param enable_normalization An argument to decide whether to use normalizaiton or not,  default is TRUE
#' @param column_sum_normalization An argument to decide whether to use column sum normalization or not, default it FALSE
#' 
#' @return A list that contains the projected scores of each dataset on every component.
#'
#' @keywords projection, twoStageiLCA, iLCA
#'
#' @examples
#' \dontrun{
#' proj_dataset = list(matrix(runif(5000, 1, 2), nrow = 100, ncol = 50))
#' proj_group = c(TRUE, TRUE) # which groupings in the twoStageiLCA analysis you want to project on.
#' list_component = twoStageiLCA_res$linked_component_list # from twoStageiLCA result
#' ica_score = twoStageiLCA_res$ica_score # from twoStageiLCA result
#' res_projiLCA = projectiLCA(
#' proj_dataset = proj_dataset,
#' proj_group = proj_group,
#' list_component = list_component,
#' ica_score = ica_score)
#' }
#' 
#' 
#' @export


## Projection function

projectiLCA <- function(
    proj_dataset,
    proj_group,
    list_component = NULL,
    ica_score = NULL,
    max_ite = 1000,
    max_err = 0.0001,
    enable_normalization = TRUE,
    column_sum_normalization = FALSE,
    projection_component_list = NULL
){

    if(is.null(proj_dataset)){
        stop("proj_dataset cannot be NULL.", call. = FALSE)
    }

    # Construct projection matrices from legacy inputs,
    # if explicit projection matrices are not supplied.

    if(is.null(projection_component_list)){

        if(is.null(list_component) || is.null(ica_score)){
            stop(
                "Supply projection_component_list or both list_component and ica_score.",
                call. = FALSE
            )
        }

        if(length(list_component) != length(ica_score)){
            stop(
                "list_component and ica_score must have matching lengths.",
                call. = FALSE
            )
        }

        projection_component_list = lapply(
            seq_along(list_component),
            function(j){

                U = list_component[[j]]

                # Zero- and single-rank groupings
                # do not require an ICA transformation.

                if(ncol(U) <= 1L || all(U == 0)){
                    return(U)
                }

                if(is.null(ica_score[[j]])){
                    stop(
                        "Missing ICA model for a multi-component grouping.",
                        call. = FALSE
                    )
                }

                P = U %*%
                    ica_score[[j]]$K %*%
                    ica_score[[j]]$W

                rownames(P) = rownames(U)
                colnames(P) = colnames(U)

                return(P)
            }
        )

        names(projection_component_list) =
            names(list_component)

    }else{

        if(!is.null(list_component) || !is.null(ica_score)){
            stop(
                "Supply either projection_component_list or the legacy ICA inputs, not both.",
                call. = FALSE
            )
        }
    }

    # Validate projection groupings.

    if(!is.logical(proj_group) ||
       anyNA(proj_group) ||
       length(proj_group) !=
           length(projection_component_list)){

        stop(
            "proj_group must contain one logical value per grouping.",
            call. = FALSE
        )
    }

    # Preserve sample and grouping annotations.

    proj_dataset = as.matrix(proj_dataset)

    proj_sample_name = sampleNameExtractor(proj_dataset)

    group_name = names(projection_component_list)

    if(is.null(group_name)){
        group_name = paste0(
            "group",
            seq_along(projection_component_list)
        )
    }

    # Align projection data and learned projection matrices.

    aligned = alignProjectionGenes(
        proj_dataset,
        projection_component_list
    )

    proj_dataset = aligned$dataset

    projection_component_list = aligned$component

    # Apply PCA/ICA normalization.

    proj_dataset = normalizeData(
        list(proj_dataset),
        enable_normalization,
        column_sum_normalization,
        nonnegative_normalization = FALSE
    )[[1]]

    # Calculate projected scores.

    proj_list_score = vector(
        "list",
        length(proj_group)
    )

    for(j in seq_along(proj_group)){

        if(proj_group[[j]]){

            proj_list_score[[j]] =
                crossprod(
                    projection_component_list[[j]],
                    proj_dataset
                )

        }else{

            proj_list_score[[j]] = NA
        }
    }

    proj_list_score = scoreNameAssignProj(
        proj_list_score,
        group_name
    )

    proj_list_score = sampleNameAssignProj(
        proj_list_score,
        proj_sample_name
    )

    return(proj_list_score)
}
