#' Project a dataset onto previously estimated ICA components
#'
#' Estimate sample scores using the projection matrices returned by
#' sepICA(), concatICA(), jointICA(), twoStageiLCA(), or twoStageiLCA.rank().
#' Genes are matched by row identifiers before normalization and projection.
#'
#' @param proj_dataset A matrix or data frame with unique gene row names.
#' @param proj_group A logical vector with one value per component grouping,
#' indicating which groupings to project onto.
#' @param projection_component_list The projection_component_list returned
#' by an ICA decomposition. This is the recommended input.
#' @param list_component Legacy input: the PCA loading matrices
#' (pca_component_list) from the ICA decomposition.
#' @param ica_score Legacy input: the corresponding fitted ICA models.
#' Supply both legacy inputs or projection_component_list, but not both.
#' @param max_ite Retained for backward compatibility; not used.
#' @param max_err Retained for backward compatibility; not used.
#' @param enable_normalization If TRUE (default), apply normalization.
#' If FALSE, apply row centering only.
#' @param column_sum_normalization If TRUE, use column-sum normalization
#' when enable_normalization is TRUE. The default is FALSE.
#'
#' @return A list of projected score matrices, with components in rows
#' and samples in columns. Unrequested groupings contain NA.
#'
#' @details Use the same normalization settings as in the original
#' decomposition. Only genes shared between the projection dataset and
#' the projection matrices are used.
#'
#' @keywords projection, ICA
#'
#' @examples
#' set.seed(123)
#' x = matrix(runif(2000, 1, 2), nrow = 50)
#' rownames(x) = paste0("gene", seq_len(nrow(x)))
#' res = sepICA(list(x), comp_num = 2)
#' projected = projectiLCA(
#'     proj_dataset = x,
#'     proj_group = TRUE,
#'     projection_component_list = res$projection_component_list
#' )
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
