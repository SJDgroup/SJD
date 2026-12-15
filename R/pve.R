#' Percentage of Variance Explained for separate data set
#'
#' Compute the PVE (percentage of variance explained) for each data set
#'
#' @param dataset A list of data sets for input
#' @param list_score A list of extracted scores by the corresponding algorithm
#' @param list_component A list of components comptuted by the corresponding algorithm
#'
#' @return The list of scores
#'
#' @keywords PVE, Separate analysis
#'
#' @examples
#' dataset = list(matrix(runif(5000, 1, 2), nrow = 100, ncol = 50))
#' comp_num = 2
#' res_sepPCA = sepPCA(dataset, comp_num)
#' pveSep(dataset, res_sepPCA$score_list, res_sepPCA$linked_component_list)
#'
#' @export

pveSep <- function(dataset, list_score, list_component){

    ## Compute total variance for each dataset
    total_variance = vapply(
        dataset,
        function(x) sum(x^2),
        numeric(1)
    )

    ## Compute PVE for each component
    for(i in seq_along(list_component)){
        for(j in seq_len(ncol(list_component[[i]]))){

            pve_temp = pveComponent(
                dataset = dataset[[i]],
                component = list_component[[i]][, j],
                total_variance = total_variance[i]
            )

            rownames(list_score[[i]])[j] = paste0(
                rownames(list_score[[i]])[j],
                ", PVE: ",
                formatC(pve_temp, digits = 6, format = "f")
            )
        }
    }

    return(list_score)
}


#' Percentage of Variance Explained for Multiple Data sets
#'
#' Compute the PVE (Percentage of Variance Explained) for multiple data sets on multiple components
#'
#' @param dataset A list of dataset to be analyzed
#' @param group A list of grouping of the datasets, indicating the relationship between datasets
#' @param comp_num A vector indicates the dimension of each compoent
#' @param list_score A list of extracted scores by the corresponding algorithm
#' @param list_component A list of components comptuted by the corresponding algorithm
#'
#' @return The list of scores
#'
#' @keywords PVE, Multiple analysis
#'
#' @examples
#' dataset = list(matrix(runif(5000, 1, 2), nrow = 100, ncol = 50),
#' matrix(runif(5000, 1, 2), nrow = 100, ncol = 50),
#' matrix(runif(5000, 1, 2), nrow = 100, ncol = 50),
#' matrix(runif(5000, 1, 2), nrow = 100, ncol = 50))
#' group = list(c(1,2,3,4), c(1,2), c(3,4), c(1,3), c(2,4), c(1), c(2), c(3), c(4))
#' comp_num = c(2,2,2,2,2,2,2,2,2)
#' res_concatPCA = concatPCA(dataset, group, comp_num)
#' pveMultiple(dataset, group, comp_num, res_concatPCA$score_list, res_concatPCA$linked_component_list)
#'
#'@export

pveMultiple <- function(
    dataset,
    group,
    comp_num,
    list_score,
    list_component
){

    ## Compute total variance for each dataset
    total_variance = vapply(
        dataset,
        function(x) sum(x^2),
        numeric(1)
    )

    ## Compute PVE for each component in each grouping
    for(i in seq_along(group)){
        for(j in group[[i]]){
            for(k in seq_len(ncol(list_component[[i]]))){

                pve_temp = pveComponent(
                    dataset = dataset[[j]],
                    component = list_component[[i]][, k],
                    total_variance = total_variance[j]
                )

                rownames(list_score[[j]][[i]])[k] = paste0(
                    rownames(list_score[[j]][[i]])[k],
                    ", PVE: ",
                    formatC(pve_temp, digits = 6, format = "f")
                )
            }
        }
    }

    return(list_score)
}




## Compute directional PVE for a single component
pveComponent <- function(dataset, component, total_variance){

    if(!is.finite(total_variance) || total_variance <= 0){
        return(NA_real_)
    }

    component_norm = sqrt(sum(component^2))

    if(!is.finite(component_norm)){
        return(NA_real_)
    }

    if(component_norm == 0){
        return(0)
    }

    u = component / component_norm

    pve_temp = sum((t(u) %*% dataset)^2) /
        total_variance

    return(pve_temp)
}
