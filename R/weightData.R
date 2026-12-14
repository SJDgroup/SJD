#' Weighting Data Set
#'
#' To weight each data set based on input weighting vector
#'
#' @param dataset A list of data sets
#' @param weighting A numeric vector of positive, finite relative weights,
#' with one weight per dataset. Each matrix is multiplied by the square
#' root of its corresponding weight. If NULL, the matrices are returned
#' unchanged.
#'
#' @return A list of weighted data sets
#'
#' @keywords weighting
#'
#' @examples
#' dataset = list(matrix(runif(5000, 1, 2), nrow = 100, ncol = 50),
#' matrix(runif(5000, 1, 2), nrow = 100, ncol = 50))
#' weighting = c(1, 2)
#' weighted_dataset = weightData(dataset, weighting)
#'
#' @export

#weightData <- function(dataset, weighting){
#    if(is.null(weighting)){
#        return(dataset)
#    }
#
#    for(i in 1 : length(dataset)){
#        dataset[[i]] = dataset[[i]] * weighting[i]
#    }
#
#    return(dataset)
#}

weightData <- function(dataset, weighting) {
    if (is.null(weighting)) {
        return(dataset)
    }

    if (!is.numeric(weighting) ||
        length(weighting) != length(dataset) ||
        any(!is.finite(weighting) | weighting <= 0)) {
        stop(
            "weighting must contain one positive, finite weight per dataset.",
            call. = FALSE
        )
    }

    for (i in seq_along(dataset)) {
        dataset[[i]] = dataset[[i]] * sqrt(weighting[i])
    }

    return(dataset)
}

###
unweightScores <- function(list_score, group, weighting){

    if(is.null(weighting)){
        return(list_score)
    }

    for(i in seq_along(group)){
        for(j in group[[i]]){
            list_score[[j]][[i]] =
                list_score[[j]][[i]] / sqrt(weighting[j])
        }
    }

    return(list_score)
}
