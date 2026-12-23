#' Gene Screen
#'
#' Screen genes based on their standard deviation
#'
#' @param dataset A list of dataset to be analyzed
#' @param screen_prob A vector of gene standard-deviation quantile thresholds,
#' one per dataset. Genes exceeding the corresponding threshold in every
#' dataset are retained.
#'
#' @return A list of matrices restricted to the retained genes,
#' preserving their gene identifiers and matrix dimensions.
#'
#' @keywords screen, gene
#'
#' @examples
#' dataset = list(matrix(runif(5000, 1, 2), nrow = 100, ncol = 50),
#' matrix(runif(5000, 1, 2), nrow = 100, ncol = 50),
#' matrix(runif(5000, 1, 2), nrow = 100, ncol = 50),
#' matrix(runif(5000, 1, 2), nrow = 100, ncol = 50))
#'
#' screen_prob = c(0.2, 0.2, 0.2, 0.2)
#'
#' screened_dataset = geneScreen(dataset, screen_prob)
#'
#' @export

geneScreen <- function(dataset, screen_prob){
    p = nrow(dataset[[1]])
    N = length(dataset)
    gene_index = list()

    for(i in 1 : N){
        geneSd = apply(dataset[[i]], 1, sd)
        cutoff = quantile(geneSd, screen_prob[i])
        gene_index[[i]] = which(geneSd > cutoff)
    }

    geneSelected = c(1 : p)
    for(i in 1 : N){
        geneSelected = intersect(geneSelected, gene_index[[i]])
    }

    ###
    if(length(geneSelected) == 0){
    stop("No genes remain after screening. Reduce screen_prob.",
         call. = FALSE)
    }###
    
#    output_dataset = list()
#
#    for(i in 1 : N){
#        ###output_dataset[[i]] = dataset[[i]][geneSelected, ]
#        output_dataset[[i]] = dataset[[i]][geneSelected, , drop = FALSE]
#    }

#    return(output_dataset)

output_dataset = list()###

for(i in 1 : N){
    output_dataset[[i]] = dataset[[i]][geneSelected, , drop = FALSE]

    if(is.null(rownames(dataset[[i]]))){###
        rownames(output_dataset[[i]]) = paste0("gene_No.", geneSelected)###
    }
}###

return(output_dataset)

    
}
