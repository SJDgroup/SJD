#' Single Data Set Decomposition with Nonnegative Matrix Factorization
#'
#' Apply NMF (Nonnegative Matrix Factorization) to a single data set
#'
#' @param dataset A list of one element containing the dataframe/matrix to be decomposed
#' @param comp_num Number of NMFs to be extracted
#' @param weighting A numeric vector of positive, finite relative weights,
#' with one weight per dataset in the order supplied in dataset.
#' Weights are applied internally using their square roots so that the
#' specified weights correspond to relative coefficients in squared-norm
#' objectives. For example, c(1, 1, 1, 3) assigns the fourth dataset
#' a nominal weight equal to the combined weights of the first three.
#' The default is NULL, indicating no differential weighting.
#' @param perturbation A small perturbation added to each dataset before the NMF when
#'   \code{method = "brunet"} (the KL loss is undefined at zero). Not used by \code{"hals"}.
#' @param enable_normalization An argument to decide whether to use normalizaiton or not,  default is TRUE
#' @param column_sum_normalization An argument to decide whether to use column sum normalization or not, default it FALSE
#' @param screen_prob A vector of probabilies for genes to be chosen
#' @param method Algorithm used for each dataset's NMF. \code{"hals"} (default) minimizes the
#'   Frobenius (least-squares) loss with hierarchical alternating least squares, the same solver
#'   used for the first stage of \code{twoStageNMF()}. \code{"brunet"} reproduces the previous
#'   behaviour: \code{NMF::nmf()} with its default algorithm (KL divergence).
#' @param max_ite Maximum number of iterations. Used only when \code{method = "hals"}.
#' @param tol Relative change in the error at which the \code{"hals"} iterations stop.
#'   Used only when \code{method = "hals"}.
#' @param ... extra arguments passed to NMF::nmf when \code{method = "brunet"}; ignored otherwise
#'
#' @importFrom NMF nmf
#'
#' @return A list of scores and component
#'
#' @keywords separate analysis, NMF
#'
#' @examples
#' dataset = list(matrix(runif(5000, 1, 2), nrow = 100, ncol = 50))
#' comp_num = 2
#' res_sepNMF = sepNMF(dataset, comp_num)
#'
#' @export

sepNMF <- function(dataset, comp_num, weighting = NULL, perturbation = 0.0001, enable_normalization = TRUE, column_sum_normalization = FALSE, screen_prob = NULL, method = c("hals", "brunet"), max_ite = 1000, tol = 1e-4, ...){

    method <- match.arg(method)

    ## Obtain names for dataset, gene and samples
    dataset_name = datasetNameExtractor(dataset)
    ##gene_name = geneNameExtractor(dataset)
    sample_name = sampleNameExtractor(dataset)

    dataset = frameToMatrix(dataset)

    if(!is.null(screen_prob)){
        dataset = geneScreen(dataset, screen_prob)
    }

    gene_name = geneNameExtractor(dataset)###

    dataset = normalizeData(dataset, enable_normalization, column_sum_normalization, nonnegative_normalization = TRUE)
    dataset = weightData(dataset, weighting)

    N = length(dataset)

    list_component = list()
    list_score = list()

    for(i in 1:N){

        if (method == "brunet") {
            nmf_temp = nmf(dataset[[i]] + perturbation, comp_num[i], ...)
            component = nmf_temp@fit@W
            score = nmf_temp@fit@H
        } else {
            fit = halsNMF(dataset[[i]], comp_num[i], max_ite = max_ite, tol = tol)
            component = fit$W
            score = fit$H
        }

      # Max-normalize each component's sample scores to [0,1]
      # Compensate by scaling gene embeddings to preserve reconstruction
      eps <- 1e-12

      for(k in 1:nrow(score)){

        component_max <- max(score[k, ], na.rm = TRUE)

        if(component_max > eps){

          # Normalize sample scores (H)
          score[k, ] <- score[k, ] / component_max

          # Compensate by scaling gene embeddings (W)
          component[, k] <- component[, k] * component_max
        }
      }

      list_component[[i]] = component
      list_score[[i]] = score
    }

    ## Assign name for components
    list_component = compNameAssignSep(list_component, dataset_name)
    list_component = geneNameAssign(list_component, gene_name)
    list_score = scoreNameAssignSep(list_score, dataset_name)
    list_score = sampleNameAssignSep(list_score, sample_name)

    return(list(linked_component_list = list_component, score_list = list_score))
}
