fitGroupICA <- function(pca_component, pca_scores, weighting = NULL,
                        balance = TRUE){

    r = ncol(pca_component)
    N = length(pca_scores)

    if(is.null(weighting)){
        weighting = rep(1, N)
    }

    if(length(weighting) != N ||
       any(!is.finite(weighting)) ||
       any(weighting <= 0)){
        stop("Invalid ICA dataset weights.",
             call. = FALSE)
    }

    ## Handle zero- and one-component groupings
    if(r <= 1 || all(pca_component == 0)){

        return(list(
            component = pca_component,
            projection = pca_component,
            score = pca_scores,
            ica_model = NULL
        ))
    }

    ### Balance and weight scores for ICA estimation
    balanced_scores = lapply(seq_len(N), function(i){
        if(balance){
            pca_scores[[i]] * sqrt(weighting[i] / ncol(pca_scores[[i]]))
        }else{
            pca_scores[[i]] * sqrt(weighting[i])
        }
    })

    pooled_scores = do.call(cbind, balanced_scores)

    ## Estimate a common ICA transformation
    ica_model = fastICA(
        t(pooled_scores),
        n.comp = r
    )

    ## ICA gene loadings
    ica_component = pca_component %*%
        t(ica_model$A)

    ## ICA projection matrix
    ica_projection = pca_component %*%
        ica_model$K %*%
        ica_model$W

    ## Apply ICA transformation to original PCA scores
    ica_scores = lapply(pca_scores, function(x){

        t(t(x) %*% ica_model$K %*% ica_model$W)
    })

    return(list(
        component = ica_component,
        projection = ica_projection,
        score = ica_scores,
        ica_model = ica_model
    ))
}
