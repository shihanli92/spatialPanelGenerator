#' Calculate Principal Components using SVD
#'
#' @param mat Numeric matrix with genes as columns and cells as rows
#' @param genes Character vector of gene names to use for PCA
#' @param dims Integer, number of principal components to calculate (default: 12)
#' @param scaled Logical, whether to scale the data (default: FALSE)
#' @param use_weighting Character, weighting scheme for PCs based on explained variance.
#'   Options: "none", "linear", "sqrt", "variance", "log" (default: "none")
#' @return Matrix of principal component scores (cells x components)
#' @export
calculate_pca <- function(mat, genes, dims = 12, scaled = FALSE, use_weighting = "none") {
    
    # Extract gene subset
    gene_mat <- mat[, genes, drop = FALSE]
    
    # Calculate appropriate dims based on gene length
    # Maximum recommended dimensions is 25% of number of genes
    # Use the smaller of input dims or calculated max dims
    final_dims <- min(dims, ceiling(0.25 * length(genes)))
    
    # Inform user if dims was adjusted
    if (final_dims < dims) {
        message(paste0("Adjusted dims from ", dims, " to ", final_dims, 
                       " (25% of ", length(genes), " genes)"))
    }
    
    # Perform SVD to get principal components
    tryCatch({
        svd_result <- RSpectra::svds(A = gene_mat, k = final_dims, scale = scaled)
        
        # Calculate explained variance for each component
        total_variance <- sum(svd_result$d^2)
        explained_variance <- svd_result$d^2 / total_variance
        
        # Calculate PC weights based on explained variance
        pc_weights <- calculate_pc_weights(explained_variance, use_weighting)
        
        # Calculate principal component scores (U * D) with optional weighting
        pc_scores <- svd_result$u %*% diag(svd_result$d * pc_weights)
        
        # Add row names if available
        if (!is.null(rownames(mat))) {
            rownames(pc_scores) <- rownames(mat)
        }
        
        # Add column names for components
        colnames(pc_scores) <- paste0("PC", 1:ncol(pc_scores))
        
        return(pc_scores)
        
    }, error = function(e) {
        stop(paste0("Error in SVD calculation: ", e$message))
    })
}

#' Calculate PC weights based on explained variance
#'
#' @param explained_variance Numeric vector of explained variance proportions
#' @param weighting_scheme Character, weighting scheme to apply
#' @return Numeric vector of weights for each PC
calculate_pc_weights <- function(explained_variance, weighting_scheme) {
    switch(weighting_scheme,
           "none" = rep(1, length(explained_variance)),
           "linear" = explained_variance,
           "sqrt" = sqrt(explained_variance),
           "variance" = explained_variance^2,
           "log" = log(1 + explained_variance),
           stop("Unknown weighting scheme: ", weighting_scheme)
    )
}