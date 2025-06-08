#' Calculate neighborhood label sharing percentages
#'
#' @param pc_scores Matrix of principal component scores (cells x components)
#' @param labels Character/factor vector of cell labels/types
#' @param gene_to_test Character vector of gene(s) being tested (can be NULL or empty)
#' @param k Integer, number of nearest neighbors to find (default: 10)
#' @param max_distance Numeric, maximum distance threshold for neighbors (default: NULL, no filtering)
#' @return Data frame with label, percent_shared, and gene columns
#' @export
calculate_neighborhood_sharing <- function(pc_scores, labels, gene_to_test = NULL, k = 10, max_distance = NULL) {
    
    # Calculate nearest neighbors
    nn_result <- FNN::get.knn(pc_scores, k = k)
    nn_mat <- nn_result$nn.index
    nn_distances <- nn_result$nn.dist
    
    # Calculate adaptive threshold if max_distance is NULL
    if (is.null(max_distance)) {
        # Default to no filtering (keep all neighbors)
        filtered_nn_mat <- nn_mat
    } else {
        # Apply distance filtering using the threshold
        valid_neighbors <- nn_distances <= max_distance
        
        # Set invalid neighbors to NA in the index matrix
        filtered_nn_mat <- nn_mat
        filtered_nn_mat[!valid_neighbors] <- NA
    }
    
    # Get dimensions
    n <- nrow(filtered_nn_mat)
    
    # Count number of shared neighbors for each cell (after distance filtering)
    # For each cell i, count how many of its valid neighbors have the same label
    shared <- sapply(1:n, function(i) {
        # Get neighbors for cell i, excluding NAs (filtered out by distance)
        neighbors <- filtered_nn_mat[i, ]
        valid_neighbors <- neighbors[!is.na(neighbors)]
        
        # If no valid neighbors, return 0
        if (length(valid_neighbors) == 0) {
            return(0)
        }
        
        # Count matches
        sum(labels[valid_neighbors] == labels[i])
    })
    
    # Count actual number of valid neighbors for each cell (for percentage calculation)
    valid_neighbor_counts <- sapply(1:n, function(i) {
        neighbors <- filtered_nn_mat[i, ]
        sum(!is.na(neighbors))
    })
    
    # Convert to percentages (handle cases with 0 valid neighbors)
    percent_shared <- ifelse(valid_neighbor_counts > 0, 
                             (shared / valid_neighbor_counts) * 100, 
                             0)
    
    # Create summary data frame
    gene_name <- if(is.null(gene_to_test) || length(gene_to_test) == 0) {
        ""
    } else {
        paste(gene_to_test, collapse = ",")
    }
    
    summary_df <- data.frame(
        label = labels,
        percent_shared = percent_shared,
        valid_neighbors = valid_neighbor_counts,
        gene = gene_name,
        stringsAsFactors = FALSE
    )
    
    return(summary_df)
}