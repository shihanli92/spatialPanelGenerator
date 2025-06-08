#' Calculate adaptive distance thresholds for neighborhood analysis
#'
#' @param nn_distances Matrix of nearest neighbor distances (cells x k)
#' @param pc_scores Matrix of principal component scores (cells x components)
#' @param method Character, method for calculating threshold: "percentile" or "density"
#' @param percentile Numeric, percentile to use for "percentile" method (default: 90)
#' @param density_percentile Numeric, percentile of local densities to use for "density" method (default: 75)
#' @return Numeric, maximum distance threshold
#' @export
calculate_adaptive_threshold <- function(nn_distances, pc_scores, method = "percentile", 
                                         percentile = 90, density_percentile = 75) {
    
    if (method == "percentile") {
        return(calculate_percentile_threshold(nn_distances, percentile))
    } else if (method == "density") {
        return(calculate_density_threshold(pc_scores, nn_distances, density_percentile))
    } else {
        stop("Method must be 'percentile' or 'density'")
    }
}

#' Calculate percentile-based distance threshold
#'
#' @param nn_distances Matrix of nearest neighbor distances
#' @param percentile Numeric, percentile threshold (0-100)
#' @return Numeric, distance threshold
calculate_percentile_threshold <- function(nn_distances, percentile) {
    
    # Get all pairwise distances from the neighbor matrix
    all_distances <- as.vector(nn_distances)
    
    # Calculate and return the specified percentile
    threshold <- quantile(all_distances, probs = percentile/100, na.rm = TRUE)
    return(as.numeric(threshold))
}

#' Calculate density-based adaptive distance threshold
#'
#' @param pc_scores Matrix of principal component scores
#' @param nn_distances Matrix of nearest neighbor distances
#' @param density_percentile Numeric, percentile of local densities to use
#' @return Numeric, distance threshold
calculate_density_threshold <- function(pc_scores, nn_distances, density_percentile) {
    
    n_cells <- nrow(pc_scores)
    k <- ncol(nn_distances)
    
    # Calculate local density for each cell
    # Density = number of neighbors / volume of sphere containing k neighbors
    local_densities <- sapply(1:n_cells, function(i) {
        # Get the distance to the k-th nearest neighbor (defines local radius)
        local_radius <- nn_distances[i, k]
        
        # Calculate volume of hypersphere in d dimensions
        d <- ncol(pc_scores)
        volume <- (pi^(d/2) * local_radius^d) / gamma(d/2 + 1)
        
        # Density = points per unit volume
        density <- k / volume
        return(density)
    })
    
    # Calculate typical distances for cells with density at specified percentile
    density_threshold <- quantile(local_densities, probs = density_percentile/100, na.rm = TRUE)
    
    # Find cells with density near this threshold
    density_tolerance <- 0.1 * density_threshold
    target_cells <- which(abs(local_densities - density_threshold) <= density_tolerance)
    
    # Use median distance of k-th neighbors for these "typical density" cells
    if (length(target_cells) > 0) {
        typical_distances <- nn_distances[target_cells, k]
        threshold <- median(typical_distances, na.rm = TRUE)
    } else {
        # Fallback: use overall median of k-th neighbor distances
        threshold <- median(nn_distances[, k], na.rm = TRUE)
    }
    
    return(threshold)
}