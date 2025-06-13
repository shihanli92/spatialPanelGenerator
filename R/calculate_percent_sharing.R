library(Seurat)
library(tidyverse)

#' PCA and NN functions - Main Wrapper
#'
#' Constructing PCA space and drawing NN graph using genes of interest
#' @param mat Numeric matrix with genes as columns and cells as rows
#' @param starting_panel Character vector of gene names for baseline analysis
#' @param gene_to_test Character vector of gene(s) to test (can be NULL)
#' @param labels Character/factor vector of cell labels/types
#' @param dims Integer, number of principal components to calculate (default: 12)
#' @param k Integer, number of nearest neighbors (default: 10)
#' @param scaled Logical, whether to scale the data (default: FALSE)
#' @param use_weighting Character, PC weighting scheme: "none", "linear", "sqrt", "variance", "log" (default: "none")
#' @param max_distance Numeric, maximum distance threshold for neighbors (default: NULL for adaptive)
#' @param adaptive_method Character, method for adaptive threshold: "percentile" or "density" (default: "percentile")
#' @param percentile Numeric, percentile for adaptive threshold (default: 90)
#' @param density_percentile Numeric, density percentile for adaptive threshold (default: 75)
#' @return Data frame with neighborhood percentage connection matrix grouped by label and gene
#' @export
calculate_percent_sharing <- function(mat,
                                      starting_panel,
                                      gene_to_test = NULL,
                                      labels,
                                      dims = 12,
                                      k = 10,
                                      scaled = FALSE,
                                      use_weighting = "none",
                                      max_distance = NULL,
                                      adaptive_method = "percentile",
                                      percentile = 90,
                                      density_percentile = 75) {

    # Step 1: Validate inputs
    validate_inputs(mat, starting_panel, gene_to_test, labels)

    # Step 2: Combine starting panel with test genes
    genes <- unique(c(starting_panel, gene_to_test))

    # Step 3: Calculate PCA with optional weighting
    pc_scores <- calculate_pca(
        mat = mat,
        genes = genes,
        dims = dims,
        scaled = scaled,
        use_weighting = use_weighting
    )

    # Step 4: Calculate adaptive distance threshold if not provided
    final_max_distance <- max_distance

    if (is.null(max_distance)) {
        # Need to get distances first for adaptive threshold calculation
        nn_result_temp <- FNN::get.knn(pc_scores, k = k)

        final_max_distance <- calculate_adaptive_threshold(
            nn_distances = nn_result_temp$nn.dist,
            pc_scores = pc_scores,
            method = adaptive_method,
            percentile = percentile,
            density_percentile = density_percentile
        )

        message(paste0("Using adaptive ", adaptive_method, " threshold: ", round(final_max_distance, 4)))
    }

    # Step 5: Calculate neighborhood sharing
    sharing_results <- calculate_neighborhood_sharing(
        pc_scores = pc_scores,
        labels = labels,
        gene_to_test = gene_to_test,
        k = k,
        max_distance = final_max_distance
    )

    # Step 6: Aggregate results
    final_results <- aggregate_sharing_results(sharing_results)

    return(final_results)
}
