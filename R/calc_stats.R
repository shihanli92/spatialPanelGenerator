' Aggregate neighborhood sharing results by label and gene
#'
#' @param sharing_results Data frame from calculate_neighborhood_sharing()
#' @return Data frame with grouped results: label, gene, pct (mean), avg (overall mean)
#' @export
aggregate_sharing_results <- function(sharing_results) {
    
    # Load required libraries
    if (!requireNamespace("dplyr", quietly = TRUE)) {
        stop("dplyr package is required for aggregation")
    }
    
    # Group by label and gene, calculate mean percentage shared
    aggregated <- sharing_results %>%
        dplyr::group_by(label, gene) %>%
        dplyr::summarise(
            pct = mean(percent_shared, na.rm = TRUE),
            n_cells = dplyr::n(),
            median_valid_neighbors = median(valid_neighbors, na.rm = TRUE),
            .groups = "drop"
        ) %>%
        # Calculate overall average across all labels for each gene
        dplyr::group_by(gene) %>%
        dplyr::mutate(
            avg = mean(pct, na.rm = TRUE)
        ) %>%
        dplyr::ungroup()
    
    return(aggregated)
}