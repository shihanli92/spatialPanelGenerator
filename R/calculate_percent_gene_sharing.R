#' Calculate percent expression per gene across cell types
#'
#' @param mat Numeric matrix with cells as rows and genes as columns
#' @param labels Character/factor vector of cell labels/types
#' @param selected_genes Character vector of gene names to analyze
#' @param scaled Logical, whether the data is z-scaled (default: FALSE)
#' @param epsilon Numeric, small value added to minimum for scaled data threshold (default: 0.001)
#' @return Data frame with labels, gene names, cell counts, and expression frequencies
#' @export
calculate_percent_expression <- function(mat, labels, selected_genes,
                                         scaled = FALSE, epsilon = 0.001) {

    # Input validation
    if (!is.matrix(mat) && !is.data.frame(mat)) {
        stop("Error: 'mat' must be a matrix or data frame")
    }

    if (is.null(rownames(mat)) || is.null(colnames(mat))) {
        stop("Error: 'mat' must have row and column names")
    }

    if (length(labels) != nrow(mat)) {
        stop(paste0("Error: Length of 'labels' (", length(labels),
                    ") must match number of rows in 'mat' (", nrow(mat), ")"))
    }

    if (is.null(selected_genes) || length(selected_genes) == 0) {
        stop("Error: 'selected_genes' must be provided and cannot be empty")
    }

    # Check that selected genes exist in matrix
    missing_genes <- selected_genes[!selected_genes %in% colnames(mat)]
    if (length(missing_genes) > 0) {
        stop(paste0("Error: The following genes are not found in 'mat' columns: ",
                    paste(missing_genes, collapse = ", ")))
    }

    # Subset matrix to selected genes
    mat <- mat[, selected_genes, drop = FALSE]

    # Apply appropriate threshold based on data type
    if (scaled) {
        # For z-scaled data: use per-gene minimum + epsilon approach
        gene_thresholds <- apply(mat, 2, min) + epsilon
        mat <- sweep(mat, 2, gene_thresholds, ">")
    } else {
        # For count data: standard > 0 threshold
        mat <- (mat > 0)
    }

    # Convert to data frame and add labels
    mat <- as.data.frame(mat)
    mat$labels <- labels

    # Pivot to long format
    mat <- mat %>%
        tidyr::pivot_longer(cols = -labels, names_to = "name", values_to = "value")

    # Convert to factors to preserve all levels
    mat$name <- factor(mat$name)
    mat$value <- factor(mat$value, levels = c(FALSE, TRUE))
    mat$labels <- factor(mat$labels)

    # Calculate frequencies
    result <- mat %>%
        dplyr::group_by(labels, name, value, .drop = FALSE) %>%
        dplyr::summarise(n_cells = dplyr::n(), .groups = "drop") %>%
        dplyr::group_by(labels, name, .drop = FALSE) %>%
        dplyr::mutate(
            total_cells = sum(n_cells),
            percent_expressing = (n_cells / total_cells) * 100
        ) %>%
        dplyr::filter(value == TRUE) %>%
        dplyr::select(labels, name, n_cells, total_cells, percent_expressing)

    # Rename columns for clarity
    colnames(result) <- c("label", "gene", "n_expressing", "n_total", "percent_expressing")

    return(result)
}
