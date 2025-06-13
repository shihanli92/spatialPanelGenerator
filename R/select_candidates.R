#' Calculate gene expression statistics, rank by variance, and remove redundant genes
#'
#' @param mat Numeric matrix with genes as columns and cells as rows
#' @param labels Character/factor vector of cell labels/types
#' @param candidates Character vector of gene names to analyze
#' @param correlation_threshold Numeric, correlation threshold for redundancy removal (default: 0.85)
#' @return List containing: expression_stats, ranked_genes, and final_selection
#' @export
calculate_gene_expression_stats <- function(mat, labels, candidates, correlation_threshold = 0.85) {

    # Validate inputs
    if (length(labels) != nrow(mat)) {
        stop("Length of labels must match number of rows in mat")
    }

    # Check candidates exist in matrix
    missing_genes <- candidates[!candidates %in% colnames(mat)]
    if (length(missing_genes) > 0) {
        warning(paste("Genes not found in matrix:", paste(missing_genes, collapse = ", ")))
        candidates <- candidates[candidates %in% colnames(mat)]
    }

    if (length(candidates) == 0) {
        stop("No valid candidate genes found in matrix")
    }

    # Step 1: Calculate mean expression per gene per cell type
    expression_stats <- cbind(labels = labels, mat[, candidates, drop = FALSE]) %>%
        as.data.frame() %>%
        tidyr::pivot_longer(-labels, names_to = "name", values_to = "value") %>%
        dplyr::group_by(labels, name) %>%
        dplyr::summarise(mean = mean(as.numeric(value)), .groups = "drop")

    # Step 2: Calculate variance across cell types for each gene and rank
    gene_variance <- expression_stats %>%
        dplyr::group_by(name) %>%
        dplyr::summarise(
            variance_across_celltypes = var(mean, na.rm = TRUE),
            mean_expression = mean(mean, na.rm = TRUE),
            .groups = "drop"
        ) %>%
        dplyr::arrange(desc(variance_across_celltypes)) %>%
        dplyr::mutate(rank = row_number())

    # Step 3: Create gene x cell-type matrix for correlation analysis
    gene_celltype_matrix <- expression_stats %>%
        tidyr::pivot_wider(names_from = labels, values_from = mean) %>%
        tibble::column_to_rownames("name")

    # Step 4: Calculate pairwise correlations between genes
    cor_matrix <- cor(t(gene_celltype_matrix), use = "complete.obs")

    # Step 5: Remove redundant genes based on correlation threshold
    # Start with highest ranked genes and remove lower ranked correlated genes
    genes_to_keep <- character(0)
    genes_to_remove <- character(0)

    for (i in 1:nrow(gene_variance)) {
        current_gene <- gene_variance$name[i]

        # Skip if this gene was already marked for removal
        if (current_gene %in% genes_to_remove) {
            next
        }

        # Keep this gene
        genes_to_keep <- c(genes_to_keep, current_gene)

        # Find genes highly correlated with current gene
        correlations <- cor_matrix[current_gene, ]
        highly_correlated <- names(correlations)[correlations >= correlation_threshold & names(correlations) != current_gene]

        # Mark lower-ranked correlated genes for removal
        for (corr_gene in highly_correlated) {
            if (!corr_gene %in% genes_to_keep) {
                genes_to_remove <- c(genes_to_remove, corr_gene)
            }
        }
    }

    # Step 6: Create final selection
    final_selection <- gene_variance %>%
        dplyr::filter(name %in% genes_to_keep) %>%
        dplyr::mutate(
            final_rank = row_number(),
            removed_redundant = length(genes_to_remove),
            correlation_threshold_used = correlation_threshold
        )

    # Step 7: Create summary of removed genes
    removed_genes_summary <- gene_variance %>%
        dplyr::filter(name %in% genes_to_remove) %>%
        dplyr::select(name, rank, variance_across_celltypes, mean_expression) %>%
        dplyr::mutate(reason_removed = "High correlation with higher-ranked gene")

    # Return comprehensive results
    result <- list(
        expression_stats = expression_stats,
        ranked_genes = gene_variance,
        final_selection = final_selection,
        removed_genes = removed_genes_summary,
        correlation_matrix = cor_matrix,
        parameters = list(
            n_candidates_input = length(candidates),
            n_candidates_found = length(candidates[candidates %in% colnames(mat)]),
            n_genes_kept = length(genes_to_keep),
            n_genes_removed = length(genes_to_remove),
            correlation_threshold = correlation_threshold
        )
    )

    # Print summary
    cat("=== GENE SELECTION SUMMARY ===\n")
    cat(sprintf("Input candidates: %d\n", result$parameters$n_candidates_input))
    cat(sprintf("Found in matrix: %d\n", result$parameters$n_candidates_found))
    cat(sprintf("After variance ranking and redundancy removal: %d\n", result$parameters$n_genes_kept))
    cat(sprintf("Removed due to correlation (r >= %.2f): %d\n", correlation_threshold, result$parameters$n_genes_removed))
    cat(sprintf("\nTop 5 selected genes:\n"))
    print(head(final_selection[, c("final_rank", "name", "variance_across_celltypes", "mean_expression")], 5))

    return(result)
}
