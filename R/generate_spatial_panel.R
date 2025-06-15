#' Generate spatial gene panel through iterative candidate testing
#'
#' @param mat Numeric matrix with genes as columns and cells as rows
#' @param starting_panel Character vector of baseline genes to start with
#' @param candidate_genes Character vector of genes to consider for addition
#' @param panel_size Integer, target size for the final gene panel
#' @param ... Additional arguments passed to test_candidate_genes()
#' @return List containing final_panel, iteration_results, and selection_summary
#' @export
generate_spatial_panel <- function(mat,
                                   starting_panel,
                                   candidate_genes,
                                   panel_size,
                                   labels,
                                   ...,
                                   delete_inital_panel = F) {

    # Validate inputs
    if (panel_size <= length(starting_panel)) {
        stop(paste0("panel_size (", panel_size, ") must be greater than starting panel size (",
                    length(starting_panel), ")"))
    }

    # Initialize tracking variables
    current_panel <- starting_panel
    remaining_candidates <- candidate_genes[!candidate_genes %in% starting_panel]
    iteration_results <- list()
    selection_summary <- data.frame(
        iteration = integer(),
        gene_added = character(),
        stringsAsFactors = FALSE
    )

    iteration = 1
    # Calculate genes needed to add
    genes_to_add <- panel_size - length(starting_panel)

    message(paste0("Starting iterative panel generation:"))
    message(paste0("  Starting panel size: ", length(starting_panel)))
    message(paste0("  Target panel size: ", panel_size))


    # Iterative gene addition
    while (length(current_panel) < panel_size) {

        message(paste0("\n=== ITERATION ", iteration, " ==="))
        message(paste0("Current panel size: ", length(current_panel)))
        message(paste0("Remaining candidates: ", length(remaining_candidates)))

        # Stop if no more candidates available
        if (length(remaining_candidates) == 0) {
            warning(paste0("No more candidate genes available at iteration ", iteration))
            break
        }

        if (delete_inital_panel == T) {

            if(length(current_panel) >= 2 * length(starting_panel)){

                current_panel <- current_panel[!current_panel %in% starting_panel]
                delete_inital_panel = F

            }
        }


        # Test remaining candidates with current panel
        test_results <- test_candidate_genes(
            mat = mat,
            starting_panel = current_panel,
            candidate_genes = remaining_candidates,
            labels=labels,
            include_baseline = (iteration == 1),  # Only include baseline on first iteration
            ...
        )

                # Store iteration results
        iteration_results[[paste0("iteration_", iteration)]] <- test_results

        # Get selected genes from test results
        selected_genes <- test_results$selected_genes

        # Check if we found genes (should always find some unless no candidates)
        if (is.null(selected_genes) || length(selected_genes) == 0) {
            warning(paste0("No genes selected at iteration ", iteration, ". Stopping early."))
            break
        }

        # Add selected genes to panel
        current_panel <- c(current_panel, selected_genes)
        remaining_candidates <- remaining_candidates[!remaining_candidates %in% selected_genes]

        # Record selection
        for (gene in selected_genes) {
            selection_summary <- rbind(selection_summary, data.frame(
                iteration = iteration,
                gene_added = gene,
                stringsAsFactors = FALSE
            ))
        }

        message(paste0("Selected genes: ", paste(selected_genes, collapse = ", ")))

        iteration = iteration + 1
    }

    # Final summary
    message(paste0("\n=== PANEL GENERATION COMPLETE ==="))
    message(paste0("Final panel size: ", length(current_panel)))
    message(paste0("Genes added: ", nrow(selection_summary)))
    message(paste0("Final panel: ", paste(current_panel, collapse = ", ")))

    # Prepare return object
    result <- list(
        final_panel = current_panel,
        iteration_results = iteration_results,
        selection_summary = selection_summary
    )

    return(result)
}
