##' Test multiple candidate genes in parallel
##'
##' @param mat Numeric matrix with genes as columns and cells as rows
##' @param starting_panel Character vector of baseline genes
##' @param candidate_genes Character vector of genes to test
##' @param labels Character/factor vector of cell labels/types
##' @param dims Integer, number of principal components (default: 12)
##' @param k Integer, number of nearest neighbors (default: 10)
##' @param scaled Logical, whether to scale data (default: FALSE)
##' @param use_weighting Character, PC weighting scheme (default: "none")
##' @param max_distance Numeric, distance threshold (default: NULL for adaptive)
##' @param adaptive_method Character, adaptive threshold method (default: "percentile")
##' @param percentile Numeric, percentile for adaptive threshold (default: 90)
##' @param density_percentile Numeric, density percentile (default: 75)
##' @param ncores Integer, number of cores for parallel processing (default: 1)
##' @param progress Logical, show progress bar (default: TRUE)
##' @return Data frame with results for all tested genes
##' @export
#test_candidate_genes <- function(mat,
#                                 starting_panel,
#                                 candidate_genes,
#                                 labels,
#                                 dims = 12,
#                                 k = 10,
#                                 scaled = FALSE,
#                                 use_weighting = "none",
#                                 max_distance = NULL,
#                                 adaptive_method = "percentile",
#                                 percentile = 90,
#                                 density_percentile = 75,
#                                 ncores = 1,
#                                 progress = TRUE) {
#
#    # Validate inputs
#    if (length(candidate_genes) == 0) {
#        stop("candidate_genes cannot be empty")
#    }
#
#    # Pre-filter matrix to only contain relevant genes
#    all_relevant_genes <- unique(c(starting_panel, candidate_genes))
#    available_genes <- all_relevant_genes[all_relevant_genes %in% colnames(mat)]
#
#    if (length(available_genes) == 0) {
#        stop("No genes from starting_panel or candidate_genes found in matrix columns")
#    }
#
#    # Create filtered matrix - much smaller for parallel processing
#    filtered_mat <- mat[, available_genes, drop = FALSE]
#
#    # Update gene lists to only include available genes
#    available_starting <- starting_panel[starting_panel %in% colnames(filtered_mat)]
#    available_candidates <- candidate_genes[candidate_genes %in% colnames(filtered_mat)]
#
#    if (length(available_starting) == 0) {
#        stop("No starting_panel genes found in matrix columns")
#    }
#
#    if (length(available_candidates) == 0) {
#        stop("No candidate_genes found in matrix columns")
#    }
#
#    # Report filtering results
#    n_missing_starting <- length(starting_panel) - length(available_starting)
#    n_missing_candidates <- length(candidate_genes) - length(available_candidates)
#
#    if (n_missing_starting > 0) {
#        warning(paste(n_missing_starting, "starting_panel genes not found in matrix"))
#    }
#
#    if (n_missing_candidates > 0) {
#        warning(paste(n_missing_candidates, "candidate_genes not found in matrix"))
#    }
#
#    message(paste("Matrix filtered from", ncol(mat), "to", ncol(filtered_mat), "genes"))
#    message(paste("Memory reduction: ~", round((1 - ncol(filtered_mat)/ncol(mat)) * 100, 1), "%"))
#
#    # Check if parallel processing is requested and available
#    use_parallel <- ncores > 1 && requireNamespace("parallel", quietly = TRUE)
#
#    if (ncores > 1 && !use_parallel) {
#        warning("parallel package not available or ncores = 1, using sequential processing")
#        ncores <- 1
#    }
#
#    # Set up progress bar if requested
#    if (progress && requireNamespace("progress", quietly = TRUE)) {
#        pb <- progress::progress_bar$new(
#            format = "Testing genes [:bar] :percent (:current/:total) ETA: :eta",
#            clear = FALSE,
#            total = length(candidate_genes),
#            width = 60
#        )
#        pb$tick(0)
#    } else {
#        pb <- NULL
#    }
#
#    # Define function to test a single gene (uses filtered matrix)
#    test_single_gene <- function(gene_to_test) {
#        tryCatch({
#            result <- calculate_percent_sharing(
#                mat = filtered_mat,  # Use filtered matrix instead of full matrix
#                starting_panel = available_starting,
#                gene_to_test = gene_to_test,
#                labels = labels,
#                dims = dims,
#                k = k,
#                scaled = scaled,
#                use_weighting = use_weighting,
#                max_distance = max_distance,
#                adaptive_method = adaptive_method,
#                percentile = percentile,
#                density_percentile = density_percentile
#            )
#
#            # Update progress bar if available (only works in sequential mode)
#            if (!is.null(pb) && ncores == 1) {
#                pb$tick()
#            }
#
#            return(result)
#
#        }, error = function(e) {
#            warning(paste("Error testing gene", gene_to_test, ":", e$message))
#            return(NULL)
#        })
#    }
#
#    # Run gene testing (parallel or sequential)
#    if (use_parallel) {
#        message(paste("Testing", length(available_candidates), "genes using", ncores, "cores"))
#
#        gene_results <- parallel::mclapply(
#            available_candidates,  # Use available candidates only
#            test_single_gene,
#            mc.cores = ncores,
#            mc.silent = FALSE
#        )
#
#    } else {
#        message(paste("Testing", length(available_candidates), "genes sequentially"))
#
#        gene_results <- lapply(available_candidates, test_single_gene)  # Use available candidates only
#    }
#
#    # Filter out failed results and combine
#    successful_results <- gene_results[!sapply(gene_results, is.null)]
#
#    if (length(successful_results) == 0) {
#        stop("No genes were successfully tested")
#    }
#
#    # Combine all results
#    combined_results <- do.call(rbind, successful_results)
#
#    # Add metadata about the test
#    combined_results$round <- 1  # Can be modified for iterative selection
#    combined_results$n_starting_genes <- length(starting_panel)
#    combined_results$test_timestamp <- Sys.time()
#
#    # Report summary
#    n_failed <- length(available_candidates) - length(successful_results)
#    if (n_failed > 0) {
#        warning(paste(n_failed, "genes failed testing"))
#    }
#
#    message(paste("Successfully tested", length(successful_results), "out of",
#                  length(available_candidates), "available candidate genes"))
#
#    return(combined_results)
#}








#' Test candidate genes with baseline comparison
#'
#' @param mat Numeric matrix with genes as columns and cells as rows
#' @param starting_panel Character vector of baseline genes
#' @param candidate_genes Character vector of genes to test
#' @param labels Character/factor vector of cell labels/types
#' @param dims Integer, number of principal components (default: 12)
#' @param k Integer, number of nearest neighbors (default: 10)
#' @param scaled Logical, whether to scale data (default: FALSE)
#' @param use_weighting Character, PC weighting scheme (default: "none")
#' @param max_distance Numeric, distance threshold (default: NULL for adaptive)
#' @param adaptive_method Character, adaptive threshold method (default: "percentile")
#' @param percentile Numeric, percentile for adaptive threshold (default: 90)
#' @param density_percentile Numeric, density percentile (default: 75)
#' @param ncores Integer, number of cores for parallel processing (default: 1)
#' @param progress Logical, show progress bar (default: TRUE)
#' @param include_baseline Logical, whether to include baseline results (default: TRUE)
#' @return List containing baseline results and candidate gene results with improvement metrics
#' @export
test_candidate_genes <- function(mat,
                                               starting_panel,
                                               candidate_genes,
                                               labels,
                                               dims = 12,
                                               k = 10,
                                               scaled = FALSE,
                                               use_weighting = "none",
                                               max_distance = NULL,
                                               adaptive_method = "percentile",
                                               percentile = 90,
                                               density_percentile = 75,
                                               ncores = 1,
                                               progress = TRUE,
                                               include_baseline = TRUE) {

    # Filter out starting genes from canddate pool
    candidate_genes <- candidate_genes[!candidate_genes %in% starting_panel]
    # Validate inputs first
    validate_inputs(mat, starting_panel, candidate_genes, labels)

    # Pre-filter matrix to only contain relevant genes
    all_relevant_genes <- unique(c(starting_panel, candidate_genes))
    available_genes <- all_relevant_genes[all_relevant_genes %in% colnames(mat)]
    filtered_mat <- mat[, available_genes, drop = FALSE]

    # Update gene lists to only include available genes
    available_starting <- starting_panel[starting_panel %in% colnames(filtered_mat)]
    available_candidates <- candidate_genes[candidate_genes %in% colnames(filtered_mat)]

    if (length(available_starting) == 0) {
        stop("No starting_panel genes found in matrix columns")
    }

    if (length(available_candidates) == 0) {
        stop("No candidate_genes found in matrix columns")
    }

    message(paste("Calculating baseline with", length(available_starting), "starting genes"))

    # Calculate baseline percentage sharing
    baseline_results <- calculate_percent_sharing(
        mat = filtered_mat,
        starting_panel = available_starting,
        gene_to_test = NULL,
        labels = labels,
        dims = dims,
        k = k,
        scaled = scaled,
        use_weighting = use_weighting,
        max_distance = max_distance,
        adaptive_method = adaptive_method,
        percentile = percentile,
        density_percentile = density_percentile
    )

    # Add metadata to baseline
    baseline_results$analysis_type <- "baseline"
    baseline_results$n_genes_used <- length(available_starting)
    baseline_results$genes_used <- paste(available_starting, collapse = ",")

    message(paste("Baseline average sharing:",
                  round(mean(baseline_results$avg, na.rm = TRUE), 2), "%"))

    # STEP 2: Test each candidate gene
    message(paste("Testing", length(available_candidates), "candidate genes"))

    # Set up progress bar
    if (progress && requireNamespace("progress", quietly = TRUE)) {
        pb <- progress::progress_bar$new(
            format = "Testing genes [:bar] :percent (:current/:total) ETA: :eta\n",
            clear = FALSE,
            total = length(available_candidates),
            width = 60
        )
        pb$tick(0)
    } else {
        pb <- NULL
    }

    # Define function to test a single gene with baseline comparison
    test_single_gene_with_baseline <- function(gene_to_test) {
        tryCatch({
            # Calculate percentage sharing with this gene added
            result <- calculate_percent_sharing(
                mat = filtered_mat,
                starting_panel = available_starting,
                gene_to_test = gene_to_test,
                labels = labels,
                dims = dims,
                k = k,
                scaled = scaled,
                use_weighting = use_weighting,
                max_distance = max_distance,
                adaptive_method = adaptive_method,
                percentile = percentile,
                density_percentile = density_percentile
            )

            # Add metadata
            result$analysis_type <- "with_candidate"
            result$n_genes_used <- length(available_starting) + 1
            result$genes_used <- paste(c(available_starting, gene_to_test), collapse = ",")

            # Calculate improvement metrics by merging with baseline
            result_with_improvement <- calculate_improvement_metrics(result, baseline_results, gene_to_test)

            # Update progress bar (only works in sequential mode)
            if (!is.null(pb) && ncores == 1) {
                pb$tick()
            }

            return(result_with_improvement)

        }, error = function(e) {
            warning(paste("Error testing gene", gene_to_test, ":", e$message))
            return(NULL)
        })
    }

    # Run gene testing (parallel or sequential)
    use_parallel <- ncores > 1 && requireNamespace("parallel", quietly = TRUE)

    if (use_parallel) {
        message(paste("Using", ncores, "cores for parallel processing"))
        gene_results <- parallel::mclapply(
            available_candidates,
            test_single_gene_with_baseline,
            mc.cores = ncores,
            mc.silent = FALSE
        )
    } else {
        gene_results <- lapply(available_candidates, test_single_gene_with_baseline)
    }

    # Filter out failed results and combine
    successful_results <- gene_results[!sapply(gene_results, is.null)]

    if (length(successful_results) == 0) {
        stop("No genes were successfully tested")
    }

    # Combine all candidate results
    combined_candidate_results <- do.call(rbind, successful_results)

    # Report summary
    n_failed <- length(available_candidates) - length(successful_results)
    if (n_failed > 0) {
        warning(paste(n_failed, "genes failed testing"))
    }

    message(paste("Successfully tested", length(successful_results), "out of",
                  length(available_candidates), "candidate genes"))

    # Create summary of improvements
    improvement_summary <- create_improvement_summary(combined_candidate_results)

    # Prepare return object
    results <- list(
        baseline = if(include_baseline) baseline_results else NULL,
        candidate_results = combined_candidate_results,
        improvement_summary = improvement_summary,
        metadata = list(
            n_starting_genes = length(available_starting),
            starting_genes = available_starting,
            n_candidates_tested = length(successful_results),
            n_candidates_failed = n_failed,
            test_timestamp = Sys.time(),
            parameters = list(
                dims = dims, k = k, scaled = scaled,
                use_weighting = use_weighting,
                adaptive_method = adaptive_method,
                percentile = percentile
            )
        )
    )

    return(results)
}

#' Calculate improvement metrics by comparing candidate results to baseline
#'
#' @param candidate_results Data frame with candidate gene results
#' @param baseline_results Data frame with baseline results
#' @param gene_name Character, name of the candidate gene
#' @return Data frame with added improvement metrics
calculate_improvement_metrics <- function(candidate_results, baseline_results, gene_name) {

    # Merge baseline and candidate results by label
    merged <- merge(
        candidate_results,
        baseline_results[, c("label", "pct", "avg")],
        by = "label",
        suffixes = c("", "_baseline")
    )

    # Calculate improvement metrics
    merged$pct_improvement <- merged$pct - merged$pct_baseline
    merged$pct_fold_change <- merged$pct / merged$pct_baseline
    merged$avg_improvement <- merged$avg - merged$avg_baseline
    merged$avg_fold_change <- merged$avg / merged$avg_baseline

    # Calculate relative improvement (improvement as % of baseline)
    merged$pct_relative_improvement <- (merged$pct_improvement / merged$pct_baseline) * 100
    merged$avg_relative_improvement <- (merged$avg_improvement / merged$avg_baseline) * 100

    return(merged)
}

#' Create summary of improvements across all candidate genes
#'
#' @param combined_results Data frame with all candidate gene results
#' @return Data frame summarizing improvements by gene
create_improvement_summary <- function(combined_results) {

    # Load required library
    if (!requireNamespace("dplyr", quietly = TRUE)) {
        stop("dplyr package is required for improvement summary")
    }

    # Calculate summary statistics by gene
    improvement_summary <- combined_results %>%
        dplyr::group_by(gene) %>%
        dplyr::summarise(
            mean_pct_improvement = mean(pct_improvement, na.rm = TRUE),
            median_pct_improvement = median(pct_improvement, na.rm = TRUE),
            max_pct_improvement = max(pct_improvement, na.rm = TRUE),
            min_pct_improvement = min(pct_improvement, na.rm = TRUE),
            mean_avg_improvement = mean(avg_improvement, na.rm = TRUE),
            median_avg_improvement = median(avg_improvement, na.rm = TRUE),
            n_labels_improved = sum(pct_improvement > 0, na.rm = TRUE),
            n_labels_total = dplyr::n(),
            pct_labels_improved = (n_labels_improved / n_labels_total) * 100,
            overall_avg_final = mean(avg, na.rm = TRUE),
            overall_avg_baseline = mean(avg_baseline, na.rm = TRUE),
            .groups = "drop"
        ) %>%
        dplyr::arrange(desc(mean_avg_improvement))

    return(improvement_summary)
}

#' Print summary of baseline and improvement results
#'
#' @param results List returned from test_candidate_genes_with_baseline()
#' @param top_n Integer, number of top genes to display (default: 10)
#' @export
print_improvement_summary <- function(results, top_n = 10) {

    cat("=== BASELINE RESULTS ===\n")
    if (!is.null(results$baseline)) {
        baseline_avg <- mean(results$baseline$avg, na.rm = TRUE)
        cat(sprintf("Overall average sharing: %.2f%%\n", baseline_avg))
        cat(sprintf("Number of starting genes: %d\n", results$metadata$n_starting_genes))
        cat(sprintf("Starting genes: %s\n\n", paste(results$metadata$starting_genes, collapse = ", ")))
    }

    cat("=== TOP CANDIDATE GENES ===\n")
    top_genes <- head(results$improvement_summary, top_n)

    for (i in 1:nrow(top_genes)) {
        gene <- top_genes$gene[i]
        improvement <- top_genes$mean_avg_improvement[i]
        final_avg <- top_genes$overall_avg_final[i]
        pct_improved <- top_genes$pct_labels_improved[i]

        cat(sprintf("%d. %s\n", i, gene))
        cat(sprintf("   Average improvement: %+.2f%%\n", improvement))
        cat(sprintf("   Final average sharing: %.2f%%\n", final_avg))
        cat(sprintf("   Labels improved: %.1f%% (%d/%d)\n\n",
                    pct_improved, top_genes$n_labels_improved[i], top_genes$n_labels_total[i]))
    }

    cat(sprintf("Total candidates tested: %d\n", results$metadata$n_candidates_tested))
    if (results$metadata$n_candidates_failed > 0) {
        cat(sprintf("Failed tests: %d\n", results$metadata$n_candidates_failed))
    }
}
