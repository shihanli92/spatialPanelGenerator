#' Test multiple candidate genes in parallel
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
#' @return Data frame with results for all tested genes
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
                                 progress = TRUE) {
    
    # Validate inputs
    if (length(candidate_genes) == 0) {
        stop("candidate_genes cannot be empty")
    }
    
    # Pre-filter matrix to only contain relevant genes
    all_relevant_genes <- unique(c(starting_panel, candidate_genes))
    available_genes <- all_relevant_genes[all_relevant_genes %in% colnames(mat)]
    
    if (length(available_genes) == 0) {
        stop("No genes from starting_panel or candidate_genes found in matrix columns")
    }
    
    # Create filtered matrix - much smaller for parallel processing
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
    
    # Report filtering results
    n_missing_starting <- length(starting_panel) - length(available_starting)
    n_missing_candidates <- length(candidate_genes) - length(available_candidates)
    
    if (n_missing_starting > 0) {
        warning(paste(n_missing_starting, "starting_panel genes not found in matrix"))
    }
    
    if (n_missing_candidates > 0) {
        warning(paste(n_missing_candidates, "candidate_genes not found in matrix"))
    }
    
    message(paste("Matrix filtered from", ncol(mat), "to", ncol(filtered_mat), "genes"))
    message(paste("Memory reduction: ~", round((1 - ncol(filtered_mat)/ncol(mat)) * 100, 1), "%"))
    
    # Check if parallel processing is requested and available
    use_parallel <- ncores > 1 && requireNamespace("parallel", quietly = TRUE)
    
    if (ncores > 1 && !use_parallel) {
        warning("parallel package not available or ncores = 1, using sequential processing")
        ncores <- 1
    }
    
    # Set up progress bar if requested
    if (progress && requireNamespace("progress", quietly = TRUE)) {
        pb <- progress::progress_bar$new(
            format = "Testing genes [:bar] :percent (:current/:total) ETA: :eta",
            clear = FALSE, 
            total = length(candidate_genes), 
            width = 60
        )
        pb$tick(0)
    } else {
        pb <- NULL
    }
    
    # Define function to test a single gene (uses filtered matrix)
    test_single_gene <- function(gene_to_test) {
        tryCatch({
            result <- calculate_percent_sharing(
                mat = filtered_mat,  # Use filtered matrix instead of full matrix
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
            
            # Update progress bar if available (only works in sequential mode)
            if (!is.null(pb) && ncores == 1) {
                pb$tick()
            }
            
            return(result)
            
        }, error = function(e) {
            warning(paste("Error testing gene", gene_to_test, ":", e$message))
            return(NULL)
        })
    }
    
    # Run gene testing (parallel or sequential)
    if (use_parallel) {
        message(paste("Testing", length(available_candidates), "genes using", ncores, "cores"))
        
        gene_results <- parallel::mclapply(
            available_candidates,  # Use available candidates only
            test_single_gene,
            mc.cores = ncores,
            mc.silent = FALSE
        )
        
    } else {
        message(paste("Testing", length(available_candidates), "genes sequentially"))
        
        gene_results <- lapply(available_candidates, test_single_gene)  # Use available candidates only
    }
    
    # Filter out failed results and combine
    successful_results <- gene_results[!sapply(gene_results, is.null)]
    
    if (length(successful_results) == 0) {
        stop("No genes were successfully tested")
    }
    
    # Combine all results
    combined_results <- do.call(rbind, successful_results)
    
    # Add metadata about the test
    combined_results$round <- 1  # Can be modified for iterative selection
    combined_results$n_starting_genes <- length(starting_panel)
    combined_results$test_timestamp <- Sys.time()
    
    # Report summary
    n_failed <- length(available_candidates) - length(successful_results)
    if (n_failed > 0) {
        warning(paste(n_failed, "genes failed testing"))
    }
    
    message(paste("Successfully tested", length(successful_results), "out of", 
                  length(available_candidates), "available candidate genes"))
    
    return(combined_results)
}