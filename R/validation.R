#' Validate inputs for PCA neighborhood analysis
#'
#' @param mat Numeric matrix with genes as columns and cells as rows
#' @param starting_panel Character vector of gene names to include in analysis
#' @param gene_to_test Character vector of gene(s) to test (can be NULL)
#' @param labels Character/factor vector of cell labels/types
#' @return Concatenated vector of unique genes
#' @export
validate_inputs <- function(mat, starting_panel, gene_to_test = NULL, labels) {
    
    # Check that mat is a matrix or data frame
    if (!is.matrix(mat) && !is.data.frame(mat)) {
        stop("Error: 'mat' must be a matrix or data frame")
    }
    
    # Check that mat is numeric
    if (!is.numeric(as.matrix(mat))) {
        stop("Error: 'mat' must contain numeric values")
    }
    
    # Check that mat has row and column names
    if (is.null(rownames(mat))) {
        stop("Error: 'mat' must have row names (cell identifiers)")
    }
    
    if (is.null(colnames(mat))) {
        stop("Error: 'mat' must have column names (gene names)")
    }
    
    # Check that labels is provided and not empty
    if (is.null(labels) || length(labels) == 0) {
        stop("Error: 'labels' must be provided and cannot be empty")
    }
    
    # Check that length of labels matches number of rows in mat
    if (length(labels) != nrow(mat)) {
        stop(paste0("Error: Length of 'labels' (", length(labels), 
                    ") must match number of rows in 'mat' (", nrow(mat), ")"))
    }
    
    # Check that starting_panel is provided and not empty
    if (is.null(starting_panel) || length(starting_panel) == 0) {
        stop("Error: 'starting_panel' must be provided and cannot be empty")
    }
    
    # Check that starting_panel genes exist in mat column names
    missing_genes <- starting_panel[!starting_panel %in% colnames(mat)]
    if (length(missing_genes) > 0) {
        stop(paste0("Error: The following genes from 'starting_panel' are not found in 'mat' columns: ",
                    paste(missing_genes, collapse = ", ")))
    }
    
    # Check gene_to_test if provided
    if (!is.null(gene_to_test) && length(gene_to_test) > 0) {
        missing_test_genes <- gene_to_test[!gene_to_test %in% colnames(mat)]
        if (length(missing_test_genes) > 0) {
            stop(paste0("Error: The following genes from 'gene_to_test' are not found in 'mat' columns: ",
                        paste(missing_test_genes, collapse = ", ")))
        }
    }
    
    # Check for duplicate genes between starting_panel and gene_to_test
    if (!is.null(gene_to_test) && length(gene_to_test) > 0) {
        duplicates <- intersect(starting_panel, gene_to_test)
        if (length(duplicates) > 0) {
            warning(paste0("Warning: The following genes appear in both 'starting_panel' and 'gene_to_test': ",
                           paste(duplicates, collapse = ", "), 
                           ". They will only be included once."))
        }
    }
    
    # Check that there are no missing values in the selected gene columns
    all_genes <- unique(c(starting_panel, gene_to_test))
    selected_mat <- mat[, all_genes, drop = FALSE]
    
    if (any(is.na(selected_mat))) {
        stop("Error: Missing values (NA) found in selected gene columns. Please handle missing data before analysis.")
    }
    
    # Check that labels don't contain missing values
    if (any(is.na(labels))) {
        stop("Error: Missing values (NA) found in 'labels'. Please provide complete cell labels.")
    }
    
    # If we get here, all validations passed
    return(c(starting_panel, gene_to_test))
}