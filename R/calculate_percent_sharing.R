library(Seurat)
library(tidyverse)

##' PCA and NN functions
##'
##' Constructing PCA space and drawing NN graph using genes of interest
##' @return neighbourhood percentage connection matrix
##' @export
#calculate_percent_sharing = function(mat = mat, 
#                                     starting_panel = c(), 
#                                     gene_to_test = NULL, 
#                                     labels = NULL, 
#                                     dims = 12,
#                                     k = 10, 
#                                     scaled=F){
#    
#    # Concat starting panel with single gene
#    genes = c(starting_panel, gene_to_test)
#    # Adjust matrix base if necessary and calculate PCs
#    pc_mat <- RSpectra::svds(A = mat[,genes], k = dims, scale=scaled)
#    pc_mat <- pc_mat$u %*% diag(pc_mat$d)
#    
#    # Calculate Neighbours
#    nn = FNN::get.knn(pc_mat, k = k)
#    
#    nn_mat = nn$nn.index
#    n <- nrow(nn_mat)
#    k <- ncol(nn_mat)
#    
#    # Count number of shared neighbors exist
#    shared <- mapply(function(i, neighbors) {sum(labels[neighbors] == labels[i])}, 
#                     i = 1:n, 
#                     neighbors = split(nn_mat, row(nn_mat)))
#    
#    percent_shared <- (shared / k) * 100
#    summary = data.frame(label=labels,
#                         percent_shared = percent_shared, 
#                         gene=ifelse(length(gene_to_test) == 0,'', gene_to_test))
#    #return(summary)
#    return(summary %>% 
#               group_by(label, gene) %>% 
#               summarise(pct = mean(percent_shared)) %>% 
#               group_by(gene) %>% 
#               mutate(avg = mean(pct)))
#    
#}
#
#
#
#run_gene_selection <- function(mat,
#                               candidate_genes,
#                               starting_panel=NULL,
#                               labels=NULL,
#                               dims=12, 
#                               k=10, 
#                               scaled=F, rounds = 5, ncores=8, keep=5,
#                               remove_starting_panel=T){
#    
#    pb <- progress::progress_bar$new(
#        format = "Round :what [:bar] :percent",
#        clear = FALSE, total = rounds, width = 60)
#    
#    pb$tick(0,tokens = list(what = "0"))
#    # calculate percentages without 
#    # dataframe with all each gene test over each round
#    all_data = list()
#    # dataframe containing new percentage with selected gene
#    selected_df = list()
#    init_dim=dims # remmeber user dim input
#    dims = ifelse(dims > 0.25 * length(starting_panel), 
#                  ceiling( 0.25 * length(starting_panel)), 
#                  init_dim)
#
#    init_gene = calculate_percent_sharing(mat = mat, starting_panel = starting_panel, 
#                                          gene_to_test = NULL, labels = labels, 
#                                          dims = dims, scaled = scaled) %>% 
#        pivot_wider(id_cols = c(gene,avg), 
#                    names_from = 'label', 
#                    values_from = 'pct') %>% mutate(round=0)
#
#    all_data[[1]] = init_gene
#    selected_df[[1]] = init_gene
#    true_starting_genes <- starting_panel
#    if(remove_starting_panel == F){
#        
#        true_starting_genes <- c()
#    }
#        for(i in 1:rounds){
#        
#        dims = ifelse(dims > 0.25 * length(starting_panel), 
#                      ceiling( 0.25 * length(starting_panel)), 
#                      init_dim)
#
#        start_time = Sys.time()
#        genes_round = candidate_genes %>% parallel::mclapply(function(x){
#            calculate_percent_sharing(mat = mat, starting_panel = starting_panel, 
#                                      gene_to_test = x, labels = labels, 
#                                      dims = dims, scaled = scaled)}, mc.cores = ncores)
#        #print(genes_round)
#        df =do.call(rbind, genes_round) %>% 
#            pivot_wider(id_cols = c(gene,avg), 
#                        names_from = 'label', values_from = 'pct') %>% mutate(round = i)
#        all_data[[i+1]] = df
#        
#        test = rbind(init_gene, df)
#        
#        z = test %>% pivot_longer(-c('gene', 'round'))
#        z = left_join(z[z$round == i, c('name', 'value', 'gene', 'round')], 
#                      z[z$round == i-1, c('name', 'value')], by = c('name'), suffix = c('', '_init'))
#        z$diff <- z$value - z$value_init
#        #print(z %>% group_by(round, name) %>% slice_max(diff, n = 1, with_ties = F))
#        selected_gene = z %>% 
#            group_by(round, name) %>% 
#            slice_max(diff, n = 1, with_ties = F) %>% 
#            group_by(gene, name) %>% slice_max(diff, n = 1, with_ties = F) %>% 
#            arrange(desc(diff)) %>% pull(gene)
#        selected_gene = selected_gene[1:keep]
#
#        starting_panel = c(starting_panel, selected_gene)
#        candidate_genes = candidate_genes[!candidate_genes %in% selected_gene]
#        
#        # remove starting panel cells if inputted genes are not user defined. 
#        if(length(starting_panel) > (2 * length(true_starting_genes))){
#            if(length(true_starting_genes) > 0){
#                print('deleting initial panel')
#                }
#            starting_panel <- starting_panel[!starting_panel %in% true_starting_genes]
#            true_starting_genes <- c()
#        }
#        
#        init_gene = calculate_percent_sharing(mat = mat, starting_panel = starting_panel, 
#                                              gene_to_test = NULL, labels = labels, 
#                                              dims = dims, scaled = scaled) %>% 
#            pivot_wider(id_cols = c(gene,avg), 
#                        names_from = 'label', 
#                        values_from = 'pct') %>% mutate(round=i, gene='')
#        selected_df[[i+1]] = init_gene
#        pb$tick(tokens = list(what = i))
#        Sys.sleep(1 / rounds)
#    }
#    
#    
#    
#
#    
#    list('allGenes'=do.call(rbind,all_data),
#         'selectedGenes' = do.call(rbind,selected_df),
#         'panel' = starting_panel)
#    
#}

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
