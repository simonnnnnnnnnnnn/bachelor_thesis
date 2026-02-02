

library(fgsea)
library(clusterProfiler)
library(dplyr)
library(tibble)
library(msigdbr)
library(tidyr)
library(ggplot2)
library(ComplexHeatmap)
library(circlize)
library(limma)
library(ggrepel)
library(RColorBrewer)
library(viridis)

# helper
"%R%" <- function(x, n) paste(rep(x, n), collapse = "")


# this function splits the dataset from the executing / second script into a list of df
# each of these dfs corresponds to one unique tissue-perturbation combination
# or i make it even easier: assign more detailed IDs to each data subset in the creationof the combined dataset --> the just use these
split_in_conditions <- function(df){
    # do something
    condition_list <- list()
    temp <- unique(df$dataset_id)
    for (i in 1:length(temp)){
        temp_df <- df[df$dataset_id == temp[i], ] # subset df to get only the rows of one dataset (marked by the dataset_id)
        condition_list[[i]] <- temp_df
        #condition_list <- append(condition_list, temp_df)
    }
    # get the names for the dataframes
    names(condition_list) <- temp

    return(condition_list) # now i return a list of dataframes pver which the master function can iterate --> can call fgsea and so on on specific conditions
}


# clusterProfiler
make_clusterProfiler_kegg <- function(my_df) {
    # gene_list <- setNames(as.numeric(gene_list), names(gene_list))
    # gene_list <- gene_list[!is.na(gene_list) & !is.na(names(gene_list))]

    gene_list <- my_df$log2FoldChange
    names(gene_list) <- my_df$gene_id

    # eliminate duplicates --> GSEA is not fond of those
    if (any(duplicated(names(gene_list)))) {
        gene_df <- data.frame(
            gene = names(gene_list),
            value = gene_list,
            stringsAsFactors = FALSE
        ) %>%
            group_by(gene) %>%
            slice_max(order_by = abs(value), n = 1, with_ties = FALSE) %>%
            ungroup()
        
        gene_list <- gene_df$value
        names(gene_list) <- gene_df$gene
    }
    gene_list <- sort(gene_list, decreasing = TRUE)
    
    msigdb <- msigdbr::msigdbr(species = "Homo sapiens", category = "C2", subcollection = "CP:KEGG_MEDICUS")
    msigdb_t2g <- msigdb %>% dplyr::select(gs_name, gene_symbol) %>% as.data.frame()


    # Check gene mapping before running GSEA
    genes_in_pathways <- sum(names(gene_list) %in% msigdb_t2g$gene_symbol)
    cat("clusterProfiler: ", genes_in_pathways, " / ", length(gene_list), 
        " genes map to KEGG pathways\n", sep = "")
    
    if (genes_in_pathways == 0) {
        cat("WARNING: No genes mapped to KEGG pathways. Returning NULL.\n")
        cat("First 10 gene IDs in your data: ", paste(head(names(gene_list), 10), collapse = ", "), "\n")
        cat("First 10 gene symbols in KEGG: ", paste(head(unique(msigdb_t2g$gene_symbol), 10), collapse = ", "), "\n")
        return(NULL)
    }

    
    gsea_result <- clusterProfiler::GSEA(
        geneList = gene_list,
        TERM2GENE = msigdb_t2g,
        pvalueCutoff = 1,
        minGSSize = 15,
        maxGSSize = 500,
        pAdjustMethod = "BH",
        verbose = FALSE
    )

    # GSEA can still return NULL even with mapped genes if no pathways are significant
    # or if pathway sizes don't meet criteria
    if (is.null(gsea_result)) {
        cat("clusterProfiler GSEA returned NULL (no pathways meet criteria)\n")
        return(NULL)
    }
    
    return(gsea_result)
}

# fgsea
make_fgsea_kegg <- function(my_df) {
    # gene_list <- setNames(as.numeric(gene_list), names(gene_list))
    # gene_list <- gene_list[!is.na(gene_list) & !is.na(names(gene_list))]

    gene_list <- my_df$log2FoldChange
    names(gene_list) <- my_df$gene_id

    # eliminate duplicates --> GSEA is not fond of those
    if (any(duplicated(names(gene_list)))) {
        gene_df <- data.frame(
            gene = names(gene_list),
            value = gene_list,
            stringsAsFactors = FALSE
        ) %>%
            group_by(gene) %>%
            slice_max(order_by = abs(value), n = 1, with_ties = FALSE) %>%
            ungroup()
        
        gene_list <- gene_df$value
        names(gene_list) <- gene_df$gene
    }
    gene_list <- sort(gene_list, decreasing = TRUE)
    
    msigdb <- msigdbr::msigdbr(species = "Homo sapiens", category = "C2", subcollection = "CP:KEGG_MEDICUS")
    kegg_list <- split(msigdb$gene_symbol, msigdb$gs_name)
    kegg_list <- lapply(kegg_list, as.character)
    

    # Check gene mapping
    all_pathway_genes <- unique(unlist(kegg_list))
    genes_in_pathways <- sum(names(gene_list) %in% all_pathway_genes)
    cat("fgsea: ", genes_in_pathways, " / ", length(gene_list), 
        " genes map to KEGG pathways\n", sep = "")
    
    if (genes_in_pathways == 0) {
        cat("WARNING: No genes mapped to KEGG pathways. Returning empty dataframe.\n")
        return(data.frame(
            pathway = character(0),
            pval = numeric(0),
            padj = numeric(0),
            NES = numeric(0),
            ES = numeric(0),
            size = integer(0),
            stringsAsFactors = FALSE
        ))
    }

    fgsea_result <- fgseaMultilevel(
        pathways = kegg_list,
        stats = gene_list,
        minSize = 15,
        maxSize = 500,
        nPermSimple = 10000
    )
    
    return(fgsea_result)
}

# # limma/cameraPR
make_limma_kegg <- function(my_df, kegg_list = NULL){
    # gene_list <- setNames(as.numeric(gene_list), names(gene_list))
    # gene_list <- gene_list[!is.na(gene_list) & !is.na(names(gene_list))]

    gene_list <- my_df$log2FoldChange
    names(gene_list) <- my_df$gene_id

    # eliminate duplicates --> GSEA is not fond of those
    if (any(duplicated(names(gene_list)))) {
        gene_df <- data.frame(
            gene = names(gene_list),
            value = gene_list,
            stringsAsFactors = FALSE
        ) %>%
            group_by(gene) %>%
            slice_max(order_by = abs(value), n = 1, with_ties = FALSE) %>%
            ungroup()
        
        gene_list <- gene_df$value
        names(gene_list) <- gene_df$gene
    }
    gene_list <- sort(gene_list, decreasing = TRUE)
    
    msigdb <- msigdbr::msigdbr(species = "Homo sapiens", category = "C2", subcollection = "CP:KEGG_MEDICUS")
    kegg_list <- split(msigdb$gene_symbol, msigdb$gs_name)
    kegg_list <- lapply(kegg_list, as.character)
    
    idx <- limma::ids2indices(kegg_list, names(gene_list))


    # Check how many genes mapped
    mapped_genes <- sum(sapply(idx, length) > 0)
    total_pathways <- length(idx)
    cat("limma: ", mapped_genes, " / ", total_pathways, 
        " pathways have at least one mapped gene\n", sep = "")
    
    # Check if any pathways have genes
    if (all(sapply(idx, length) == 0)) {
        cat("WARNING: No genes mapped to any KEGG pathways. Returning empty dataframe.\n")
        return(data.frame(
            PValue = numeric(0),
            FDR = numeric(0),
            Direction = character(0),
            NGenes = integer(0),
            enrichmentScore = numeric(0),
            stringsAsFactors = FALSE
        ))
    }


    res <- limma::cameraPR(statistic = gene_list, index = idx, use.ranks = TRUE, inter.gene.cor = 0.05)
    
    # Create enrichment scores
    enrichment_scores <- sapply(rownames(res), function(pathway){
        genes_in_set <- idx[[pathway]]
        if(length(genes_in_set) > 0){
            mean(gene_list[genes_in_set])
        } else{
            NA
        }
    })
    
    res$enrichmentScore <- enrichment_scores
    return(res)
}




# Standardization functions
standardize_clusterProfiler <- function(cp_res){

    # Handle NULL input
    if (is.null(cp_res)) {
        cat("standardize_clusterProfiler: Received NULL input, returning empty dataframe\n")
        return(data.frame(
            term_id = character(0),
            p_value = numeric(0),
            p_adjusted = numeric(0),
            NES = numeric(0),
            enrichment_score = numeric(0),
            gene_count = integer(0),
            stringsAsFactors = FALSE
        ))
    }

    df <- as.data.frame(cp_res@result)
    
    standardized <- data.frame(
        term_id = df$ID,
        p_value = df$pvalue,
        p_adjusted = df$p.adjust,
        NES = df$NES,
        enrichment_score = df$enrichmentScore,
        gene_count = df$setSize,
        stringsAsFactors = FALSE
    )
    
    return(standardized)
}

standardize_fgsea <- function(fgsea_res){

    # Handle empty dataframe (when no genes mapped)
    if (is.null(fgsea_res) || nrow(fgsea_res) == 0) {
        cat("standardize_fgsea: Received NULL or empty input, returning empty dataframe\n")
        return(data.frame(
            term_id = character(0),
            p_value = numeric(0),
            p_adjusted = numeric(0),
            NES = numeric(0),
            enrichment_score = numeric(0),
            gene_count = integer(0),
            stringsAsFactors = FALSE
        ))
    }

    standardized <- data.frame(
        term_id = fgsea_res$pathway,
        p_value = fgsea_res$pval,
        p_adjusted = fgsea_res$padj,
        NES = fgsea_res$NES,
        enrichment_score = fgsea_res$ES,
        gene_count = fgsea_res$size,
        stringsAsFactors = FALSE
    )
    
    return(standardized)
}

standardize_limma <- function(limma_res){

    # Handle empty dataframe (when no genes mapped)
    if (is.null(limma_res) || nrow(limma_res) == 0) {
        cat("standardize_limma: Received NULL or empty input, returning empty dataframe\n")
        return(data.frame(
            term_id = character(0),
            p_value = numeric(0),
            p_adjusted = numeric(0),
            NES = numeric(0),
            enrichment_score = numeric(0),
            gene_count = integer(0),
            stringsAsFactors = FALSE
        ))
    }

    limma_res <- as.data.frame(limma_res)
    limma_res$term_id <- rownames(limma_res)
    
    standardized <- data.frame(
        term_id = limma_res$term_id,
        p_value = limma_res$PValue,
        p_adjusted = limma_res$FDR,
        NES = ifelse(limma_res$Direction == "Up", 
                    abs(limma_res$enrichmentScore), 
                    -abs(limma_res$enrichmentScore)),
        enrichment_score = limma_res$enrichmentScore,
        gene_count = limma_res$NGenes,
        stringsAsFactors = FALSE
    )
    
    return(standardized)
}


# over representation analysis with fishers exact test
run_ora <- function(df, logfc_threshold = 1) {
    
    cat("\n", "=" %R% 70, "\n")
    cat("ORA ON SINGLE CONDITION\n")
    cat("=" %R% 70, "\n\n")
    
    # Get dysregulated genes from this condition
    dysreg_genes <- df %>%
        filter(abs(log2FoldChange) >= logfc_threshold) %>%
        pull(gene_id) %>%
        unique()
    
    cat("Dysregulated genes:", length(dysreg_genes), "\n")
    
    universe <- unique(df$gene_id)
    
    msigdb <- msigdbr(species = "Homo sapiens", category = "C2", 
                      subcollection = "CP:KEGG_MEDICUS")
    term2gene <- msigdb %>% dplyr::select(gs_name, gene_symbol)
    
    ora_result <- enricher(
        gene = dysreg_genes,
        universe = universe,
        TERM2GENE = term2gene,
        pAdjustMethod = "BH",
        pvalueCutoff = 0.1,
        qvalueCutoff = 0.2,
        minGSSize = 10,
        maxGSSize = Inf
    )
    
    # cat("Significant pathways (padj < 0.1):", sum(ora_result@result$p.adjust < 0.1), "\n\n")
    
    # return(ora_result)
    if (is.null(ora_result)) {
        cat("No gene sets passed size filters (10 to Inf genes)\n")
        cat("Returning NULL - this will be handled downstream\n\n")
        return(NULL)
    }

    cat("Significant pathways (padj < 0.1):", sum(ora_result@result$p.adjust < 0.1), "\n\n")

    return(ora_result)
}


# stadardize ORA results without NES
# standardize_ora <- function(ora_res) {
#     ora_df <- as.data.frame(ora_res@result)
    
#     standardized <- data.frame(
#         term_id = ora_df$ID,
#         p_value = ora_df$pvalue,
#         p_adjusted = ora_df$p.adjust,
#         NES = NA,  # ORA doesn't have normalized enrichment score
#         enrichment_score = ora_df$FoldEnrichment,  # Use FoldEnrichment as ES
#         gene_count = ora_df$Count,
#         stringsAsFactors = FALSE
#     )
    
#     return(standardized)
# }


# standardize ORA with NES
standardize_ora <- function(ora_res, df, logfc_threshold = 1) {

    # Handle NULL input (when no gene sets passed filters)
    if (is.null(ora_res)) {
        cat("standardize_ora: Received NULL input, returning empty dataframe\n")
        return(data.frame(
            term_id = character(0),
            p_value = numeric(0),
            p_adjusted = numeric(0),
            NES = numeric(0),
            enrichment_score = numeric(0),
            gene_count = integer(0),
            stringsAsFactors = FALSE
        ))
    }

    ora_df <- as.data.frame(ora_res@result)
    
    # For each pathway, calculate proportion of genes that are upregulated
    ora_df$direction_score <- sapply(ora_df$geneID, function(genes) {
        gene_list <- strsplit(genes, "/")[[1]]
        
        # Get logFC for these genes
        logfc_vals <- df %>%
            filter(gene_id %in% gene_list, 
                   abs(log2FoldChange) >= logfc_threshold) %>%
            pull(log2FoldChange)
        
        if(length(logfc_vals) == 0) return(0)
        
        # Calculate net direction: +1 if all up, -1 if all down, 0 if mixed
        up_count <- sum(logfc_vals > 0)
        down_count <- sum(logfc_vals < 0)
        
        (up_count - down_count) / length(logfc_vals)
    })
    
    standardized <- data.frame(
        term_id = ora_df$ID,
        p_value = ora_df$pvalue,
        p_adjusted = ora_df$p.adjust,
        NES = ora_df$FoldEnrichment * sign(ora_df$direction_score),  # Signed NES
        enrichment_score = ora_df$FoldEnrichment,
        gene_count = ora_df$Count,
        # direction = ifelse(ora_df$direction_score > 0.5, "Up",
        #                   ifelse(ora_df$direction_score < -0.5, "Down", "Mixed")),
        stringsAsFactors = FALSE
    )
    
    return(standardized)
}




conservative_consensus <- function(res_cluster, res_fgsea, res_limma, res_ora){

    # use max pval for the consenses
    all_results <- bind_rows(
        res_cluster %>% mutate(method = "clusterProfiler"),
        res_fgsea %>% mutate(method = "fgsea"),
        res_limma %>% mutate(method = "limma"),
        res_ora %>% mutate(method = "ora")
    )

    # now for each pathway keep the max pval --> after filtering there might be very few results
    conservative <- all_results %>%
        group_by(term_id) %>%
        summarise(
            p_value = max(p_value),
            p_adjusted = max(p_adjusted),
            mean_NES = mean(NES),
            mean_enrichment_score = mean(enrichment_score),
            n_methods = n()
        ) %>%
        arrange(p_adjusted)
    
    # filter
    sig_conservative <- conservative %>% filter(p_adjusted < 0.05)

    return(sig_conservative)
}



optimistic_consensus <- function(res_cluster, res_fgsea, res_limma, res_ora){

    # use min pval for the consenses
    all_results <- bind_rows(
        res_cluster %>% mutate(method = "clusterProfiler"),
        res_fgsea %>% mutate(method = "fgsea"),
        res_limma %>% mutate(method = "limma"),
        res_ora %>% mutate(method = "ora")
    )

    # now for each pathway keep the max pval --> after filtering there might be very few results
    optimistic <- all_results %>%
        group_by(term_id) %>%
        summarise(
            p_value = min(p_value),
            p_adjusted = min(p_adjusted),
            mean_NES = mean(NES),
            mean_enrichment_score = mean(enrichment_score),
            n_methods = n()
        ) %>%
        arrange(p_adjusted)
    
    # filter
    sig_optimistic <- optimistic %>% filter(p_adjusted < 0.05)

    return(sig_optimistic)
}


ensemble_consensus <- function(res_cluster, res_fgsea, res_limma, res_ora){

    # this one uses majority voting for results, since i have 4 methods this will be on the conservative side
    all_results <- bind_rows(
        res_cluster %>% mutate(method = "clusterProfiler"),
        res_fgsea %>% mutate(method = "fgsea"),
        res_limma %>% mutate(method = "limma"),
        res_ora %>% mutate(method = "ora")
    )

    ensemble <- all_results %>%
        group_by(term_id) %>%
        summarise(
            n_methods_total = n(),
            n_methods_significant = sum(p_adjusted < 0.05),
            p_value = mean(p_value),
            p_adjusted = mean(p_adjusted),
            mean_NES = mean(NES),
            mean_enrichment_score = mean(enrichment_score),
        ) %>%
        filter(n_methods_significant >= 3) %>% arrange(desc(n_methods_significant), p_adjusted)

    return(ensemble)

}



# this function executes the analyses and makes an consensus between their results for ONE condition
execute_one_condition <- function(df, consensus_method = "conservative"){

    # run the analysis steps
    res_cp <- make_clusterProfiler_kegg(df)
    res_fgsea <- make_fgsea_kegg(df)
    res_limma <- make_limma_kegg(df)
    res_ora <- run_ora(df)

    # format the results
    standard_cluster <- standardize_clusterProfiler(res_cp)
    standard_fgsea <- standardize_fgsea(res_fgsea)
    standard_limma <- standardize_limma(res_limma)
    standard_ora <- standardize_ora(res_ora, df)

    # depending on chosen consensus method, make the consensus
    if (consensus_method == "conservative"){

        consensus <- conservative_consensus(standard_cluster, standard_fgsea, standard_limma, standard_ora)

    } else if (consensus_method == "optimistic"){
        
        consensus <- optimistic_consensus(standard_cluster, standard_fgsea, standard_limma, standard_ora)
    } else if(consensus_method == "ensemble"){

        consensus <- ensemble_consensus(standard_cluster, standard_fgsea, standard_limma, standard_ora)
    } else{
        stop("this should be impossible")
    }

    return(consensus)
}


# outsource the actual calculate from the second consensus function
fishers_combined_pvalue <- function(pvals){

    # gettinf rid of 0 or 1 pvals as that tends to cause issues
    p_values <- pvals[!is.na(pvals)]
    p_values <- p_values[p_values > 0 & p_values < 1]


    # fishers combined pval method: chi-square = -2 * sum(ln(p_i))
    chi_square <- -2 * sum(log(p_values))

    # degrees of freedom (insert bald eagle screach here)
    df <- 2 * length(p_values)

    # combined pvals form chi-square distribution
    combined <- pchisq(chi_square, df = df, lower.tail = FALSE)

    return(combined)
}



# this function finds a consensus across all the different conditions
second_consensus <- function(condition_list, frequency_threshold = 0.5){

    # combine the incoming list of dfs into a single larger df
    all_pathways <- bind_rows(
        lapply(names(condition_list), function(cond_name) {
            condition_list[[cond_name]] %>% mutate(condition = cond_name)
        })
    )

    n_conditions <- length(condition_list)
    
    # Group by pathway and calculate consensus statistics
    meta_consensus <- all_pathways %>%
        group_by(term_id) %>%
        summarise(
            # Count how many conditions this pathway appears in
            n_conditions_present = n(),
            frequency = n() / n_conditions,
            
            # Apply Fisher's combined p-value method
            fisher_combined_pval = fishers_combined_pvalue(p_value),
            
            # Consensus effect size metrics
            mean_NES = mean(mean_NES, na.rm = TRUE),
            median_NES = median(mean_NES, na.rm = TRUE),
            sd_NES = sd(mean_NES, na.rm = TRUE),
            
            mean_enrichment_score = mean(mean_enrichment_score, na.rm = TRUE),
            
            # Track which conditions the pathway was significant in
            conditions = paste(condition, collapse = "; "),
            
            .groups = "drop"
        ) %>%
        # Apply BH correction to Fisher's combined p-values
        mutate(
            fisher_combined_padj = p.adjust(fisher_combined_pval, method = "BH")
        ) %>%
        # Filter by frequency threshold
        #filter(frequency >= frequency_threshold) %>%
        # Sort by combined p-value
        arrange(fisher_combined_pval)
    
    cat("\n", "=" %R% 70, "\n")
    cat("SECOND CONSENSUS ACROSS CONDITIONS\n")
    cat("=" %R% 70, "\n\n")
    cat("Total conditions analyzed:", n_conditions, "\n")
    cat("Frequency threshold:", frequency_threshold, "\n")
    cat("Total unique pathways:", n_distinct(all_pathways$term_id), "\n")
    cat("Pathways meeting frequency threshold:", nrow(meta_consensus), "\n")
    cat("Significant pathways (Fisher padj < 0.075):", sum(meta_consensus$fisher_combined_padj < 0.075, na.rm = TRUE), "\n\n")
    
    return(meta_consensus)

}


# this function executes all other function for an incoming df from the cross validation --> returns the results for a fold
master <- function(df, cons_method){

    # first split the incoming df into its condition
    conditions <- split_in_conditions(df)

    # now loop over the resulting list, get results per condition and combine them into a new list
    condition_results <- list()
    for (i in 1:length(conditions)){
        temp <- execute_one_condition(conditions[[i]], cons_method) # result for current condition condition

        # now append that results to the results list
        condition_results[[i]] <- temp
    }
    names(condition_results) <- names(conditions) # now the resulting consensi are stored in their new list


    # now find a consensus across the conditions
    final_consensus <- second_consensus(condition_results)
    
    return(list(
        condition_results = condition_results,
        final_consensus = final_consensus
    ))
}






####################################################################################################
# test section

df <- read.csv("~/work/data/improved_dataset.csv", header = TRUE, stringsAsFactors = FALSE)
df <- df[is.finite(df$log2FoldChange) & !is.na(df$gene_id) & df$gene_id != "", ]

# datalist <- split_in_conditions(df)
# first <- datalist[[1]]

# # now run the anylysis functions for one condition
# ora_res <- run_ora(first)
# print("results ora")
# print(head(ora_res))


result <- master(df, "optimistic")
print(head(result[[2]]))
