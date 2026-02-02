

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
library(biomaRt)
library(GO.db)

# helperr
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
# make_clusterProfiler_pfam <- function(my_df) {
#     # gene_list <- setNames(as.numeric(gene_list), names(gene_list))
#     # gene_list <- gene_list[!is.na(gene_list) & !is.na(names(gene_list))]

#     gene_list <- my_df$log2FoldChange
#     names(gene_list) <- my_df$gene_id

#     # eliminate duplicates --> GSEA is not fond of those
#     if (any(duplicated(names(gene_list)))) {
#         gene_df <- data.frame(
#             gene = names(gene_list),
#             value = gene_list,
#             stringsAsFactors = FALSE
#         ) %>%
#             group_by(gene) %>%
#             slice_max(order_by = abs(value), n = 1, with_ties = FALSE) %>%
#             ungroup()
        
#         gene_list <- gene_df$value
#         names(gene_list) <- gene_df$gene
#     }
#     gene_list <- sort(gene_list, decreasing = TRUE)



#     # Get PFAM mappings from BioMart
#     organism = "hsapiens"
#     # mart <- useMart("ensembl", dataset = paste0(organism, "_gene_ensembl"))
    
#     # pfam_mapping <- getBM(
#     #     attributes = c("hgnc_symbol", "pfam"),
#     #     filters = "hgnc_symbol",
#     #     values = names(gene_list),
#     #     mart = mart
#     # )
    
#     # Get PFAM mappings from BioMart
#     mart <- biomaRt::useMart("ensembl", dataset = paste0(organism, "_gene_ensembl"))
    
#     pfam_mapping <- biomaRt::getBM(
#         attributes = c("hgnc_symbol", "pfam"),
#         filters = "hgnc_symbol",
#         values = names(gene_list),
#         mart = mart
#     )
    
#     # Remove entries without PFAM annotations
#     pfam_mapping <- pfam_mapping[pfam_mapping$pfam != "", ]
    
#     # Create TERM2GENE format for clusterProfiler
#     pfam_t2g <- pfam_mapping %>% 
#         dplyr::select(pfam, hgnc_symbol) %>% 
#         as.data.frame()

#     # Check gene mapping before running GSEA
#     genes_in_pathways <- sum(names(gene_list) %in% pfam_t2g$hgnc_symbol)
    
#     if (nrow(pfam_t2g) == 0 || genes_in_pathways == 0) {
#         cat("clusterProfiler: No genes mapped to PFAM. Returning NULL.\n")
#         cat("  Genes in data: ", length(gene_list), "\n", sep = "")
#         cat("  Genes mapped to PFAM: ", genes_in_pathways, "\n", sep = "")
#         return(NULL)
#     }
    
#     # msigdb <- msigdbr::msigdbr(species = "Homo sapiens", category = "C2", subcollection = "CP:KEGG_MEDICUS")
#     # msigdb_t2g <- msigdb %>% dplyr::select(gs_name, gene_symbol) %>% as.data.frame()


#     # # Check gene mapping before running GSEA
#     # genes_in_pathways <- sum(names(gene_list) %in% msigdb_t2g$gene_symbol)
#     # cat("clusterProfiler: ", genes_in_pathways, " / ", length(gene_list), 
#     #     " genes map to KEGG pathways\n", sep = "")
    
#     # if (genes_in_pathways == 0) {
#     #     cat("WARNING: No genes mapped to KEGG pathways. Returning NULL.\n")
#     #     cat("First 10 gene IDs in your data: ", paste(head(names(gene_list), 10), collapse = ", "), "\n")
#     #     cat("First 10 gene symbols in KEGG: ", paste(head(unique(msigdb_t2g$gene_symbol), 10), collapse = ", "), "\n")
#     #     return(NULL)
#     # }
#     # listlen <- nrow(pfam_t2g)
#     # if (listlen == 0){
#     #     cat("no genes mapped to pfam in clusterProfiler")
#     #     return(NULL)
#     # }

    
#     gsea_result <- clusterProfiler::GSEA(
#         geneList = gene_list,
#         TERM2GENE = pfam_t2g,
#         pvalueCutoff = 1,
#         minGSSize = 15,
#         maxGSSize = 500,
#         pAdjustMethod = "BH",
#         verbose = FALSE
#     )

#     # GSEA can still return NULL even with mapped genes if no pathways are significant
#     # or if pathway sizes don't meet criteria
#     if (is.null(gsea_result)) {
#         cat("clusterProfiler GSEA returned NULL (no pathways meet criteria)\n")
#         return(NULL)
#     }
    
#     return(gsea_result)
# }


make_clusterProfiler_GO <- function(my_df, go_level = 3) {
    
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
    
    # Get GO:BP terms from msigdbr
    msigdb <- msigdbr::msigdbr(species = "Homo sapiens", category = "C5", 
                               subcollection = "GO:BP")
    
    # Extract GO IDs from gs_exact_source
    msigdb$go_id <- gsub(".*?(GO:\\d+).*", "\\1", msigdb$gs_exact_source)
    
    # Remove rows where GO ID extraction failed
    msigdb <- msigdb %>% filter(grepl("^GO:\\d+$", go_id))
    
    # Get GO levels from GO.db
    go_level_map <- as.list(GO.db::GOBPANCESTOR)
    
    # Get unique GO IDs
    go_ids <- unique(msigdb$go_id)
    
    # Calculate levels for GO terms
    levels <- sapply(go_ids, function(id) {
        anc <- go_level_map[[id]]
        if (is.null(anc) || all(is.na(anc))) return(NA)
        anc <- anc[anc != "all"]
        length(anc) + 1
    })
    
    # Create a lookup table
    go_level_df <- data.frame(
        go_id = go_ids,
        level = levels,
        stringsAsFactors = FALSE
    )
    
    # Filter for target level
    target_go_ids <- go_level_df %>%
        filter(level == go_level) %>%
        pull(go_id)
    
    cat("clusterProfiler: Level", go_level, "GO terms found:", length(target_go_ids), "\n")
    
    # Filter msigdb for these GO IDs
    msigdb_filtered <- msigdb %>%
        filter(go_id %in% target_go_ids)
    
    # Create TERM2GENE format for clusterProfiler
    # clusterProfiler expects: term_id, gene_symbol
    go_t2g <- msigdb_filtered %>% 
        dplyr::select(gs_name, gene_symbol) %>% 
        as.data.frame()
    
    # Check gene mapping before running GSEA
    genes_in_pathways <- sum(names(gene_list) %in% go_t2g$gene_symbol)
    cat("clusterProfiler: ", genes_in_pathways, " / ", length(gene_list), 
        " genes map to GO:BP level ", go_level, " pathways\n", sep = "")
    
    if (nrow(go_t2g) == 0 || genes_in_pathways == 0) {
        cat("WARNING: No genes mapped to GO:BP level", go_level, "pathways. Returning NULL.\n")
        cat("  First 10 gene IDs in your data: ", paste(head(names(gene_list), 10), collapse = ", "), "\n")
        if (nrow(go_t2g) > 0) {
            cat("  First 10 gene symbols in GO:BP: ", paste(head(unique(go_t2g$gene_symbol), 10), collapse = ", "), "\n")
        }
        return(NULL)
    }
    
    gsea_result <- clusterProfiler::GSEA(
        geneList = gene_list,
        TERM2GENE = go_t2g,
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

# # fgsea
# make_fgsea_GO <- function(my_df, go_level = 3) {
    
#     gene_list <- my_df$log2FoldChange
#     names(gene_list) <- my_df$gene_id

#     # eliminate duplicates --> GSEA is not fond of those
#     if (any(duplicated(names(gene_list)))) {
#         gene_df <- data.frame(
#             gene = names(gene_list),
#             value = gene_list,
#             stringsAsFactors = FALSE
#         ) %>%
#             group_by(gene) %>%
#             slice_max(order_by = abs(value), n = 1, with_ties = FALSE) %>%
#             ungroup()
        
#         gene_list <- gene_df$value
#         names(gene_list) <- gene_df$gene
#     }
#     gene_list <- sort(gene_list, decreasing = TRUE)
    
#     # Get GO:BP terms
#     msigdb <- msigdbr::msigdbr(species = "Homo sapiens", category = "C5", 
#                                subcollection = "GO:BP")
    
#     # Filter for level 3 GO terms
#     go_level_map <- as.list(GO.db::GOBPANCESTOR)
#     print("go db list")
#     print(length(go_level_map))
#     go_ids <- unique(msigdb$gs_id)
    
#     levels <- sapply(go_ids, function(id) {
#         anc <- go_level_map[[id]]
#         if (is.null(anc) || all(is.na(anc))) return(NA)
#         anc <- anc[anc != "all"]
#         length(anc) + 1
#     })
    
#     target_ids <- go_ids[which(levels == go_level)]
    
#     msigdb_filtered <- msigdb %>%
#         filter(gs_id %in% target_ids)
    
#     # Create GO list (replaces kegg_list)
#     go_list <- split(msigdb_filtered$gene_symbol, msigdb_filtered$gs_name)
#     go_list <- lapply(go_list, as.character)
    
#     cat("GO:BP level", go_level, "terms found:", length(go_list), "\n")
    
#     # Check gene mapping
#     all_go_genes <- unique(unlist(go_list))
#     genes_in_pathways <- sum(names(gene_list) %in% all_go_genes)
#     cat("fgsea: ", genes_in_pathways, " / ", length(gene_list), 
#         " genes map to GO:BP pathways\n", sep = "")
    
#     if (genes_in_pathways == 0) {
#         cat("WARNING: No genes mapped to GO:BP pathways. Returning empty dataframe.\n")
#         return(data.frame(
#             pathway = character(0),
#             pval = numeric(0),
#             padj = numeric(0),
#             NES = numeric(0),
#             ES = numeric(0),
#             size = integer(0),
#             stringsAsFactors = FALSE
#         ))
#     }

#     fgsea_result <- fgseaMultilevel(
#         pathways = go_list,  # Using go_list instead of kegg_list
#         stats = gene_list,
#         minSize = 15,
#         maxSize = 500,
#         nPermSimple = 10000
#     )
    
#     return(fgsea_result)
# }


# diagnostic
# make_fgsea_GO <- function(my_df, go_level = 3) {
    
#     gene_list <- my_df$log2FoldChange
#     names(gene_list) <- my_df$gene_id

#     # eliminate duplicates
#     if (any(duplicated(names(gene_list)))) {
#         gene_df <- data.frame(
#             gene = names(gene_list),
#             value = gene_list,
#             stringsAsFactors = FALSE
#         ) %>%
#             group_by(gene) %>%
#             slice_max(order_by = abs(value), n = 1, with_ties = FALSE) %>%
#             ungroup()
        
#         gene_list <- gene_df$value
#         names(gene_list) <- gene_df$gene
#     }
#     gene_list <- sort(gene_list, decreasing = TRUE)
    
#     # Get GO:BP terms from msigdbr
#     msigdb <- msigdbr::msigdbr(species = "Homo sapiens", category = "C5", 
#                                subcollection = "GO:BP")
    
#     # Extract clean GO IDs (remove any prefixes)
#     # msigdbr might use format like "GO:0008150" or "M12345"
#     cat("Sample msigdbr gs_id values:\n")
#     print(head(unique(msigdb$gs_id), 5))
    
#     # Clean GO IDs - extract just the GO:XXXXXXX part
#     msigdb$clean_go_id <- gsub(".*?(GO:\\d+).*", "\\1", msigdb$gs_id)
    
#     # Get GO levels from GO.db
#     go_level_map <- as.list(GO.db::GOBPANCESTOR)
    
#     # Get unique GO IDs that we're working with
#     go_ids <- unique(msigdb$clean_go_id)
#     cat("\nSample cleaned GO IDs:\n")
#     print(head(go_ids, 5))
    
#     # Check overlap
#     go_db_ids <- names(go_level_map)
#     cat("\nGO IDs in msigdbr:", length(go_ids), "\n")
#     cat("GO IDs in GO.db:", length(go_db_ids), "\n")
#     cat("Overlap:", sum(go_ids %in% go_db_ids), "\n")
    
#     # Calculate levels
#     levels <- sapply(go_ids, function(id) {
#         anc <- go_level_map[[id]]
#         if (is.null(anc) || all(is.na(anc))) return(NA)
#         anc <- anc[anc != "all"]
#         length(anc) + 1
#     })
    
#     # Filter for target level
#     target_ids <- go_ids[which(levels == go_level & !is.na(levels))]
    
#     cat("Level", go_level, "GO terms found:", length(target_ids), "\n")
    
#     # Filter msigdb for these GO IDs
#     msigdb_filtered <- msigdb %>%
#         filter(clean_go_id %in% target_ids)
    
#     # Create GO list
#     go_list <- split(msigdb_filtered$gene_symbol, msigdb_filtered$gs_name)
#     go_list <- lapply(go_list, as.character)
    
#     cat("GO:BP level", go_level, "gene sets:", length(go_list), "\n")
    
#     # Check gene mapping
#     all_go_genes <- unique(unlist(go_list))
#     genes_in_pathways <- sum(names(gene_list) %in% all_go_genes)
#     cat("fgsea: ", genes_in_pathways, " / ", length(gene_list), 
#         " genes map to GO:BP pathways\n", sep = "")
    
#     if (genes_in_pathways == 0 || length(go_list) == 0) {
#         cat("WARNING: No genes mapped to GO:BP pathways. Returning empty dataframe.\n")
#         return(data.frame(
#             pathway = character(0),
#             pval = numeric(0),
#             padj = numeric(0),
#             NES = numeric(0),
#             ES = numeric(0),
#             size = integer(0),
#             stringsAsFactors = FALSE
#         ))
#     }

#     fgsea_result <- fgseaMultilevel(
#         pathways = go_list,
#         stats = gene_list,
#         minSize = 15,
#         maxSize = 500,
#         nPermSimple = 10000
#     )
    
#     return(fgsea_result)
# }


# second diagnostic
make_fgsea_GO <- function(my_df, go_level = 3) {
    
    gene_list <- my_df$log2FoldChange
    names(gene_list) <- my_df$gene_id

    # eliminate duplicates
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
    
    # Get GO:BP terms from msigdbr
    msigdb <- msigdbr::msigdbr(species = "Homo sapiens", category = "C5", 
                               subcollection = "GO:BP")
    
    # The GO ID should be in gs_exact_source column
    # Extract GO IDs from gs_exact_source (format is usually like "GO:0008150")
    msigdb$go_id <- gsub(".*?(GO:\\d+).*", "\\1", msigdb$gs_exact_source)
    
    # Remove rows where GO ID extraction failed
    msigdb <- msigdb %>% filter(grepl("^GO:\\d+$", go_id))
    
    cat("Sample extracted GO IDs:\n")
    print(head(unique(msigdb$go_id), 5))
    
    # Get GO levels from GO.db
    go_level_map <- as.list(GO.db::GOBPANCESTOR)
    
    # Get unique GO IDs
    go_ids <- unique(msigdb$go_id)
    
    cat("\nGO IDs in msigdbr:", length(go_ids), "\n")
    cat("GO IDs in GO.db:", length(go_level_map), "\n")
    cat("Overlap:", sum(go_ids %in% names(go_level_map)), "\n")
    
    # Calculate levels for GO terms
    levels <- sapply(go_ids, function(id) {
        anc <- go_level_map[[id]]
        if (is.null(anc) || all(is.na(anc))) return(NA)
        anc <- anc[anc != "all"]
        length(anc) + 1
    })
    
    # Create a lookup table
    go_level_df <- data.frame(
        go_id = go_ids,
        level = levels,
        stringsAsFactors = FALSE
    )
    
    cat("\nLevel distribution:\n")
    print(table(go_level_df$level, useNA = "always"))
    
    # Filter for target level
    target_go_ids <- go_level_df %>%
        filter(level == go_level) %>%
        pull(go_id)
    
    cat("\nLevel", go_level, "GO terms found:", length(target_go_ids), "\n")
    
    # Filter msigdb for these GO IDs
    msigdb_filtered <- msigdb %>%
        filter(go_id %in% target_go_ids)
    
    # Create GO list using the original gene set names
    go_list <- split(msigdb_filtered$gene_symbol, msigdb_filtered$gs_name)
    go_list <- lapply(go_list, as.character)
    
    cat("GO:BP level", go_level, "gene sets:", length(go_list), "\n")
    
    # Check gene mapping
    if (length(go_list) == 0) {
        cat("WARNING: No GO:BP level", go_level, "terms found. Returning empty dataframe.\n")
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
    
    all_go_genes <- unique(unlist(go_list))
    genes_in_pathways <- sum(names(gene_list) %in% all_go_genes)
    cat("fgsea: ", genes_in_pathways, " / ", length(gene_list), 
        " genes map to GO:BP pathways\n", sep = "")
    
    if (genes_in_pathways == 0) {
        cat("WARNING: No genes mapped to GO:BP pathways. Returning empty dataframe.\n")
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
        pathways = go_list,
        stats = gene_list,
        minSize = 15,
        maxSize = 500,
        nPermSimple = 10000
    )
    
    return(fgsea_result)
}

# limma/cameraPR
# make_limma_pfam <- function(my_df, kegg_list = NULL){
#     # gene_list <- setNames(as.numeric(gene_list), names(gene_list))
#     # gene_list <- gene_list[!is.na(gene_list) & !is.na(names(gene_list))]

#     gene_list <- my_df$log2FoldChange
#     names(gene_list) <- my_df$gene_id

#     # eliminate duplicates --> GSEA is not fond of those
#     if (any(duplicated(names(gene_list)))) {
#         gene_df <- data.frame(
#             gene = names(gene_list),
#             value = gene_list,
#             stringsAsFactors = FALSE
#         ) %>%
#             group_by(gene) %>%
#             slice_max(order_by = abs(value), n = 1, with_ties = FALSE) %>%
#             ungroup()
        
#         gene_list <- gene_df$value
#         names(gene_list) <- gene_df$gene
#     }
#     gene_list <- sort(gene_list, decreasing = TRUE)



#     # Get PFAM mappings from BioMart
#     organism <- "hsapiens"
#     mart <- biomaRt::useMart("ensembl", dataset = paste0(organism, "_gene_ensembl"))
    
#     pfam_mapping <- biomaRt::getBM(
#         attributes = c("hgnc_symbol", "pfam"),
#         filters = "hgnc_symbol",
#         values = names(gene_list),
#         mart = mart
#     )
    
#     # Remove entries without PFAM annotations
#     pfam_mapping <- pfam_mapping[pfam_mapping$pfam != "", ]
    
#     # Create PFAM list
#     pfam_list <- split(pfam_mapping$hgnc_symbol, pfam_mapping$pfam)
#     pfam_list <- lapply(pfam_list, unique)

#     # Check gene mapping
#     all_pathway_genes <- unique(unlist(pfam_list))
#     genes_in_pathways <- sum(names(gene_list) %in% all_pathway_genes)
    
#     if (length(pfam_list) == 0 || genes_in_pathways == 0) {
#         cat("limma: No genes mapped to PFAM. Returning NULL.\n")
#         cat("  Genes in data: ", length(gene_list), "\n", sep = "")
#         cat("  Genes mapped to PFAM: ", genes_in_pathways, "\n", sep = "")
#         return(NULL)
#     }
    
#     idx <- limma::ids2indices(pfam_list, names(gene_list))
#     res <- limma::cameraPR(statistic = gene_list, index = idx, use.ranks = TRUE, inter.gene.cor = 0.05)


    
#     # msigdb <- msigdbr::msigdbr(species = "Homo sapiens", category = "C2", subcollection = "CP:KEGG_MEDICUS")
#     # kegg_list <- split(msigdb$gene_symbol, msigdb$gs_name)
#     # kegg_list <- lapply(kegg_list, as.character)
    
#     # idx <- limma::ids2indices(kegg_list, names(gene_list))


#     # # Check how many genes mapped
#     # mapped_genes <- sum(sapply(idx, length) > 0)
#     # total_pathways <- length(idx)
#     # cat("limma: ", mapped_genes, " / ", total_pathways, 
#     #     " pathways have at least one mapped gene\n", sep = "")
    
#     # # Check if any pathways have genes
#     # if (all(sapply(idx, length) == 0)) {
#     #     cat("WARNING: No genes mapped to any KEGG pathways. Returning empty dataframe.\n")
#     #     return(data.frame(
#     #         PValue = numeric(0),
#     #         FDR = numeric(0),
#     #         Direction = character(0),
#     #         NGenes = integer(0),
#     #         enrichmentScore = numeric(0),
#     #         stringsAsFactors = FALSE
#     #     ))
#     # }


#     # res <- limma::cameraPR(statistic = gene_list, index = idx, use.ranks = TRUE, inter.gene.cor = 0.05)
    
#     # Create enrichment scores
#     enrichment_scores <- sapply(rownames(res), function(pathway){
#         genes_in_set <- idx[[pathway]]
#         if(length(genes_in_set) > 0){
#             mean(gene_list[genes_in_set])
#         } else{
#             NA
#         }
#     })
    
#     res$enrichmentScore <- enrichment_scores
#     return(res)
# }


make_limma_GO <- function(my_df, go_level = 3){
    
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
    
    # Get GO:BP terms from msigdbr
    msigdb <- msigdbr::msigdbr(species = "Homo sapiens", category = "C5", 
                               subcollection = "GO:BP")
    
    # Extract GO IDs from gs_exact_source
    msigdb$go_id <- gsub(".*?(GO:\\d+).*", "\\1", msigdb$gs_exact_source)
    
    # Remove rows where GO ID extraction failed
    msigdb <- msigdb %>% filter(grepl("^GO:\\d+$", go_id))
    
    # Get GO levels from GO.db
    go_level_map <- as.list(GO.db::GOBPANCESTOR)
    
    # Get unique GO IDs
    go_ids <- unique(msigdb$go_id)
    
    # Calculate levels for GO terms
    levels <- sapply(go_ids, function(id) {
        anc <- go_level_map[[id]]
        if (is.null(anc) || all(is.na(anc))) return(NA)
        anc <- anc[anc != "all"]
        length(anc) + 1
    })
    
    # Create a lookup table
    go_level_df <- data.frame(
        go_id = go_ids,
        level = levels,
        stringsAsFactors = FALSE
    )
    
    # Filter for target level
    target_go_ids <- go_level_df %>%
        filter(level == go_level) %>%
        pull(go_id)
    
    cat("limma: Level", go_level, "GO terms found:", length(target_go_ids), "\n")
    
    # Filter msigdb for these GO IDs
    msigdb_filtered <- msigdb %>%
        filter(go_id %in% target_go_ids)
    
    # Create GO list (same format as kegg_list)
    go_list <- split(msigdb_filtered$gene_symbol, msigdb_filtered$gs_name)
    go_list <- lapply(go_list, as.character)
    
    # Convert to indices for limma
    idx <- limma::ids2indices(go_list, names(gene_list))

    # Check how many genes mapped
    mapped_genes <- sum(sapply(idx, length) > 0)
    total_pathways <- length(idx)
    cat("limma: ", mapped_genes, " / ", total_pathways, 
        " GO:BP level ", go_level, " pathways have at least one mapped gene\n", sep = "")
    
    # Check if any pathways have genes
    if (all(sapply(idx, length) == 0)) {
        cat("WARNING: No genes mapped to any GO:BP level", go_level, "pathways. Returning empty dataframe.\n")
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

    fgsea_res <- as.data.frame(fgsea_res)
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
# run_ora <- function(df, logfc_threshold = 1) {
    
#     cat("\n", "=" %R% 70, "\n")
#     cat("ORA ON SINGLE CONDITION\n")
#     cat("=" %R% 70, "\n\n")
    
#     # Get dysregulated genes from this condition
#     dysreg_genes <- df %>%
#         filter(abs(log2FoldChange) >= logfc_threshold) %>%
#         pull(gene_id) %>%
#         unique()
    
#     cat("Dysregulated genes:", length(dysreg_genes), "\n")
    
#     universe <- unique(df$gene_id)


#     # Get PFAM mappings from BioMart
#     organism <- "hsapiens"
#     mart <- biomaRt::useMart("ensembl", dataset = paste0(organism, "_gene_ensembl"))
    
#     pfam_mapping <- biomaRt::getBM(
#         attributes = c("hgnc_symbol", "pfam"),
#         filters = "hgnc_symbol",
#         #values = names(gene_list),
#         values = universe,
#         mart = mart
#     )
    
#     # Remove entries without PFAM annotations
#     pfam_mapping <- pfam_mapping[pfam_mapping$pfam != "", ]
    
#     # Create TERM2GENE format for clusterProfiler
#     pfam_t2g <- pfam_mapping %>% 
#         dplyr::select(pfam, hgnc_symbol) %>% 
#         as.data.frame()

#     # Check gene mapping before running ORA
#     genes_in_pathways <- sum(dysreg_genes %in% pfam_t2g$hgnc_symbol)
    
#     if (nrow(pfam_t2g) == 0 || genes_in_pathways == 0) {
#         cat("ORA: No genes mapped to PFAM. Returning NULL.\n")
#         cat("  Dysregulated genes: ", length(dysreg_genes), "\n", sep = "")
#         cat("  Genes mapped to PFAM: ", genes_in_pathways, "\n\n", sep = "")
#         return(NULL)
#     }
    
    
#     # msigdb <- msigdbr(species = "Homo sapiens", category = "C2", 
#     #                   subcollection = "CP:KEGG_MEDICUS")
#     # term2gene <- msigdb %>% dplyr::select(gs_name, gene_symbol)
    
#     ora_result <- enricher(
#         gene = dysreg_genes,
#         universe = universe,
#         TERM2GENE = pfam_t2g,
#         pAdjustMethod = "BH",
#         pvalueCutoff = 0.1,
#         qvalueCutoff = 0.2,
#         minGSSize = 10,
#         maxGSSize = Inf
#     )
    
#     # cat("Significant pathways (padj < 0.1):", sum(ora_result@result$p.adjust < 0.1), "\n\n")
    
#     # return(ora_result)
#     if (is.null(ora_result)) {
#         cat("No gene sets passed size filters (10 to Inf genes)\n")
#         cat("Returning NULL - this will be handled downstream\n\n")
#         return(NULL)
#     }

#     cat("Significant pathways (padj < 0.1):", sum(ora_result@result$p.adjust < 0.1), "\n\n")

#     return(ora_result)
# }


run_ora_GO <- function(df, go_level = 3, logfc_threshold = 1) {
    
    cat("\n", "=" %R% 70, "\n")
    cat("ORA ON SINGLE CONDITION (GO:BP Level ", go_level, ")\n", sep = "")
    cat("=" %R% 70, "\n\n")
    
    # Get dysregulated genes from this condition
    dysreg_genes <- df %>%
        filter(abs(log2FoldChange) >= logfc_threshold) %>%
        pull(gene_id) %>%
        unique()
    
    cat("Dysregulated genes:", length(dysreg_genes), "\n")
    
    universe <- unique(df$gene_id)
    
    # Get GO:BP terms from msigdbr
    msigdb <- msigdbr(species = "Homo sapiens", category = "C5", 
                      subcollection = "GO:BP")
    
    # Extract GO IDs from gs_exact_source
    msigdb$go_id <- gsub(".*?(GO:\\d+).*", "\\1", msigdb$gs_exact_source)
    
    # Remove rows where GO ID extraction failed
    msigdb <- msigdb %>% filter(grepl("^GO:\\d+$", go_id))
    
    # Get GO levels from GO.db
    go_level_map <- as.list(GO.db::GOBPANCESTOR)
    
    # Get unique GO IDs
    go_ids <- unique(msigdb$go_id)
    
    # Calculate levels for GO terms
    levels <- sapply(go_ids, function(id) {
        anc <- go_level_map[[id]]
        if (is.null(anc) || all(is.na(anc))) return(NA)
        anc <- anc[anc != "all"]
        length(anc) + 1
    })
    
    # Create a lookup table
    go_level_df <- data.frame(
        go_id = go_ids,
        level = levels,
        stringsAsFactors = FALSE
    )
    
    # Filter for target level
    target_go_ids <- go_level_df %>%
        filter(level == go_level) %>%
        pull(go_id)
    
    cat("ORA: Level", go_level, "GO terms found:", length(target_go_ids), "\n")
    
    # Filter msigdb for these GO IDs
    msigdb_filtered <- msigdb %>%
        filter(go_id %in% target_go_ids)
    
    # Create TERM2GENE format for enricher
    term2gene <- msigdb_filtered %>% dplyr::select(gs_name, gene_symbol)
    
    cat("Gene sets for ORA:", length(unique(term2gene$gs_name)), "\n")
    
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
    res_cp <- make_clusterProfiler_GO(df)
    res_fgsea <- make_fgsea_GO(df)
    res_limma <- make_limma_GO(df)
    res_ora <- run_ora_GO(df)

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




# ============================================================================
# CONVENIENCE FUNCTION
# ============================================================================

# get_high_confidence_pathways <- function(results, min_approaches = 3) {
    
#     high_conf <- results$consensus %>%
#         filter(n_approaches >= min_approaches) %>%
#         mutate(
#             pathway_clean = gsub("KEGG_MEDICUS_", "", pathway),
#             pathway_clean = gsub("_", " ", pathway_clean)
#         )
    
#     cat("\nHIGH CONFIDENCE PATHWAYS (", min_approaches, "+ approaches):\n", sep = "")
#     cat("  Total:", nrow(high_conf), "pathways\n\n")
    
#     if (nrow(high_conf) > 0) {
#         print(high_conf %>% dplyr::select(pathway_clean, n_approaches, approaches))
#     }
    
#     return(high_conf)
# }


# test section

df <- read.csv("~/work/data/improved_dataset.csv", header = TRUE, stringsAsFactors = FALSE)
df <- df[is.finite(df$log2FoldChange) & !is.na(df$gene_id) & df$gene_id != "", ]

# datalist <- split_in_conditions(df)
# first <- datalist[[3]]

# go_cluster_res <- make_clusterProfiler_GO(first)
# print("results pfam clusterprofiler")
# print(head(go_cluster_res))

# go_fgsea_res <- make_fgsea_GO(first)
# print("results pfam fgsea")
# print(head(go_fgsea_res))

# go_limma_res <- make_limma_GO(first)
# print("results pfam limma")
# print(head(go_limma_res))

# go_ora_res <- run_ora_GO(first)
# print("results pfam ORA")
# print(head(go_ora_res))



result <- master(df, "optimistic")
print(head(result[[2]]))
print("done")
