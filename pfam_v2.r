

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

# Helper operator
"%R%" <- function(x, n) paste(rep(x, n), collapse = "")


# ============================================================================
# LOCAL PFAM ANNOTATION SYSTEM
# ============================================================================
# Downloads complete gene-to-PFAM mappings ONCE and stores locally
# All following lookups use the cache as the api calls didnt wok out, once the servers were down, the other time i have no idea
# ============================================================================


get_pfam_cache_path <- function(cache_dir = "~/work/data/pfam_cache") {
    if (!dir.exists(cache_dir)) {
        dir.create(cache_dir, recursive = TRUE)
    }
    file.path(cache_dir, "human_gene_pfam_mapping.rds")
}


# get pfam annotations
download_pfam_annotations <- function(cache_dir = "~/work/data/pfam_cache",
                                      force_download = FALSE,
                                      verbose = TRUE) {
    
    cache_file <- get_pfam_cache_path(cache_dir)
    
    # Check if we already have a valid cache
    if (!force_download && file.exists(cache_file)) {
        cache_age <- difftime(Sys.time(), file.mtime(cache_file), units = "days")
        if (cache_age < 90) {  # Valid for 90 days
            if (verbose) {
                cat("========================================\n")
                cat("PFAM annotations found in local cache\n")
                cat("  File:", cache_file, "\n")
                cat("  Age:", round(cache_age, 1), "days\n")
                cat("========================================\n\n")
            }
            return(readRDS(cache_file))
        } else {
            if (verbose) cat("Cache is", round(cache_age, 0), "days old, downloading fresh copy...\n")
        }
    }
    
    if (verbose) {
        cat("========================================\n")
        cat("DOWNLOADING PFAM ANNOTATIONS\n")
        cat("This only needs to happen once!\n")
        cat("========================================\n\n")
    }
    
    # Try multiple download methods
    pfam_data <- NULL
    

    # METHOD 1: Direct download from Ensembl BioMart via XML query

    if (verbose) cat("Method 1: Ensembl BioMart XML query...\n")
    
    # BioMart XML query to get ALL human gene-PFAM mappings
    query_xml <- '<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE Query>
<Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" count="" datasetConfigVersion="0.6">
    <Dataset name="hsapiens_gene_ensembl" interface="default">
        <Attribute name="hgnc_symbol"/>
        <Attribute name="pfam"/>
    </Dataset>
</Query>'
    
    # URLs to try (including archives which are often more stable)
    biomart_urls <- c(
        "https://www.ensembl.org/biomart/martservice",
        "https://useast.ensembl.org/biomart/martservice",
        "https://uswest.ensembl.org/biomart/martservice",
        "https://asia.ensembl.org/biomart/martservice",
        # Archives (very stable, slightly older data)
        "https://jan2024.archive.ensembl.org/biomart/martservice",
        "https://oct2023.archive.ensembl.org/biomart/martservice"
    )
    
    for (url in biomart_urls) {
        if (verbose) cat("  Trying:", url, "...\n")
        
        result <- tryCatch({
            # Set longer timeout
            options(timeout = 600)  # 10 minutes
            
            # Create temp file for download
            temp_file <- tempfile(fileext = ".tsv")
            
            # Build full URL with query
            full_url <- paste0(url, "?query=", utils::URLencode(query_xml, reserved = TRUE))
            
            # Download using base R (more reliable than httr in some environments)
            download.file(full_url, temp_file, mode = "wb", quiet = !verbose)
            
            # Read the result
            if (file.exists(temp_file) && file.size(temp_file) > 1000) {
                df <- read.delim(temp_file, header = TRUE, stringsAsFactors = FALSE,
                                quote = "", comment.char = "", fill = TRUE)
                unlink(temp_file)
                
                if (ncol(df) >= 2 && nrow(df) > 10000) {
                    colnames(df)[1:2] <- c("hgnc_symbol", "pfam")
                    df <- df[, c("hgnc_symbol", "pfam")]
                    df <- df[!is.na(df$hgnc_symbol) & df$hgnc_symbol != "" &
                            !is.na(df$pfam) & df$pfam != "", ]
                    if (verbose) cat("    SUCCESS! Got", nrow(df), "annotations\n")
                    df
                } else {
                    NULL
                }
            } else {
                NULL
            }
        }, error = function(e) {
            if (verbose) cat("    Failed:", substr(conditionMessage(e), 1, 60), "\n")
            NULL
        }, warning = function(w) {
            NULL
        })
        
        if (!is.null(result) && nrow(result) > 10000) {
            pfam_data <- result
            break
        }
        
        Sys.sleep(1)
    }
    

    # METHOD 2: Use biomaRt package (if Method 1 failed)

    if (is.null(pfam_data)) {
        if (verbose) cat("\nMethod 2: biomaRt R package...\n")
        
        # Require biomaRt only if needed
        if (!requireNamespace("biomaRt", quietly = TRUE)) {
            stop("Please install biomaRt: BiocManager::install('biomaRt')")
        }
        
        mirrors <- c("useast.ensembl.org", "uswest.ensembl.org", 
                    "asia.ensembl.org", "www.ensembl.org")
        
        for (host in mirrors) {
            if (verbose) cat("  Trying:", host, "...\n")
            
            result <- tryCatch({
                mart <- biomaRt::useMart(
                    biomart = "ensembl",
                    dataset = "hsapiens_gene_ensembl",
                    host = host
                )
                
                df <- biomaRt::getBM(
                    attributes = c("hgnc_symbol", "pfam"),
                    mart = mart
                )
                
                df <- df[!is.na(df$hgnc_symbol) & df$hgnc_symbol != "" &
                        !is.na(df$pfam) & df$pfam != "", ]
                
                if (nrow(df) > 10000) {
                    if (verbose) cat("    SUCCESS! Got", nrow(df), "annotations\n")
                    df
                } else {
                    NULL
                }
            }, error = function(e) {
                if (verbose) cat("    Failed:", substr(conditionMessage(e), 1, 60), "\n")
                NULL
            })
            
            if (!is.null(result)) {
                pfam_data <- result
                break
            }
            
            Sys.sleep(2)
        }
    }
    

    # Check if dataa is there

    if (is.null(pfam_data) || nrow(pfam_data) < 10000) {
        stop("\n",
             "========================================\n",
             "FAILED TO DOWNLOAD PFAM ANNOTATIONS\n",
             "========================================\n",
             "Could not connect to Ensembl servers.\n\n",
             "SOLUTIONS:\n",
             "1. Check your internet connection\n",
             "2. Try again in a few hours (servers may be busy)\n",
             "3. If behind a firewall/proxy, you may need to configure it\n",
             "4. Download manually from:\n",
             "   https://www.ensembl.org/biomart/martview\n",
             "   Select: Human genes -> Attributes -> Gene -> HGNC symbol, Pfam ID\n",
             "   Save as TSV, then load with:\n",
             "   df <- read.delim('your_file.tsv')\n",
             "   saveRDS(df, '", cache_file, "')\n",
             "========================================\n")
    }
    
    # Save to cache
    saveRDS(pfam_data, cache_file)
    
    if (verbose) {
        cat("\n========================================\n")
        cat("PFAM ANNOTATIONS DOWNLOADED SUCCESSFULLY\n")
        cat("  Total mappings:", nrow(pfam_data), "\n")
        cat("  Unique genes:", length(unique(pfam_data$hgnc_symbol)), "\n")
        cat("  Unique PFAM IDs:", length(unique(pfam_data$pfam)), "\n")
        cat("  Saved to:", cache_file, "\n")
        cat("  (Will be reused for 90 days)\n")
        cat("========================================\n\n")
    }
    
    return(pfam_data)
}


# get pfam mappings for a set of genes (from the cache)
get_pfam_for_genes <- function(genes, pfam_data = NULL, verbose = FALSE) {
    
    # Load annotations if not provided
    if (is.null(pfam_data)) {
        pfam_data <- download_pfam_annotations(verbose = verbose)
    }
    
    # Filter to requested genes
    genes <- unique(genes)
    result <- pfam_data[pfam_data$hgnc_symbol %in% genes, ]
    
    if (verbose) {
        cat("PFAM lookup: ", nrow(result), " annotations for ", 
            length(unique(result$hgnc_symbol)), "/", length(genes), " genes\n", sep = "")
    }
    
    return(result)
}



# This ensures we download once and reuse throughout the analysis

cat("Initializing PFAM annotation data...\n")
PFAM_ANNOTATIONS <- download_pfam_annotations(verbose = TRUE)



# function to split an incoming 80% subset into its 99 individual datasets
split_in_conditions <- function(df){
    condition_list <- list()
    temp <- unique(df$dataset_id)
    for (i in 1:length(temp)){
        temp_df <- df[df$dataset_id == temp[i], ]
        condition_list[[i]] <- temp_df
    }
    names(condition_list) <- temp
    return(condition_list)
}


# Helper function to get Pfam entry types
get_pfam_entry_types <- function(cache_file = "pfam_cache/pfam_entry_types.rds") {
    
    # Ensure directory exists
    cache_dir <- dirname(cache_file)
    if (!dir.exists(cache_dir)) {
        dir.create(cache_dir, recursive = TRUE)
    }
    
    # Check if cached version exists
    if (file.exists(cache_file)) {
        return(readRDS(cache_file))
    }
    
    cat("Downloading Pfam entry types (one-time download)...\n")
    
    # Download Pfam-A.hmm.dat.gz from InterPro FTP
    url <- "https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.dat.gz"
    temp_file <- tempfile(fileext = ".gz")
    
    tryCatch({
        download.file(url, temp_file, mode = "wb", quiet = TRUE)
        
        # Read and parse the file
        lines <- readLines(gzfile(temp_file))
        
        # Extract accession and type
        acc_lines <- grep("^#=GF AC", lines, value = TRUE)
        type_lines <- grep("^#=GF TP", lines, value = TRUE)
        
        # Parse values
        pfam_acc <- gsub("^#=GF AC\\s+", "", acc_lines)
        pfam_acc <- gsub("\\.\\d+$", "", pfam_acc)
        pfam_type <- gsub("^#=GF TP\\s+", "", type_lines)
        
        pfam_types <- data.frame(
            pfam = pfam_acc,
            type = pfam_type,
            stringsAsFactors = FALSE
        )
        
        unlink(temp_file)
        saveRDS(pfam_types, cache_file)
        
        cat("Downloaded Pfam types for", nrow(pfam_types), "entries\n")
        return(pfam_types)
        
    }, error = function(e) {
        cat("Warning: Could not download Pfam types:", conditionMessage(e), "\n")
        cat("Proceeding without type filtering.\n")
        # Return empty dataframe - functions will skip filtering
        return(data.frame(pfam = character(0), type = character(0)))
    })
}


# ============================================================================
# ANALYSIS FUNCTIONS (using local PFAM data)
# ============================================================================

make_clusterProfiler_pfam <- function(my_df, pfam_type = "Family", 
                                      cache_file = "pfam_cache/pfam_entry_types.rds") {
    
    gene_list <- my_df$log2FoldChange
    names(gene_list) <- my_df$gene_id

    # Eliminate duplicates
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

    # Get PFAM mappings from LOCAL cache (no API call!)
    pfam_mapping <- get_pfam_for_genes(names(gene_list), PFAM_ANNOTATIONS, verbose = TRUE)
    
    # Filter for PFAM type
    if (!is.null(pfam_type) && nrow(pfam_mapping) > 0) {
        pfam_types <- get_pfam_entry_types(cache_file)
        if (nrow(pfam_types) > 0) {
            valid_pfam <- pfam_types$pfam[pfam_types$type %in% pfam_type]
            n_before <- length(unique(pfam_mapping$pfam))
            pfam_mapping <- pfam_mapping[pfam_mapping$pfam %in% valid_pfam, ]
            n_after <- length(unique(pfam_mapping$pfam))
            cat("Filtered Pfam entries: ", n_before, " -> ", n_after, 
                " (keeping type: ", paste(pfam_type, collapse = ", "), ")\n", sep = "")
        }
    }
    
    # Create TERM2GENE format
    pfam_t2g <- pfam_mapping %>% 
        dplyr::select(pfam, hgnc_symbol) %>% 
        as.data.frame()

    genes_in_pathways <- sum(names(gene_list) %in% pfam_t2g$hgnc_symbol)
    cat("clusterProfiler: ", genes_in_pathways, " / ", length(gene_list), 
        " genes map to PFAM entries\n", sep = "")
    
    if (nrow(pfam_t2g) == 0 || genes_in_pathways == 0) {
        cat("clusterProfiler: No genes mapped to PFAM. Returning NULL.\n")
        return(NULL)
    }
    
    gsea_result <- clusterProfiler::GSEA(
        geneList = gene_list,
        TERM2GENE = pfam_t2g,
        pvalueCutoff = 1,
        minGSSize = 15,
        maxGSSize = 500,
        pAdjustMethod = "BH",
        verbose = FALSE
    )

    if (is.null(gsea_result)) {
        cat("clusterProfiler GSEA returned NULL (no pathways meet criteria)\n")
        return(NULL)
    }
    
    return(gsea_result)
}


make_fgsea_pfam <- function(my_df, pfam_type = "Family",
                            cache_file = "pfam_cache/pfam_entry_types.rds") {
    
    gene_list <- my_df$log2FoldChange
    names(gene_list) <- my_df$gene_id

    # Eliminate duplicates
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

    # Get PFAM mappings from LOCAL cache
    pfam_mapping <- get_pfam_for_genes(names(gene_list), PFAM_ANNOTATIONS, verbose = TRUE)
    
    # Filter for PFAM type
    if (!is.null(pfam_type) && nrow(pfam_mapping) > 0) {
        pfam_types <- get_pfam_entry_types(cache_file)
        if (nrow(pfam_types) > 0) {
            valid_pfam <- pfam_types$pfam[pfam_types$type %in% pfam_type]
            pfam_mapping <- pfam_mapping[pfam_mapping$pfam %in% valid_pfam, ]
            cat("Filtered to", length(unique(pfam_mapping$pfam)), "Pfam entries of type:", 
                paste(pfam_type, collapse = ", "), "\n")
        }
    }
    
    # Create pathway list
    pfam_list <- split(pfam_mapping$hgnc_symbol, pfam_mapping$pfam)
    pfam_list <- lapply(pfam_list, unique)

    all_pathway_genes <- unique(unlist(pfam_list))
    genes_in_pathways <- sum(names(gene_list) %in% all_pathway_genes)
    
    cat("fgsea: ", genes_in_pathways, " / ", length(gene_list), 
        " genes map to PFAM entries\n", sep = "")
    
    if (length(pfam_list) == 0 || genes_in_pathways == 0) {
        cat("fgsea: No genes mapped to PFAM. Returning NULL.\n")
        return(NULL)
    }

    fgsea_result <- fgseaMultilevel(
        pathways = pfam_list,
        stats = gene_list,
        minSize = 15,
        maxSize = 500,
        nPermSimple = 10000
    )
    
    return(fgsea_result)
}


make_limma_pfam <- function(my_df, pfam_type = "Family", 
                            cache_file = "pfam_cache/pfam_entry_types.rds") {
    
    gene_list <- my_df$log2FoldChange
    names(gene_list) <- my_df$gene_id

    # Eliminate duplicates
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

    # Get PFAM mappings from LOCAL cache
    pfam_mapping <- get_pfam_for_genes(names(gene_list), PFAM_ANNOTATIONS, verbose = TRUE)
    
    # Filter for PFAM type
    if (!is.null(pfam_type) && nrow(pfam_mapping) > 0) {
        pfam_types <- get_pfam_entry_types(cache_file)
        if (nrow(pfam_types) > 0) {
            valid_pfam <- pfam_types$pfam[pfam_types$type %in% pfam_type]
            n_before <- length(unique(pfam_mapping$pfam))
            pfam_mapping <- pfam_mapping[pfam_mapping$pfam %in% valid_pfam, ]
            n_after <- length(unique(pfam_mapping$pfam))
            cat("Filtered Pfam entries: ", n_before, " -> ", n_after, 
                " (keeping type: ", paste(pfam_type, collapse = ", "), ")\n", sep = "")
        }
    }
    
    # Create PFAM list
    pfam_list <- split(pfam_mapping$hgnc_symbol, pfam_mapping$pfam)
    pfam_list <- lapply(pfam_list, unique)

    all_pathway_genes <- unique(unlist(pfam_list))
    genes_in_pathways <- sum(names(gene_list) %in% all_pathway_genes)
    
    cat("limma: ", genes_in_pathways, " / ", length(gene_list), 
        " genes map to PFAM entries\n", sep = "")
    
    if (length(pfam_list) == 0 || genes_in_pathways == 0) {
        cat("limma: No genes mapped to PFAM. Returning NULL.\n")
        return(NULL)
    }
    
    idx <- limma::ids2indices(pfam_list, names(gene_list))
    res <- limma::cameraPR(statistic = gene_list, index = idx, use.ranks = TRUE, inter.gene.cor = 0.05)
    
    # Create enrichment scores
    enrichment_scores <- sapply(rownames(res), function(pathway) {
        genes_in_set <- idx[[pathway]]
        if (length(genes_in_set) > 0) {
            mean(gene_list[genes_in_set])
        } else {
            NA
        }
    })
    
    res$enrichmentScore <- enrichment_scores
    return(res)
}


run_ora <- function(df, logfc_threshold = 1, pfam_type = "Family", 
                    cache_file = "pfam_cache/pfam_entry_types.rds") {
    
    cat("\n", "=" %R% 70, "\n")
    cat("ORA ON SINGLE CONDITION\n")
    cat("=" %R% 70, "\n\n")
    
    dysreg_genes <- df %>%
        filter(abs(log2FoldChange) >= logfc_threshold) %>%
        pull(gene_id) %>%
        unique()
    
    cat("Dysregulated genes:", length(dysreg_genes), "\n")
    
    universe <- unique(df$gene_id)

    # Get PFAM mappings from LOCAL cache
    pfam_mapping <- get_pfam_for_genes(universe, PFAM_ANNOTATIONS, verbose = TRUE)
    
    # Filter for PFAM type
    if (!is.null(pfam_type) && nrow(pfam_mapping) > 0) {
        pfam_types <- get_pfam_entry_types(cache_file)
        if (nrow(pfam_types) > 0) {
            valid_pfam <- pfam_types$pfam[pfam_types$type %in% pfam_type]
            n_before <- length(unique(pfam_mapping$pfam))
            pfam_mapping <- pfam_mapping[pfam_mapping$pfam %in% valid_pfam, ]
            n_after <- length(unique(pfam_mapping$pfam))
            cat("Filtered Pfam entries: ", n_before, " -> ", n_after, 
                " (keeping type: ", paste(pfam_type, collapse = ", "), ")\n", sep = "")
        }
    }
    
    pfam_t2g <- pfam_mapping %>% 
        dplyr::select(pfam, hgnc_symbol) %>% 
        as.data.frame()

    genes_in_pathways <- sum(dysreg_genes %in% pfam_t2g$hgnc_symbol)
    
    cat("ORA: ", genes_in_pathways, " / ", length(dysreg_genes), 
        " dysregulated genes map to PFAM entries\n", sep = "")
    
    if (nrow(pfam_t2g) == 0 || genes_in_pathways == 0) {
        cat("ORA: No genes mapped to PFAM. Returning NULL.\n\n")
        return(NULL)
    }
    
    ora_result <- enricher(
        gene = dysreg_genes,
        universe = universe,
        TERM2GENE = pfam_t2g,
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


# ============================================================================
# STANDARDIZATION FUNCTIONS
# ============================================================================

standardize_clusterProfiler <- function(cp_res){
    if (is.null(cp_res)) {
        cat("standardize_clusterProfiler: Received NULL input, returning empty dataframe\n")
        return(data.frame(
            term_id = character(0), p_value = numeric(0), p_adjusted = numeric(0),
            NES = numeric(0), enrichment_score = numeric(0), gene_count = integer(0),
            stringsAsFactors = FALSE
        ))
    }
    df <- as.data.frame(cp_res@result)
    data.frame(
        term_id = df$ID, p_value = df$pvalue, p_adjusted = df$p.adjust,
        NES = df$NES, enrichment_score = df$enrichmentScore, gene_count = df$setSize,
        stringsAsFactors = FALSE
    )
}

standardize_fgsea <- function(fgsea_res){
    if (is.null(fgsea_res) || nrow(fgsea_res) == 0) {
        cat("standardize_fgsea: Received NULL or empty input, returning empty dataframe\n")
        return(data.frame(
            term_id = character(0), p_value = numeric(0), p_adjusted = numeric(0),
            NES = numeric(0), enrichment_score = numeric(0), gene_count = integer(0),
            stringsAsFactors = FALSE
        ))
    }
    fgsea_res <- as.data.frame(fgsea_res)
    data.frame(
        term_id = fgsea_res$pathway, p_value = fgsea_res$pval, p_adjusted = fgsea_res$padj,
        NES = fgsea_res$NES, enrichment_score = fgsea_res$ES, gene_count = fgsea_res$size,
        stringsAsFactors = FALSE
    )
}

standardize_limma <- function(limma_res){
    if (is.null(limma_res) || nrow(limma_res) == 0) {
        cat("standardize_limma: Received NULL or empty input, returning empty dataframe\n")
        return(data.frame(
            term_id = character(0), p_value = numeric(0), p_adjusted = numeric(0),
            NES = numeric(0), enrichment_score = numeric(0), gene_count = integer(0),
            stringsAsFactors = FALSE
        ))
    }
    limma_res <- as.data.frame(limma_res)
    limma_res$term_id <- rownames(limma_res)
    data.frame(
        term_id = limma_res$term_id, p_value = limma_res$PValue, p_adjusted = limma_res$FDR,
        NES = ifelse(limma_res$Direction == "Up", abs(limma_res$enrichmentScore), -abs(limma_res$enrichmentScore)),
        enrichment_score = limma_res$enrichmentScore, gene_count = limma_res$NGenes,
        stringsAsFactors = FALSE
    )
}

standardize_ora <- function(ora_res, df, logfc_threshold = 1) {
    if (is.null(ora_res)) {
        cat("standardize_ora: Received NULL input, returning empty dataframe\n")
        return(data.frame(
            term_id = character(0), p_value = numeric(0), p_adjusted = numeric(0),
            NES = numeric(0), enrichment_score = numeric(0), gene_count = integer(0),
            stringsAsFactors = FALSE
        ))
    }
    ora_df <- as.data.frame(ora_res@result)
    
    ora_df$direction_score <- sapply(ora_df$geneID, function(genes) {
        gene_list <- strsplit(genes, "/")[[1]]
        lfc_vals <- df$log2FoldChange[df$gene_id %in% gene_list]
        mean(lfc_vals, na.rm = TRUE)
    })
    
    ora_df$pseudo_NES <- ora_df$Count * sign(ora_df$direction_score) * 
                         (ora_df$Count / as.numeric(sub("/.*", "", ora_df$BgRatio)))
    
    data.frame(
        term_id = ora_df$ID, p_value = ora_df$pvalue, p_adjusted = ora_df$p.adjust,
        NES = ora_df$pseudo_NES, enrichment_score = ora_df$direction_score,
        gene_count = ora_df$Count, stringsAsFactors = FALSE
    )
}


# ============================================================================
# CONSENSUS FUNCTIONS
# ============================================================================

conservative_consensus <- function(res_cluster, res_fgsea, res_limma, res_ora){
    res_cluster_sig <- res_cluster[res_cluster$p_adjusted < 0.05, ]
    res_fgsea_sig <- res_fgsea[res_fgsea$p_adjusted < 0.05, ]
    res_limma_sig <- res_limma[res_limma$p_adjusted < 0.05, ]
    res_ora_sig <- res_ora[res_ora$p_adjusted < 0.05, ]

    all_results <- bind_rows(
        res_cluster_sig %>% mutate(method = "clusterProfiler"),
        res_fgsea_sig %>% mutate(method = "fgsea"),
        res_limma_sig %>% mutate(method = "limma"),
        res_ora_sig %>% mutate(method = "ora")
    )

    all_results %>%
        group_by(term_id) %>%
        summarise(
            p_value = mean(p_value), p_adjusted = mean(p_adjusted),
            mean_NES = mean(NES), mean_enrichment_score = mean(enrichment_score),
            n_methods = n()
        ) %>%
        filter(n_methods >= 3) %>%
        arrange(p_adjusted)
}

optimistic_consensus <- function(res_cluster, res_fgsea, res_limma, res_ora){
    all_results <- bind_rows(
        res_cluster %>% mutate(method = "clusterProfiler"),
        res_fgsea %>% mutate(method = "fgsea"),
        res_limma %>% mutate(method = "limma"),
        res_ora %>% mutate(method = "ora")
    )

    all_results %>%
        group_by(term_id) %>%
        summarise(
            p_value = mean(p_value), p_adjusted = mean(p_adjusted),
            mean_NES = mean(NES), mean_enrichment_score = mean(enrichment_score),
            n_methods = n()
        ) %>%
        arrange(p_adjusted) %>%
        filter(p_adjusted < 0.05)
}

ensemble_consensus <- function(res_cluster, res_fgsea, res_limma, res_ora){
    all_results <- bind_rows(
        res_cluster %>% mutate(method = "clusterProfiler"),
        res_fgsea %>% mutate(method = "fgsea"),
        res_limma %>% mutate(method = "limma"),
        res_ora %>% mutate(method = "ora")
    )

    all_results %>%
        group_by(term_id) %>%
        summarise(
            n_methods_total = n(),
            n_methods_significant = sum(p_adjusted < 0.05),
            p_value = mean(p_value), p_adjusted = mean(p_adjusted),
            mean_NES = mean(NES), mean_enrichment_score = mean(enrichment_score)
        ) %>%
        filter(n_methods_significant >= 3) %>%
        arrange(desc(n_methods_significant), p_adjusted)
}


execute_one_condition <- function(df, consensus_method = "conservative"){
    res_cp <- make_clusterProfiler_pfam(df)
    res_fgsea <- make_fgsea_pfam(df)
    res_limma <- make_limma_pfam(df)
    res_ora <- run_ora(df)

    standard_cluster <- standardize_clusterProfiler(res_cp)
    standard_fgsea <- standardize_fgsea(res_fgsea)
    standard_limma <- standardize_limma(res_limma)
    standard_ora <- standardize_ora(res_ora, df)

    if (consensus_method == "conservative"){
        conservative_consensus(standard_cluster, standard_fgsea, standard_limma, standard_ora)
    } else if (consensus_method == "optimistic"){
        optimistic_consensus(standard_cluster, standard_fgsea, standard_limma, standard_ora)
    } else if(consensus_method == "ensemble"){
        ensemble_consensus(standard_cluster, standard_fgsea, standard_limma, standard_ora)
    } else{
        stop("Invalid consensus method")
    }
}


fishers_combined_pvalue <- function(pvals){
    p_values <- pvals[!is.na(pvals)]
    p_values <- p_values[p_values > 0 & p_values < 1]
    chi_square <- -2 * sum(log(p_values))
    df <- 2 * length(p_values)
    pchisq(chi_square, df = df, lower.tail = FALSE)
}


second_consensus <- function(condition_list, frequency_threshold = 0.5){
    all_pathways <- bind_rows(
        lapply(names(condition_list), function(cond_name) {
            condition_list[[cond_name]] %>% mutate(condition = cond_name)
        })
    )

    n_conditions <- length(condition_list)
    
    meta_consensus <- all_pathways %>%
        group_by(term_id) %>%
        summarise(
            n_conditions_present = n(),
            frequency = n() / n_conditions,
            fisher_combined_pval = fishers_combined_pvalue(p_value),
            mean_NES = mean(mean_NES, na.rm = TRUE),
            median_NES = median(mean_NES, na.rm = TRUE),
            sd_NES = sd(mean_NES, na.rm = TRUE),
            mean_enrichment_score = mean(mean_enrichment_score, na.rm = TRUE),
            conditions = paste(condition, collapse = "; "),
            .groups = "drop"
        ) %>%
        mutate(fisher_combined_padj = p.adjust(fisher_combined_pval, method = "BH")) %>%
        arrange(fisher_combined_pval)
    
    cat("\n", "=" %R% 70, "\n")
    cat("SECOND CONSENSUS ACROSS CONDITIONS\n")
    cat("=" %R% 70, "\n\n")
    cat("Total conditions analyzed:", n_conditions, "\n")
    cat("Frequency threshold:", frequency_threshold, "\n")
    cat("Total unique pathways:", n_distinct(all_pathways$term_id), "\n")
    cat("Pathways meeting frequency threshold:", nrow(meta_consensus), "\n")
    cat("Significant pathways (Fisher padj < 0.075):", 
        sum(meta_consensus$fisher_combined_padj < 0.075, na.rm = TRUE), "\n\n")
    
    return(meta_consensus)
}


master <- function(df, cons_method){
    conditions <- split_in_conditions(df)
    
    condition_results <- list()
    for (i in 1:length(conditions)){
        temp <- execute_one_condition(conditions[[i]], cons_method)
        condition_results[[i]] <- temp
    }
    names(condition_results) <- names(conditions)

    final_consensus <- second_consensus(condition_results)
    
    list(
        condition_results = condition_results,
        final_consensus = final_consensus
    )
}


# ============================================================================
# TEST SECTION
# ============================================================================

df <- read.csv("~/work/data/improved_dataset.csv", header = TRUE, stringsAsFactors = FALSE)
df <- df[is.finite(df$log2FoldChange) & !is.na(df$gene_id) & df$gene_id != "", ]

datalist <- split_in_conditions(df)
first <- datalist[[1]]

result <- master(df, "optimistic")
print(head(result[[2]]))
print("done")
