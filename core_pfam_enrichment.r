

library(clusterProfiler)
library(dplyr)
library(tidyr)
library(ggplot2)
library(biomaRt)



# Bootstrap parameters
N_BOOTSTRAP <- 30
SUBSAMPLE_FRACTION <- 0.8
SET_SEED <- 42

# Thresholds
CORE_P_CUTOFF <- 0.05
CORE_Q_CUTOFF <- 0.1
HUB_P_CUTOFF <- 0.1
HUB_Q_CUTOFF <- 0.2

# Pfam configuration
PFAM_TYPE <- "Family"  # Can be "Family", "Domain", "Motif", "Repeat", etc.
PFAM_CACHE_FILE <- "pfam_cache/pfam_entry_types.rds"

# Global variable for Pfam annotations (loaded once)
PFAM_ANNOTATIONS <- NULL

# ============================================================================
# PFAM HELPER FUNCTIONS
# ============================================================================

# Get Pfam entry types from cache
get_pfam_entry_types <- function(cache_file = "pfam_cache/pfam_entry_types.rds") {
    if (file.exists(cache_file)) {
        cat("Loading Pfam entry types from cache...\n")
        return(readRDS(cache_file))
    } else {
        cat("WARNING: Pfam entry types cache not found at:", cache_file, "\n")
        cat("Returning empty data frame - no type filtering will be applied.\n")
        return(data.frame(pfam = character(), type = character(), stringsAsFactors = FALSE))
    }
}

# Get Pfam annotations for genes using biomaRt
get_pfam_annotations <- function(verbose = TRUE) {
    if (verbose) cat("Fetching Pfam annotations from Ensembl BioMart...\n")
    
    # Connect to Ensembl
    ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
    
    # Get Pfam annotations
    pfam_data <- getBM(
        attributes = c("hgnc_symbol", "pfam"),
        mart = ensembl
    )
    
    # Clean up
    pfam_data <- pfam_data %>%
        filter(!is.na(hgnc_symbol) & hgnc_symbol != "" &
               !is.na(pfam) & pfam != "")
    
    if (verbose) {
        cat("  Retrieved", nrow(pfam_data), "gene-Pfam mappings\n")
        cat("  Unique genes:", length(unique(pfam_data$hgnc_symbol)), "\n")
        cat("  Unique Pfam entries:", length(unique(pfam_data$pfam)), "\n")
    }
    
    return(pfam_data)
}

# Get Pfam mappings for a set of genes
get_pfam_for_genes <- function(genes, pfam_annotations, verbose = TRUE) {
    # Filter to genes of interest
    pfam_mapping <- pfam_annotations %>%
        filter(hgnc_symbol %in% genes)
    
    if (verbose) {
        cat("  Genes with Pfam annotations:", 
            length(unique(pfam_mapping$hgnc_symbol)), "/", length(genes), "\n")
    }
    
    return(pfam_mapping)
}

# ============================================================================
# LOAD PFAM FAMILIES
# ============================================================================

load_pfam_families <- function(universe, pfam_type = "Family", 
                                cache_file = "pfam_cache/pfam_entry_types.rds") {
    
    cat("Loading Pfam annotations...\n")
    
    # Get Pfam annotations (use global if already loaded)
    global_env <- globalenv()
    if (is.null(global_env$PFAM_ANNOTATIONS)) {
        global_env$PFAM_ANNOTATIONS <- get_pfam_annotations(verbose = TRUE)
    }
    pfam_annotations <- global_env$PFAM_ANNOTATIONS
    
    # Get Pfam mappings for universe genes
    pfam_mapping <- get_pfam_for_genes(universe, pfam_annotations, verbose = TRUE)
    
    # Filter for Pfam type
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
    
    # Create TERM2GENE format for enricher
    term2gene <- pfam_mapping %>% 
        dplyr::select(pfam, hgnc_symbol) %>% 
        distinct() %>%
        as.data.frame()
    
    colnames(term2gene) <- c("gs_name", "gene_symbol")
    
    cat("Loaded", length(unique(term2gene$gs_name)), "Pfam families\n")
    
    return(term2gene)
}


# SINGLE ORA RUN


run_ora_single <- function(
    gene_list,
    universe,
    term2gene,
    p_cutoff = 0.05,
    q_cutoff = 0.1,
    min_gs_size = 10,
    max_gs_size = 500
) {
    # Suppress warnings for cleaner bootstrap output
    ora_result <- suppressWarnings(
        enricher(
            gene = gene_list,
            universe = universe,
            TERM2GENE = term2gene,
            pAdjustMethod = "BH",
            pvalueCutoff = 1,
            qvalueCutoff = 1,
            minGSSize = min_gs_size,
            maxGSSize = max_gs_size
        )
    )
    
    if (is.null(ora_result) || nrow(ora_result@result) == 0) {
        return(NULL)
    }
    
    result_df <- as.data.frame(ora_result@result)
    
    # Calculate fold enrichment
    result_df <- result_df %>%
        mutate(
            gene_ratio_num = as.numeric(sub("/.*", "", GeneRatio)),
            gene_ratio_denom = as.numeric(sub(".*/", "", GeneRatio)),
            bg_ratio_num = as.numeric(sub("/.*", "", BgRatio)),
            bg_ratio_denom = as.numeric(sub(".*/", "", BgRatio)),
            fold_enrichment = (gene_ratio_num / gene_ratio_denom) /
                              (bg_ratio_num / bg_ratio_denom)
        )
    
    return(result_df)
}


# BOOTSTRAPPED ORA this time really bootstrapped


run_ora_bootstrap <- function(
    gene_list,
    universe,
    term2gene,
    n_bootstrap = 100,
    subsample_fraction = 0.8,
    p_cutoff = 0.05,
    q_cutoff = 0.1,
    min_gs_size = 10,
    max_gs_size = 500,
    analysis_name = "ORA",
    seed = 42
) {
    
    cat("\n", paste(rep("=", 70), collapse = ""), "\n")
    cat(toupper(analysis_name), " - BOOTSTRAPPED\n", sep = "")
    cat(paste(rep("=", 70), collapse = ""), "\n\n")
    
    # Basic stats
    cat("Input gene list size:", length(gene_list), "\n")
    cat("Universe size:", length(universe), "\n")
    cat("Bootstrap iterations:", n_bootstrap, "\n")
    cat("Subsample fraction:", subsample_fraction, "\n")
    cat("Genes per bootstrap:", floor(length(gene_list) * subsample_fraction), "\n\n")
    
    # Check overlap with Pfam families
    pfam_genes <- unique(term2gene$gene_symbol)
    genes_in_pfam <- sum(gene_list %in% pfam_genes)
    cat("Genes mapping to Pfam families:", genes_in_pfam, "/", length(gene_list), "\n\n")
    
    if (genes_in_pfam < 5) {
        cat("WARNING: Too few genes map to Pfam families for meaningful analysis.\n")
        return(NULL)
    }
    
    set.seed(seed)
    subsample_size <- floor(length(gene_list) * subsample_fraction)
    
    # Storage for bootstrap results
    bootstrap_results <- list()
    
    cat("Running bootstrap iterations:\n")
    pb <- txtProgressBar(min = 0, max = n_bootstrap, style = 3)
    
    for (i in 1:n_bootstrap) {
        # Subsample genes
        sampled_genes <- sample(gene_list, subsample_size, replace = FALSE)
        
        # Run ORA
        result <- run_ora_single(
            gene_list = sampled_genes,
            universe = universe,
            term2gene = term2gene,
            p_cutoff = p_cutoff,
            q_cutoff = q_cutoff,
            min_gs_size = min_gs_size,
            max_gs_size = max_gs_size
        )
        
        if (!is.null(result)) {
            result$bootstrap_iter <- i
            bootstrap_results[[i]] <- result
        }
        
        setTxtProgressBar(pb, i)
    }
    close(pb)
    
    # Combine all bootstrap results
    if (length(bootstrap_results) == 0) {
        cat("\nNo enrichments found in any bootstrap iteration.\n")
        return(NULL)
    }
    
    all_bootstrap <- bind_rows(bootstrap_results)
    
    cat("\nSuccessful bootstrap iterations:", length(bootstrap_results), "/", n_bootstrap, "\n")
    

    # Aggregate bootstrap results

    
    aggregated <- all_bootstrap %>%
        group_by(ID) %>%
        summarise(
            # Stability: how often does this family appear?
            n_appearances = n(),
            stability = n() / n_bootstrap,
            
            # P-value statistics
            mean_pvalue = mean(pvalue, na.rm = TRUE),
            median_pvalue = median(pvalue, na.rm = TRUE),
            sd_pvalue = sd(pvalue, na.rm = TRUE),
            min_pvalue = min(pvalue, na.rm = TRUE),
            max_pvalue = max(pvalue, na.rm = TRUE),
            
            # Adjusted p-value statistics
            mean_padj = mean(p.adjust, na.rm = TRUE),
            median_padj = median(p.adjust, na.rm = TRUE),
            
            # Fold enrichment statistics
            mean_fold_enrichment = mean(fold_enrichment, na.rm = TRUE),
            median_fold_enrichment = median(fold_enrichment, na.rm = TRUE),
            sd_fold_enrichment = sd(fold_enrichment, na.rm = TRUE),
            
            # Gene count statistics
            mean_gene_count = mean(Count, na.rm = TRUE),
            median_gene_count = median(Count, na.rm = TRUE),
            
            .groups = "drop"
        ) %>%
        arrange(desc(stability), median_pvalue)
    
    # Add description column (Pfam IDs are already clean, just copy)
    aggregated <- aggregated %>%
        mutate(description = ID) %>%
        relocate(description, .after = ID)
    
    # ----------------------
    # Summary statistics
    # --------------------
    
    cat("\n", paste(rep("-", 50), collapse = ""), "\n")
    cat("BOOTSTRAP SUMMARY\n")
    cat(paste(rep("-", 50), collapse = ""), "\n\n")
    
    cat("Total unique Pfam families detected:", nrow(aggregated), "\n")
    cat("Pfam families in 100% of bootstraps:", sum(aggregated$stability == 1), "\n")
    cat("Pfam families in >90% of bootstraps:", sum(aggregated$stability > 0.9), "\n")
    cat("Pfam families in >75% of bootstraps:", sum(aggregated$stability > 0.75), "\n")
    cat("Pfam families in >50% of bootstraps:", sum(aggregated$stability > 0.5), "\n")
    
    # Identify high-confidence Pfam families (stable + significant)
    high_conf <- aggregated %>%
        filter(stability > 0.5 & median_padj < p_cutoff)
    
    cat("\nHigh-confidence Pfam families (stability >50% & median padj <", p_cutoff, "):",
        nrow(high_conf), "\n")
    
    return(list(
        aggregated = aggregated,
        high_confidence = high_conf,
        all_bootstrap = all_bootstrap,
        params = list(
            n_bootstrap = n_bootstrap,
            subsample_fraction = subsample_fraction,
            p_cutoff = p_cutoff,
            q_cutoff = q_cutoff,
            n_input_genes = length(gene_list),
            n_genes_in_pfam = genes_in_pfam
        )
    ))
}

# ============================================================================
# VISUALIZATION
# ============================================================================

plot_bootstrap_stability <- function(bootstrap_results, output_file, top_n = 25) {
    
    if (is.null(bootstrap_results) || nrow(bootstrap_results$aggregated) == 0) {
        cat("No results to plot.\n")
        return(NULL)
    }
    
    plot_data <- bootstrap_results$aggregated %>%
        slice_head(n = top_n) %>%
        mutate(
            description = factor(description, levels = rev(description)),
            sig_category = case_when(
                median_padj < 0.01 ~ "p < 0.01",
                median_padj < 0.05 ~ "p < 0.05",
                median_padj < 0.1 ~ "p < 0.1",
                TRUE ~ "p >= 0.1"
            )
        )
    
    p <- ggplot(plot_data, aes(x = stability, y = description)) +
        geom_segment(aes(x = 0, xend = stability, yend = description),
                     color = "gray70", linewidth = 0.5) +
        geom_point(aes(size = mean_fold_enrichment, color = sig_category)) +
        scale_color_manual(
            values = c("p < 0.01" = "#d62728",
                       "p < 0.05" = "#ff7f0e",
                       "p < 0.1" = "#2ca02c",
                       "p >= 0.1" = "#7f7f7f"),
            name = "Median adj. p-value"
        ) +
        scale_size_continuous(name = "Mean Fold\nEnrichment", range = c(2, 8)) +
        scale_x_continuous(labels = scales::percent, limits = c(0, 1.05)) +
        labs(
            x = "Bootstrap Stability (% of iterations)",
            y = NULL,
            title = paste("Top", top_n, "Pfam Families by Bootstrap Stability"),
            subtitle = paste0("Based on ", bootstrap_results$params$n_bootstrap,
                              " bootstrap iterations (",
                              bootstrap_results$params$subsample_fraction * 100,
                              "% subsampling)")
        ) +
        theme_bw() +
        theme(
            axis.text.y = element_text(size = 9),
            legend.position = "right",
            plot.title = element_text(face = "bold")
        )
    
    ggsave(output_file, p, width = 12, height = 10, dpi = 150)
    cat("Plot saved to:", output_file, "\n")
    
    return(p)
}

# ============================================================================
# MAIN EXECUTION
# ============================================================================

main <- function() {

    output_dir <- "~/work/gene_level/pfam/"
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    
    cat("\n", paste(rep("=", 70), collapse = ""), "\n")
    cat("BOOTSTRAPPED ORA ENRICHMENT: CORE GENES - PFAM FAMILIES\n")
    cat(paste(rep("=", 70), collapse = ""), "\n\n")
    


    # geometric core genes
    core_df <- read.csv("~/work/gene_level/bootstrap_geometric_gene_stability.csv", header = TRUE, stringsAsFactors = FALSE)

    # custom scoring core genes
    #core_df <- read.csv("~/work/gene_level/bootstrap_gene_stability.csv", header = TRUE, stringsAsFactors = FALSE)

    # core genes list
    n_genes <- min(1000, nrow(core_df))
    core_df_final <- core_df[1:n_genes, ]
    core_genes <- core_df_final$gene_id

    # Load universe
    cat("\nLoading universe from full dataset...\n")
    df <- read.csv("~/work/data/final_dataset.csv", header = TRUE, stringsAsFactors = FALSE)
    df <- df[is.finite(df$log2FoldChange) & !is.na(df$gene_id) & df$gene_id != "", ]
    universe <- unique(df$gene_id)
    cat("Universe size:", length(universe), "genes\n")
    
    # Load Pfam families for universe
    cat("\nLoading Pfam families...\n")
    term2gene <- load_pfam_families(
        universe = universe, 
        pfam_type = PFAM_TYPE,
        cache_file = PFAM_CACHE_FILE
    )
    cat("Loaded", length(unique(term2gene$gs_name)), "Pfam families\n\n")
    
    # -------------------------------------------------------------------------
    # Core Genes Analysis
    # -------------------------------------------------------------------------
    
    # Bootstrapped ORA
    core_bootstrap <- run_ora_bootstrap(
        gene_list = core_genes,
        universe = universe,
        term2gene = term2gene,
        n_bootstrap = N_BOOTSTRAP,
        subsample_fraction = SUBSAMPLE_FRACTION,
        p_cutoff = CORE_P_CUTOFF,
        q_cutoff = CORE_Q_CUTOFF,
        min_gs_size = 10,
        max_gs_size = 500,
        analysis_name = "Core Genes - Pfam Families",
        seed = SET_SEED
    )
    
    # -------------------------------------------------------------------------
    # Save results
    # -------------------------------------------------------------------------
    
    cat("\n", paste(rep("=", 70), collapse = ""), "\n")
    cat("SAVING RESULTS\n")
    cat(paste(rep("=", 70), collapse = ""), "\n\n")
    
    if (!is.null(core_bootstrap)) {
        write.csv(core_bootstrap$aggregated,
                  paste0(output_dir, "geometric_core_genes_pfam_bootstrap_aggregated.csv"),
                  row.names = FALSE)
        write.csv(core_bootstrap$high_confidence,
                  paste0(output_dir, "geometric_core_genes_pfam_bootstrap_high_confidence.csv"),
                  row.names = FALSE)
        cat("Saved: core_genes_pfam_bootstrap_aggregated.csv\n")
        cat("Saved: core_genes_pfam_bootstrap_high_confidence.csv\n")
    }
    
    # -------------------------------------------------------------------------
    # Visualizations
    # -------------------------------------------------------------------------
    
    cat("\nCreating visualizations...\n")
    
    if (!is.null(core_bootstrap)) {
        plot_bootstrap_stability(
            core_bootstrap,
            paste0(output_dir, "geometric_core_genes_pfam_bootstrap_stability.png"),
            top_n = 25
        )
    }
    
    # -------------------------------------------------------------------------
    # Print top results
    # -------------------------------------------------------------------------
    
    cat("\n", paste(rep("=", 70), collapse = ""), "\n")
    cat("TOP STABLE ENRICHED PFAM FAMILIES\n")
    cat(paste(rep("=", 70), collapse = ""), "\n")
    
    if (!is.null(core_bootstrap) && nrow(core_bootstrap$high_confidence) > 0) {
        cat("\nCore Genes - High Confidence (stable + significant):\n")
        print(
            core_bootstrap$high_confidence %>%
                dplyr::select(description, stability, median_padj, mean_fold_enrichment) %>%
                head(15) %>%
                as.data.frame()
        )
    }
    
    cat("\n", paste(rep("=", 70), collapse = ""), "\n")
    cat("ANALYSIS COMPLETE\n")
    cat(paste(rep("=", 70), collapse = ""), "\n")
    
    # Return results
    return(list(
        core_bootstrap = core_bootstrap
    ))
}

# executeion
results <- main()
