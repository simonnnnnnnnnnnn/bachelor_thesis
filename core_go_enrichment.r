
library(clusterProfiler)
library(msigdbr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(GO.db)



# Output directory
#OUTPUT_DIR <- "~/work/go/core_enrichment/"
#dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Bootstrap parameters
N_BOOTSTRAP <- 30
SUBSAMPLE_FRACTION <- 0.8
SET_SEED <- 42

# Thresholds
CORE_P_CUTOFF <- 0.05
CORE_Q_CUTOFF <- 0.1
HUB_P_CUTOFF <- 0.1
HUB_Q_CUTOFF <- 0.2


GO_LEVEL <- 3

###################
# get GO:BP Terms #
###################

load_go_bp_level <- function(go_level = 3) {
    
    cat("Loading GO:BP terms at level", go_level, "...\n")
    
    # Get GO:BP terms from msigdbr
    msigdb <- msigdbr(species = "Homo sapiens", category = "C5", 
                      subcollection = "GO:BP")
    
    # Extract GO IDs from gs_exact_source
    msigdb$go_id <- gsub(".*?(GO:\\d+).*", "\\1", msigdb$gs_exact_source)
    
    # Remove rows where GO ID extraction failed
    msigdb <- msigdb %>% filter(grepl("^GO:\\d+$", go_id))
    
    cat("  Total GO:BP terms in msigdbr:", length(unique(msigdb$go_id)), "\n")
    
    # Get GO levels from GO.db
    go_level_map <- as.list(GO.db::GOBPANCESTOR)
    
    # Get unique GO IDs
    go_ids <- unique(msigdb$go_id)
    
    # Calculate levels for GO terms
    cat("  Calculating GO term levels...\n")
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
    
    cat("  GO terms at level", go_level, ":", length(target_go_ids), "\n")
    
    # Filter msigdb for these GO IDs
    msigdb_filtered <- msigdb %>%
        filter(go_id %in% target_go_ids)
    
    # Create TERM2GENE format for enricher and other methods
    term2gene <- msigdb_filtered %>% dplyr::select(gs_name, gene_symbol)
    
    cat("  Gene sets for ORA:", length(unique(term2gene$gs_name)), "\n")
    
    return(term2gene)
}


# single run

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
    
    # Check overlap with GO terms
    go_genes <- unique(term2gene$gene_symbol)
    genes_in_go <- sum(gene_list %in% go_genes)
    cat("Genes mapping to GO terms:", genes_in_go, "/", length(gene_list), "\n\n")
    
    if (genes_in_go < 5) {
        cat("WARNING: Too few genes map to GO terms for meaningful analysis.\n")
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
    

    # Aggregate bootstrap results --> this time actual bootstrap

    
    aggregated <- all_bootstrap %>%
        group_by(ID) %>%
        summarise(
            # Stability: how often does this term appear?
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
    
    # Add clean GO term names (remove GOBP_ prefix and replace underscores)
    aggregated <- aggregated %>%
        mutate(
            description = gsub("^GOBP_", "", ID),
            description = gsub("_", " ", description),
            description = tolower(description),
            description = tools::toTitleCase(description)
        ) %>%
        relocate(description, .after = ID)
    
    # -------------------------------------------------------------------------
    # Summary statistics
    # -------------------------------------------------------------------------
    
    cat("\n", paste(rep("-", 50), collapse = ""), "\n")
    cat("BOOTSTRAP SUMMARY\n")
    cat(paste(rep("-", 50), collapse = ""), "\n\n")
    
    cat("Total unique GO terms detected:", nrow(aggregated), "\n")
    cat("GO terms in 100% of bootstraps:", sum(aggregated$stability == 1), "\n")
    cat("GO terms in >90% of bootstraps:", sum(aggregated$stability > 0.9), "\n")
    cat("GO terms in >75% of bootstraps:", sum(aggregated$stability > 0.75), "\n")
    cat("GO terms in >50% of bootstraps:", sum(aggregated$stability > 0.5), "\n")
    
    # Identify high-confidence GO terms (stable + significant)
    high_conf <- aggregated %>%
        filter(stability > 0.5 & median_padj < p_cutoff)
    
    cat("\nHigh-confidence GO terms (stability >50% & median padj <", p_cutoff, "):",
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
            n_genes_in_go = genes_in_go
        )
    ))
}

# visualization part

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
            title = paste("Top", top_n, "GO:BP Terms (Level 3) by Bootstrap Stability"),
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

# execution section

main <- function() {

    output_dir <- "~/work/gene_level/go/"
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    
    cat("\n", paste(rep("=", 70), collapse = ""), "\n")
    cat("BOOTSTRAPPED ORA ENRICHMENT: CORE GENES - GO:BP LEVEL", GO_LEVEL, "\n")
    cat(paste(rep("=", 70), collapse = ""), "\n\n")
    
    # Load GO:BP terms at specified level
    term2gene <- load_go_bp_level(go_level = GO_LEVEL)
    cat("Loaded", length(unique(term2gene$gs_name)), "GO:BP gene sets\n\n")
    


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
    

    
    # bootstrapped ORA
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
        analysis_name = "Core Genes - GO:BP Level 3",
        seed = SET_SEED
    )
    

    
    cat("\n", paste(rep("=", 70), collapse = ""), "\n")
    cat("SAVING RESULTS\n")
    cat(paste(rep("=", 70), collapse = ""), "\n\n")
    
    if (!is.null(core_bootstrap)) {
        write.csv(core_bootstrap$aggregated,
                  paste0(output_dir, "geometric_core_genes_go_bp_level3_bootstrap_aggregated.csv"),
                  row.names = FALSE)
        write.csv(core_bootstrap$high_confidence,
                  paste0(output_dir, "geometric_core_genes_go_bp_level3_bootstrap_high_confidence.csv"),
                  row.names = FALSE)
        cat("Saved: core_genes_go_bp_level3_bootstrap_aggregated.csv\n")
        cat("Saved: core_genes_go_bp_level3_bootstrap_high_confidence.csv\n")
    }
    

    
    cat("\nCreating visualizations...\n")
    
    if (!is.null(core_bootstrap)) {
        plot_bootstrap_stability(
            core_bootstrap,
            paste0(output_dir, "geometric_core_genes_go_bp_level3_bootstrap_stability.png"),
            top_n = 25
        )
    }
    

    
    cat("\n", paste(rep("=", 70), collapse = ""), "\n")
    cat("TOP STABLE ENRICHED GO:BP TERMS (LEVEL 3)\n")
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

# execution section

results <- main()
