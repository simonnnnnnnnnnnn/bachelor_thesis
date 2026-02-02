

library(clusterProfiler)
library(msigdbr)
library(dplyr)
library(tidyr)
library(ggplot2)



# File paths - adjust these to your actual file locations
# CORE_GENES_FILE <- "~/work/data/core_genes.csv"
# HUB_GENES_FILE <- "~/work/data/hub_genes.csv"
# UNIVERSE_FILE <- "~/work/data/improved_dataset.csv"

# Output directory
#OUTPUT_DIR <- "~/work/kegg/core_enrichment/"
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

# ============================================================================
# LOAD KEGG PATHWAYS
# ============================================================================

load_kegg_pathways <- function() {
    msigdb <- msigdbr(
        species = "Homo sapiens",
        category = "C2",
        subcollection = "CP:KEGG_MEDICUS"
    )
    term2gene <- msigdb %>% dplyr::select(gs_name, gene_symbol)
    return(term2gene)
}

# ============================================================================
# SINGLE ORA RUN (INTERNAL)
# ============================================================================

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

# ============================================================================
# BOOTSTRAPPED ORA
# ============================================================================

run_ora_bootstrap <- function(
    gene_list,
    universe,
    term2gene,
    n_bootstrap = 100,
    subsample_fraction = 0.8,
    p_cutoff = 0.1,
    #p_cutoff = 0.05,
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
    
    # Check overlap with pathways
    pathway_genes <- unique(term2gene$gene_symbol)
    genes_in_pathways <- sum(gene_list %in% pathway_genes)
    cat("Genes mapping to KEGG pathways:", genes_in_pathways, "/", length(gene_list), "\n\n")
    
    if (genes_in_pathways < 5) {
        cat("WARNING: Too few genes map to pathways for meaningful analysis.\n")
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
    
    # -------------------------------------------------------------------------
    # Aggregate bootstrap results
    # -------------------------------------------------------------------------
    
    aggregated <- all_bootstrap %>%
        group_by(ID) %>%
        summarise(
            # Stability: how often does this pathway appear?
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
    
    # Add clean pathway names
    aggregated <- aggregated %>%
        mutate(
            description = gsub("KEGG_MEDICUS_", "", ID),
            description = gsub("_", " ", description)
        ) %>%
        relocate(description, .after = ID)
    
    # -------------------------------------------------------------------------
    # Summary statistics
    # -------------------------------------------------------------------------
    
    cat("\n", paste(rep("-", 50), collapse = ""), "\n")
    cat("BOOTSTRAP SUMMARY\n")
    cat(paste(rep("-", 50), collapse = ""), "\n\n")
    
    cat("Total unique pathways detected:", nrow(aggregated), "\n")
    cat("Pathways in 100% of bootstraps:", sum(aggregated$stability == 1), "\n")
    cat("Pathways in >90% of bootstraps:", sum(aggregated$stability > 0.9), "\n")
    cat("Pathways in >75% of bootstraps:", sum(aggregated$stability > 0.75), "\n")
    cat("Pathways in >50% of bootstraps:", sum(aggregated$stability > 0.5), "\n")
    
    # Identify high-confidence pathways (stable + significant)
    high_conf <- aggregated %>%
        filter(stability > 0.3 & median_padj < p_cutoff)
    
    cat("\nHigh-confidence pathways (stability >50% & median padj <", p_cutoff, "):",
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
            n_genes_in_pathways = genes_in_pathways
        )
    ))
}

# ============================================================================
# RUN FULL ANALYSIS (NO BOOTSTRAP) FOR REFERENCE
# ============================================================================

# run_ora_full <- function(
#     gene_list,
#     universe,
#     term2gene,
#     p_cutoff = 0.05,
#     q_cutoff = 0.1,
#     min_gs_size = 10,
#     max_gs_size = 500,
#     analysis_name = "ORA"
# ) {
    
#     cat("\n", paste(rep("=", 70), collapse = ""), "\n")
#     cat(toupper(analysis_name), " - FULL GENE LIST\n", sep = "")
#     cat(paste(rep("=", 70), collapse = ""), "\n\n")
    
#     cat("Input gene list size:", length(gene_list), "\n")
#     cat("Universe size:", length(universe), "\n")
    
#     result <- run_ora_single(
#         gene_list = gene_list,
#         universe = universe,
#         term2gene = term2gene,
#         p_cutoff = p_cutoff,
#         q_cutoff = q_cutoff,
#         min_gs_size = min_gs_size,
#         max_gs_size = max_gs_size
#     )
    
#     if (is.null(result)) {
#         cat("No enrichments found.\n")
#         return(NULL)
#     }
    
#     # Standardize output
#     result <- result %>%
#         mutate(
#             description = gsub("KEGG_MEDICUS_", "", ID),
#             description = gsub("_", " ", description)
#         ) %>%
#         dplyr::select(
#             term_id = ID,
#             description,
#             p_value = pvalue,
#             p_adjusted = p.adjust,
#             q_value = qvalue,
#             fold_enrichment,
#             gene_count = Count,
#             bg_ratio = BgRatio,
#             gene_ids = geneID
#         ) %>%
#         arrange(p_adjusted)
    
#     cat("Pathways tested:", nrow(result), "\n")
#     cat("Significant (padj <", p_cutoff, "):", sum(result$p_adjusted < p_cutoff), "\n")
    
#     return(result)
# }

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
            title = paste("Top", top_n, "Pathways by Bootstrap Stability"),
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
# LOAD GENES HELPER
# ============================================================================

# load_gene_list <- function(filepath, verbose = TRUE) {
    
#     if (verbose) cat("Loading genes from:", filepath, "\n")
    
#     df <- read.csv(filepath, header = TRUE, stringsAsFactors = FALSE)
    
#     # Try common column names
#     gene_col <- NULL
#     for (col in c("gene_id", "gene_symbol", "gene", "Gene", "GENE", "symbol")) {
#         if (col %in% colnames(df)) {
#             gene_col <- col
#             break
#         }
#     }
    
#     if (is.null(gene_col)) {
#         # Assume first column
#         gene_col <- colnames(df)[1]
#         if (verbose) cat("  Using first column as gene IDs:", gene_col, "\n")
#     } else {
#         if (verbose) cat("  Found gene column:", gene_col, "\n")
#     }
    
#     genes <- unique(df[[gene_col]])
#     genes <- genes[!is.na(genes) & genes != ""]
    
#     if (verbose) cat("  Loaded", length(genes), "unique genes\n")
    
#     return(genes)
# }

# ============================================================================
# MAIN EXECUTION
# ============================================================================

main <- function() {

    output_dir <- "~/work/gene_level/kegg/"
    
    cat("\n", paste(rep("=", 70), collapse = ""), "\n")
    cat("BOOTSTRAPPED ORA ENRICHMENT: CORE AND HUB GENES\n")
    cat(paste(rep("=", 70), collapse = ""), "\n\n")
    
    # Load KEGG pathways
    cat("Loading KEGG pathways...\n")
    term2gene <- load_kegg_pathways()
    cat("Loaded", length(unique(term2gene$gs_name)), "pathways\n\n")
    
    # -------------------------------------------------------------------------
    # Load gene lists
    # -------------------------------------------------------------------------

    # geometric core genes
    core_df <- core_df <- read.csv("~/work/gene_level/bootstrap_geometric_gene_stability.csv", header = TRUE, stringsAsFactors = FALSE)

    # custom scoring core genes
    #core_df <- core_df <- read.csv("~/work/gene_level/bootstrap_gene_stability.csv", header = TRUE, stringsAsFactors = FALSE)

    # core genes list
    n_genes <- min(1000, nrow(core_df))
    core_df_final <- core_df[1:n_genes, ]
    core_genes <- core_df_final$gene_id
    
    #core_genes <- load_gene_list(CORE_GENES_FILE)
    #hub_genes <- load_gene_list(HUB_GENES_FILE)


    # load hub genes
    
    # Load universe
    cat("\nLoading universe from full dataset...\n")
    df <- read.csv("~/work/data/final_dataset.csv", header = TRUE, stringsAsFactors = FALSE)
    df <- df[is.finite(df$log2FoldChange) & !is.na(df$gene_id) & df$gene_id != "", ]
    universe <- unique(df$gene_id)
    cat("Universe size:", length(universe), "genes\n")
    
    # -------------------------------------------------------------------------
    # Core Genes Analysis
    # -------------------------------------------------------------------------
    
    # Full ORA (for reference)
    # core_full <- run_ora_full(
    #     gene_list = core_genes,
    #     universe = universe,
    #     term2gene = term2gene,
    #     p_cutoff = CORE_P_CUTOFF,
    #     q_cutoff = CORE_Q_CUTOFF,
    #     min_gs_size = 10,
    #     max_gs_size = 500,
    #     analysis_name = "Core Genes"
    # )
    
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
        analysis_name = "Core Genes",
        seed = SET_SEED
    )
    
    # -------------------------------------------------------------------------
    # Hub Genes Analysis (lenient thresholds)
    # -------------------------------------------------------------------------
    
    # Full ORA
    # hub_full <- run_ora_full(
    #     gene_list = hub_genes,
    #     universe = universe,
    #     term2gene = term2gene,
    #     p_cutoff = HUB_P_CUTOFF,
    #     q_cutoff = HUB_Q_CUTOFF,
    #     min_gs_size = 5,
    #     max_gs_size = 500,
    #     analysis_name = "Hub Genes"
    # )
    
    # # Bootstrapped ORA
    # hub_bootstrap <- run_ora_bootstrap(
    #     gene_list = hub_genes,
    #     universe = universe,
    #     term2gene = term2gene,
    #     n_bootstrap = N_BOOTSTRAP,
    #     subsample_fraction = SUBSAMPLE_FRACTION,
    #     p_cutoff = HUB_P_CUTOFF,
    #     q_cutoff = HUB_Q_CUTOFF,
    #     min_gs_size = 5,
    #     max_gs_size = 500,
    #     analysis_name = "Hub Genes",
    #     seed = SET_SEED
    # )
    
    # -------------------------------------------------------------------------
    # Save results
    # -------------------------------------------------------------------------
    
    cat("\n", paste(rep("=", 70), collapse = ""), "\n")
    cat("SAVING RESULTS\n")
    cat(paste(rep("=", 70), collapse = ""), "\n\n")
    
    # Core genes
    # if (!is.null(core_full)) {
    #     write.csv(core_full,
    #               paste0(OUTPUT_DIR, "core_genes_ora_full.csv"),
    #               row.names = FALSE)
    #     cat("Saved: core_genes_ora_full.csv\n")
    # }
    
    if (!is.null(core_bootstrap)) {
        write.csv(core_bootstrap$aggregated,
                  paste0(output_dir, "geometric_core_genes_ora_bootstrap_aggregated.csv"),
                  row.names = FALSE)
        write.csv(core_bootstrap$high_confidence,
                  paste0(output_dir, "geometric_core_genes_ora_bootstrap_high_confidence_lowered.csv"),
                  row.names = FALSE)
        cat("Saved: core_genes_ora_bootstrap_aggregated.csv\n")
        cat("Saved: core_genes_ora_bootstrap_high_confidence_01.csv\n")
    }
    
    # Hub genes
    # if (!is.null(hub_full)) {
    #     write.csv(hub_full,
    #               paste0(OUTPUT_DIR, "hub_genes_ora_full.csv"),
    #               row.names = FALSE)
    #     cat("Saved: hub_genes_ora_full.csv\n")
    # }
    
    # if (!is.null(hub_bootstrap)) {
    #     write.csv(hub_bootstrap$aggregated,
    #               paste0(OUTPUT_DIR, "hub_genes_ora_bootstrap_aggregated.csv"),
    #               row.names = FALSE)
    #     write.csv(hub_bootstrap$high_confidence,
    #               paste0(OUTPUT_DIR, "hub_genes_ora_bootstrap_high_confidence.csv"),
    #               row.names = FALSE)
    #     cat("Saved: hub_genes_ora_bootstrap_aggregated.csv\n")
    #     cat("Saved: hub_genes_ora_bootstrap_high_confidence.csv\n")
    # }
    
    # -------------------------------------------------------------------------
    # Visualizations
    # -------------------------------------------------------------------------
    
    cat("\nCreating visualizations...\n")
    
    if (!is.null(core_bootstrap)) {
        plot_bootstrap_stability(
            core_bootstrap,
            paste0(output_dir, "core_genes_bootstrap_stability.png"),
            top_n = 25
        )
    }
    
    # if (!is.null(hub_bootstrap)) {
    #     plot_bootstrap_stability(
    #         hub_bootstrap,
    #         paste0(OUTPUT_DIR, "hub_genes_bootstrap_stability.png"),
    #         top_n = 25
    #     )
    # }
    
    # -------------------------------------------------------------------------
    # Print top results
    # -------------------------------------------------------------------------
    
    cat("\n", paste(rep("=", 70), collapse = ""), "\n")
    cat("TOP STABLE ENRICHED PATHWAYS\n")
    cat(paste(rep("=", 70), collapse = ""), "\n")
    
    if (!is.null(core_bootstrap) && nrow(core_bootstrap$high_confidence) > 0) {
        cat("\nCore Genes - High Confidence (stable + significant):\n")
        print(
            core_bootstrap$high_confidence %>%
                select(description, stability, median_padj, mean_fold_enrichment) %>%
                head(15) %>%
                as.data.frame()
        )
    }
    
    # if (!is.null(hub_bootstrap) && nrow(hub_bootstrap$high_confidence) > 0) {
    #     cat("\nHub Genes - High Confidence (stable + significant):\n")
    #     print(
    #         hub_bootstrap$high_confidence %>%
    #             select(description, stability, median_padj, mean_fold_enrichment) %>%
    #             head(15) %>%
    #             as.data.frame()
    #     )
    # }
    
    cat("\n", paste(rep("=", 70), collapse = ""), "\n")
    cat("ANALYSIS COMPLETE\n")
    cat(paste(rep("=", 70), collapse = ""), "\n")
    
    # Return results
    return(list(
        #core_full = core_full,
        core_bootstrap = core_bootstrap
        #hub_full = hub_full,
        #hub_bootstrap = hub_bootstrap
    ))
}

# ============================================================================
# RUN
# ============================================================================

results <- main()
