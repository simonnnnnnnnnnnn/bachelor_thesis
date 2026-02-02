library(dplyr)
library(readr)
library(ggplot2)
library(tibble)

# Set seed for reproducibility
set.seed(42)

# Read in and filter
df <- read.csv("~/work/data/final_dataset.csv", header = TRUE, stringsAsFactors = FALSE)

df <- df[is.finite(df$log2FoldChange) & !is.na(df$gene_id) & df$gene_id != "", ]

#######################################################################################
### perturbation TLE has many duplicate genes, that massively distorts the analysis ###
#######################################################################################

# Get rid of duplicate genes in TLE (and everywhere else)
# Keep copy with the highest abs logFC
df <- df %>% 
    group_by(gene_id, dataset_id) %>% 
    slice_max(order_by = abs(log2FoldChange), n = 1, with_ties = FALSE) %>% 
    ungroup()

# Only keep the full dataset (no outlier removal for now)
# sig_df <- df



#################################
### better filtering strategy ###
#################################

min_datasets_per_gene <- 5  

# Count how many datasets each gene appears in
gene_dataset_counts <- df %>%
    group_by(gene_id) %>%
    summarise(n_datasets = n_distinct(dataset_id), .groups = 'drop')

genes_to_keep <- gene_dataset_counts$gene_id[gene_dataset_counts$n_datasets >= min_datasets_per_gene]
sig_df <- df %>% filter(gene_id %in% genes_to_keep)

########################################
### BOOTSTRAP CROSS VALIDATION SETUP ###
########################################

# Get all unique datasets
unique_datasets <- unique(sig_df$dataset_id)
n_datasets <- length(unique_datasets)

cat(sprintf("Total unique datasets: %d\n", n_datasets))
cat(sprintf("Total rows in dataset: %d\n", nrow(sig_df)))

# Bootstrap parameters
n_iterations <- 100
subset_size <- round(n_datasets * 0.8)  # 80% of datasets per iteration, 97 or 99, probably 99

cat(sprintf("\nGenerating %d bootstrap iterations, each with %d datasets (~80%%)\n", 
            n_iterations, subset_size))

# Pre-generate all bootstrap samples
bootstrap_samples <- list()
for (i in 1:n_iterations) {
    bootstrap_samples[[i]] <- sample(unique_datasets, subset_size, replace = FALSE)
}

##################################################
### CUSTOM SCORING FUNCTION (geometric method) ###
##################################################

make_scores <- function(df) {
    # geometric version
    genes <- unique(df$gene_id) 

    # make list with gene vectors: a vector holds all logFCs for one gene_id
    gene_list <- df %>%
        group_by(gene_id) %>%
        summarise(logFC = list(log2FoldChange), .groups = 'drop') %>%
        tibble::deframe()

    # now a second list with the core genes:
    temp <- gene_list

    for (i in 1:length(temp)){
        numerator <- sum(abs(temp[[i]]))
        denominator <- sqrt(length(temp[[i]]))
        res <- numerator / denominator
        temp[[i]] <- res
    }

    core_list <- temp # rename

    core_df <- data.frame(
        gene_id = names(core_list),
        score = unlist(core_list)
    ) %>%
        arrange(desc(score))

    return(core_df)
}

###############################
### Stability analysis loop ###
###############################

# Initialize storage for results
all_genes_ranks <- list()


for (iteration in 1:n_iterations) {
    
    cat(sprintf("Processing Iteration %d/%d...\n", iteration, n_iterations))
    start_time <- Sys.time()
    
    # Select datasets for this iteration
    selected_datasets <- bootstrap_samples[[iteration]]
    
    # Subset the data to only include selected datasets
    iteration_df <- sig_df[sig_df$dataset_id %in% selected_datasets, ]
    
    cat(sprintf("  - Datasets: %d/%d (%.1f%%)\n", 
                length(selected_datasets), n_datasets, 
                100 * length(selected_datasets) / n_datasets))
    cat(sprintf("  - Rows: %d/%d (%.1f%%)\n", 
                nrow(iteration_df), nrow(sig_df), 
                100 * nrow(iteration_df) / nrow(sig_df)))
    
    # Calculate scores on this bootstrap sample
    tryCatch({
        iteration_scores <- make_scores(iteration_df)
        
        # Add iteration and rank information
        iteration_scores$iteration <- iteration
        iteration_scores$rank <- 1:nrow(iteration_scores)
        
        # Store results
        all_genes_ranks[[iteration]] <- iteration_scores[, c("gene_id", "iteration", "score", "rank")]
        
        end_time <- Sys.time()
        elapsed <- difftime(end_time, start_time, units = "secs")
        
        cat(sprintf("  - Completed in %.1f seconds\n", elapsed))
        cat(sprintf("  - Genes scored: %d\n", nrow(iteration_scores)))
        
        # Show top 5 genes for this iteration
        cat("  - Top 5 genes:\n")
        top5 <- head(iteration_scores[, c("gene_id", "score", "rank")], 5)
        for (j in 1:nrow(top5)) {
            cat(sprintf("    %d. %s (score: %.2f)\n", 
                       j, top5$gene_id[j], top5$score[j]))
        }
        
    }, error = function(e) {
        cat(sprintf("  - ERROR in iteration %d: %s\n", iteration, e$message))
        all_genes_ranks[[iteration]] <- NULL
    })
    
    cat("\n")
}

###########################################
### AGGREGATE RESULTS ACROSS ITERATIONS ###
###########################################

# that makes the output a lot more readable
cat(rep("=", 70), "\n", sep = "")
cat("binding resuklts from all iterations\n")
cat(rep("=", 70), "\n\n", sep = "")

# Combine all iteration rankings
all_ranks_df <- do.call(rbind, all_genes_ranks)

cat(sprintf("Total result rows: %d\n", nrow(all_ranks_df)))

# Calculate stability metrics for each gene
gene_stability <- all_ranks_df %>%
    group_by(gene_id) %>%
    summarise(
        num_iterations_present = n(),
        mean_rank = mean(rank),
        sd_rank = sd(rank),
        mean_score = mean(score),
        sd_score = sd(score),
        min_rank = min(rank),
        max_rank = max(rank),
        pct_iterations = 100 * n() / n_iterations,
        .groups = 'drop'
    ) %>%
    arrange((mean_rank))

cat("\n", rep("=", 70), "\n", sep = "")
cat("BOOTSTRAP CROSS-VALIDATION SUMMARY\n")
cat(rep("=", 70), "\n\n", sep = "")

cat(sprintf("Total genes analyzed: %d\n", nrow(gene_stability)))
cat(sprintf("Genes present in all %d iterations: %d\n", 
            n_iterations, sum(gene_stability$num_iterations_present == n_iterations)))
cat(sprintf("Genes present in >75%% of iterations: %d\n", 
            sum(gene_stability$pct_iterations > 75)))
cat(sprintf("Genes present in >50%% of iterations: %d\n", 
            sum(gene_stability$pct_iterations > 50)))

cat("\nTop 20 most stable genes (by mean rank):\n")
print(head(gene_stability, 20))

######################################
### FINAL MODEL: TRAIN ON ALL DATA ### again no longer needed
######################################

cat("\n", rep("=", 70), "\n", sep = "")
cat("FINAL MODEL (trained on all data)\n")
cat(rep("=", 70), "\n", sep = "")

final_scores <- make_scores(sig_df)
cat("\nTop 20 genes from final model:\n")
print(head(final_scores, 20))

######################
### EXPORT RESULTS ###
######################

cat("\n", rep("=", 70), "\n", sep = "")
cat("SAVING RESULTS\n")
cat(rep("=", 70), "\n\n", sep = "")

# Export bootstrap stability summary
readr::write_csv(gene_stability, "~/work/gene_level/bootstrap_geometric_gene_stability.csv")
cat("Bootstrap stability results saved\n")

# # Export final model scores
# readr::write_csv(final_scores, "~/work/gene_level/bootstrap_geometric_final_scores.csv")
# cat("Final model scores saved\n")

# Export all individual iteration results for detailed analysis
readr::write_csv(all_ranks_df, "~/work/gene_level/bootstrap_geometric_all_iterations.csv")
cat("All iteration results saved\n")

# Save bootstrap sample assignments for reproducibility
bootstrap_info <- data.frame(
    iteration = 1:n_iterations,
    n_datasets = sapply(bootstrap_samples, length),
    datasets = sapply(bootstrap_samples, function(x) paste(x, collapse = ";"))
)
readr::write_csv(bootstrap_info, "~/work/gene_level/bootstrap_geometric_sample_assignments.csv")
cat("Bootstrap sample assignments saved\n")

###########################
### VISUALIZE STABILITY ###
###########################

cat("\n", rep("=", 70), "\n", sep = "")
cat("GENERATING VISUALIZATIONS\n")
cat(rep("=", 70), "\n\n", sep = "")

# Plot 1: Rank stability for top genes across iterations
top_genes <- gene_stability$gene_id[1:20]
top_genes_ranks <- all_ranks_df[all_ranks_df$gene_id %in% top_genes, ]
    
p1 <- ggplot(top_genes_ranks, aes(x = iteration, y = rank, group = gene_id, color = gene_id)) +
    geom_line(alpha = 0.6) +
    geom_point(size = 0.8, alpha = 0.6) +
    scale_y_reverse() +
    labs(title = "Rank Stability Across Bootstrap Iterations (Top 20 Genes)",
        subtitle = paste0(n_iterations, " iterations, ", subset_size, " datasets per iteration (~80%)"),
        x = "Bootstrap Iteration", y = "Rank", color = "Gene ID") +
    theme_minimal() +
    theme(legend.position = "right",
          legend.text = element_text(size = 8))
    
ggsave("~/work/gene_level/bootstrap_geometric_rank_stability.png", p1, width = 14, height = 8, dpi = 300)
cat("Rank stability plot saved\n")

# Plot 2: Distribution of mean ranks vs standard deviation
p2 <- ggplot(gene_stability, aes(x = mean_rank, y = sd_rank)) +
    geom_point(aes(color = pct_iterations, size = mean_score), alpha = 0.6) +
    geom_text(data = head(gene_stability, 15), 
              aes(label = gene_id), 
              size = 3, hjust = -0.1, vjust = 0.5) +
    scale_color_viridis_c(option = "plasma", name = "% Iterations\nPresent") +
    scale_size_continuous(name = "Mean Score", range = c(1, 5)) +
    scale_x_log10() +
    scale_y_log10() +
    labs(title = "Gene Stability: Mean Rank vs Rank Variability",
         subtitle = "Top 15 genes labeled",
         x = "Mean Rank (log scale)", 
         y = "Standard Deviation of Rank (log scale)") +
    theme_minimal() +
    theme(legend.position = "right")

ggsave("~/work/gene_level/bootstrap_geometric_stability_scatter.png", p2, width = 12, height = 8, dpi = 300)
cat("Stability scatter plot saved\n")

# Plot 3: Presence frequency histogram
p3 <- ggplot(gene_stability, aes(x = pct_iterations)) +
    geom_histogram(bins = 50, fill = "#2c7fb8", color = "white") +
    geom_vline(xintercept = c(50, 75, 100), linetype = "dashed", color = "red", alpha = 0.5) +
    labs(title = "Gene Presence Across Bootstrap Iterations",
         subtitle = paste0("Dashed lines: 50%, 75%, and 100% presence"),
         x = "% of Iterations Gene Appears In",
         y = "Number of Genes") +
    theme_minimal()

ggsave("~/work/gene_level/bootstrap_geometric_presence_histogram.png", p3, width = 10, height = 6, dpi = 300)
cat("Presence histogram saved\n")

##########################################
### tissue perturbation stability plot ###
##########################################

cat("\nGenerating tissue-perturbation stability plots...\n")

# Get top 10 genes
top_10_genes <- gene_stability$gene_id[1:10]

# Filter original data for top 10 genes only
top_10_data <- sig_df %>%
    filter(gene_id %in% top_10_genes) %>%
    select(gene_id, tissue, perturbation, log2FoldChange)

# Calculate metrics for each gene-tissue-perturbation combination
combination_metrics <- top_10_data %>%
    group_by(gene_id, tissue, perturbation) %>%
    summarise(
        n_observations = n(),
        mean_logFC = mean(log2FoldChange),
        abs_mean_logFC = abs(mean(log2FoldChange)),
        median_abs_logFC = median(abs(log2FoldChange)),
        .groups = "drop"
    ) %>%
    mutate(
        combination = paste(tissue, perturbation, sep = "_"),
        direction = ifelse(mean_logFC > 0, "Up", "Down")
    )

# Order genes by their stability rank
combination_metrics$gene_id <- factor(combination_metrics$gene_id, 
                                      levels = top_10_genes)

# better label combining tissue and perturbation
combination_metrics <- combination_metrics %>%
    arrange(gene_id, tissue, perturbation)

# Count how many combinations each gene appears in
gene_combination_counts <- combination_metrics %>%
    group_by(gene_id) %>%
    summarise(n_combinations = n(), .groups = "drop")

cat("\nNumber of tissue-perturbation combinations per top 10 gene:\n")
print(gene_combination_counts)

# Create detailed plot with tiles and points
p4 <- ggplot(combination_metrics, aes(x = combination, y = gene_id)) +
    geom_tile(aes(fill = abs_mean_logFC), color = "white", linewidth = 0.5) +
    geom_point(aes(shape = direction, size = n_observations), alpha = 0.7) +
    scale_fill_gradient2(
        low = "#f7f7f7", 
        high = "#d73027",
        mid = "#fee090",
        midpoint = median(combination_metrics$abs_mean_logFC),
        name = "Abs Mean\nlog2FC"
    ) +
    scale_shape_manual(
        values = c("Up" = 24, "Down" = 25),
        name = "Direction"
    ) +
    scale_size_continuous(
        range = c(2, 6),
        name = "N obs"
    ) +
    labs(
        title = "Top 10 Stable Genes: Presence and Effect Across Tissue-Perturbation Combinations",
        subtitle = "Color intensity = absolute mean log2FC | Triangle direction = up/down regulation | Size = number of observations",
        x = "Tissue-Perturbation Combination",
        y = "Gene ID (ordered by bootstrap stability rank)"
    ) +
    theme_minimal() +
    theme(
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8),
        axis.text.y = element_text(size = 10),
        legend.position = "right",
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 9, color = "gray30")
    )

ggsave("~/work/gene_level/bootstrap_top10_geometric_tissue_perturbation_stability.png", 
       p4, width = 16, height = 8, dpi = 300)
cat("Tissue-perturbation stability plot saved\n")

# Create simpler heatmap version
p5 <- ggplot(combination_metrics, aes(x = combination, y = gene_id)) +
    geom_tile(aes(fill = median_abs_logFC), color = "white", linewidth = 0.5) +
    scale_fill_viridis_c(
        option = "plasma",
        name = "Median Abs\nlog2FC"
    ) +
    labs(
        title = "Top 10 Stable Genes: Effect Size Across Tissue-Perturbation Combinations",
        subtitle = "Genes ranked by bootstrap stability",
        x = "Tissue-Perturbation Combination",
        y = "Gene ID (ordered by bootstrap stability rank)"
    ) +
    theme_minimal() +
    theme(
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8),
        axis.text.y = element_text(size = 10),
        legend.position = "right",
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 12)
    )

ggsave("~/work/gene_level/bootstrap_top10_geometric_tissue_perturbation_heatmap.png", 
       p5, width = 16, height = 8, dpi = 300)
cat("Tissue-perturbation heatmap saved\n")

# Export the combination metrics for further analysis
readr::write_csv(combination_metrics, 
                "~/work/gene_level/bootstrap_top10_geometric_combination_metrics.csv")
cat("Combination metrics saved\n")


print("done")
