source("pfam_v2.r")


df <- read.csv("~/work/data/final_dataset.csv", header = TRUE, stringsAsFactors = FALSE)
df <- df[is.finite(df$log2FoldChange) & !is.na(df$gene_id) & df$gene_id != "", ]

# ============================================================================
# SEQUENTIAL CROSS-VALIDATION SETUP
# ============================================================================

set.seed(42)

# Get all unique tissue-perturbation combinations
# df$combo_id <- paste(df$tissue, df$perturbation, sep = "_")
# unique_combos <- unique(df$combo_id)
# n_combos <- length(unique_combos)

unique_datasets <- unique(df$dataset_id)
n_datasets <- length(unique_datasets)

cat(sprintf("Total unique tissue-perturbation combinations: %d\n", n_datasets))
cat(sprintf("Total rows in dataset: %d\n", nrow(df)))

# Generate 30 random subsets, each with ~80% of combinations
n_folds <- 10
subset_size <- round(n_datasets * 0.8)

cat(sprintf("\nGenerating %d folds, each with %d combinations (~80%%)\n", 
            n_folds, subset_size))

# Pre-generate all fold assignments
fold_assignments <- list()
for (i in 1:n_folds) {
    fold_assignments[[i]] <- sample(unique_datasets, subset_size, replace = FALSE)
}

# ============================================================================
# SEQUENTIAL PROCESSING OF EACH FOLD
# ============================================================================

# Initialize storage for results
all_results <- list()
all_high_conf <- list()

cat("\n" , rep("=", 70), "\n", sep = "")
cat("STARTING SEQUENTIAL CROSS-VALIDATION\n")
cat(rep("=", 70), "\n\n", sep = "")

for (fold_idx in 1:n_folds) {
    
    cat(sprintf("Processing Fold %d/%d...\n", fold_idx, n_folds))
    start_time <- Sys.time()
    
    # Select combinations for this fold
    selected_combos <- fold_assignments[[fold_idx]]
    
    # Subset the data to only include selected combinations
    df_fold <- df[df$dataset_id %in% selected_combos, ]
    
    cat(sprintf("  - Combinations: %d/%d (%.1f%%)\n", 
                length(selected_combos), n_datasets, 
                100 * length(selected_combos) / n_datasets))
    cat(sprintf("  - Rows: %d/%d (%.1f%%)\n", 
                nrow(df_fold), nrow(df), 
                100 * nrow(df_fold) / nrow(df)))
    
    # Run complete analysis for this fold
    tryCatch({
        results_fold <- master(df = df_fold, "optimistic")

        results_frame <- as.data.frame(results_fold[[2]]) # each fold returns a list with tibbles
        
        # Get high-confidence pathways for this fold
        high_conf_fold <- results_frame[results_frame$fisher_combined_padj < 0.05, ]
        
        # Store results with fold identifier
        results_frame$fold <- fold_idx
        high_conf_fold$fold <- fold_idx
        
        all_results[[fold_idx]] <- results_frame
        all_high_conf[[fold_idx]] <- high_conf_fold
        
        end_time <- Sys.time()
        elapsed <- difftime(end_time, start_time, units = "secs")
        
        cat(sprintf("  - Completed in %.1f seconds\n", elapsed))
        cat(sprintf("  - High-confidence pathways found: %d\n", nrow(high_conf_fold)))
        
        # Clean up to free memory
        #rm(df_fold, results_fold, high_conf_fold)
        #gc(verbose = FALSE)
        
    }, error = function(e) {
        cat(sprintf("  - ERROR in fold %d: %s\n", fold_idx, e$message))
        all_results[[fold_idx]] <- NULL
        all_high_conf[[fold_idx]] <- NULL
    })
    
    cat("\n")
}

# ============================================================================
# COMBINE RESULTS FROM ALL FOLDS
# ============================================================================

cat(rep("=", 70), "\n", sep = "")
cat("COMBINING RESULTS FROM ALL FOLDS\n")
cat(rep("=", 70), "\n\n", sep = "")

# Combine all results into single data frames
combined_results <- do.call(rbind, all_results)
combined_high_conf <- do.call(rbind, all_high_conf)

cat(sprintf("Total results rows: %d\n", nrow(combined_results)))
cat(sprintf("Total high-confidence pathways: %d\n", nrow(combined_high_conf)))

# ============================================================================
# ANALYZE PATHWAY STABILITY ACROSS FOLDS
# ============================================================================

cat("\n", rep("=", 70), "\n", sep = "")
cat("PATHWAY STABILITY ANALYSIS\n")
cat(rep("=", 70), "\n\n", sep = "")

# Count how many folds each pathway appears in
if (nrow(combined_high_conf) > 0) {
    pathway_counts <- table(combined_high_conf$term_id)
    pathway_freq <- as.data.frame(pathway_counts)
    colnames(pathway_freq) <- c("pathway_id", "n_folds")
    pathway_freq <- pathway_freq[order(-pathway_freq$n_folds), ]
    
    # Add percentage
    pathway_freq$pct_folds <- 100 * pathway_freq$n_folds / n_folds
    
    cat("Most stable pathways (appearing in most folds):\n\n")
    print(head(pathway_freq, 20))
    
    # Summary statistics
    cat("\n\nStability Summary:\n")
    cat(sprintf("  - Pathways appearing in all %d folds: %d\n", 
                n_folds, sum(pathway_freq$n_folds == n_folds)))
    cat(sprintf("  - Pathways appearing in >75%% of folds: %d\n", 
                sum(pathway_freq$n_folds > 0.75 * n_folds)))
    cat(sprintf("  - Pathways appearing in >50%% of folds: %d\n", 
                sum(pathway_freq$n_folds > 0.5 * n_folds)))
    cat(sprintf("  - Mean folds per pathway: %.1f\n", mean(pathway_freq$n_folds)))
    cat(sprintf("  - Median folds per pathway: %.0f\n", median(pathway_freq$n_folds)))
    
} else {
    cat("No high-confidence pathways found across any folds.\n")
    pathway_freq <- NULL
}

# ============================================================================
# SAVE RESULTS
# ============================================================================

cat("\n", rep("=", 70), "\n", sep = "")
cat("SAVING RESULTS\n")
cat(rep("=", 70), "\n\n", sep = "")

# Save combined results
write.csv(combined_results, "~/work/pfam/cv_combined_results.csv", row.names = FALSE)
write.csv(combined_high_conf, "~/work/pfam/cv_high_confidence_pathways.csv", row.names = FALSE)

if (!is.null(pathway_freq)) {
    write.csv(pathway_freq, "~/work/pfam/cv_pathway_stability.csv", row.names = FALSE)
}

# Save fold assignments for reproducibility
fold_info <- data.frame(
    fold = 1:n_folds,
    n_combos = sapply(fold_assignments, length),
    combos = sapply(fold_assignments, function(x) paste(x, collapse = ";"))
)
write.csv(fold_info, "~/work/pfam/cv_fold_assignments.csv", row.names = FALSE)

cat("Results saved:\n")
cat("  - cv_combined_results.csv\n")
cat("  - cv_high_confidence_pathways.csv\n")
cat("  - cv_pathway_stability.csv\n")
cat("  - cv_fold_assignments.csv\n")

cat("\n", rep("=", 70), "\n", sep = "")
cat("CROSS-VALIDATION COMPLETE\n")
cat(rep("=", 70), "\n", sep = "")
