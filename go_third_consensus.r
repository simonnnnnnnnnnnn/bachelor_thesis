

library(tidyverse)




input_files <- c(
  "~/work/go/cv_high_confidence_pathways.csv",
  "~/work/go/cv_high_confidence_pathways_conservative.csv",
  "~/work/go/cv_high_confidence_pathways_ensemble.csv"
)


output_dir <- "~/work/go"



analyze_single_file <- function(filepath, file_label) {
  
  cat("\n", strrep("=", 70), "\n")
  cat("Analyzing:", file_label, "\n")
  cat(strrep("=", 70), "\n")
  
  # read in data
  df <- read_csv(filepath, show_col_types = FALSE)
  
  # get number of folds
  n_folds <- max(df$fold, na.rm = TRUE)
  cat(sprintf("Total folds in file: %d\n", n_folds))
  cat(sprintf("Total pathway-fold combinations: %d\n", nrow(df)))
  

  # STABILITY ANALYSIS: Count folds per pathway

  
  stability <- df %>%
    group_by(term_id) %>%
    summarise(
      n_folds_present = n_distinct(fold),
      mean_frequency = mean(frequency, na.rm = TRUE),
      mean_n_conditions = mean(n_conditions_present, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      pct_folds = 100 * n_folds_present / n_folds
    ) %>%
    arrange(desc(n_folds_present), desc(mean_frequency))
  
  # Add stability rank (1 = most stable)
  stability <- stability %>%
    mutate(stability_rank = row_number())
  

  # 2. SIGNIFICANCE: Aggregate p-values

  
  significance <- df %>%
    group_by(term_id) %>%
    summarise(
      # Use median of adjusted p-values across folds
      median_padj = median(fisher_combined_padj, na.rm = TRUE),
      min_padj = min(fisher_combined_padj, na.rm = TRUE),
      max_padj = max(fisher_combined_padj, na.rm = TRUE),
      # Effect size metrics
      mean_NES_overall = mean(mean_NES, na.rm = TRUE),
      sd_NES_across_folds = sd(mean_NES, na.rm = TRUE),
      mean_enrichment = mean(mean_enrichment_score, na.rm = TRUE),
      # Direction consistency: proportion of folds with same sign
      n_positive = sum(mean_NES > 0, na.rm = TRUE),
      n_negative = sum(mean_NES < 0, na.rm = TRUE),
      n_folds_with_NES = sum(!is.na(mean_NES)),
      .groups = "drop"
    ) %>%
    arrange(median_padj)
  
  # Add significance rank (1 = most significant)
  significance <- significance %>%
    mutate(significance_rank = row_number())
  

  # 3. combined rankings

  
  combined <- stability %>%
    inner_join(significance, by = "term_id") %>%
    mutate(
      # Combined score: average of stability and significance ranks
      mean_rank = (stability_rank + significance_rank) / 2,
      # Weighted score: emphasize pathways that are both stable AND significant
      # Lower is better
      combined_score = stability_rank * significance_rank
    ) %>%
    arrange(mean_rank)
  
  # Add combined rank
  combined <- combined %>%
    mutate(combined_rank = row_number())
  

  
  cat("\n--- STABILITY SUMMARY ---\n")
  cat(sprintf("  Total unique pathways: %d\n", nrow(stability)))
  cat(sprintf("  Pathways in ALL %d folds: %d\n", 
              n_folds, sum(stability$n_folds_present == n_folds)))
  cat(sprintf("  Pathways in >75%% of folds: %d\n", 
              sum(stability$pct_folds > 75)))
  cat(sprintf("  Pathways in >50%% of folds: %d\n", 
              sum(stability$pct_folds > 50)))
  cat(sprintf("  Mean folds per pathway: %.1f\n", mean(stability$n_folds_present)))
  cat(sprintf("  Median folds per pathway: %.0f\n", median(stability$n_folds_present)))
  
  cat("\n--- TOP 15 MOST STABLE PATHWAYS ---\n")
  print(stability %>% 
          select(term_id, n_folds_present, pct_folds, mean_frequency) %>%
          head(15), n = 15)
  
  cat("\n--- TOP 15 MOST SIGNIFICANT PATHWAYS ---\n")
  print(significance %>% 
          select(term_id, median_padj, mean_NES_overall) %>%
          head(15), n = 15)
  
  cat("\n--- TOP 15 COMBINED (STABLE + SIGNIFICANT) ---\n")
  print(combined %>%
          select(term_id, stability_rank, significance_rank, mean_rank, 
                 pct_folds, median_padj) %>%
          head(15), n = 15)
  
  # Return results
  list(
    file_label = file_label,
    n_folds = n_folds,
    stability = stability,
    significance = significance,
    combined = combined
  )
}



aggregate_across_files <- function(results_list) {
  
  cat("\n", strrep("=", 70), "\n")
  cat("CROSS-FILE AGGREGATION\n")
  cat(strrep("=", 70), "\n")
  
  n_files <- length(results_list)
  file_labels <- sapply(results_list, function(x) x$file_label)
  
  # Extract combined rankings from each file
  all_rankings <- map2_dfr(results_list, file_labels, function(res, label) {
    res$combined %>%
      select(term_id, stability_rank, significance_rank, mean_rank,
             pct_folds, median_padj, mean_NES_overall) %>%
      mutate(file = label)
  })
  
  # Count how many files each pathway appears in
  pathway_presence <- all_rankings %>%
    group_by(term_id) %>%
    summarise(
      n_files_present = n_distinct(file),
      files_present = paste(unique(file), collapse = "; "),
      .groups = "drop"
    )
  
  # Aggregate rankings across files
  aggregated <- all_rankings %>%
    group_by(term_id) %>%
    summarise(
      n_files = n_distinct(file),
      # Average ranks across files
      mean_stability_rank = mean(stability_rank, na.rm = TRUE),
      mean_significance_rank = mean(significance_rank, na.rm = TRUE),
      mean_combined_rank = mean(mean_rank, na.rm = TRUE),
      # Stability metrics
      mean_pct_folds = mean(pct_folds, na.rm = TRUE),
      min_pct_folds = min(pct_folds, na.rm = TRUE),
      # Significance metrics
      mean_median_padj = mean(median_padj, na.rm = TRUE),
      min_median_padj = min(median_padj, na.rm = TRUE),
      # Effect size
      mean_NES_across_files = mean(mean_NES_overall, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(desc(n_files), mean_combined_rank)
  
#   # Add final aggregated rank
#   aggregated <- aggregated %>%
#     mutate(
#       final_rank = row_number(),
#       # Bonus for appearing in all files with consistent direction
#       quality_score = case_when(
#         n_files == n_files & direction_consistent ~ "★★★ High confidence",
#         n_files == n_files ~ "★★ All files (mixed direction)",
#         n_files >= 2 & direction_consistent ~ "★ Multiple files",
#         TRUE ~ "Single file only"
#       )
#     )
  
  # ---------------------------------------------
  # PRINT SUMMARIES
  # ---------------------------------------------
  
  cat(sprintf("\nTotal unique pathways across all files: %d\n", nrow(aggregated)))
  cat(sprintf("Pathways in ALL %d files: %d\n", 
              n_files, sum(aggregated$n_files == n_files)))
  cat(sprintf("Pathways in %d+ files: %d\n", 
              n_files - 1, sum(aggregated$n_files >= n_files - 1)))
  
  # Pathways in all files
  in_all_files <- aggregated %>% 
    filter(n_files == n_files) %>%
    arrange(mean_combined_rank)
  
  cat(sprintf("\n--- PATHWAYS IN ALL %d FILES (Top 20) ---\n", n_files))
  if (nrow(in_all_files) > 0) {
    print(in_all_files %>%
            select(term_id, mean_stability_rank, mean_significance_rank, 
                   mean_combined_rank, mean_pct_folds) %>%
            head(20), n = 20)
  } else {
    cat("No pathways found in all files.\n")
  }
  
  # High confidence pathways (all files)
  high_conf <- aggregated %>%
    filter(n_files == n_files) %>%
    arrange(desc(n_files), mean_combined_rank)
  
  cat(sprintf("\n--- HIGH CONFIDENCE PATHWAYS (All files + consistent direction) ---\n"))
  if (nrow(high_conf) > 0) {
    cat(sprintf("Found %d high confidence pathways\n\n", nrow(high_conf)))
    print(high_conf %>%
            select(term_id, mean_combined_rank, mean_pct_folds, 
                   mean_median_padj, mean_NES_across_files) %>%
            head(25), n = 25)
  } else {
    cat("No high confidence pathways found.\n")
  }
  
  # Return aggregated results
  list(
    aggregated = aggregated,
    in_all_files = in_all_files,
    high_confidence = high_conf,
    all_rankings = all_rankings,
    pathway_presence = pathway_presence
  )
}


# =============================================================================
# MAIN ANALYSIS
# =============================================================================

# Check which files exist
existing_files <- input_files[file.exists(input_files)]

if (length(existing_files) == 0) {
  stop("No input files found! Please update the 'input_files' vector with your file paths.")
}

cat("Found", length(existing_files), "input files:\n")
cat(paste(" -", existing_files), sep = "\n")

# Analyze each file
results_list <- map2(existing_files, 
                     paste0("File_", seq_along(existing_files)),
                     analyze_single_file)

# Aggregate across files
aggregated_results <- aggregate_across_files(results_list)

# =============================================================================
# SAVE OUTPUTS
# =============================================================================

cat("\n", strrep("=", 70), "\n")
cat("SAVING RESULTS\n")
cat(strrep("=", 70), "\n")

# Save individual file results
for (i in seq_along(results_list)) {
  res <- results_list[[i]]
  file_prefix <- paste0(output_dir, "/", res$file_label)
  
  write_csv(res$combined, paste0(file_prefix, "third_consensus_term_rankings.csv"))
  cat(sprintf("Saved: %s_third_consensus_term_rankings.csv\n", file_prefix))
}

# Save aggregated results
write_csv(aggregated_results$aggregated, 
          paste0(output_dir, "/third_consensus_aggregated_all_terms.csv"))
cat(sprintf("Saved: %s/aggregated_all_terms.csv\n", output_dir))

if (nrow(aggregated_results$in_all_files) > 0) {
  write_csv(aggregated_results$in_all_files,
            paste0(output_dir, "/third_consensus_terms_in_all_files.csv"))
  cat(sprintf("Saved: %s/terms_in_all_files.csv\n", output_dir))
}

if (nrow(aggregated_results$high_confidence) > 0) {
  write_csv(aggregated_results$high_confidence,
            paste0(output_dir, "/third_consensus_high_confidence_terms.csv"))
  cat(sprintf("Saved: %s/high_confidence_terms.csv\n", output_dir))
}

# Save detailed cross-file rankings
write_csv(aggregated_results$all_rankings,
          paste0(output_dir, "/third_consensus_all_rankings_by_file.csv"))
cat(sprintf("Saved: %s/all_rankings_by_file.csv\n", output_dir))

cat("\n✓ Analysis complete!\n")
