library(tidyverse)


dataset_enrichment <- read_csv("~/work/go/third_consensus_high_confidence_terms.csv")

# for geometric
core_enrichment <- read_csv("~/work/gene_level/go/geometric_core_genes_go_bp_level3_bootstrap_high_confidence.csv")



# Compare: find each core enrichment term in the dataset enrichment
results <- core_enrichment %>%
  mutate(
    found_in_dataset = ID %in% dataset_enrichment$term_id,
    dataset_row = match(ID, dataset_enrichment$term_id)
  ) %>%
  dplyr::select(ID, description, found_in_dataset, dataset_row)

results <- as.data.frame(results)

# Print results
print("=== Geometric Results ===")
print(results)

# Summary
cat("\n=== Summary ===\n")
cat("Core enrichment terms:", nrow(core_enrichment), "\n")
cat("Found in dataset enrichment:", sum(results$found_in_dataset), "\n")
cat("Not found:", sum(!results$found_in_dataset), "\n")

# save ti

write.csv(results, "~/work/gene_level/go/geometric_enrichment_comparison.csv", row.names = FALSE)
print("wrote geometric comparison")






#####################################################################################################

# for custom
core_enrichment <- read_csv("~/work/gene_level/go/core_genes_go_bp_level3_bootstrap_high_confidence.csv")

# Compare: find each core enrichment term in the dataset enrichment
results <- core_enrichment %>%
  mutate(
    found_in_dataset = ID %in% dataset_enrichment$term_id,
    dataset_row = match(ID, dataset_enrichment$term_id)
  ) %>%
  dplyr::select(ID, description, found_in_dataset, dataset_row)

results <- as.data.frame(results)

# Print results
print("=== Custom Results ===")
print(results)

# Summary
cat("\n=== Summary ===\n")
cat("Core enrichment terms:", nrow(core_enrichment), "\n")
cat("Found in dataset enrichment:", sum(results$found_in_dataset), "\n")
cat("Not found:", sum(!results$found_in_dataset), "\n")

# save ti

write.csv(results, "~/work/gene_level/go/custom_enrichment_comparison.csv", row.names = FALSE)
print("wrote custom comparison")
