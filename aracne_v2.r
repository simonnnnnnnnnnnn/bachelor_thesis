########################################
### IMPROVED ARACNE NETWORK ANALYSIS ###
########################################

library(tidyverse)
library(minet)
library(igraph)
library(ggraph)

# Optional: biomaRt for gene annotation (uncomment if available)
# library(biomaRt)


####################
### 1: LOAD DATA ###
####################

cat("=== Loading Data ===\n")

# Load your full dataset
df <- read.csv("~/work/data/final_dataset.csv", header = TRUE, stringsAsFactors = FALSE)
df <- df[is.finite(df$log2FoldChange) & !is.na(df$gene_id) & df$gene_id != "", ]

# Clean data
df$gene_id <- trimws(df$gene_id)

# Load your core genes
# run for geometric gene stability
core_df <- read.csv("~/work/gene_level/bootstrap_gene_stability.csv", header = TRUE, stringsAsFactors = FALSE)

#run for custom gene stability
#core_df <- read.csv("~/work/gene_level/bootstrap_gene_stability.csv", header = TRUE, stringsAsFactors = FALSE)

core_df$gene_id <- trimws(core_df$gene_id)


#####################################################
### DETECT AND REMOVE PROBLEMATIC GENE IDs ###
#####################################################

# cat("\n=== Gene ID Quality Check ===\n")

# # Check for numeric-only gene IDs (these are likely row numbers, not real genes)
# numeric_ids <- grep("^[0-9]+$", core_df$gene_id, value = TRUE)
# cat("Numeric-only gene IDs found:", length(numeric_ids), "\n")
# if (length(numeric_ids) > 0) {
#     cat("Examples:", head(numeric_ids, 10), "\n")
#     cat("WARNING: These appear to be row numbers, not gene symbols. Removing them.\n")
# }

# Check for clone/locus IDs (AC######.#, AL######.#, etc.)
clone_ids <- grep("^(AC|AL|AP|BX)[0-9]+\\.[0-9]+$", core_df$gene_id, value = TRUE)
cat("Clone/locus IDs found:", length(clone_ids), "\n")
if (length(clone_ids) > 0) {
    cat("Examples:", head(clone_ids, 10), "\n")
}

# Check for pseudogenes (ending in P followed by numbers)
pseudogene_pattern <- "P[0-9]*$"
potential_pseudogenes <- grep(pseudogene_pattern, core_df$gene_id, value = TRUE)
cat("Potential pseudogenes (ending in P#):", length(potential_pseudogenes), "\n")

# Check for non-coding RNAs
ncrna_patterns <- c("^MIR", "^RNU", "^RNA5S", "^SNOR", "^LINC", "^LOC[0-9]")
ncrna_ids <- core_df$gene_id[grepl(paste(ncrna_patterns, collapse = "|"), core_df$gene_id)]
cat("Non-coding RNA genes found:", length(ncrna_ids), "\n")


##########################################################
### FILTER TO HIGH-QUALITY PROTEIN-CODING GENES ###
##########################################################

cat("\n=== Filtering Gene List ===\n")

# Remove numeric IDs (definitely invalid)
core_df_filtered <- core_df[!grepl("^[0-9]+$", core_df$gene_id), ]
cat("After removing numeric IDs:", nrow(core_df_filtered), "genes\n")

# Remove clone/locus IDs
core_df_filtered <- core_df_filtered[!grepl("^(AC|AL|AP|BX)[0-9]+\\.[0-9]+$", core_df_filtered$gene_id), ]
cat("After removing clone IDs:", nrow(core_df_filtered), "genes\n")

# Remove microRNAs (highly variable, often technical noise)
core_df_filtered <- core_df_filtered[!grepl("^MIR[0-9]", core_df_filtered$gene_id), ]
cat("After removing microRNAs:", nrow(core_df_filtered), "genes\n")

# Remove small nuclear/nucleolar RNAs
core_df_filtered <- core_df_filtered[!grepl("^(RNU|RNA5S|SNOR)", core_df_filtered$gene_id), ]
cat("After removing sn/snoRNAs:", nrow(core_df_filtered), "genes\n")

# Remove LOC genes (uncharacterized)
core_df_filtered <- core_df_filtered[!grepl("^LOC[0-9]", core_df_filtered$gene_id), ]
cat("After removing LOC genes:", nrow(core_df_filtered), "genes\n")

# Remove LINC RNAs
core_df_filtered <- core_df_filtered[!grepl("^LINC", core_df_filtered$gene_id), ]
cat("After removing LINC RNAs:", nrow(core_df_filtered), "genes\n")


################################################################################
### OPTIONAL: USE biomaRt FOR RIGOROUS PROTEIN-CODING FILTER
### Uncomment this section if biomaRt is available
################################################################################

cat("\n=== Fetching Gene Biotypes from Ensembl ===\n")

tryCatch({
    ensembl <- biomaRt::useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")
    
    gene_info <- biomaRt::getBM(
        attributes = c("hgnc_symbol", "gene_biotype"),
        filters = "hgnc_symbol",
        values = core_df_filtered$gene_id,
        mart = ensembl
    )
    
    # Keep only protein-coding genes
    protein_coding <- gene_info$hgnc_symbol[gene_info$gene_biotype == "protein_coding"]
    cat("Protein-coding genes found in Ensembl:", length(protein_coding), "\n")
    
    # Also report what we're removing
    other_biotypes <- gene_info %>%
        filter(gene_biotype != "protein_coding") %>%
        count(gene_biotype, sort = TRUE)
    
    if (nrow(other_biotypes) > 0) {
        cat("\nNon-protein-coding genes being removed:\n")
        print(head(other_biotypes, 10))
    }
    
    core_df_filtered <- core_df_filtered[core_df_filtered$gene_id %in% protein_coding, ]
    cat("\nAfter protein-coding filter:", nrow(core_df_filtered), "genes\n")
    
}, error = function(e) {
    cat("WARNING: Could not connect to Ensembl. Proceeding without biotype filter.\n")
    cat("Error:", conditionMessage(e), "\n")
})


########################################
### SELECT TOP GENES AFTER FILTERING ###
########################################

# Take top 1000 from the FILTERED list
n_genes <- min(1000, nrow(core_df_filtered))
core_df_final <- core_df_filtered[1:n_genes, ]
core_genes <- core_df_final$gene_id

cat("\n=== Final Gene Selection ===\n")
cat("Using top", n_genes, "genes after quality filtering\n")
cat("Sample of selected genes:\n")
print(head(core_genes, 20))


##############################
### MAKE EXPRESSION MATRIX ###
##############################

cat("\n=== Building Expression Matrix ===\n")

# Aggregate duplicates (take mean of replicates per condition)
df_aggregated <- df %>%
    group_by(gene_id, dataset_id) %>%
    summarise(log2FoldChange = mean(log2FoldChange, na.rm = TRUE), .groups = "drop")

# Build expression matrix: genes (rows) × conditions (columns)
expr_matrix_full <- df_aggregated %>%
    pivot_wider(
        id_cols = gene_id,
        names_from = dataset_id,
        values_from = log2FoldChange
    ) %>%
    as.data.frame() %>%
    column_to_rownames("gene_id")

cat("Total genes in expression matrix:", nrow(expr_matrix_full), "\n")

# Check overlap
genes_in_both <- intersect(core_genes, rownames(expr_matrix_full))
cat("Genes found in both datasets:", length(genes_in_both), "\n")

if (length(genes_in_both) < 100) {
    cat("\n!!! WARNING: Very few matching genes !!!\n")
    cat("This may indicate a gene ID format mismatch.\n")
    
    # Diagnostic info
    cat("\nSample core genes:\n")
    print(head(core_genes, 10))
    cat("\nSample expression matrix genes:\n")
    print(head(rownames(expr_matrix_full), 10))
}

if (length(genes_in_both) == 0) {
    stop("Cannot proceed without matching genes. Please fix gene ID mismatch.")
}

# Subset to core genes
expr_matrix <- expr_matrix_full[genes_in_both, , drop = FALSE]

cat("\nFinal matrix dimensions:", dim(expr_matrix), "\n")

# Handle NAs
expr_matrix[is.na(expr_matrix)] <- 0


##################################
### REMOVE ZERO VARIANCE GENES ###
##################################

cat("\n=== Variance Check ===\n")

gene_variances <- apply(expr_matrix, 1, var)
zero_var_genes <- names(gene_variances[gene_variances < 1e-10])
cat("Genes with zero/near-zero variance:", length(zero_var_genes), "\n")

if (length(zero_var_genes) > 0) {
    cat("Removing zero-variance genes\n")
    expr_matrix <- expr_matrix[gene_variances >= 1e-10, , drop = FALSE]
    cat("Matrix dimensions after filtering:", dim(expr_matrix), "\n")
}

if (nrow(expr_matrix) < 10) {
    stop("Too few genes remaining after filtering. Check your data quality.")
}

cat("\n=== Final Matrix Check ===\n")
cat("Rows (genes):", nrow(expr_matrix), "\n")
cat("Columns (conditions):", ncol(expr_matrix), "\n")
cat("Value range:", range(expr_matrix), "\n")


##################
### RUN ARACNE ###
##################

# Transpose: minet expects samples in rows, genes in columns
expr_matrix_t <- t(expr_matrix)

cat("\n=== Running ARACNE ===\n")
cat("Input matrix: ", nrow(expr_matrix_t), "samples ×", ncol(expr_matrix_t), "genes\n")

# Build mutual information matrix
cat("Calculating mutual information...\n")
mi_matrix <- build.mim(
    expr_matrix_t,
    estimator = "spearman",
    disc = "equalfreq",
    nbins = sqrt(nrow(expr_matrix_t))
)

# Check for NAs
if (sum(is.na(mi_matrix)) > 0) {
    cat("WARNING: Replacing", sum(is.na(mi_matrix)), "NAs in MI matrix with 0\n")
    mi_matrix[is.na(mi_matrix)] <- 0
}

########################################
### MORE STRINGENT ARACNE PARAMETERS ###
########################################

# Apply ARACNE with more aggressive pruning
cat("Applying ARACNE algorithm (eps = 0.1 for more stringent filtering)...\n")
net_aracne <- aracne(mi_matrix, eps = 0.1)  # Increased from 0.05

# Check output
if (sum(is.na(net_aracne)) > 0) {
    cat("WARNING: Replacing NAs in ARACNE output with 0\n")
    net_aracne[is.na(net_aracne)] <- 0
}


##########################
### APPLY MI THRESHOLD ###
##########################

cat("\n=== Applying MI Threshold ===\n")

# Get distribution of non-zero MI values
nonzero_mi <- net_aracne[net_aracne > 0]
cat("Non-zero MI values:", length(nonzero_mi), "\n")
cat("MI value distribution:\n")
print(summary(nonzero_mi))


# that appears to still be far too dense
#mi_threshold <- quantile(nonzero_mi, 0.5)

# new mi threshold based on quantiles
mi_threshold <- quantile(nonzero_mi, 0.50)
cat("\nApplying MI threshold:", round(mi_threshold, 4), "(median)\n")

net_aracne_filtered <- net_aracne
net_aracne_filtered[net_aracne_filtered < mi_threshold] <- 0

edges_before <- sum(net_aracne > 0) / 2
edges_after <- sum(net_aracne_filtered > 0) / 2
cat("Edges before threshold:", edges_before, "\n")
cat("Edges after threshold:", edges_after, "\n")


#################################
### BUILD AND ANALYZE NETWORK ###
#################################

cat("\n=== Building Network ===\n")

# Use filtered network
diag(net_aracne_filtered) <- 0
g_aracne <- graph_from_adjacency_matrix(
    net_aracne_filtered,
    mode = "undirected",
    weighted = TRUE,
    diag = FALSE
)

# Network statistics
cat("\n=== ARACNE Network Results ===\n")
cat("Nodes (genes):", vcount(g_aracne), "\n")
cat("Edges (interactions):", ecount(g_aracne), "\n")
cat("Network density:", round(edge_density(g_aracne), 4), "\n")
cat("Average degree:", round(mean(degree(g_aracne)), 2), "\n")

# Check for disconnected nodes
isolated <- which(degree(g_aracne) == 0)
if (length(isolated) > 0) {
    cat("Isolated nodes (no connections):", length(isolated), "\n")
}

# Get edge list
edge_list <- as_data_frame(g_aracne, what = "edges") %>%
    arrange(desc(weight))

cat("\nTop 10 strongest interactions:\n")
print(head(edge_list, 10))

# Save edge list
write.csv(edge_list, "~/work/gene_level/aracne_edge_list_1000_improved.csv", row.names = FALSE)


######################
### FIND HUB GENES ###
######################

cat("\n=== Hub Gene Analysis ===\n")

# Calculate centrality measures
degrees <- degree(g_aracne)
betweenness_scores <- betweenness(g_aracne, normalized = TRUE)
closeness_scores <- closeness(g_aracne, normalized = TRUE)

# Eigenvector centrality (better for finding influential hubs)
# eigen_centrality <- eigen_centrality(g_aracne)$vector

hub_genes <- data.frame(
    gene = names(degrees),
    degree = degrees,
    betweenness = betweenness_scores,
    closeness = closeness_scores,
    #eigenvector = eigen_centrality,
    stringsAsFactors = FALSE
) %>%
    arrange(desc(degree))

cat("\n=== Top 15 Hub Genes by Degree ===\n")
print(head(hub_genes, 15))

cat("\n=== Top 15 Hub Genes by Betweenness ===\n")
print(head(hub_genes %>% arrange(desc(betweenness)), 15))

# cat("\n=== Top 15 Hub Genes by Eigenvector Centrality ===\n")
# print(head(hub_genes %>% arrange(desc(eigenvector)), 15))

# Save hub analysis
write.csv(hub_genes, "~/work/gene_level/aracne_hub_genes_1000_improved.csv", row.names = FALSE)


##########################
### VALIDATE HUB GENES ###
##########################

cat("\n=== Hub Gene Validation ===\n")

# Check if top hubs are real genes (basic validation)
top_hubs <- head(hub_genes$gene, 20)

# Check for suspicious patterns
suspicious <- c(
    grep("^[0-9]+$", top_hubs, value = TRUE),  # Numeric
    grep("^(AC|AL|AP|BX)[0-9]+", top_hubs, value = TRUE),  # Clone IDs
    grep("^LOC[0-9]", top_hubs, value = TRUE)  # Uncharacterized
)

if (length(suspicious) > 0) {
    cat("WARNING: Some top hubs may be low-quality gene IDs:\n")
    print(suspicious)
} else {
    cat("Top hub genes pass basic validation\n")
}

# Show gene symbol patterns in top hubs
cat("\nTop 20 hub genes:\n")
print(top_hubs)


#################
### VISUALIZE ###
#################

cat("\n=== Creating Visualizations ===\n")

# Only visualize if network isn't too dense
if (edge_density(g_aracne) < 0.3 && ecount(g_aracne) < 5000) {
    
    # Full network
    p <- ggraph(g_aracne, layout = "fr") +
        geom_edge_link(aes(alpha = weight), color = "gray50", show.legend = FALSE) +
        scale_edge_alpha(range = c(0.1, 0.6)) +
        geom_node_point(aes(size = degree(g_aracne)), color = "forestgreen", alpha = 0.7) +
        scale_size_continuous(range = c(2, 8), name = "Degree") +
        geom_node_text(
            aes(label = ifelse(degree(g_aracne) > quantile(degree(g_aracne), 0.95), name, "")),
            repel = TRUE, size = 3
        ) +
        theme_graph() +
        ggtitle(paste("ARACNE Network:", vcount(g_aracne), "genes,", ecount(g_aracne), "edges"))
    
    ggsave("~/work/gene_level/aracne_network_improved.png", p, width = 14, height = 14, dpi = 300)
    cat("Saved: aracne_network_improved.png\n")
    
} else {
    cat("Network too dense for full visualization. Creating filtered view...\n")
}

# High-confidence subnetwork
threshold_high <- quantile(E(g_aracne)$weight, 0.90)
g_filtered <- delete_edges(g_aracne, E(g_aracne)[weight < threshold_high])
g_filtered <- delete_vertices(g_filtered, which(degree(g_filtered) == 0))

p_filtered <- ggraph(g_filtered, layout = "fr") +
    geom_edge_link(aes(width = weight), alpha = 0.5, color = "gray50") +
    scale_edge_width(range = c(0.3, 2)) +
    geom_node_point(aes(size = degree(g_filtered)), color = "steelblue", alpha = 0.8) +
    scale_size_continuous(range = c(3, 10), name = "Degree") +
    geom_node_text(aes(label = name), repel = TRUE, size = 3) +
    theme_graph() +
    ggtitle("ARACNE Network (Top 10% Edges)")

ggsave("~/work/gene_level/aracne_network_filtered_improved.png", p_filtered, width = 14, height = 14, dpi = 300)
cat("Saved: aracne_network_filtered_improved.png\n")

# Hub visualization
V(g_aracne)$is_hub <- degree(g_aracne) > quantile(degree(g_aracne), 0.90)

p_hubs <- ggraph(g_aracne, layout = "fr") +
    geom_edge_link(alpha = 0.1, color = "gray70") +
    geom_node_point(aes(size = degree(g_aracne), color = is_hub), alpha = 0.8) +
    scale_size_continuous(range = c(2, 10), name = "Degree") +
    scale_color_manual(values = c("steelblue", "red"), name = "Hub Gene") +
    geom_node_text(
        aes(label = ifelse(is_hub, name, "")),
        repel = TRUE, size = 3, fontface = "bold"
    ) +
    theme_graph() +
    ggtitle("ARACNE Network - Hub Genes Highlighted")

ggsave("~/work/gene_level/aracne_hubs_improved.png", p_hubs, width = 14, height = 14, dpi = 300)
cat("Saved: aracne_hubs_improved.png\n")


######################
### SUMMARY REPORT ###
######################

cat("\n")
cat("================================================================================\n")
cat("                           ANALYSIS COMPLETE\n")
cat("================================================================================\n")
cat("\n")
cat("Input genes (after quality filter):", n_genes, "\n")
cat("Genes in final network:", vcount(g_aracne), "\n")
cat("Network edges:", ecount(g_aracne), "\n")
cat("Network density:", round(edge_density(g_aracne), 4), "\n")
cat("Average degree:", round(mean(degree(g_aracne)), 2), "\n")
cat("\n")
cat("Output files:\n")
cat("  - aracne_edge_list_1000_improved.csv\n")
cat("  - aracne_hub_genes_1000_improved.csv\n")
cat("  - aracne_network_improved.png\n")
cat("  - aracne_network_filtered_improved.png\n")
cat("  - aracne_hubs_improved.png\n")
cat("\n")
cat("If hub genes still look suspicious, consider:\n")
cat("  1. Enabling the biomaRt section for rigorous protein-coding filtering\n")
cat("  2. Increasing the MI threshold (currently using median)\n")
cat("  3. Reviewing your input gene scoring method\n")
cat("\n")

print("Done!")
