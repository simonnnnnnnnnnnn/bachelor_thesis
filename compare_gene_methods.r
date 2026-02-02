# the purpose of this script is to see how different both core genes are
# i will compare my custom scoring method to Dr. Hallabs geometric scoring method

library(dplyr)
library(ggplot2)
library(tibble)
library(VennDiagram)


# read in the files

custom_df <- read.csv("~/work/gene_level/bootstrap_gene_stability.csv", header = TRUE, stringsAsFactors = FALSE)
geometric_df <- read.csv("~/work/gene_level/bootstrap_geometric_gene_stability.csv", header = TRUE, stringsAsFactors = FALSE)


# filter for significance .. or some other stuff

# sig_df <- df %>% filter(gene_id %in% genes_to_keep)


# idea: make a plot showing a graph of the spearman correlation score of each gene
# so the graph is aline with as many datapoints as there are overlapping genes
# for simplification filtering for pvals could be done beforehand --> only use the best ones meeting some threshold


############################
### Correlation Analysis ###
############################

correlation_analysis <- function(custom, geometric){

    in_both <- intersect(custom$gene_id, geometric$gene_id)

    # subset my dfs to the genes that are found in both --> those are the interesting ones for the correlation
    custom <- custom %>% filter(custom$gene_id %in% in_both)
    geometric <- geometric %>% filter(geometric$gene_id %in% in_both)


    joined <- inner_join(
        custom %>% select(gene_id, rank1 = mean_rank),
        geometric %>% select(gene_id, rank2 = mean_rank),
        by = "gene_id"
    )

    spearman <- cor(joined$rank1, joined$rank2, method = "spearman")
    print("spearman correlation")
    print(spearman)

    # Hexbin plot - shows density through color
    library(hexbin)
    p1 <- ggplot(joined, aes(rank1, rank2)) +
        geom_hex(bins = 50) +
        geom_smooth(method = "lm", se = FALSE, color = "red", linewidth = 1) +
        scale_fill_viridis_c(option = "plasma", trans = "log10") +
        labs(
            x = "custom scoring mean rank", 
            y = "geometric scoring mean rank",
            fill = "Count",
            title = paste0("Spearman ρ = ", round(spearman, 3))
        ) +
        theme_minimal()
    
    ggsave("~/work/gene_level/spearman_correlation_hexbin.png", 
            plot = p1, bg = "white", width = 8, height = 6)

    # Alternative: 2D density contours
    p2 <- ggplot(joined, aes(rank1, rank2)) +
        stat_density_2d(aes(fill = after_stat(level)), geom = "polygon", alpha = 0.5) +
        geom_smooth(method = "lm", se = FALSE, color = "red", linewidth = 1) +
        scale_fill_viridis_c(option = "plasma") +
        labs(
            x = "custom scoring mean rank", 
            y = "geometric scoring mean rank",
            fill = "Density",
            title = paste0("Spearman ρ = ", round(spearman, 3))
        ) +
        theme_minimal()
    
    ggsave("~/work/gene_level/spearman_correlation_density.png", 
            plot = p2, bg = "white", width = 8, height = 6)

    # now with kendalls tau
    k <- 100

    top_genes <- intersect(
        custom %>% arrange(mean_rank) %>% slice_head(n = k) %>% pull(gene_id),
        geometric %>% arrange(mean_rank) %>% slice_head(n = k) %>% pull(gene_id)
    )

    top_joined <- joined %>% filter(gene_id %in% top_genes)

    kendall <- cor(top_joined$rank1, top_joined$rank2, method = "kendall")
    print("kendalls tau")
    print(kendall)

}


###############
### Overlap ###
###############

# overlap <- function(custom, geometric){

#     k <- 100
#     custom <- custom[1:k, ]
#     geometric <- geometric[1:k, ]

#     overlapping <- intersect(custom$gene_id, geometric$gene_id)
#     print("overlap")
#     print(overlapping)

#     png("~/work/gene_level/venn_diagram_method_comparison_top100.png", bg = "white")
#     grid.newpage()
#     draw.pairwise.venn(area1 = k, area2 = k, cross.area = length(overlapping), col = "black", fill = c("red", "blue"))
#     dev.off()
# }





################################
### Rank Difference Analysis ###
################################


# idea: get intersect of top 100 genes (2 times: top 100 from custom, then top 100 from geo), make scatterplots
rank_difference <- function(custom, geometric){

    top_custom <- custom[1:50, ]
    gene_list <- top_custom$gene_id


    # now get the mean ranks from both for the selected gene ids
    comparison_df <- data.frame(
        gene_id = character(),
        custom_rank = numeric(),
        geometric_rank = numeric(),
        stringsAsFactors = FALSE
    )

    for (i in 1:length(gene_list)){

        # find the index of the gene_id in custom
        custom_idx <- match(gene_list[i], custom$gene_id)
        custom_rank <- custom$mean_rank[custom_idx]

        # now the same for geometric
        geo_idx <- match(gene_list[i], geometric$gene_id)
        geo_rank <- geometric$mean_rank[geo_idx]

        # add to dataframe
        comparison_df <- rbind(comparison_df, 
                                data.frame(gene_id = gene_list[i],
                                        custom_rank = custom_rank,
                                        geometric_rank = geo_rank))
    }

    # calculate rank difference
    comparison_df$rank_diff <- comparison_df$custom_rank - comparison_df$geometric_rank


    # now make a scatterplot showing their differences
    library(ggplot2)
    
    p <- ggplot(comparison_df, aes(x = custom_rank, y = geometric_rank)) +
        geom_point(size = 3, alpha = 0.6) +
        geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "red") +
        geom_text(aes(label = gene_id), vjust = -0.5, size = 3, check_overlap = TRUE) +
        labs(title = "Rank Comparison: Custom vs Geometric Method",
            subtitle = paste0("Top ", length(gene_list), " genes from Custom method"),
            x = "Custom Method Mean Rank",
            y = "Geometric Method Mean Rank") +
        theme_bw() +
        theme(plot.title = element_text(hjust = 0.5),
            plot.subtitle = element_text(hjust = 0.5))
    ggsave("~/work/gene_level/rank_difference_comparison_top50_custom.png", bg = "white")
    
    #return(comparison_df)

}

# execution section
correlation_analysis(custom_df, geometric_df)
#overlap(custom_df, geometric_df)
#rank_difference(custom_df, geometric_df)


print("done")







# other idea: get intersect, then get the 100 with the highest combined mean rank --> then plot those