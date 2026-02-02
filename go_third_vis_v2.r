


library(ggplot2)
library(dplyr)
library(tidyr)
library(scales)
library(ggrepel)
library(RColorBrewer)


df <- read.csv("~/work/go/third_consensus_high_confidence_terms.csv", stringsAsFactors = FALSE)

# Clean pathway names - remove prefix and make readable
clean_pathway_name <- function(name) {
  clean <- gsub("GOBP_", "", name)
  clean <- gsub("_", " ", clean)
  # Title case
  clean <- tools::toTitleCase(tolower(clean))
  #clean <- gsub("Gobp ", "", name)
  return(clean)
}

df$pathway <- sapply(df$term_id, clean_pathway_name)

# Calculate -log10(p-value) for significance
# Handle zeros by replacing with very small number
df$neg_log10_padj <- -log10(ifelse(df$mean_median_padj == 0, 1e-300, df$mean_median_padj))

# Determine direction based on NES
df$direction <- ifelse(df$mean_NES_across_files > 0, "Upregulated", "Downregulated")





# color scheme, i was told it must be uniform
theme_publication <- theme_minimal(base_size = 11) +
  theme(
    text = element_text(family = "sans"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0, margin = margin(b = 15)),
    plot.subtitle = element_text(size = 10, color = "gray40", margin = margin(b = 10)),
    axis.title = element_text(size = 11, face = "bold"),
    axis.text = element_text(size = 9, color = "gray20"),
    axis.line = element_line(color = "gray40", linewidth = 0.5),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 9),
    legend.background = element_rect(fill = "white", color = "gray80", linewidth = 0.3),
    plot.margin = margin(20, 20, 20, 20)
  )

# red is down, blue is up
colors_direction <- c("Upregulated" = "#2166AC", "Downregulated" = "#B2182B")

###################################################
### 1: top 10 enriched pathways, just a barplot ###
###################################################

top10 <- head(df, 10)
top10$pathway <- factor(top10$pathway, levels = rev(top10$pathway))

# Calculate position for p-value label (middle of y-axis)
p_threshold <- -log10(0.05)

fig1 <- ggplot(top10, aes(x = neg_log10_padj, y = pathway, fill = direction)) +
  geom_col(width = 0.7, color = "white", linewidth = 0.3) +
  geom_vline(xintercept = p_threshold, linetype = "dashed", 
             color = "gray40", linewidth = 0.8, alpha = 0.7) +
  scale_fill_manual(values = colors_direction, name = "Direction") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(
    title = "Top 10 Enriched GO:BP Level 3 Terms",
    x = expression(bold(-log[10](adjusted~p-value))),
    y = NULL
  ) +
  theme_publication +
  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(size = 9, hjust = 1),
    legend.position = c(0.85, 0.2)
  ) +
  
  # getting the position right took way to much time
  annotate("text", x = (p_threshold +5), y = 10.5, label = "p = 0.05", 
           size = 3, color = "gray40", hjust = 0.5, vjust = -0.5) +
  coord_cartesian(clip = "off")

ggsave("~/work/go/visualizations/top10_pathways_compared.png", fig1, 
       width = 10, height = 6, dpi = 300, bg = "white")


print("figure 1 done")

###############################################################
### 2. dot plot showing significance and stability with NES ###
###############################################################


top15 <- head(df, 10)
top15$pathway <- factor(top15$pathway, levels = rev(top15$pathway))

fig2 <- ggplot(top15, aes(x = neg_log10_padj, y = pathway)) +
  geom_point(aes(size = mean_pct_folds, fill = mean_NES_across_files), 
             shape = 21, color = "gray30", stroke = 0.5, alpha = 0.85) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", 
             color = "gray40", linewidth = 0.8, alpha = 0.7) +
  scale_size_continuous(
    name = "Reproducibility\n(% Fold Coverage)",
    range = c(3, 12),
    breaks = c(80, 90, 100)
    #labels = c("80%", "90%", "100%")
  ) +
  scale_fill_gradient2(
    name = "NES",
    low = "#B2182B", mid = "#F7F7F7", high = "#2166AC",
    midpoint = 0,
    limits = c(-0.8, 0.5)
  ) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(
    title = "GO:BP Level 3 Term Enrichment: Significance, Direction & Reproducibility",
    x = expression(bold(-log[10](adjusted~p-value))),
    y = NULL
  ) +
  theme_publication +
  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(size = 9, hjust = 1)
  ) +
  guides(
    fill = guide_colorbar(order = 1, barwidth = 1, barheight = 8),
    size = guide_legend(order = 2)
  )

ggsave("~/work/go/visualizations/dotplot_significance.png", fig2, 
       width = 15, height = 8, dpi = 300, bg = "white")


print("Figure 2 done")



####################################################################################
### 3. heatmap comparing the ranks for stability, significance and combined rank ###
####################################################################################


top15 <- head(df, 10)

# Prepare data for heatmap
heatmap_data <- top15 %>%
  select(pathway, mean_stability_rank, mean_significance_rank, mean_combined_rank) %>%
  pivot_longer(
    cols = c(mean_stability_rank, mean_significance_rank, mean_combined_rank),
    names_to = "metric",
    values_to = "rank"
  )

# Clean metric names
heatmap_data$metric <- factor(heatmap_data$metric,
  levels = c("mean_stability_rank", "mean_significance_rank", "mean_combined_rank"),
  labels = c("Stability\nRank", "Significance\nRank", "Combined\nRank")
)

# Normalize ranks for coloring (lower is better, so invert)
heatmap_data <- heatmap_data %>%
  group_by(metric) %>%
  mutate(rank_normalized = 1 - (rank - min(rank)) / (max(rank) - min(rank) + 0.001)) %>%
  ungroup()

# Factor pathway in order
heatmap_data$pathway <- factor(heatmap_data$pathway, levels = rev(top15$pathway))

fig3 <- ggplot(heatmap_data, aes(x = metric, y = pathway, fill = rank_normalized)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.1f", rank)), 
            size = 3, fontface = "plain",
            color = ifelse(heatmap_data$rank_normalized > 0.6, "white", "black")) +
  scale_fill_gradient(
    name = "Relative Rank\n(darker = better)",
    low = "#F7FCF5", high = "#00441B",
    limits = c(0, 1)
  ) +
  labs(
    title = "GO Term Ranking Metrics Comparison",
    x = NULL,
    y = NULL
  ) +
  theme_publication +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(size = 10, face = "bold", lineheight = 0.9),
    axis.text.y = element_text(size = 9, hjust = 1),
    axis.ticks = element_blank(),
    legend.position = "right"
  ) +
  coord_fixed(ratio = 0.3)

ggsave("~/work/go/visualizations/heatmap_ranks.png", fig3, 
       width = 16, height = 10, dpi = 300, bg = "white")


cat("figure 3 done\n")


################################################
### volcano plot showing NES vs significance ###
################################################


# significance flag
df$significant <- df$mean_median_padj < 0.05

# coloring category
df$category <- paste(df$direction, ifelse(df$significant, "(p < 0.05)", "(n.s.)"))

# Select top pathways for labeling
# Label top 10 by combined rank that are also significant
top_to_label <- df %>%
  filter(significant) %>%
  head(10)

# Calculate axis ranges for better positioning
x_range <- range(df$mean_NES_across_files, na.rm = TRUE)
y_max <- max(df$neg_log10_padj, na.rm = TRUE)

fig4 <- ggplot(df, aes(x = mean_NES_across_files, y = neg_log10_padj)) +
  # Non-significant points (lighter)
  geom_point(
    data = df[!df$significant, ],
    aes(shape = direction),
    color = ifelse(df[!df$significant, ]$direction == "Upregulated", "#2166AC", "#B2182B"),
    alpha = 0.3, size = 3
  ) +
  # Significant points
  geom_point(
    data = df[df$significant, ],
    aes(color = direction, shape = direction),
    alpha = 0.85, size = 4, stroke = 0.5
  ) +
  # Reference lines
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", 
             color = "gray40", linewidth = 0.8, alpha = 0.5) +
  geom_vline(xintercept = 0, linetype = "solid", 
             color = "gray40", linewidth = 0.5, alpha = 0.3) +
  # IMPROVED: Labels with better ggrepel settings for less overlap
  geom_label_repel(
    data = top_to_label,
    aes(label = pathway),
    size = 2.5,
    fill = alpha("white", 0.9),
    color = "gray20",
    label.padding = unit(0.15, "lines"),
    box.padding = unit(0.8, "lines"),
    point.padding = unit(0.5, "lines"),
    segment.color = "gray50",
    segment.size = 0.3,
    segment.alpha = 0.6,
    max.overlaps = 25,
    min.segment.length = 0,
    force = 3,
    force_pull = 0.5,
    max.iter = 10000,
    seed = 42,
    # Nudge labels away from the dense center
    direction = "both",
    xlim = c(NA, NA),
    ylim = c(NA, NA)
  ) +
  scale_color_manual(values = colors_direction, name = "Direction (p < 0.05)") +
  scale_shape_manual(values = c("Upregulated" = 17, "Downregulated" = 25), 
                     name = "Direction (p < 0.05)") +
  # Expand axes to give labels more room
  scale_x_continuous(expand = expansion(mult = c(0.15, 0.15))) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.08))) +
  labs(
    title = "GO:BP Level 3 Terms: Effect Size vs Statistical Significance",
    x = "Normalized Enrichment Score (NES)",
    y = expression(bold(-log[10](adjusted~p-value)))
  ) +
  theme_publication +
  theme(
    legend.position = c(0.88, 0.85)
  ) +
  # FIXED: Position quadrant annotations in corners away from data
  annotate("text", x = x_range[2] * 0.7, y = y_max * 0.95, 
           label = "Upregulated &\nHighly Significant", 
           size = 3, color = "#2166AC", fontface = "bold", alpha = 0.7, hjust = 0.5) +
  annotate("text", x = x_range[1] * 0.7, y = y_max * 0.95, 
           label = "Downregulated &\nHighly Significant", 
           size = 3, color = "#B2182B", fontface = "bold", alpha = 0.7, hjust = 0.5) +
  # Significance threshold label - positioned at right edge
  annotate("text", x = x_range[2] * 0.9, y = -log10(0.05), 
           label = "p = 0.05", size = 3, color = "gray40", hjust = 1, vjust = -0.5)

ggsave("~/work/go/visualizations/volcano_plot.png", fig4, 
       width = 12, height = 9, dpi = 300, bg = "white")


cat("Figure 4: Volcano-style Plot - Complete\n")


print("done")
