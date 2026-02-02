#library(tidyverse)
library(dplyr)
library(psych)
library(tidyr)
library(ggplot2)
library(hexbin)

# start by reading the file
df <- read.csv("~/work/data/final_dataset.csv", header = TRUE, stringsAsFactors= FALSE)

df <- df[is.finite(df$log2FoldChange) & !is.na(df$pvalue), ]

# 1: very basic overview to start
# get the structure
print("structure")
print(str(df))

# get statistic on how many NA cols studoes have--> piechart with 0, 1, 2 missing cols depicted
print("1a")
res_1a <- df %>%
  group_by(study_id) %>%
  summarise(
    na_cols = sum(sapply(cur_data()[setdiff(names(cur_data()), "study_id")],
                         function(col) all(is.na(col))))
  )
res_1a <- as.data.frame(res_1a)
print(res_1a)

# now plot it
# plot_1a <- table(res_1a$na_cols)
# pdf("~/work/descriptive_statistics/piechart_na_cols_per_study.pdf")
# pie(plot_1a, main = "NA cols per study", init.angle = 90, col = rainbow(length(plot_1a)), labels = NA)
# legend("topright", legend= names(plot_1a), fill = rainbow(length(plot_1a)), cex=0.8, bty="n")
# dev.off()

# nicer version with ggplot:
df_plot <- res_1a %>%
  group_by(na_cols) %>%                # Count how many studies have the same number of NA columns
  summarise(count = n()) %>%
  mutate(
    fraction = count / sum(count),      # Fraction of total
    label = paste(count)                # Labels for the pie slices
  )

# Create pie chart with labels on slices
p <- ggplot(df_plot, aes(x = "", y = fraction, fill = factor(na_cols))) +
  geom_col(width = 1, color = "white") +
  coord_polar(theta = "y") +
  geom_text(aes(label = label), 
            position = position_stack(vjust = 0.5)) + # place labels in middle of slices
  labs(fill = "NA columns", 
       title = "NA cols per study") +
  theme_void() +  # remove background and axes
  theme(legend.position = "right")

# Save as PDF
ggsave("~/work/descriptive_statistics/piechart_na_cols_per_study.png", p, width = 6, height = 6, dpi = 600, bg = "white")


# count how often a column is NA --> make barplot for this
print("1b")

# list of columns to check (exclude study_id)
non_id_cols <- setdiff(names(df), "study_id")

# 1) For each study, create a single-row summary: TRUE if the column is all NA in that study
per_study <- df %>%
  group_by(study_id) %>%
  summarise(across(all_of(non_id_cols), ~ all(is.na(.))), .groups = "drop")

# 2) Count across studies how many times each column was all-NA, and pivot to key-value
res_1b <- per_study %>%
  summarise(across(everything(), ~ sum(.))) %>%
  pivot_longer(everything(), names_to = "column", values_to = "n_studies_all_na") %>%
  arrange(desc(n_studies_all_na))
res_1b <- as.data.frame(res_1b)
# drop first row
print(res_1b)



# first remove study_id (i grouped after it), and data_info as I likely no longer include it anyways
plot_1b <- res_1b[-c(1, nrow(res_1b)), ]
# pdf("~/work/descriptive_statistics/how_often_coltype_na.pdf")
# barplot(plot_1b$n_studies_all_na, main="number of times a coltype is missing", ylab = "coltype", names.arg=plot_1b$column, las=2, cex.names=0.8)
# dev.off()


# onve again ggplot mightbe super verbose but it look 10x better
# Reorder columns so bars go from highest to lowest
plot_1b <- plot_1b %>%
  mutate(column = factor(column, levels = rev(column)))  # reverse for descending order in plot

# Create ggplot bar chart
p <- ggplot(plot_1b, aes(x = column, y = n_studies_all_na)) +
  geom_col(fill = "steelblue") +                     # bars in a nice color
  geom_text(aes(label = n_studies_all_na),           # add numbers on top of bars
            vjust = -0.3, size = 3) +
  labs(title = "Number of times each column type is missing",
       x = "Column",
       y = "Number of studies all-NA") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),  # rotate labels for readability
    axis.title.x = element_text(margin = margin(t = 10)), 
    axis.title.y = element_text(margin = margin(r = 10))
  )
ggsave("~/work/descriptive_statistics/how_often_coltype_na.png", p, width = 8, height = 5, dpi = 600, bg = "white")

# 2: further descriptive statistics
# get a summary
print("summary")
print(summary(df))

# further descriptive stuff
desc <- describe(df %>% select(baseMean, log2FoldChange, pvalue, FDR, avg_patient_age))
print("descriptive statistics")
print(desc)


# # 3: distributions
# # histogram baseMean
# pdf("~/work/descriptive_statistics/histogram_basemean.pdf")
# ggplot(df, aes(x = baseMean)) +
#   geom_histogram(bins = 50, fill = "skyblue", color = "black") +
#   theme_minimal() +
#   labs(title = "Verteilung von baseMean")
# dev.off()

# # density ploit logFC
# pdf("~/work/descriptive_statistics/density_logFC.pdf")
# ggplot(df, aes(x = log2FoldChange)) +
#   geom_density(fill = "orange", alpha = 0.5) +
#   theme_minimal() +
#   labs(title = "Density plot von log2FoldChange")
# dev.off()

# # 4: empirische verteilung
# # für p-vals
# pdf("~/work/descriptive_statistics/emp_distribution_pvals.pdf")
# ggplot(df, aes(x = pvalue)) +
#   stat_ecdf(geom = "step", color = "blue") +
#   theme_minimal() +
#   labs(title = "Empirische Verteilungsfunktion der p-Werte",
#        y = "F(x)", x = "pvalue")
# dev.off()

# # für logFCs
# pdf("~/work/descriptive_statistics/emp_distribution_logFC.pdf")
# ggplot(df, aes(x = log2FoldChange)) +
#   stat_ecdf(geom = "step", color = "blue") +
#   theme_minimal() +
#   labs(title = "Empirische Verteilungsfunktion der logFCs",
#        y = "F(x)", x = "pvalue")
# dev.off()



##############################
### 3: basic distributions ###
##############################
# Histogram of logFC
p <- ggplot(df, aes(x = log2FoldChange)) +
  geom_histogram(bins = 50, fill = "steelblue", alpha = 0.7) +
  geom_vline(xintercept = 0, color = "red", linetype = "dashed") +
  labs(title = "Distribution of Log Fold Changes",
       x = "Log Fold Change", y = "Count") +
  theme_minimal()
ggsave("~/work/descriptive_statistics/histogram_logFC.png", p, width = 6, height = 6, dpi = 600)

# Histogram of p-values
p <- ggplot(df, aes(x = pvalue)) +
  geom_histogram(bins = 100, fill = "coral", alpha = 0.7) +
  labs(title = "Distribution of P-values",
       x = "P-value", y = "Count") +
  theme_minimal()
ggsave("~/work/descriptive_statistics/histogram_pvalue.png", p, width = 6, height = 6, dpi = 600)

# Density plots (smoothed distributions)
p <- ggplot(df, aes(x = log2FoldChange)) +
  geom_density(fill = "steelblue", alpha = 0.5) +
  geom_vline(xintercept = 0, color = "red", linetype = "dashed") +
  labs(title = "Density Plot of Log Fold Changes") +
  theme_minimal()
ggsave("~/work/descriptive_statistics/density_plot_logFC.png", p, width = 6, height = 6, dpi = 600)


#####################################################
### 4: empirical cumulative distribution function ###
#####################################################
ecdf_logfc <- ecdf(df$log2FoldChange)
ecdf_pval <- ecdf(df$pvalue)

# Plot ECDF for logFC
png("~/work/descriptive_statistics/ECDF_logFC.png")
plot(ecdf_logfc, main = "Empirical CDF of Log Fold Changes",
     xlab = "Log Fold Change", ylab = "Cumulative Probability")
abline(v = 0, col = "red", lty = 2)
dev.off()

# Plot ECDF for p-values
png("~/work/descriptive_statistics/ECDF_pvalue.png")
plot(ecdf_pval, main = "Empirical CDF of P-values",
     xlab = "P-value", ylab = "Cumulative Probability")
dev.off()


######################
### 5: percentiles ###
######################
# percentiles logFC
percentiles_logfc <- quantile(df$log2FoldChange, probs = seq(0, 1, 0.1))
print("LogFC Percentiles:")
print(percentiles_logfc)

# Get percentiles for p-values
percentiles_pval <- quantile(df$pvalue, probs = seq(0, 1, 0.1))
print("P-value Percentiles:")
print(percentiles_pval)

# More detailed percentiles (every 5%)
detailed_percentiles_logfc <- quantile(df$log2FoldChange, probs = seq(0, 1, 0.05))
detailed_percentiles_pval <- quantile(df$pvalue, probs = seq(0, 1, 0.05))


########################################
### 6: logFC with percentile markers ###
########################################
df_cut <- df %>% filter(log2FoldChange >= quantile(log2FoldChange, 0.05) & log2FoldChange <= quantile(log2FoldChange, 0.95))
p1 <- ggplot(df_cut, aes(x = log2FoldChange)) +
  geom_histogram(aes(y = after_stat(density)), bins = 50, 
                 fill = "steelblue", alpha = 0.7) +
  geom_density(color = "darkblue", linewidth = 1) +
  geom_vline(xintercept = quantile(df_cut$log2FoldChange, c(0.25, 0.5, 0.75)), 
             color = "red", linetype = "dashed", linewidth = 0.8) +
  annotate("text", x = quantile(df_cut$log2FoldChange, 0.25), y = Inf, 
           label = "Q1", vjust = 2, color = "red") +
  annotate("text", x = quantile(df_cut$log2FoldChange, 0.5), y = Inf, 
           label = "Median", vjust = 2, color = "red") +
  annotate("text", x = quantile(df_cut$log2FoldChange, 0.75), y = Inf, 
           label = "Q3", vjust = 2, color = "red") +
  labs(title = "LogFC Distribution with Quartiles",
       x = "Log Fold Change", y = "Density") +
  theme_minimal()
ggsave("~/work/descriptive_statistics/percentile_histogram_logFC.png", p1, width = 6, height = 6, dpi = 600)


################################################
### 7: comparison by tissue and perturbation ###
################################################
# Compare distributions across tissues
p <- ggplot(df_cut, aes(x = log2FoldChange, fill = tissue)) +
  geom_density(alpha = 0.5) +
  labs(title = "LogFC Distribution by Tissue") +
  theme_minimal()
ggsave("~/work/descriptive_statistics/logFCs_by_tissue.png", p, width = 10, height = 6, dpi = 600)


# Compare distributions across conditions
p <- ggplot(df_cut, aes(x = log2FoldChange, fill = perturbation)) +
  geom_density(alpha = 0.5) +
  labs(title = "LogFC Distribution by Condition") +
  theme_minimal()
ggsave("~/work/descriptive_statistics/logFCs_by_perturbation.png", p, width = 10, height = 6, dpi = 600)


##################################################
### 8: QQ plot (comapre to normal distributin) ###
##################################################
png("~/work/descriptive_statistics/QQ-plot_logFC.png")
qqnorm(df$log2FoldChange, main = "Q-Q Plot: LogFC vs Normal Distribution")
qqline(df$log2FoldChange, col = "red")
dev.off() 

# 2million datapoints lead to masive overplotting effectively hiding info on the density of values
# so make use of hexagonal bining to showcase that better
# Create a data frame with theoretical quantiles
qq_result <- qqnorm(df$log2FoldChange, plot.it = FALSE)
qq_data <- data.frame(
  theoretical = qq_result$x,
  sample = qq_result$y
)

png("~/work/descriptive_statistics/QQ-plot_logFC_hexbin.png", width = 800, height = 800)
ggplot(qq_data, aes(x = theoretical, y = sample)) +
  geom_hex(bins = 100) +
  geom_abline(intercept = 0, slope = 1, color = "red", linewidth = 1) +
  scale_fill_viridis_c(name = "Count", trans = "log10") +
  labs(x = "Theoretical Quantiles", 
       y = "Sample Quantiles",
       title = "Q-Q Plot: LogFC vs Normal Distribution") +
  theme_bw()
dev.off()


########################
### 9: summary table ###
########################
print("summary table")
summary_stats <- df %>%
  summarise(
    mean_logfc = mean(log2FoldChange),
    median_logfc = median(log2FoldChange),
    sd_logfc = sd(log2FoldChange),
    q25_logfc = quantile(log2FoldChange, 0.25),
    q75_logfc = quantile(log2FoldChange, 0.75),
    mean_pval = mean(pvalue),
    median_pval = median(pvalue)
  )
print(summary_stats)




# # 5: grouped statistics
# # nach tissue
# pdf("~/work/descriptive_statistics/logFCs_by_tissue.pdf")
# ggplot(df, aes(x = tissue, y = log2FoldChange, fill = tissue)) +
#   geom_boxplot() +
#   theme_minimal() +
#   labs(title = "Verteilung von log2FoldChange nach Gewebe (tissue)") +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1))
# dev.off()

# # nach condition
# pdf("~/work/descriptive_statistics/logFCs_by_perturbation.pdf")
# ggplot(df, aes(x = perturbation, y = log2FoldChange, fill = tissue)) +
#   geom_boxplot() +
#   theme_minimal() +
#   labs(title = "Verteilung von log2FoldChange nach Perturbation") +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1))
# dev.off()

# 6: first correlations




# 7: broad classification of diseases
# perturbation_types <- c("neurological / neurodegenerative", "cardiovascular / metabolic", "cancers", "autoimmune / inflammatory", "infectious", "stress", "psychological")
# diseases_per_type <- c(7, 6, 5, 6, 1)
# pdf("~/work/descriptive_statistics/broad_classification_perturbations.pdf")
# pie(diseases_per_type, init.angle=90, main="broad classification", labels=NA, col=rainbow(5))
# legend("topright", legend=perturbation_types, fill = rainbow(5), cex=0.8, bty="n")
# dev.off()


perturbation_category_distribution <- table(df$perturbation_category)

# Create data frame with percentages for legend labels
df_plot <- data.frame(
  type = names(perturbation_category_distribution),
  count = as.numeric(perturbation_category_distribution)
) %>%
  mutate(
    fraction = count / sum(count),
    percentage = sprintf("%.2f%%", fraction * 100),
    # Combine type name with percentage for legend
    type_with_pct = paste0(type, " (", percentage, ")")
  )

# Create pie chart without labels on the chart itself
p <- ggplot(df_plot, aes(x = "", y = fraction, fill = type_with_pct)) +
  geom_col(width = 1, color = "white") +
  coord_polar(theta = "y") +
  labs(title = "Broad classification of perturbations", 
       fill = "Perturbation type") +
  theme_void() +
  theme(legend.position = "right",
  plot.background = element_rect(fill = "white", color = NA))

# Save to PDF
ggsave("~/work/descriptive_statistics/broad_classification_perturbations.png", p, width = 6, height = 6, dpi = 600, bg = "white")
print("done")
