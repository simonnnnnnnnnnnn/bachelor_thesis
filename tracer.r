library(dplyr)


df <- read.csv("~/work/data/final_dataset.csv", header = TRUE, stringsAsFactors = FALSE)
df <- df[is.finite(df$log2FoldChange) & !is.na(df$gene_id) & df$gene_id != "", ]



candidate_df <- df[df$gene_id == "HMCN2", ]

cat("occurences ", nrow(candidate_df),"\n")
cat("mean abs logFC ", mean(abs(candidate_df$log2FoldChange)), "\n")