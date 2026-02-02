# options(error = function() {
#     cat("\n---- TRACEBACK ----\n")
#     traceback()
#     cat("--------------------\n")
#     quit(status = 1)
# })
options(error = function() { traceback(2); quit(status = 1) })


# ok
#install.packages("openxlsx")
#BiocManager::install("biomaRt") # this will come in handy once only NCBI or Ensemble notations are available
#install.packages("tidyverse")
library(openxlsx)
library(dplyr)
#library(biomaRt)
library(readxl)
library(readr)
library(docxtractr)
#library(tidyverse)
#print("everything there")
# # mass comment
# #strg +k +c
# # undo it
# # strg k u


###############
### study 1 ###
###############
# name: RNA_sequencing_analysis_of_hepatocellular_carcinoma_identified_oxidative_phosphorylation_as_a_major_pathologic_feature
infile <- "studies/RNA_sequencing_analysis_of_hepatocellular_carcinoma_identified_oxidative_phosphorylation_as_a_major_pathologic_feature/table1_total_DE_genes.xlsx"
df1 <- read.xlsx(xlsxFile = infile, sheet = 1, colNames = TRUE)
print(head(df1))
ages1 <- c(86, 73, 84, 68, 78, 86, 64, 96, 65, 76, 84, 78, 69, 70, 71, 65, 68)
avg_patient_age1 <- rep(mean(ages1), nrow(df1))
data_info1 <- rep("raw", nrow(df1))
perturbation1 <- rep("hepatocellular_carcinoma", nrow(df1))
tissue1 <- rep("liver", nrow(df1))
study_id1 <- rep(1, nrow(df1))
perturbation_category1 <- rep("cancers", nrow(df1))
dataset_id <- rep(1, nrow(df1))

# bind the extra cols
big_table <- df1
big_table$perturbation <- perturbation1
big_table$tissue <- tissue1
big_table$avg_patient_age <- avg_patient_age1
big_table$data_info <- data_info1
big_table$study_id <- study_id1
big_table$perturbation_category <- perturbation_category1
big_table$dataset_id <- dataset_id

# drop unused columns
big_table <- big_table %>% dplyr::select(-lfcSE, -stat)
print(head(big_table))


###############
### study 2 ###
###############
# name: Transcriptome_analysis_of_human_heart_failure_reveals_dysregulated_cell_adhesion_in_dilated_cardiomyopathy_and_activated_immune_pathways_in_ischemic_heart_failure
infile2 <- "studies/Transcriptome_analysis_of_human_heart_failure_reveals_dysregulated_cell_adhesion_in_dilated_cardiomyopathy_and_activated_immune_pathways_in_ischemic_heart_failure/12864_2018_5213_MOESM4_ESM.xlsx"
df2 <- read.xlsx(xlsxFile = infile2, sheet = 1, startRow = 3, colNames = TRUE)
print(head(df2))
ages_infile2 <- "studies/Transcriptome_analysis_of_human_heart_failure_reveals_dysregulated_cell_adhesion_in_dilated_cardiomyopathy_and_activated_immune_pathways_in_ischemic_heart_failure/patient_characteristics.xlsx"
df_ages2 <- read.xlsx(xlsxFile = ages_infile2, sheet = 1, startRow = 2, colNames = TRUE)
print(head(df_ages2))
avg_patient_age2 <- mean(df_ages2$Age.at.Transplant)
data_info2 <- rep("raw", nrow(df2))
perturbation2 <- rep("dilated_heart_failure_(DCM)", nrow(df2))
tissue2 <- rep("heart", nrow(df2))
study_id2 <- rep(2, nrow(df2))
perturbation_category2 <- rep("cardiovascular_metabolic", nrow(df2))
dataset_id <- rep(2, nrow(df2))

# append everything to the big table
# also append genes, logFC, FDR from df2
# fill columns that wont have values with NA to have a placeholder
print(nrow(big_table)) # check before and after appending to validate
new_rows2 <- data.frame(
    gene_id = df2$Gene,
    baseMean =df2$NF_mean,
    log2FoldChange = df2$FC,
    pvalue = df2$Pval,
    FDR = df2$FDR,
    perturbation = perturbation2,
    tissue = tissue2,
    avg_patient_age = avg_patient_age2,
    data_info = data_info2,
    study_id = study_id2,
    perturbation_category = perturbation_category2,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows2)
print(nrow(big_table))
print("2 done")


# second table: ischemic left ventricular
df2_2 <- read.xlsx(xlsxFile = infile2, sheet = 2, startRow = 3, colNames = TRUE)
data_info2_2 <- rep("raw", nrow(df2_2))
perturbation2_2 <- rep("ischemic_heart_failure_(DCM)", nrow(df2_2))
tissue2_2 <- rep("heart", nrow(df2_2))
study_id2_2 <- rep(2, nrow(df2_2))
perturbation_category2_2 <- rep("cardiovascular_metabolic", nrow(df2_2))
dataset_id <- rep(3, nrow(df2_2))

new_rows2_2 <- data.frame(
    gene_id = df2_2$Gene,
    baseMean =df2_2$NF_mean,
    log2FoldChange = df2_2$FC,
    pvalue = df2_2$Pval,
    FDR = df2_2$FDR,
    perturbation = perturbation2_2,
    tissue = tissue2_2,
    avg_patient_age = NA_character_,
    data_info = data_info2_2,
    study_id = study_id2_2,
    perturbation_category = perturbation_category2_2,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows2_2)
print(nrow(big_table))

# ###############
# ### study 3 ###
# ###############
# # name: Whole transcriptome RNA-seq reveals key regulatory factors involved in type 2 diabetes pathology in peripheral fat of Asian Indians
# # here there is a difficulty: the study has a bunch of miRNAs that have their own kind of notation
# # but first things first: import the data
# infile3 <- "studies/Whole transcriptome RNA-seq reveals key regulatory factors involved in type 2 diabetes pathology in peripheral fat of Asian Indians/DE_values.xlsx"

# # get the first (relevant) sheet in:
# df3_1 <- read.xlsx(xlsxFile = infile3, sheet = 2, colNames = TRUE)
# print(head(df3_1))
# data_info3_1 <- rep("raw", nrow(df3_1))
# perturbation3_1 <- rep("diabetes", nrow(df3_1))
# tissue3_1 <- rep("femoral_fat", rep(nrow(df3_1)))
# study_id3_1 <- rep(3, nrow(df3_1))
# perturbation_category3_1 <- rep("autoimmune_inflammatory", nrow(df3_1))
# dataset_id <- rep(3, nrow(df3_1))

# new_rows3_1 <- data.frame(
#     gene_id = df3_1$Gene,
#     baseMean = df3_1$Mean_Control,
#     log2FoldChange = df3_1$LogFC,
#     pvalue = df3_1$Pvalue,
#     FDR = df3_1$FDR,
#     perturbation = perturbation3_1,
#     tissue = tissue3_1,
#     avg_patient_age = NA_character_,
#     data_info = data_info3_1,
#     study_id = study_id3_1,
#     perturbation_category = perturbation_category3_1,
#     dataset_id = dataset_id
# )
# big_table <- rbind(big_table, new_rows3_1)
# print(nrow(big_table))

# ------------------------------------- ask here ------------------------------------------------------------------------

# # now the second relevant sheet
# df3_2 <- read.xlsx(xlsxFile = infile3, sheet = 3, colNames = TRUE)

# # handle the miRNA Notation
# ensembl <- biomaRt::useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")
# mirnas <- df3_2$Gene
# clean_mirnas <- toupper(gsub("hsa-", "", mirnas))
# print(head(clean_mirnas))
# mirna_map <- biomaRt::getBM(attributes = c("hgnc_symbol"), filters = "hgnc_symbol", values = "genes", mart = ensembl)
# print(head(mirna_map))

# ----------------------------------------------------------------------------------------------------------------------

###############
### study 4 ###
###############
# name: Common gene expression signatures in Parkinson’s disease are driven by changes in cell composition
infile4 <- "studies/Common gene expression signatures in Parkinson’s disease are driven by changes in cell composition/complete_DE_results.xlsx"
df4_1 <- read.xlsx(xlsxFile = infile4, sheet = 1, colNames = TRUE)
data_info4_1 <- rep("raw", nrow(df4_1))
perturbation4_1 <- rep("parkinson", nrow(df4_1))
tissue4_1 <- rep("prefrontal_cortex", nrow(df4_1))
study_id4_1 <- rep(4, nrow(df4_1))
perturbation_category4_1 <- rep("neurological_neurodegenerative", nrow(df4_1))
dataset_id <- rep(4, nrow(df4_1))

# get the avg patient age
age_infile4 <- "studies/Common gene expression signatures in Parkinson’s disease are driven by changes in cell composition/patient_characteristics.xlsx"
df4_1_age <- read.xlsx(xlsxFile = age_infile4, sheet = 1, colNames = TRUE)
ages4_1 <- rep(mean(df4_1_age[[5]][df4_1_age[[3]] == "Park West"]), nrow(df4_1))
print(head(ages4_1))

# prepare new rows
new_rows4_1 <- data.frame(
    gene_id = df4_1$GeneSymbol,
    baseMean = df4_1$baseMean,
    log2FoldChange = df4_1$log2FoldChange,
    pvalue = df4_1$pvalue,
    FDR = NA_character_,
    perturbation = perturbation4_1,
    tissue = tissue4_1,
    avg_patient_age = ages4_1,
    data_info = data_info4_1,
    study_id = study_id4_1,
    perturbation_category = perturbation_category4_1,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows4_1)
print(nrow(big_table))

# second sheet
df4_2 <- read.xlsx(xlsxFile = infile4, sheet = 2, colNames = TRUE)
data_info4_2 <- rep("raw", nrow(df4_2))
perturbation4_2 <- rep("parkison", nrow(df4_2))
tissue4_2 <- rep("prefrontal_cortex", nrow(df4_2))
study_id4_2 <- rep(4, nrow(df4_2))
perturbation_category4_2 <- rep("neurological_neurodegenerative", nrow(df4_2))
dataset_id <- rep(5, nrow(df4_2))

# again the ages
ages4_2 <- rep(mean(df4_1_age[[5]][df4_1_age[[3]] == "Netherlands Brain Bank"]), nrow(df4_2))

# new rows
new_rows4_2 <- data.frame(
    gene_id = df4_2$GeneSymbol,
    baseMean = df4_2$baseMean,
    log2FoldChange = df4_2$log2FoldChange,
    pvalue = df4_2$pvalue,
    FDR = NA_character_,
    perturbation = perturbation4_2,
    tissue = tissue4_2,
    avg_patient_age = ages4_2,
    data_info = data_info4_2,
    study_id = study_id4_2,
    perturbation_category = perturbation_category4_2,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows4_2)
print(nrow(big_table))

###############
### study 5 ###
###############

# decided to give 2 dataset ids as one table has inhibitory neurons and the other excitory ones

# name: Identification of epilepsy-associated neuronal subtypes and gene expression underlying epileptogenesis
infile5 <- "studies/Identification of epilepsy-associated neuronal subtypes and gene expression underlying epileptogenesis/full_data.xlsx"
df5_1 <- read.xlsx(xlsxFile = infile5, sheet = 6, startRow = 4, cols = 1:9, colNames = TRUE)
data_info5_1 <- rep("bonferroni", nrow(df5_1))
perturbation5_1 <- rep("TLE", nrow(df5_1))
tissue5_1 <- rep("temporal_cortex_inhibitory_cells", nrow(df5_1))
study_id5_1 <- rep(5, nrow(df5_1))
perturbation_category5_1 <- rep("neurological_neurodegenerative", nrow(df5_1))
dataset_id <- rep(6, nrow(df5_1))

# ages --> out until clarification
#age_infile5 <- read.xlsx(xlsxFile = infile4, sheet = 6, startRow = 4, cols = 1:9, colNames = TRUE)

new_rows5_1 <- data.frame(
    gene_id = df5_1$Gene,
    baseMean = df5_1$baseMean,
    log2FoldChange = df5_1$log2FoldChange,
    pvalue = df5_1$pvalue,
    FDR = NA_character_,
    perturbation = perturbation5_1,
    tissue = tissue5_1,
    avg_patient_age = NA_character_,
    data_info = data_info5_1,
    study_id = study_id5_1,
    perturbation_category = perturbation_category5_1,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows5_1)
print(nrow(big_table))

# second table
df5_2 <- read.xlsx(xlsxFile = infile5, sheet = 6, startRow = 4, cols = 12:20, colNames = TRUE)
data_info5_2 <- rep("bonferroni", nrow(df5_2))
perturbation5_2 <- rep("TLE", nrow(df5_2))
tissue5_2 <- rep("temporal_cortex_excitory_cells", nrow(df5_2))
study_id5_2 <- rep(5, nrow(df5_2))
perturbation_category5_2 <- rep("neurological_neurodegenerative", nrow(df5_2))
dataset_id <- rep(7, nrow(df5_2))

# ages --> out until clarification
#age_infile5 <- read.xlsx(xlsxFile = infile4, sheet = 6, startRow = 4, cols = 1:9, colNames = TRUE)

new_rows5_2 <- data.frame(
    gene_id = df5_2$Gene,
    baseMean = df5_2$baseMean,
    log2FoldChange = df5_2$log2FoldChange,
    pvalue = df5_2$pvalue,
    FDR = NA_character_,
    perturbation = perturbation5_2,
    tissue = tissue5_2,
    avg_patient_age = NA_character_,
    data_info = data_info5_2,
    study_id = study_id5_2,
    perturbation_category = perturbation_category5_2,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows5_2)
print(nrow(big_table))


###############
### study 6 ###
###############
# name: RNA-seq and Network Analysis Reveal Unique Chemokine Activity Signatures in the Synovial Tissue of Patients With Rheumatoid Arthritis
infile6 <- "studies/RNA-seq and Network Analysis Reveal Unique Chemokine Activity Signatures in the Synovial Tissue of Patients With Rheumatoid Arthritis/datafile.xlsx"
# since xls is apparently not a zip based format like xlsx is: different method to parse it
df6 <- read.xlsx(xlsxFile = infile6, sheet = 1, colNames = TRUE)
valid6 <- !is.na(suppressWarnings(as.numeric(df6$log2FoldChange))) # check where log2FoldChange has real values, not empty cells or #NAME
genes6 <- df6$gene_id[valid6]
base6 <- df6$BaseMean[valid6]
logFC6 <- df6$log2FoldChange[valid6]
pval6 <- df6$pValue[valid6]
# no FDR listed
age6 <- mean(c(73, 62, 61, 57, 72, 70, 70, 64, 52))

data_info6 <- rep("bonferroni", length(genes6))
perturbation6 <- rep("Rheumatoid arthritis", length(genes6))
tissue6 <- rep("synovial joint", length(genes6))
study_id6 <- rep(6, length(genes6))
perturbation_category6 <- rep("autoimmune_inflammatory", length(genes6))
dataset_id <- rep(8, length(genes6))

new_rows6 <- data.frame(
    gene_id = genes6,
    baseMean = base6,
    log2FoldChange = logFC6,
    pvalue = pval6,
    FDR = NA_character_,
    perturbation = perturbation6,
    tissue = tissue6,
    avg_patient_age = age6,
    data_info = data_info6,
    study_id = study_id6,
    perturbation_category = perturbation_category6,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows6)
print(nrow(big_table))


###############
### study 7 ###
###############
# name: Profound gene expression changes in the epithelial monolayer of active ulcerative colitis and Crohn’s disease
# here only the median ages are available so they will be used here
infile7 <- "studies/Profound gene expression changes in the epithelial monolayer of active ulcerative colitis and Crohn’s disease/IBDa_vs_Hc.xlsx"
df7_1 <- read.xlsx(xlsxFile = infile7, sheet = 1, colNames = TRUE)
data_info7_1 <- rep("bonferroni", nrow(df7_1))
perturbation7_1 <- rep("inflammatory_bowel_disease_active_inflammation", nrow(df7_1))
tissue7_1 <- rep("epithelium", nrow(df7_1))
age7_1 <- rep(50, nrow(df7_1))
study_id7_1 <- rep(7, nrow(df7_1))
perturbation_category7_1 <- rep("autoimmune_inflammatory", nrow(df7_1))
dataset_id <- rep(9, nrow(df7_1))

new_rows7_1 <- data.frame(
    gene_id = df7_1$external_gene_name,
    baseMean = NA_character_,
    log2FoldChange = df7_1$logFC,
    pvalue = df7_1$P.Value,
    FDR = NA_character_,
    perturbation = perturbation7_1,
    tissue = tissue7_1,
    avg_patient_age = age7_1,
    data_info = data_info7_1,
    study_id = study_id7_1,
    perturbation_category = perturbation_category7_1,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows7_1)
print(nrow(big_table))

# next subcondition
df7_2 <- read.xlsx(xlsxFile = infile7, sheet = 2, colNames = TRUE)
data_info7_2 <- rep("bonferroni", nrow(df7_2))
perturbation7_2 <- rep("ulcerative_colitis_active_inflammation", nrow(df7_2))
tissue7_2 <- rep("epithelium", nrow(df7_2))
age7_2 <- rep(38, nrow(df7_2))
study_id7_2 <- rep(7, nrow(df7_2))
perturbation_category7_2 <- rep("autoimmune_inflammatory", nrow(df7_2))
dataset_id <- rep(10, nrow(df7_2))

new_rows7_2 <- data.frame(
    gene_id = df7_2$external_gene_name,
    baseMean = NA_character_,
    log2FoldChange = df7_2$logFC,
    pvalue = df7_2$P.Value,
    FDR = NA_character_,
    perturbation = perturbation7_2,
    tissue = tissue7_2,
    avg_patient_age = age7_2,
    data_info = data_info7_2,
    study_id = study_id7_2,
    perturbation_category = perturbation_category7_2,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows7_2)
print(nrow(big_table))

# next subcondition
df7_3 <- read.xlsx(xlsxFile = infile7, sheet = 3, colNames = TRUE)
data_info7_3 <- rep("bonferroni", nrow(df7_3))
perturbation7_3 <- rep("crohns_disease_active_inflammation", nrow(df7_3))
tissue7_3 <- rep("epithelium", nrow(df7_3))
age7_3 <- rep(33, nrow(df7_3))
study_id7_3 <- rep(7, nrow(df7_3))
perturbation_category7_3 <- rep("autoimmune_inflammatory", nrow(df7_3))
dataset_id <- rep(11, nrow(df7_3))

new_rows7_3 <- data.frame(
    gene_id = df7_3$external_gene_name,
    baseMean = NA_character_,
    log2FoldChange = df7_3$logFC,
    pvalue = df7_3$P.Value,
    FDR = NA_character_,
    perturbation = perturbation7_3,
    tissue = tissue7_3,
    avg_patient_age = age7_3,
    data_info = data_info7_3,
    study_id = study_id7_3,
    perturbation_category = perturbation_category7_3,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows7_3)
print(nrow(big_table))

# next subcondition
df7_4 <- read.xlsx(xlsxFile = infile7, sheet = 4, colNames = TRUE)
data_info7_4 <- rep("bonferroni", nrow(df7_4))
perturbation7_4 <- rep("ulceratice_colitis_no_inflammation", nrow(df7_4))
tissue7_4 <- rep("epithelium", nrow(df7_4))
age7_4 <- rep(47, nrow(df7_4))
study_id7_4 <- rep(7, nrow(df7_4))
perturbation_category7_4 <- rep("autoimmune_inflammatory", nrow(df7_4))
dataset_id <- rep(12, nrow(df7_4))

new_rows7_4 <- data.frame(
    gene_id = df7_4$external_gene_name,
    baseMean = NA_character_,
    log2FoldChange = df7_4$logFC,
    pvalue = df7_4$P.Value,
    FDR = NA_character_,
    perturbation = perturbation7_4,
    tissue = tissue7_4,
    avg_patient_age = age7_4,
    data_info = data_info7_4,
    study_id = study_id7_4,
    perturbation_category = perturbation_category7_4,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows7_4)
print(nrow(big_table))

# next subcondition
df7_5 <- read.xlsx(xlsxFile = infile7, sheet = 5, colNames = TRUE)
data_info7_5 <- rep("bonferroni", nrow(df7_5))
perturbation7_5 <- rep("crohns_disease_no_inflammation", nrow(df7_5))
tissue7_5 <- rep("epithelium", nrow(df7_5))
age7_5 <- rep(42, nrow(df7_5))
study_id7_5 <- rep(7, nrow(df7_5))
perturbation_category7_5 <- rep("autoimmune_inflammatory", nrow(df7_5))
dataset_id <- rep(13, nrow(df7_5))

new_rows7_5 <- data.frame(
    gene_id = df7_5$external_gene_name,
    baseMean = NA_character_,
    log2FoldChange = df7_5$logFC,
    pvalue = df7_5$P.Value,
    FDR = NA_character_,
    perturbation = perturbation7_5,
    tissue = tissue7_5,
    avg_patient_age = age7_5,
    data_info = data_info7_5,
    study_id = study_id7_5,
    perturbation_category = perturbation_category7_5,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows7_5)
print(nrow(big_table))


# ###############
# ### study 8 ###
# ###############
# # name: A combined approach with gene-wise normalization improves the analysis of RNA-seq data in human breast cancer subtypes
# infile8_1 <- "studies/A combined approach with gene-wise normalization improves the analysis of RNA-seq data in human breast cancer subtypes/S3_DEGs_identified_in_TNBC_and_ER+HER2-BC.xlsx"
# df8_1 <- read.xlsx(xlsxFile = infile8_1, sheet = 1, colNames = TRUE)
# data_info8_1 <- rep("bonferroni", nrow(df8_1))
# perturbation8_1 <- rep("breast_cancer", nrow(df8_1))
# tissue8_1 <- rep("breast", nrow(df8_1))
# # age not found
# study_id8_1 <- rep(8, nrow(df8_1))
# perturbation_category8_1 <- rep("cancers", nrow(df8_1))
# dataset_id <- rep(14, nrow(df8_1))

# new_rows8_1 <- data.frame(
#     gene_id = df8_1$symb,
#     baseMean = df8_1$baseMean,
#     log2FoldChange = df8_1$log2FoldChange,
#     pvalue = df8_1$pvalue,
#     FDR = NA_character_,
#     perturbation = perturbation8_1,
#     tissue = tissue8_1,
#     avg_patient_age = NA_character_,
#     data_info = data_info8_1,
#     study_id = study_id8_1,
#     perturbation_category = perturbation_category8_1,
#     dataset_id = dataset_id
# )
# big_table <- rbind(big_table, new_rows8_1)
# print(nrow(big_table))

# # next table
# infile8_2 <- "studies/A combined approach with gene-wise normalization improves the analysis of RNA-seq data in human breast cancer subtypes/S4_DEGs_uniquely_identified_in_TNBC.xlsx"
# df8_2 <- read.xlsx(xlsxFile = infile8_2, sheet = 1, colNames = TRUE)
# data_info8_2 <- rep("bonferroni", nrow(df8_2))
# perturbation8_2 <- rep("breast_cancer", nrow(df8_2))
# tissue8_2 <- rep("breast", nrow(df8_2))
# # age not found
# study_id8_2 <- rep(8, nrow(df8_2))
# perturbation_category8_2 <- rep("cancers", nrow(df8_2))
# dataset_id <- rep(15, nrow(df8_2))

# new_rows8_2 <- data.frame(
#     gene_id = df8_2$symb,
#     baseMean = df8_2$baseMean,
#     log2FoldChange = df8_2$log2FoldChange,
#     pvalue = df8_2$pvalue,
#     FDR = NA_character_,
#     perturbation = perturbation8_2,
#     tissue = tissue8_2,
#     avg_patient_age = NA_character_,
#     data_info = data_info8_2,
#     study_id = study_id8_2,
#     perturbation_category = perturbation_category8_2,
#     dataset_id = dataset_id
# )
# big_table <- rbind(big_table, new_rows8_2)
# print(nrow(big_table))

# # next table
# infile8_3 <- "studies/A combined approach with gene-wise normalization improves the analysis of RNA-seq data in human breast cancer subtypes/S5_DEGs_uniquely_in_ER+HER2-BC5.xlsx"
# df8_3 <- read.xlsx(xlsxFile = infile8_3, sheet = 1, colNames = TRUE)
# data_info8_3 <- rep("bonferroni", nrow(df8_3))
# perturbation8_3 <- rep("breast_cancer", nrow(df8_3))
# tissue8_3 <- rep("breast", nrow(df8_3))
# # age not found
# study_id8_3 <- rep(8, nrow(df8_3))
# perturbation_category8_3 <- rep("cancers", nrow(df8_3))
# dataset_id <- rep(16, nrow(df8_3))

# new_rows8_3 <- data.frame(
#     gene_id = df8_3$symb,
#     baseMean = df8_3$baseMean,
#     log2FoldChange = df8_3$log2FoldChange,
#     pvalue = df8_3$pvalue,
#     FDR = NA_character_,
#     perturbation = perturbation8_3,
#     tissue = tissue8_3,
#     avg_patient_age = NA_character_,
#     data_info = data_info8_3,
#     study_id = study_id8_3,
#     perturbation_category = perturbation_category8_3,
#     dataset_id = dataset_id
# )
# big_table <- rbind(big_table, new_rows8_3)
# print("study8")
# print(nrow(big_table))


###############
### study 9 ###
###############
# name: Identification of differentially expressed genes in non-small cell lung cancer
# ah yes the first one with a table in docx
infile9 <- "studies/Identification of differentially expressed genes in non-small cell lung cancer/aging-v11i23-102521-supplementary-material-SD1.docx"
doc9 <- docxtractr::read_docx(infile9)
table9 <- docxtractr::docx_extract_tbl(doc9, tbl_number = 1)
base_table9 <- as.data.frame(table9)
base_table9 <- base_table9[rowSums(!is.na(base_table9) & base_table9 != "") > 1, ] # get rid of the weird rows with only one col having a value
print(head(base_table9))
# change here
data_info9 <- rep("bonferroni", nrow(base_table9))
perturbation9 <- rep("non_small_lung_cancer", nrow(base_table9))
tissue9 <- rep("lung", nrow(base_table9))
study_id9 <- rep(9, nrow(base_table9))
perturbation_category9 <- rep("cancers", nrow(base_table9))
dataset_id <- rep(17, nrow(base_table9))

new_rows9 <- data.frame(
    gene_id = base_table9$Gene.symbol,
    baseMean = NA_character_,
    log2FoldChange = base_table9$Log2FC..T.vs.N.,
    pvalue = base_table9$P.value,
    FDR = NA_character_,
    perturbation = perturbation9,
    tissue = tissue9,
    avg_patient_age = NA_character_,
    data_info = data_info9,
    study_id = study_id9,
    perturbation_category = perturbation_category9,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows9)
print("study9")
print(nrow(big_table))


################
### study 10 ###
################
# name: RNA sequencing analyses reveal novel differentially expressed genes and pathways in pancreatic cancer
infile10 <- "studies/RNA sequencing analyses reveal novel differentially expressed genes and pathways in pancreatic cancer/oncotarget-08-42537-s002.xlsx"
df10 <- read.xlsx(xlsxFile = infile10, sheet = 1, startRow = 2, colNames = TRUE)
data_info10 <- rep("bonferroni", nrow(df10))
perturbation10 <- rep("pancreatic_cancer", nrow(df10))
tissue10 <- rep("pancreas", nrow(df10))
age10 <- rep(mean(c(58, 67, 56, 62, 83, 59, 61, 59, 64, 59)), nrow(df10)) # may need to revisti this
study_id10 <- rep(10, nrow(df10))
perturbation_category10 <- rep("cancers", nrow(df10))
dataset_id <- rep(18, nrow(df10))

new_rows10 <- data.frame(
    gene_id = df10$Symbol,
    baseMean = NA_character_,
    log2FoldChange = df10[[3]],
    pvalue = df10[[4]],
    FDR = df10[[5]],
    perturbation = perturbation10,
    tissue = tissue10,
    avg_patient_age = age10,
    data_info = data_info10,
    study_id = study_id10,
    perturbation_category = perturbation_category10,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows10)
print("study10")
print(nrow(big_table))


################
### study 11 ###
################
# name: RNA editing regulates glutamatergic synapses in the prefrontal cortex of a molecular subtype of Amyotrophic Lateral Sclerosis
infile11_1 <- "studies/RNA editing regulates glutamatergic synapses in the frontal cortex of a molecular subtype of Amyotrophic Lateral Sclerosis/10020_2024_863_MOESM6_ESM.xlsx"
df11_1 <- readxl::read_excel(infile11_1, sheet = 1)
df11_1 <- df11_1[1:60098, ]
# here convert ensemble names to HGNC as the existing HGNC column is patchy at best
# ensembl <-  biomaRt::useMart("ensembl", dataset = "hsapiens_gene_ensembl")
# genes11_1 <- biomaRt::getBM(attributes = "hgnc_symbol", filters = "ensembl_gene_id", values = df11_1$ensembl, mart = ensembl)
# print("genes11_1")
# print(nrow(genes11_1))
# print(head(genes11_1))

# print("df11_1")
# print(nrow(df11_1))
# df11_1_temp <- data.frame(
#     ensembl = df11_1$ensembl,
#     hgnc = genes11_1
# )

# merge that into df11_1
# df11_1_merged <- merge(df11_1, genes11_1, by.x = "ensembl", by.y = "ensembl_gene_id", all.x = TRUE)
# print(head(df11_1_merged))
# i hope all can be converted, if not I know why the column is so patchy



# when converting ensembl IDs to HGNC the reason the column was so patchy becomes clear: many dont even have an HGNC equivalent...
# so i can just use the original hgnc column
df11_1 <- df11_1[!is.na(df11_1$hgnc_symbol) & df11_1$hgnc_symbol != "", ]
df11_1 <- as.data.frame(df11_1)
print(head(df11_1))
perturbation11_1 <- rep("amyotrophic_lateral_sclerosis", nrow(df11_1))
tissue11_1 <- rep("prefrontal_cortex", nrow(df11_1))
age11_1 <- rep(62, nrow(df11_1))
data_info11_1 <- rep("bonferroni", nrow(df11_1))
study_id11_1 <- rep(11, nrow(df11_1))
perturbation_category11_1 <- rep("neurological_neurodegenerative", nrow(df11_1))
dataset_id <- rep(19, nrow(df11_1))

new_rows11_1 <- data.frame(
    gene_id = df11_1$hgnc_symbol,
    baseMean = df11_1$baseMean,
    log2FoldChange = df11_1$log2FoldChange,
    pvalue = df11_1$pvalue,
    FDR = NA_character_,
    perturbation = perturbation11_1,
    tissue = tissue11_1,
    avg_patient_age = NA_character_,
    data_info = data_info11_1,
    study_id = study_id11_1,
    perturbation_category = perturbation_category11_1,
    dataset_id = dataset_id
)
print(head(new_rows11_1))
big_table <- rbind(big_table, new_rows11_1)
print("study11")
print(nrow(big_table))



# # uses transcript expression, very odd gene symbols, many duplicative, keeping it out for now
# # second file
# infile11_2 <- "studies/RNA editing regulates glutamatergic synapses in the frontal cortex of a molecular subtype of Amyotrophic Lateral Sclerosis/10020_2024_863_MOESM7_ESM.xlsx"
# df11_2 <- readxl::read_excel(infile11_2, sheet = 1)
# # df11_2 <- as.data.frame(df11_2)
# # print(paste("rows read:", nrow(df11_2)))
# perturbation11_2 <- rep("amyotrophic_lateral_sclerosis", nrow(df11_2))
# tissue11_2 <- rep("prefrontal_cortex", nrow(df11_2))
# age11_1 <- rep(62, nrow(df11_2))
# data_info11_2 <- rep("bonferroni", nrow(df11_2))
# study_id11_2 <- rep(11, nrow(df11_2))
# perturbation_category11_2 <- rep("neurological_neurodegenerative", nrow(df11_2))
# dataset_id <- rep(20, nrow(df11_2))

# new_rows11_2 <- data.frame(
#     gene_id = df11_2$geneNames,
#     baseMean = NA_character_,
#     log2FoldChange = df11_2$log2FoldChange,
#     pvalue = df11_2$pval,
#     FDR = df11_2$qval,
#     perturbation = perturbation11_2,
#     tissue = tissue11_2,
#     avg_patient_age = NA_character_,
#     data_info = data_info11_2,
#     study_id = study_id11_2,
#     perturbation_category = perturbation_category11_2
# )
# print(head(new_rows11_2))
# big_table <- rbind(big_table, new_rows11_2)
# print("study11")
# print(nrow(big_table))


#################################
### study 12: batch 2 study 1 ###
#################################
# name: Brain macrophages acquire distinct transcriptomes in multiple sclerosis lesions and normal appearing white matter
infile12 <- "studies/Brain macrophages acquire distinct transcriptomes in multiple sclerosis lesions and normal appearing white matter/40478_2021_1306_MOESM6_ESM.xlsx"
ages12 <- read.xlsx(xlsxFile = infile12, sheet = 1, startRow = 3, colNames = TRUE)
temp_ages12 <- suppressWarnings(as.numeric(ages12[[3]]))
final_ages12 <- temp_ages12[!is.na(temp_ages12)]

df12_1 <- read.xlsx(xlsxFile = infile12, sheet = 2, startRow = 4, cols = 1:6, colNames = TRUE)
perturbation12_1 <- rep("multiple_sclerosis_NAWM", nrow(df12_1))
tissue12_1 <- rep("brain", nrow(df12_1))
ages12_1 <- rep(mean(final_ages12), nrow(df12_1))
data_info12_1 <- rep("raw", nrow(df12_1))
study_id12_1 <- rep(12, nrow(df12_1))
perturbation_category12_1 <- rep("neurological_neurodegenerative", nrow(df12_1))
dataset_id <- rep(20, nrow(df12_1))


new_rows12_1 <- data.frame(
    gene_id = df12_1$gene,
    baseMean = NA_character_,
    log2FoldChange = df12_1$logFC,
    pvalue = df12_1$PValue,
    FDR = df12_1$FDR,
    perturbation = perturbation12_1,
    tissue = tissue12_1,
    avg_patient_age = ages12_1,
    data_info = data_info12_1,
    study_id = study_id12_1,
    perturbation_category = perturbation_category12_1,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows12_1)
print(nrow(big_table))

# second table
df12_2 <- read.xlsx(xlsxFile = infile12, sheet = 2, startRow = 4, cols = 8:13, colNames = TRUE)
perturbation12_2 <- rep("multiple_sclerosis_WML", nrow(df12_2))
tissue12_2 <- rep("brain", nrow(df12_2))
ages12_2 <- rep(mean(final_ages12), nrow(df12_2))
data_info12_2 <- rep("raw", nrow(df12_2))
study_id12_2 <- rep(12, nrow(df12_2))
perturbation_category12_2 <- rep("neurological_neurodegenerative", nrow(df12_2))
dataset_id <- rep(21, nrow(df12_2))

new_rows12_2 <- data.frame(
    gene_id = df12_2$gene,
    baseMean = NA_character_,
    log2FoldChange = df12_2$logFC,
    pvalue = df12_2$PValue,
    FDR = df12_2$FDR,
    perturbation = perturbation12_2,
    tissue = tissue12_2,
    avg_patient_age = ages12_2,
    data_info = data_info12_2,
    study_id = study_id12_2,
    perturbation_category = perturbation_category12_2,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows12_2)
print("study12")
print(nrow(big_table))



################
### study 13 ###
################
# name: A modular transcriptional signature identifies phenotypic heterogeneity of human tuberculosis infection
infile13 <- "studies/A modular transcriptional signature identifies phenotypic heterogeneity of human tuberculosis infection/41467_2018_4579_MOESM3_ESM.xlsx"
df13 <- read.xlsx(xlsxFile = infile13, sheet = 1, startRow = 4, colNames = FALSE)
perturbation13 <- rep("active_tuberculosis", nrow(df13))
tissue13 <- rep("blood", nrow(df13))
# no ages found
data_info13 <- rep("bonferroni", nrow(df13))
study_id13 <- rep(13, nrow(df13))
perturbation_category13 <- rep("infectious", nrow(df13))
dataset_id <- rep(22, nrow(df13))

new_rows13 <- data.frame(
    gene_id = df13[[1]],
    baseMean = NA_character_,
    log2FoldChange = df13[[3]],
    pvalue = df13[[4]],
    FDR = df13[[5]],
    perturbation = perturbation13,
    tissue = tissue13,
    avg_patient_age = NA_character_,
    data_info = data_info13,
    study_id = study_id13,
    perturbation_category = perturbation_category13,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows13)
print("study13")
print(nrow(big_table))


################
### study 14 ###
################
# name: Unraveling transcriptomic signatures and dysregulated pathways in systemic lupus erythematosus across disease states
infile14 <- "studies/Unraveling transcriptomic signatures and dysregulated pathways in systemic lupus erythematosus across disease states/13075_2024_3327_MOESM1_ESM.xlsx"
df14_1 <- read.xlsx(xlsxFile = infile14, sheet = 1, startRow = 2, colNames = TRUE)
perturbation14_1 <- rep("remission_systemic_lupus_erythematosus", nrow(df14_1))
tissue14_1 <- rep("blood", nrow(df14_1))
age14_1 <- rep(37, nrow(df14_1))
data_info14_1 <- rep("bonferroni", nrow(df14_1))
study_id14_1 <- rep(14, nrow(df14_1))
perturbation_category14_1 <- rep("autoimmune_inflammatory", nrow(df14_1))
dataset_id <- rep(23, nrow(df14_1))

new_rows14_1 <- data.frame(
    gene_id = df14_1$gene,
    baseMean = df14_1$baseMean,
    log2FoldChange = df14_1$log2FoldChange,
    pvalue = df14_1$pvalue,
    FDR = NA_character_,
    perturbation = perturbation14_1,
    tissue = tissue14_1,
    avg_patient_age = age14_1,
    data_info = data_info14_1,
    study_id = study_id14_1,
    perturbation_category = perturbation_category14_1,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows14_1)
print(nrow(big_table))

# next table
df14_2 <- read.xlsx(xlsxFile = infile14, sheet = 3, startRow = 2, colNames = TRUE)
perturbation14_2 <- rep("active_systemic_lupus_erythematosus", nrow(df14_2))
tissue14_2 <- rep("blood", nrow(df14_2))
age14_2 <- rep(39, nrow(df14_2))
data_info14_2 <- rep("bonferroni", nrow(df14_2))
study_id14_2 <- rep(14, nrow(df14_2))
perturbation_category14_2 <- rep("autoimmune_inflammatory", nrow(df14_2))
dataset_id <- rep(24, nrow(df14_2))


new_rows14_2 <- data.frame(
    gene_id = df14_2$gene,
    baseMean = df14_2$baseMean,
    log2FoldChange = df14_2$log2FoldChange,
    pvalue = df14_2$pvalue,
    FDR = NA_character_,
    perturbation = perturbation14_2,
    tissue = tissue14_2,
    avg_patient_age = age14_2,
    data_info = data_info14_2,
    study_id = study_id14_2,
    perturbation_category = perturbation_category14_2,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows14_2)
print("study14")
print(nrow(big_table))



################
### study 15 ###
################
# name: Genome wide analysis of gene expression changes in skin from patients with type 2 diabetes
infile15 <- "studies/Genome wide analysis of gene expression changes in skin from patients with type 2 diabetes/pone.0225267.s002.xlsx"
df15 <- read.xlsx(xlsxFile = infile15, sheet = 1, startRow = 2, colNames = TRUE)
# debugging
# names(df15) <- make.names(trimws(names(df15)), unique = TRUE)
# print(names(df15))
# print(nrow(df15))
# str(df15)
# sapply(df15, length)
# which(sapply(df15, length) != nrow(df15))

# # hopefully
# # Row 1 = description, Row 2 = header
# colnames(df15_raw) <- as.character(unlist(df15_raw[2, ]))
# df15 <- df15_raw[-c(1, 2), ]  # remove description + header rows
# rownames(df15) <- NULL

# # Convert numeric columns properly
# df15[] <- lapply(df15, type.convert, as.is = TRUE)
# names(df15) <- make.names(trimws(names(df15)), unique = TRUE)

# str(df15)

perturbation15 <- rep("diabetes_type_2", nrow(df15))
tissue15 <- rep("skin", nrow(df15))
age15 <- rep(mean(c(59, 49, 49, 69, 69, 80, 39, 63, 19, 34, 60, 27, 69, 73, 47, 80, 81, 53, 77, 61, 79, 61, 79, 61, 49, 58, 72, 59, 59)), nrow(df15))
data_info15 <- rep("bonferroni", nrow(df15))
study_id15 <- rep(15, nrow(df15))
perturbation_category15 <- rep("cardiovascular_metabolic", nrow(df15))
dataset_id <- rep(25, nrow(df15))

new_rows15 <- data.frame(
    gene_id = df15$map2,
    baseMean = df15$baseMean,
    log2FoldChange = df15$log2FoldChange,
    pvalue = df15$pvalue,
    FDR = NA_character_,
    perturbation = perturbation15,
    tissue = tissue15,
    avg_patient_age = age15,
    data_info = data_info15,
    study_id = study_id15,
    perturbation_category = perturbation_category15,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows15)
print(nrow(big_table))


###############
## study 16 ###
###############
# name: Defining early changes in Alzheimer's disease from RNA sequencing of brain regions differentially affected by pathology
infile16_1 <- "studies/Defining early changes in Alzheimer’s disease from RNA sequencing of brain regions differentially affected by pathology/41598_2021_83872_MOESM3_ESM.xlsx"
# the second column here lacks any kind of name which may cause issues, it did, in fact, not cause any problems
df16_1 <- read.xlsx(xlsxFile = infile16_1, sheet = 3, colNames = TRUE)
#print(head(df16_1))
perturbation_16_1 <- rep("alzheimers", nrow(df16_1))
tissue_16_1 <- rep("precuneus", nrow(df16_1))
age16_1 <- rep(77, nrow(df16_1))
data_info16_1 <- rep("bonferroni", nrow(df16_1))
study_id16_1 <- rep(16, nrow(df16_1))
perturbation_category16_1 <- rep("neurological_neurodegenerative", nrow(df16_1))
dataset_id <- rep(26, nrow(df16_1))

new_rows16_1 <- data.frame(
    gene_id = df16_1$hgnc_symbol,
    baseMean = NA_character_,
    log2FoldChange = df16_1$logFC,
    pvalue = df16_1$PValue,
    FDR = df16_1$FDR,
    perturbation = perturbation_16_1,
    tissue = tissue_16_1,
    avg_patient_age = age16_1,
    data_info = data_info16_1,
    study_id = study_id16_1,
    perturbation_category = perturbation_category16_1,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows16_1)
print(nrow(big_table))

# next table
infile16_2 <- "studies/Defining early changes in Alzheimer’s disease from RNA sequencing of brain regions differentially affected by pathology/41598_2021_83872_MOESM5_ESM.xlsx"
df16_2 <- read.xlsx(xlsxFile = infile16_2, sheet = 3, colNames = TRUE)
perturbation_16_2 <- rep("alzheimers", nrow(df16_2))
tissue_16_2 <- rep("visual_cortex", nrow(df16_2))
age16_2 <- rep(77, nrow(df16_2))
data_info16_2 <- rep("bonferroni", nrow(df16_2))
study_id16_2 <- rep(16, nrow(df16_2))
perturbation_category16_2 <- rep("neurological_neurodegenerative", nrow(df16_2))
dataset_id <- rep(27, nrow(df16_2))

new_rows16_2 <- data.frame(
    gene_id = df16_2$hgnc_symbol,
    baseMean = NA_character_,
    log2FoldChange = df16_2$logFC,
    pvalue = df16_2$PValue,
    FDR = df16_2$FDR,
    perturbation = perturbation_16_2,
    tissue = tissue_16_2,
    avg_patient_age = age16_2,
    data_info = data_info16_2,
    study_id = study_id16_2,
    perturbation_category = perturbation_category16_2,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows16_1)
print(nrow(big_table))


################
### study 17 ###
################
# name: RNA-sequencing across three matched tissues reveals shared and tissue-specific gene expression and pathway signatures of COPD
infile17_1 <- "studies/RNA-sequencing across three matched tissues reveals shared and tissue-specific gene expression and pathway signatures of COPD/S4_DGE_bronchial_epithelium.xlsx"
df17_1 <- read.xlsx(xlsxFile = infile17_1, sheet = 1, colNames = TRUE)
perturbation17_1 <- rep("chronic_obstructive_pulmonary_disease", nrow(df17_1))
tissue17_1 <- rep("bronchial_epithelium", nrow(df17_1))
age17_1 <- rep(63, nrow(df17_1))
data_info17_1 <- rep("bonferroni", nrow(df17_1))
study_id17_1 <- rep(17, nrow(df17_1))
perturbation_category17_1 <- rep("cardiovascular_metabolic", nrow(df17_1))
dataset_id <- rep(28, nrow(df17_1))

new_rows17_1 <- data.frame(
    gene_id = df17_1$symbol,
    baseMean = df17_1$baseMean,
    log2FoldChange = df17_1$log2FoldChange,
    pvalue = df17_1$pvalue,
    FDR = NA_character_,
    perturbation = perturbation17_1,
    tissue = tissue17_1,
    avg_patient_age = age17_1,
    data_info = data_info17_1,
    study_id = study_id17_1,
    perturbation_category = perturbation_category17_1,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows17_1)
print(nrow(big_table))

# next table
infile17_2 <- "studies/RNA-sequencing across three matched tissues reveals shared and tissue-specific gene expression and pathway signatures of COPD/S5_DGE_alveolar_macrophages.xlsx"
df17_2 <- read.xlsx(xlsxFile = infile17_2, sheet = 1, colNames = TRUE)
perturbation17_2 <- rep("chronic_obstructive_pulmonary_disease", nrow(df17_2))
tissue17_2 <- rep("alveolar_macrophage", nrow(df17_2))
age17_2 <- rep(63, nrow(df17_2))
data_info17_2 <- rep("bonferroni", nrow(df17_2))
study_id17_2 <- rep(17, nrow(df17_2))
perturbation_category17_2 <- rep("cardiovascular_metabolic", nrow(df17_2))
dataset_id <- rep(29, nrow(df17_2))

new_rows17_2 <- data.frame(
    gene_id = df17_2$symbol,
    baseMean = df17_2$baseMean,
    log2FoldChange = df17_2$log2FoldChange,
    pvalue = df17_2$pvalue,
    FDR = NA_character_,
    perturbation = perturbation17_2,
    tissue = tissue17_2,
    avg_patient_age = age17_2,
    data_info = data_info17_2,
    study_id = study_id17_2,
    perturbation_category = perturbation_category17_2,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows17_2)
print(nrow(big_table))

# next table
infile17_3 <- "studies/RNA-sequencing across three matched tissues reveals shared and tissue-specific gene expression and pathway signatures of COPD/S6_DGE_peripheral_blood.xlsx"
df17_3 <- read.xlsx(xlsxFile = infile17_3, sheet = 1, colNames = TRUE)
perturbation17_3 <- rep("chronic_obstructive_pulmonary_disease", nrow(df17_3))
tissue17_3 <- rep("peripheral_blood", nrow(df17_3))
age17_3 <- rep(63, nrow(df17_3))
data_info17_3 <- rep("bonferroni", nrow(df17_3))
study_id17_3 <- rep(17, nrow(df17_3))
perturbation_category17_3 <- rep("cardiovascular_metabolic", nrow(df17_3))
dataset_id <- rep(30, nrow(df17_3))

new_rows17_3 <- data.frame(
    gene_id = df17_3$symbol,
    baseMean = df17_3$baseMean,
    log2FoldChange = df17_3$log2FoldChange,
    pvalue = df17_3$pvalue,
    FDR = NA_character_,
    perturbation = perturbation17_3,
    tissue = tissue17_3,
    avg_patient_age = age17_3,
    data_info = data_info17_3,
    study_id = study_id17_3,
    perturbation_category = perturbation_category17_3,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows17_3)
print(nrow(big_table))


################
### study 18 ###
################
# name: Differentially Expressed Genes and Signature Pathways of Human Prostate Cancer
infile18 <- "studies/Differentially Expressed Genes and Signature Pathways of Human Prostate Cancer/S4_Table.xlsx"
df18 <- read.xlsx(xlsxFile = infile18, sheet = 1, startRow = 2, colNames = TRUE)
perturbation18 <- rep("prostate_cancer", nrow(df18))
tissue18 <- rep("prostate", nrow(df18))
# age only categors u65 and ü65
data_info18 <- rep("raw", nrow(df18))
study_id18 <- rep(18, nrow(df18))
perturbation_category18 <- rep("cancers", nrow(df18))
dataset_id <- rep(31, nrow(df18))

new_rows18 <- data.frame(
    gene_id = df18[[2]],
    baseMean = df18[[5]],
    log2FoldChange = df18[[6]],
    pvalue = df18[[9]],
    FDR = NA_character_,
    perturbation = perturbation18,
    tissue = tissue18,
    avg_patient_age = NA_character_,
    data_info = data_info18,
    study_id = study_id18,
    perturbation_category = perturbation_category18,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows18)
print(nrow(big_table))

################
### study 19 ###
################
# name: Concordance between gene expression in peripheral whole blood and colonic tissue in children with inflammatory bowel disease
infile19_1 <- "studies/Concordance between gene expression in peripheral whole blood and colonic tissue in children with inflammatory bowel disease/colon_DEG.xlsx"
df19_1 <- read.xlsx(xlsxFile = infile19_1, sheet = 1, colNames = TRUE)
perturbation19_1 <- rep("inflammatory_bowel_disease", nrow(df19_1))
tissue19_1 <- rep("colon", nrow(df19_1))
# only info concerning gender, not age
data_info19_1 <- rep("raw", nrow(df19_1))
study_id19_1 <- rep(19, nrow(df19_1))
perturbation_category19_1 <- rep("autoimmune_inflammatory", nrow(df19_1))
dataset_id <- rep(32, nrow(df19_1))

new_rows19_1 <- data.frame(
    gene_id = df19_1[[2]],
    baseMean = NA_character_,
    log2FoldChange = log2(df19_1[[3]]),# data comes a FC, not log2FC
    pvalue = NA_character_,
    FDR = NA_character_,
    perturbation = perturbation19_1,
    tissue = tissue19_1,
    avg_patient_age = NA_character_,
    data_info = data_info19_1,
    study_id = study_id19_1,
    perturbation_category = perturbation_category19_1,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows19_1)
print(nrow(big_table))

# second table (and tissue)
infile19_2 <- "studies/Concordance between gene expression in peripheral whole blood and colonic tissue in children with inflammatory bowel disease/peripheral_blood_DEG.xlsx"
df19_2 <- read.xlsx(xlsxFile = infile19_2, sheet = 1, colNames = TRUE)
perturbation19_2 <- rep("inflammatory_bowel_disease", nrow(df19_2))
tissue19_2 <- rep("blood", nrow(df19_2))
# only info concerning gender, not age
data_info19_2 <- rep("raw", nrow(df19_2))
study_id19_2 <- rep(19, nrow(df19_2))
perturbation_category19_2 <- rep("autoimmune_inflammatory", nrow(df19_2))
dataset_id <- rep(33, nrow(df19_2))

new_rows19_2 <- data.frame(
    gene_id = df19_2[[2]],
    baseMean = NA_character_,
    log2FoldChange = log2(df19_2[[3]]),# same story here
    pvalue = NA_character_,
    FDR = NA_character_,
    perturbation = perturbation19_2,
    tissue = tissue19_2,
    avg_patient_age = NA_character_,
    data_info = data_info19_2,
    study_id = study_id19_2,
    perturbation_category = perturbation_category19_2,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows19_2)
print(nrow(big_table))



################
### study 20 ###
################
# name: Gene expression profiling reveals potential prognostic biomarkers associated with the progression of heart failure
infile20 <- "studies/Gene expression profiling reveals potential prognostic biomarkers associated with the progression of heart failure/DEGs_HF_vs_not_HF.docx"
doc20 <- docxtractr::read_docx(infile20)
table20 <- docxtractr::docx_extract_tbl(doc20, tbl_number = 1)
base_table20 <- as.data.frame(table20)

# convert to numeric, hope thats the issue
base_table20$Fold.change <- as.numeric(base_table20$Fold.change)
base_table20$p.value <- as.numeric(base_table20$p.value)
age20 <- rep(59, nrow(base_table20))
print(head(base_table20))
# change here
data_info20 <- rep("bonferroni", nrow(base_table20))
perturbation20 <- rep("heart_failure", nrow(base_table20))
tissue20 <- rep("blood", nrow(base_table20))
study_id20 <- rep(20, nrow(base_table20))
perturbation_category20 <- rep("cardiovascular_metabolic", nrow(base_table20))
dataset_id <- rep(34, nrow(base_table20))

new_rows20 <- data.frame(
    gene_id = base_table20$Gene.Symbol,
    baseMean = NA_character_,
    log2FoldChange = sapply(base_table20$Fold.change, function(i) log2(i)),
    pvalue = base_table20$p.value,
    FDR = NA_character_,
    perturbation = perturbation20,
    tissue = tissue20,
    avg_patient_age = age20,
    data_info = data_info20,
    study_id = study_id20,
    perturbation_category = perturbation_category20,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows20)
print(nrow(big_table))


##############################
### study 21 batch 2 study ###
##############################
# name: Celiac disease biomarkers identified by transcriptome analysis of small intestinal biopsies
infile21 <- "studies/Celiac disease biomarkers identified by transcriptome analysis of small intestinal biopsies/18_2018_2898_MOESM4_ESM.xlsx"
df21 <- read.xlsx(xlsxFile = infile21, sheet = 1, startRow = 3, colNames = TRUE)
perturbation21 <- rep("celiac_disease", nrow(df21))
tissue21 <- rep("duodenum", nrow(df21))
age21 <- rep(9, nrow(df21))
data_info21 <- rep("raw", nrow(df21))
study_id21 <- rep(21, nrow(df21))
perturbation_category21 <- rep("autoimmune_inflammatory", nrow(df21))
dataset_id <- rep(35, nrow(df21))

new_rows21 <- data.frame(
    gene_id = df21[[1]],
    baseMean = NA_character_,
    log2FoldChange = df21[[5]],
    pvalue = NA_character_,
    FDR = NA_character_,
    perturbation = perturbation21,
    tissue = tissue21,
    avg_patient_age = age21,
    data_info = data_info21,
    study_id = study_id21,
    perturbation_category = perturbation_category21,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows21)
print(nrow(big_table))



################
### study 22 ###
################
# name: Transcriptional landscape of psoriasis identifies the involvement of IL36 and IL36RN
infile22_1 <- "studies/Transcriptional landscape of psoriasis identifies the involvement of IL36 and IL36RN/12864_2015_1508_MOESM1_ESM.xlsx"
df22_1 <- read.xlsx(xlsxFile = infile22_1, sheet = 1, startRow = 2, colNames = TRUE)
perturbation22_1 <- rep("psoriases_lesional_skin", nrow(df22_1))
tissue22_1 <- rep("skin", nrow(df22_1))
age22_1 <- rep(mean(c(19, 25, 27, 29, 49, 52, 60, 28, 37, 54, 57, 58)), nrow(df22_1))
data_info22_1 <- rep("raw", nrow(df22_1))
study_id22_1 <- rep(22, nrow(df22_1))
perturbation_category22_1 <- rep("autoimmune_inflammatory", nrow(df22_1))
dataset_id <- rep(36, nrow(df22_1))

new_rows22_1 <- data.frame(
    gene_id = df22_1$symbol,
    baseMean = NA_character_,
    log2FoldChange = df22_1$logFC,
    pvalue = df22_1$PValue,
    FDR = df22_1$FDR,
    perturbation = perturbation22_1,
    tissue = tissue22_1,
    avg_patient_age = age22_1,
    data_info = data_info22_1,
    study_id = study_id22_1,
    perturbation_category = perturbation_category22_1,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows22_1)
print(nrow(big_table))

# next table
infile22_2 <- "studies/Transcriptional landscape of psoriasis identifies the involvement of IL36 and IL36RN/12864_2015_1508_MOESM3_ESM.xlsx"
df22_2 <- read.xlsx(xlsxFile = infile22_2, sheet = 1, startRow = 2, colNames = TRUE)
perturbation22_2 <- rep("psoriases_non_lesional_skin", nrow(df22_2))
tissue22_2 <- rep("skin", nrow(df22_2))
age22_2 <- rep(mean(c(19, 25, 27, 29, 49, 52, 60, 28, 37, 54, 57, 58)), nrow(df22_2))
data_info22_2 <- rep("raw", nrow(df22_2))
study_id22_2 <- rep(22, nrow(df22_2))
perturbation_category22_2 <- rep("autoimmune_inflammatory", nrow(df22_2))
dataset_id <- rep(37, nrow(df22_2))

new_rows22_2 <- data.frame(
    gene_id = df22_2$symbol,
    baseMean = NA_character_,
    log2FoldChange = df22_2$logFC,
    pvalue = df22_2$PValue,
    FDR = df22_2$FDR,
    perturbation = perturbation22_2,
    tissue = tissue22_2,
    avg_patient_age = age22_2,
    data_info = data_info22_2,
    study_id = study_id22_2,
    perturbation_category = perturbation_category22_2,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows22_2)
print(nrow(big_table))


################
### study 23 ###
################
# name: Non-parametric combination analysis of multiple data types enables detection of novel regulatory mechanisms in T cells of multiple sclerosis patients
infile23 <- "studies/Non-parametric combination analysis of multiple data types enables detection of novel regulatory mechanisms in T cells of multiple sclerosis patients/41598_2019_48493_MOESM4_ESM.xlsx"
df23 <- read.xlsx(xlsxFile = infile23, sheet = 1, startRow = 5, cols = 2:30, colNames = TRUE)
age_RR <- rep(mean(c(45, 37, 40, 44, 40, 26, 29, 34, 35, 46, 29, 32)), nrow(df23))
age_SP <- rep(mean(c(50, 56, 62, 63, 56, 35, 60, 44, 53, 53)), nrow(df23))
data_info23 <- rep("raw", nrow(df23))
study_id23 <- rep(23, nrow(df23))
perturbation_category23 <- rep("autoimmune_inflammatory", nrow(df23))

perturbation23_1 <- rep("multiple_sclerosis_relapsing_remittent", nrow(df23))
tissue23_1 <- rep("blood_CD4", nrow(df23))
dataset_id <- rep(38, nrow(df23))

new_rows23_1 <- data.frame(
    gene_id = df23$Gene.name,
    baseMean = NA_character_,
    log2FoldChange = df23$logFC.HCvsRR.CD4,
    pvalue = df23$P.Value.HCvsRR.CD4,
    FDR = NA_character_,
    perturbation = perturbation23_1,
    tissue = tissue23_1,
    avg_patient_age = age_RR,
    data_info = data_info23,
    study_id = study_id23,
    perturbation_category = perturbation_category23,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows23_1)
print(nrow(big_table))

# next table
perturbation23_2 <- rep("multiple_sclerosis_secondary_progressive", nrow(df23))
tissue23_2 <- rep("blood_CD4", nrow(df23))
dataset_id <- rep(39, nrow(df23))

new_rows23_2 <- data.frame(
    gene_id = df23$Gene.name,
    baseMean = NA_character_,
    log2FoldChange = df23$logFC.RRvsSP.CD4,
    pvalue = df23$P.Value.RRvsSP.CD4,
    FDR = NA_character_,
    perturbation = perturbation23_2,
    tissue = tissue23_2,
    avg_patient_age = age_SP,
    data_info = data_info23,
    study_id = study_id23,
    perturbation_category = perturbation_category23,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows23_2)
print(nrow(big_table))

# next table
perturbation23_3 <- rep("multiple_sclerosis_relapsing_remittent", nrow(df23))
tissue23_3 <- rep("blood_CD8", nrow(df23))
dataset_id <- rep(40, nrow(df23))

new_rows23_3 <- data.frame(
    gene_id = df23$Gene.name,
    baseMean = NA_character_,
    log2FoldChange = df23$logFC.HCvsRR.CD8,
    pvalue = df23$P.Value.HCvsRR.CD8,
    FDR = NA_character_,
    perturbation = perturbation23_3,
    tissue = tissue23_3,
    avg_patient_age = age_RR,
    data_info = data_info23,
    study_id = study_id23,
    perturbation_category = perturbation_category23,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows23_3)
print(nrow(big_table))

# next table
perturbation23_4 <- rep("multiple_sclerosis_secondary_progressive", nrow(df23))
tissue23_4 <- rep("blood_CD8", nrow(df23))
dataset_id <- rep(41, nrow(df23))

new_rows23_4 <- data.frame(
    gene_id = df23$Gene.name,
    baseMean = NA_character_,
    log2FoldChange = df23$logFC.RRvsSP.CD8,
    pvalue = df23$P.Value.RRvsSP.CD8,
    FDR = NA_character_,
    perturbation = perturbation23_4,
    tissue = tissue23_4,
    avg_patient_age = age_SP,
    data_info = data_info23,
    study_id = study_id23,
    perturbation_category = perturbation_category23,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows23_4)
print(nrow(big_table))


################
### study 24 ###
################
# name: Identification of key pathways and genes in carotid atherosclerosis through bioinformatics analysis of RNA-seq data

infile24 <- "studies/Identification of key pathways and genes in carotid atherosclerosis through bioinformatics analysis of RNA-seq data/aging-v13i9-202943-supplementary-material-SD1.docx"
doc24 <- docxtractr::read_docx(infile24)
table24 <- docxtractr::docx_extract_tbl(doc24, tbl_number = 1)
base_table24 <- as.data.frame(table24)
colnames(base_table24) <- base_table24[1, ] # assigning good names
base_table24 <- base_table24[-1, ] # getting rid of the header, i only need the colnames
print(head(base_table24))

data_info24 <- rep("raw", nrow(base_table24))
perturbation24 <- rep("carotid_atherosclerosis", nrow(base_table24))
tissue24 <- rep("carotid_intima", nrow(base_table24))
study_id24 <- rep(24, nrow(base_table24))
age24 <- rep(mean(c(61, 58, 56, 53, 55)), nrow(base_table24))
perturbation_category24 <- rep("cardiovascular_metabolic", nrow(base_table24))
dataset_id <- rep(42, nrow(base_table24))

new_rows24 <- data.frame(
    gene_id = base_table24$gene_name,
    baseMean = NA_character_,
    log2FoldChange = base_table24$log2FC,
    pvalue = base_table24$pvalue,
    FDR = NA_character_,
    perturbation = perturbation24,
    tissue = tissue24,
    avg_patient_age = NA_character_,
    data_info = data_info24,
    study_id = study_id24,
    perturbation_category = perturbation_category24,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows24)
print(nrow(big_table))


###################################
### study 25 batch 2 last study ###
###################################
# name: Transcriptional landscape of myasthenia gravis revealed by weighted gene coexpression network analysis
infile25 <- "studies/Transcriptional landscape of myasthenia gravis revealed by weighted gene coexpression network analysis/Table1.xlsx"
df25 <- read.xlsx(xlsxFile = infile25, sheet = 1, startRow = 2, colNames = TRUE)
perturbation25 <- rep("myasthenia_gravis", nrow(df25))
tissue25 <- rep("blood", nrow(df25))
# no patient age found
data_info25 <- rep("raw", nrow(df25))
study_id25 <- rep(25, nrow(df25))
perturbation_category25 <- rep("neurological_neurodegenerative", nrow(df25))
dataset_id <- rep(43, nrow(df25))


new_rows25 <- data.frame(
    gene_id = df25$Gene,
    baseMean = NA_character_,
    log2FoldChange = df25$logFC,
    pvalue = df25$P.Value,
    FDR = NA_character_,
    perturbation = perturbation25,
    tissue = tissue25,
    avg_patient_age = NA_character_,
    data_info = data_info25,
    study_id = study_id25,
    perturbation_category = perturbation_category25,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows25)
print(nrow(big_table))

print("regular studies done")

####################################################################################################
##### from here on: TCGA Data ######################################################################
####################################################################################################
library(biomaRt)
ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

################
### table 26 ###
################
# Bladder Cancer (BLCA)
infile26 <- "data/BLCA_TumorVsNormal_AllGenes.csv"
df26 <- read.csv(infile26, header = TRUE, sep = ",")


# convert ensembl to hgnc
ensembl_ids <- df26$ensembl_id_base

# Convert Ensembl IDs to HGNC symbols
gene_conversion <- getBM(
    attributes = c("ensembl_gene_id", "hgnc_symbol"),
    filters = "ensembl_gene_id",
    values = ensembl_ids,
    mart = ensembl
)

# Remove empty HGNC symbols
gene_conversion <- gene_conversion[gene_conversion$hgnc_symbol != "", ]

# Handle duplicates - keep the one with the highest absolute logFC
# merge with limma results
limma_with_hgnc <- merge(
    df26,
    gene_conversion,
    by.x = "ensembl_id_base",
    by.y = "ensembl_gene_id"
)

# Keep highest abs logFC per HGNC symbol
limma_clean <- limma_with_hgnc %>% 
    group_by(hgnc_symbol) %>% 
    slice_max(order_by = abs(logFC), n = 1, with_ties = FALSE) %>% 
    ungroup()


# produce the other columns
perturbation26 <- rep("bladder_cancer", nrow(limma_clean))
tissue26 <- rep("bladder", nrow(limma_clean))
data_info26 <- rep("log2+1", nrow(limma_clean))
study_id26 <- rep(26, nrow(limma_clean))
perturbation_category26 <- rep("cancers", nrow(limma_clean))
dataset_id <- rep(44, nrow(limma_clean))

new_rows26 <- data.frame(
    gene_id = limma_clean$hgnc_symbol,
    baseMean = NA_character_,
    log2FoldChange = limma_clean$logFC,
    pvalue = limma_clean$P.Value,
    FDR = NA_character_,
    perturbation = perturbation26,
    tissue = tissue26,
    avg_patient_age = NA_character_,
    data_info = data_info26,
    study_id = study_id26,
    perturbation_category = perturbation_category26,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows26)
print(nrow(big_table))

print("26 done")

################
### table 27 ###
################
# Breast Cancer (BRCA)
infile27 <- "data/BRCA_TumorVsNormal_AllGenes.csv"
df27 <- read.csv(infile27, header = TRUE, sep = ",")


# convert ensembl to hgnc
ensembl_ids <- df27$ensembl_id_base

# Convert Ensembl IDs to HGNC symbols
gene_conversion <- getBM(
    attributes = c("ensembl_gene_id", "hgnc_symbol"),
    filters = "ensembl_gene_id",
    values = ensembl_ids,
    mart = ensembl
)

# Remove empty HGNC symbols
gene_conversion <- gene_conversion[gene_conversion$hgnc_symbol != "", ]

# Handle duplicates - keep the one with the highest absolute logFC
# merge with limma results
limma_with_hgnc <- merge(
    df27,
    gene_conversion,
    by.x = "ensembl_id_base",
    by.y = "ensembl_gene_id"
)

# Keep highest abs logFC per HGNC symbol
limma_clean <- limma_with_hgnc %>% 
    group_by(hgnc_symbol) %>% 
    slice_max(order_by = abs(logFC), n = 1, with_ties = FALSE) %>% 
    ungroup()


# produce the other columns
perturbation27 <- rep("breast_cancer", nrow(limma_clean))
tissue27 <- rep("breast", nrow(limma_clean))
data_info27 <- rep("log2+1", nrow(limma_clean))
study_id27 <- rep(27, nrow(limma_clean))
perturbation_category27 <- rep("cancers", nrow(limma_clean))
dataset_id <- rep(45, nrow(limma_clean))

new_rows27 <- data.frame(
    gene_id = limma_clean$hgnc_symbol,
    baseMean = NA_character_,
    log2FoldChange = limma_clean$logFC,
    pvalue = limma_clean$P.Value,
    FDR = NA_character_,
    perturbation = perturbation27,
    tissue = tissue27,
    avg_patient_age = NA_character_,
    data_info = data_info27,
    study_id = study_id27,
    perturbation_category = perturbation_category27,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows27)
print(nrow(big_table))

print("27 done")


################
### table 28 ###
################
# Bile Duct Cancer (CHOL)
infile28 <- "data/CHOL_TumorVsNormal_AllGenes.csv"
df28 <- read.csv(infile28, header = TRUE, sep = ",")


# convert ensembl to hgnc
ensembl_ids <- df28$ensembl_id_base

# Convert Ensembl IDs to HGNC symbols
gene_conversion <- getBM(
    attributes = c("ensembl_gene_id", "hgnc_symbol"),
    filters = "ensembl_gene_id",
    values = ensembl_ids,
    mart = ensembl
)

# Remove empty HGNC symbols
gene_conversion <- gene_conversion[gene_conversion$hgnc_symbol != "", ]

# Handle duplicates - keep the one with the highest absolute logFC
# merge with limma results
limma_with_hgnc <- merge(
    df28,
    gene_conversion,
    by.x = "ensembl_id_base",
    by.y = "ensembl_gene_id"
)

# Keep highest abs logFC per HGNC symbol
limma_clean <- limma_with_hgnc %>% 
    group_by(hgnc_symbol) %>% 
    slice_max(order_by = abs(logFC), n = 1, with_ties = FALSE) %>% 
    ungroup()


# produce the other columns
perturbation28 <- rep("bile_duct_cancer", nrow(limma_clean))
tissue28 <- rep("bile_duct", nrow(limma_clean))
data_info28 <- rep("log2+1", nrow(limma_clean))
study_id28 <- rep(28, nrow(limma_clean))
perturbation_category28 <- rep("cancers", nrow(limma_clean))
dataset_id <- rep(46, nrow(limma_clean))

new_rows28 <- data.frame(
    gene_id = limma_clean$hgnc_symbol,
    baseMean = NA_character_,
    log2FoldChange = limma_clean$logFC,
    pvalue = limma_clean$P.Value,
    FDR = NA_character_,
    perturbation = perturbation28,
    tissue = tissue28,
    avg_patient_age = NA_character_,
    data_info = data_info28,
    study_id = study_id28,
    perturbation_category = perturbation_category28,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows28)
print(nrow(big_table))

print("28 done")


################
### table 29 ###
################
# Colon Cancer (COAD)
infile29 <- "data/COAD_TumorVsNormal_AllGenes.csv"
df29 <- read.csv(infile29, header = TRUE, sep = ",")


# convert ensembl to hgnc
ensembl_ids <- df29$ensembl_id_base

# Convert Ensembl IDs to HGNC symbols
gene_conversion <- getBM(
    attributes = c("ensembl_gene_id", "hgnc_symbol"),
    filters = "ensembl_gene_id",
    values = ensembl_ids,
    mart = ensembl
)

# Remove empty HGNC symbols
gene_conversion <- gene_conversion[gene_conversion$hgnc_symbol != "", ]

# Handle duplicates - keep the one with the highest absolute logFC
# merge with limma results
limma_with_hgnc <- merge(
    df29,
    gene_conversion,
    by.x = "ensembl_id_base",
    by.y = "ensembl_gene_id"
)

# Keep highest abs logFC per HGNC symbol
limma_clean <- limma_with_hgnc %>% 
    group_by(hgnc_symbol) %>% 
    slice_max(order_by = abs(logFC), n = 1, with_ties = FALSE) %>% 
    ungroup()


# produce the other columns
perturbation29 <- rep("colon_cancer", nrow(limma_clean))
tissue29 <- rep("colon", nrow(limma_clean))
data_info29 <- rep("log2+1", nrow(limma_clean))
study_id29 <- rep(29, nrow(limma_clean))
perturbation_category29 <- rep("cancers", nrow(limma_clean))
dataset_id <- rep(47, nrow(limma_clean))

new_rows29 <- data.frame(
    gene_id = limma_clean$hgnc_symbol,
    baseMean = NA_character_,
    log2FoldChange = limma_clean$logFC,
    pvalue = limma_clean$P.Value,
    FDR = NA_character_,
    perturbation = perturbation29,
    tissue = tissue29,
    avg_patient_age = NA_character_,
    data_info = data_info29,
    study_id = study_id29,
    perturbation_category = perturbation_category29,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows29)
print(nrow(big_table))

print("29 done")


################
### table 30 ###
################
# Esophageal Cancer (ESCA)
infile30 <- "data/ESCA_TumorVsNormal_AllGenes.csv"
df30 <- read.csv(infile30, header = TRUE, sep = ",")


# convert ensembl to hgnc
ensembl_ids <- df30$ensembl_id_base

# Convert Ensembl IDs to HGNC symbols
gene_conversion <- getBM(
    attributes = c("ensembl_gene_id", "hgnc_symbol"),
    filters = "ensembl_gene_id",
    values = ensembl_ids,
    mart = ensembl
)

# Remove empty HGNC symbols
gene_conversion <- gene_conversion[gene_conversion$hgnc_symbol != "", ]

# Handle duplicates - keep the one with the highest absolute logFC
# merge with limma results
limma_with_hgnc <- merge(
    df30,
    gene_conversion,
    by.x = "ensembl_id_base",
    by.y = "ensembl_gene_id"
)

# Keep highest abs logFC per HGNC symbol
limma_clean <- limma_with_hgnc %>% 
    group_by(hgnc_symbol) %>% 
    slice_max(order_by = abs(logFC), n = 1, with_ties = FALSE) %>% 
    ungroup()


# produce the other columns
perturbation30 <- rep("esophageal_cancer", nrow(limma_clean))
tissue30 <- rep("esophagus", nrow(limma_clean))
data_info30 <- rep("log2+1", nrow(limma_clean))
study_id30 <- rep(30, nrow(limma_clean))
perturbation_category30 <- rep("cancers", nrow(limma_clean))
dataset_id <- rep(48, nrow(limma_clean))

new_rows30 <- data.frame(
    gene_id = limma_clean$hgnc_symbol,
    baseMean = NA_character_,
    log2FoldChange = limma_clean$logFC,
    pvalue = limma_clean$P.Value,
    FDR = NA_character_,
    perturbation = perturbation30,
    tissue = tissue30,
    avg_patient_age = NA_character_,
    data_info = data_info30,
    study_id = study_id30,
    perturbation_category = perturbation_category30,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows30)
print(nrow(big_table))

print("30 done")


################
### table 31 ###
################
# Glioblastoma (GBM)
infile31 <- "data/GBM_TumorVsNormal_AllGenes.csv"
df31 <- read.csv(infile31, header = TRUE, sep = ",")


# convert ensembl to hgnc
ensembl_ids <- df31$ensembl_id_base

# Convert Ensembl IDs to HGNC symbols
gene_conversion <- getBM(
    attributes = c("ensembl_gene_id", "hgnc_symbol"),
    filters = "ensembl_gene_id",
    values = ensembl_ids,
    mart = ensembl
)

# Remove empty HGNC symbols
gene_conversion <- gene_conversion[gene_conversion$hgnc_symbol != "", ]

# Handle duplicates - keep the one with the highest absolute logFC
# merge with limma results
limma_with_hgnc <- merge(
    df31,
    gene_conversion,
    by.x = "ensembl_id_base",
    by.y = "ensembl_gene_id"
)

# Keep highest abs logFC per HGNC symbol
limma_clean <- limma_with_hgnc %>% 
    group_by(hgnc_symbol) %>% 
    slice_max(order_by = abs(logFC), n = 1, with_ties = FALSE) %>% 
    ungroup()


# produce the other columns
perturbation31 <- rep("glioblastoma", nrow(limma_clean))
tissue31 <- rep("brain", nrow(limma_clean))
data_info31 <- rep("log2+1", nrow(limma_clean))
study_id31 <- rep(31, nrow(limma_clean))
perturbation_category31 <- rep("cancers", nrow(limma_clean))
dataset_id <- rep(49, nrow(limma_clean))

new_rows31 <- data.frame(
    gene_id = limma_clean$hgnc_symbol,
    baseMean = NA_character_,
    log2FoldChange = limma_clean$logFC,
    pvalue = limma_clean$P.Value,
    FDR = NA_character_,
    perturbation = perturbation31,
    tissue = tissue31,
    avg_patient_age = NA_character_,
    data_info = data_info31,
    study_id = study_id31,
    perturbation_category = perturbation_category31,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows31)
print(nrow(big_table))

print("31 done")



################
### table 32 ###
################
# Kidney Papillary Cell Carcinoma (KIRP)
infile32 <- "data/KIRP_TumorVsNormal_AllGenes.csv"
df32 <- read.csv(infile32, header = TRUE, sep = ",")


# convert ensembl to hgnc
ensembl_ids <- df32$ensembl_id_base

# Convert Ensembl IDs to HGNC symbols
gene_conversion <- getBM(
    attributes = c("ensembl_gene_id", "hgnc_symbol"),
    filters = "ensembl_gene_id",
    values = ensembl_ids,
    mart = ensembl
)

# Remove empty HGNC symbols
gene_conversion <- gene_conversion[gene_conversion$hgnc_symbol != "", ]

# Handle duplicates - keep the one with the highest absolute logFC
# merge with limma results
limma_with_hgnc <- merge(
    df32,
    gene_conversion,
    by.x = "ensembl_id_base",
    by.y = "ensembl_gene_id"
)

# Keep highest abs logFC per HGNC symbol
limma_clean <- limma_with_hgnc %>% 
    group_by(hgnc_symbol) %>% 
    slice_max(order_by = abs(logFC), n = 1, with_ties = FALSE) %>% 
    ungroup()


# produce the other columns
perturbation32 <- rep("kidney_papillary_cell_carcinoma", nrow(limma_clean))
tissue32 <- rep("kidney_papillary_cells", nrow(limma_clean))
data_info32 <- rep("log2+1", nrow(limma_clean))
study_id32 <- rep(32, nrow(limma_clean))
perturbation_category32 <- rep("cancers", nrow(limma_clean))
dataset_id <- rep(50, nrow(limma_clean))

new_rows32 <- data.frame(
    gene_id = limma_clean$hgnc_symbol,
    baseMean = NA_character_,
    log2FoldChange = limma_clean$logFC,
    pvalue = limma_clean$P.Value,
    FDR = NA_character_,
    perturbation = perturbation32,
    tissue = tissue32,
    avg_patient_age = NA_character_,
    data_info = data_info32,
    study_id = study_id32,
    perturbation_category = perturbation_category32,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows32)
print(nrow(big_table))

print("32 done")



################
### table 33 ###
################
# Liver Cancer (LIHC)
infile33 <- "data/LIHC_TumorVsNormal_AllGenes.csv"
df33 <- read.csv(infile33, header = TRUE, sep = ",")


# convert ensembl to hgnc
ensembl_ids <- df33$ensembl_id_base

# Convert Ensembl IDs to HGNC symbols
gene_conversion <- getBM(
    attributes = c("ensembl_gene_id", "hgnc_symbol"),
    filters = "ensembl_gene_id",
    values = ensembl_ids,
    mart = ensembl
)

# Remove empty HGNC symbols
gene_conversion <- gene_conversion[gene_conversion$hgnc_symbol != "", ]

# Handle duplicates - keep the one with the highest absolute logFC
# merge with limma results
limma_with_hgnc <- merge(
    df33,
    gene_conversion,
    by.x = "ensembl_id_base",
    by.y = "ensembl_gene_id"
)

# Keep highest abs logFC per HGNC symbol
limma_clean <- limma_with_hgnc %>% 
    group_by(hgnc_symbol) %>% 
    slice_max(order_by = abs(logFC), n = 1, with_ties = FALSE) %>% 
    ungroup()


# produce the other columns
perturbation33 <- rep("liver_cancer", nrow(limma_clean))
tissue33 <- rep("liver", nrow(limma_clean))
data_info33 <- rep("log2+1", nrow(limma_clean))
study_id33 <- rep(33, nrow(limma_clean))
perturbation_category33 <- rep("cancers", nrow(limma_clean))
dataset_id <- rep(51, nrow(limma_clean))

new_rows33 <- data.frame(
    gene_id = limma_clean$hgnc_symbol,
    baseMean = NA_character_,
    log2FoldChange = limma_clean$logFC,
    pvalue = limma_clean$P.Value,
    FDR = NA_character_,
    perturbation = perturbation33,
    tissue = tissue33,
    avg_patient_age = NA_character_,
    data_info = data_info33,
    study_id = study_id33,
    perturbation_category = perturbation_category33,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows33)
print(nrow(big_table))

print("33 done")


################
### table 34 ###
################
# Lung Adenocarcinoma (LUAD)
infile34 <- "data/LUAD_TumorVsNormal_AllGenes.csv"
df34 <- read.csv(infile34, header = TRUE, sep = ",")


# convert ensembl to hgnc
ensembl_ids <- df34$ensembl_id_base

# Convert Ensembl IDs to HGNC symbols
gene_conversion <- getBM(
    attributes = c("ensembl_gene_id", "hgnc_symbol"),
    filters = "ensembl_gene_id",
    values = ensembl_ids,
    mart = ensembl
)

# Remove empty HGNC symbols
gene_conversion <- gene_conversion[gene_conversion$hgnc_symbol != "", ]

# Handle duplicates - keep the one with the highest absolute logFC
# merge with limma results
limma_with_hgnc <- merge(
    df34,
    gene_conversion,
    by.x = "ensembl_id_base",
    by.y = "ensembl_gene_id"
)

# Keep highest abs logFC per HGNC symbol
limma_clean <- limma_with_hgnc %>% 
    group_by(hgnc_symbol) %>% 
    slice_max(order_by = abs(logFC), n = 1, with_ties = FALSE) %>% 
    ungroup()


# produce the other columns
perturbation34 <- rep("lung_adenocarcinoma", nrow(limma_clean))
tissue34 <- rep("lung", nrow(limma_clean))
data_info34 <- rep("log2+1", nrow(limma_clean))
study_id34 <- rep(34, nrow(limma_clean))
perturbation_category34 <- rep("cancers", nrow(limma_clean))
dataset_id <- rep(52, nrow(limma_clean))

new_rows34 <- data.frame(
    gene_id = limma_clean$hgnc_symbol,
    baseMean = NA_character_,
    log2FoldChange = limma_clean$logFC,
    pvalue = limma_clean$P.Value,
    FDR = NA_character_,
    perturbation = perturbation34,
    tissue = tissue34,
    avg_patient_age = NA_character_,
    data_info = data_info34,
    study_id = study_id34,
    perturbation_category = perturbation_category34,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows34)
print(nrow(big_table))

print("34 done")



################
### table 35 ###
################
# Prostate Cancer (PRAD)
infile35 <- "data/PRAD_TumorVsNormal_AllGenes.csv"
df35 <- read.csv(infile35, header = TRUE, sep = ",")


# convert ensembl to hgnc
ensembl_ids <- df35$ensembl_id_base

# Convert Ensembl IDs to HGNC symbols
gene_conversion <- getBM(
    attributes = c("ensembl_gene_id", "hgnc_symbol"),
    filters = "ensembl_gene_id",
    values = ensembl_ids,
    mart = ensembl
)

# Remove empty HGNC symbols
gene_conversion <- gene_conversion[gene_conversion$hgnc_symbol != "", ]

# Handle duplicates - keep the one with the highest absolute logFC
# merge with limma results
limma_with_hgnc <- merge(
    df35,
    gene_conversion,
    by.x = "ensembl_id_base",
    by.y = "ensembl_gene_id"
)

# Keep highest abs logFC per HGNC symbol
limma_clean <- limma_with_hgnc %>% 
    group_by(hgnc_symbol) %>% 
    slice_max(order_by = abs(logFC), n = 1, with_ties = FALSE) %>% 
    ungroup()


# produce the other columns
perturbation35 <- rep("prostate_cancer", nrow(limma_clean))
tissue35 <- rep("prostate", nrow(limma_clean))
data_info35 <- rep("log2+1", nrow(limma_clean))
study_id35 <- rep(35, nrow(limma_clean))
perturbation_category35 <- rep("cancers", nrow(limma_clean))
dataset_id <- rep(53, nrow(limma_clean))


new_rows35 <- data.frame(
    gene_id = limma_clean$hgnc_symbol,
    baseMean = NA_character_,
    log2FoldChange = limma_clean$logFC,
    pvalue = limma_clean$P.Value,
    FDR = NA_character_,
    perturbation = perturbation35,
    tissue = tissue35,
    avg_patient_age = NA_character_,
    data_info = data_info35,
    study_id = study_id35,
    perturbation_category = perturbation_category35,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows35)
print(nrow(big_table))

print("35 done")



################
### table 36 ###
################
# Rectal Cancer (READ)
infile36 <- "data/READ_TumorVsNormal_AllGenes.csv"
df36 <- read.csv(infile36, header = TRUE, sep = ",")


# convert ensembl to hgnc
ensembl_ids <- df36$ensembl_id_base

# Convert Ensembl IDs to HGNC symbols
gene_conversion <- getBM(
    attributes = c("ensembl_gene_id", "hgnc_symbol"),
    filters = "ensembl_gene_id",
    values = ensembl_ids,
    mart = ensembl
)

# Remove empty HGNC symbols
gene_conversion <- gene_conversion[gene_conversion$hgnc_symbol != "", ]

# Handle duplicates - keep the one with the highest absolute logFC
# merge with limma results
limma_with_hgnc <- merge(
    df36,
    gene_conversion,
    by.x = "ensembl_id_base",
    by.y = "ensembl_gene_id"
)

# Keep highest abs logFC per HGNC symbol
limma_clean <- limma_with_hgnc %>% 
    group_by(hgnc_symbol) %>% 
    slice_max(order_by = abs(logFC), n = 1, with_ties = FALSE) %>% 
    ungroup()


# produce the other columns
perturbation36 <- rep("rectal_cancer", nrow(limma_clean))
tissue36 <- rep("rectum", nrow(limma_clean))
data_info36 <- rep("log2+1", nrow(limma_clean))
study_id36 <- rep(36, nrow(limma_clean))
perturbation_category36 <- rep("cancers", nrow(limma_clean))
dataset_id <- rep(54, nrow(limma_clean))

new_rows36 <- data.frame(
    gene_id = limma_clean$hgnc_symbol,
    baseMean = NA_character_,
    log2FoldChange = limma_clean$logFC,
    pvalue = limma_clean$P.Value,
    FDR = NA_character_,
    perturbation = perturbation36,
    tissue = tissue36,
    avg_patient_age = NA_character_,
    data_info = data_info36,
    study_id = study_id36,
    perturbation_category = perturbation_category36,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows36)
print(nrow(big_table))

print("36 done")



################
### table 37 ###
################
# Sarcoma (SARC)
infile37 <- "data/SARC_TumorVsNormal_AllGenes.csv"
df37 <- read.csv(infile37, header = TRUE, sep = ",")


# convert ensembl to hgnc
ensembl_ids <- df37$ensembl_id_base

# Convert Ensembl IDs to HGNC symbols
gene_conversion <- getBM(
    attributes = c("ensembl_gene_id", "hgnc_symbol"),
    filters = "ensembl_gene_id",
    values = ensembl_ids,
    mart = ensembl
)

# Remove empty HGNC symbols
gene_conversion <- gene_conversion[gene_conversion$hgnc_symbol != "", ]

# Handle duplicates - keep the one with the highest absolute logFC
# merge with limma results
limma_with_hgnc <- merge(
    df37,
    gene_conversion,
    by.x = "ensembl_id_base",
    by.y = "ensembl_gene_id"
)

# Keep highest abs logFC per HGNC symbol
limma_clean <- limma_with_hgnc %>% 
    group_by(hgnc_symbol) %>% 
    slice_max(order_by = abs(logFC), n = 1, with_ties = FALSE) %>% 
    ungroup()


# produce the other columns
perturbation37 <- rep("sarcoma", nrow(limma_clean))
tissue37 <- rep("mesenchymal_cells", nrow(limma_clean))
data_info37 <- rep("log2+1", nrow(limma_clean))
study_id37 <- rep(37, nrow(limma_clean))
perturbation_category37 <- rep("cancers", nrow(limma_clean))
dataset_id <- rep(55, nrow(limma_clean))

new_rows37 <- data.frame(
    gene_id = limma_clean$hgnc_symbol,
    baseMean = NA_character_,
    log2FoldChange = limma_clean$logFC,
    pvalue = limma_clean$P.Value,
    FDR = NA_character_,
    perturbation = perturbation37,
    tissue = tissue37,
    avg_patient_age = NA_character_,
    data_info = data_info37,
    study_id = study_id37,
    perturbation_category = perturbation_category37,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows37)
print(nrow(big_table))

print("37 done")



################
### table 38 ###
################
# Stomach Cancer (STAD)
infile38 <- "data/STAD_TumorVsNormal_AllGenes.csv"
df38 <- read.csv(infile38, header = TRUE, sep = ",")


# convert ensembl to hgnc
ensembl_ids <- df38$ensembl_id_base

# Convert Ensembl IDs to HGNC symbols
gene_conversion <- getBM(
    attributes = c("ensembl_gene_id", "hgnc_symbol"),
    filters = "ensembl_gene_id",
    values = ensembl_ids,
    mart = ensembl
)

# Remove empty HGNC symbols
gene_conversion <- gene_conversion[gene_conversion$hgnc_symbol != "", ]

# Handle duplicates - keep the one with the highest absolute logFC
# merge with limma results
limma_with_hgnc <- merge(
    df38,
    gene_conversion,
    by.x = "ensembl_id_base",
    by.y = "ensembl_gene_id"
)

# Keep highest abs logFC per HGNC symbol
limma_clean <- limma_with_hgnc %>% 
    group_by(hgnc_symbol) %>% 
    slice_max(order_by = abs(logFC), n = 1, with_ties = FALSE) %>% 
    ungroup()


# produce the other columns
perturbation38 <- rep("stomach_cancer", nrow(limma_clean))
tissue38 <- rep("stomach", nrow(limma_clean))
data_info38 <- rep("log2+1", nrow(limma_clean))
study_id38 <- rep(38, nrow(limma_clean))
perturbation_category38 <- rep("cancers", nrow(limma_clean))
dataset_id <- rep(56, nrow(limma_clean))

new_rows38 <- data.frame(
    gene_id = limma_clean$hgnc_symbol,
    baseMean = NA_character_,
    log2FoldChange = limma_clean$logFC,
    pvalue = limma_clean$P.Value,
    FDR = NA_character_,
    perturbation = perturbation38,
    tissue = tissue38,
    avg_patient_age = NA_character_,
    data_info = data_info38,
    study_id = study_id38,
    perturbation_category = perturbation_category38,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows38)
print(nrow(big_table))

print("38 done")



################
### table 39 ###
################
# Thyroid Cancer (THCA)
infile39 <- "data/THCA_TumorVsNormal_AllGenes.csv"
df39 <- read.csv(infile39, header = TRUE, sep = ",")


# convert ensembl to hgnc
ensembl_ids <- df39$ensembl_id_base

# Convert Ensembl IDs to HGNC symbols
gene_conversion <- getBM(
    attributes = c("ensembl_gene_id", "hgnc_symbol"),
    filters = "ensembl_gene_id",
    values = ensembl_ids,
    mart = ensembl
)

# Remove empty HGNC symbols
gene_conversion <- gene_conversion[gene_conversion$hgnc_symbol != "", ]

# Handle duplicates - keep the one with the highest absolute logFC
# merge with limma results
limma_with_hgnc <- merge(
    df39,
    gene_conversion,
    by.x = "ensembl_id_base",
    by.y = "ensembl_gene_id"
)

# Keep highest abs logFC per HGNC symbol
limma_clean <- limma_with_hgnc %>% 
    group_by(hgnc_symbol) %>% 
    slice_max(order_by = abs(logFC), n = 1, with_ties = FALSE) %>% 
    ungroup()


# produce the other columns
perturbation39 <- rep("thyroid_cancer", nrow(limma_clean))
tissue39 <- rep("thyroid_gland", nrow(limma_clean))
data_info39 <- rep("log2+1", nrow(limma_clean))
study_id39 <- rep(39, nrow(limma_clean))
perturbation_category39 <- rep("cancers", nrow(limma_clean))
dataset_id <- rep(57, nrow(limma_clean))

new_rows39 <- data.frame(
    gene_id = limma_clean$hgnc_symbol,
    baseMean = NA_character_,
    log2FoldChange = limma_clean$logFC,
    pvalue = limma_clean$P.Value,
    FDR = NA_character_,
    perturbation = perturbation39,
    tissue = tissue39,
    avg_patient_age = NA_character_,
    data_info = data_info39,
    study_id = study_id39,
    perturbation_category = perturbation_category39,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows39)
print(nrow(big_table))

print("39 done")



################
### table 40 ###
################
# Endometroid Cancer (UCEC)
infile40 <- "data/UCEC_TumorVsNormal_AllGenes.csv"
df40 <- read.csv(infile40, header = TRUE, sep = ",")


# convert ensembl to hgnc
ensembl_ids <- df40$ensembl_id_base

# Convert Ensembl IDs to HGNC symbols
gene_conversion <- getBM(
    attributes = c("ensembl_gene_id", "hgnc_symbol"),
    filters = "ensembl_gene_id",
    values = ensembl_ids,
    mart = ensembl
)

# Remove empty HGNC symbols
gene_conversion <- gene_conversion[gene_conversion$hgnc_symbol != "", ]

# Handle duplicates - keep the one with the highest absolute logFC
# merge with limma results
limma_with_hgnc <- merge(
    df40,
    gene_conversion,
    by.x = "ensembl_id_base",
    by.y = "ensembl_gene_id"
)

# Keep highest abs logFC per HGNC symbol
limma_clean <- limma_with_hgnc %>% 
    group_by(hgnc_symbol) %>% 
    slice_max(order_by = abs(logFC), n = 1, with_ties = FALSE) %>% 
    ungroup()


# produce the other columns
perturbation40 <- rep("endometrial_cancer", nrow(limma_clean))
tissue40 <- rep("endometrium", nrow(limma_clean))
data_info40 <- rep("log2+1", nrow(limma_clean))
study_id40 <- rep(40, nrow(limma_clean))
perturbation_category40 <- rep("cancers", nrow(limma_clean))
dataset_id <- rep(58, nrow(limma_clean))

new_rows40 <- data.frame(
    gene_id = limma_clean$hgnc_symbol,
    baseMean = NA_character_,
    log2FoldChange = limma_clean$logFC,
    pvalue = limma_clean$P.Value,
    FDR = NA_character_,
    perturbation = perturbation40,
    tissue = tissue40,
    avg_patient_age = NA_character_,
    data_info = data_info40,
    study_id = study_id40,
    perturbation_category = perturbation_category40,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows40)
print(nrow(big_table))

print("40 done")



################################################################################
### ab hier: ExpressionAtlas Data ##############################################
################################################################################

# input tables name their cols x.foldChange --> values however suggest a logFC as a Fold Change can only be in the intervall of 0 to 1

################
### study 41 ###
################
# name: RNA-seq of Th2 cells from subjects with allergic asthma allergic rhinitis or healthy non-atopic subjects
infile41 <- "~/work/ExpressionAtlasFiles/E-GEOD-75011-query-results.tsv"
df41 <- read.table(infile41, sep = "\t", skip = 4, header = FALSE)

perturbation41_1 <- rep("allergic_rhinitis", nrow(df41))
tissue41_1 <- rep("blood", nrow(df41))
data_info41_1 <- rep("iRAP", nrow(df41))
study_id41_1 <- rep(41, nrow(df41))
perturbation_category41_1 <- rep("autoimmune_inflammatory", nrow(df41))
dataset_id <- rep(59, nrow(df41))

new_rows41_1 <- data.frame(
    gene_id = df41[[2]],
    baseMean = NA_character_,
    log2FoldChange = df41[[3]],
    pvalue = df41[[4]],
    FDR = NA_character_,
    perturbation = perturbation41_1,
    tissue = tissue41_1,
    avg_patient_age = NA_character_,
    data_info = data_info41_1,
    study_id = study_id41_1,
    perturbation_category = perturbation_category41_1,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows41_1)
print(nrow(big_table))


# second condition
perturbation41_2 <- rep("asthma", nrow(df41))
tissue41_2 <- rep("blood", nrow(df41))
data_info41_2 <- rep("iRAP", nrow(df41))
study_id41_2 <- rep(41, nrow(df41))
perturbation_category41_2 <- rep("autoimmune_inflammatory", nrow(df41))
dataset_id <- rep(60, nrow(df41))

new_rows41_2 <- data.frame(
    gene_id = df41[[2]],
    baseMean = NA_character_,
    log2FoldChange = df41[[5]],
    pvalue = df41[[6]],
    FDR = NA_character_,
    perturbation = perturbation41_2,
    tissue = tissue41_2,
    avg_patient_age = NA_character_,
    data_info = data_info41_2,
    study_id = study_id41_2,
    perturbation_category = perturbation_category41_2,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows41_2)
print(nrow(big_table))



################
### study 42 ###
################
# name: Lung and colon transcriptome profiling of fatal COVID-19 cases
infile42 <- "~/work/ExpressionAtlasFiles/E-ENAD-46-query-results.tsv"
df42 <- read.table(infile42, sep = "\t", skip = 4, header = FALSE)

perturbation42_1 <- rep("covid-19", nrow(df42))
tissue42_1 <- rep("colon", nrow(df42))
data_info42_1 <- rep("iRAP", nrow(df42))
study_id42_1 <- rep(42, nrow(df42))
perturbation_category42_1 <- rep("infectious", nrow(df42))
dataset_id <- rep(61, nrow(df42))

new_rows42_1 <- data.frame(
    gene_id = df42[[2]],
    baseMean = NA_character_,
    log2FoldChange = df42[[3]],
    pvalue = df42[[4]],
    FDR = NA_character_,
    perturbation = perturbation42_1,
    tissue = tissue42_1,
    avg_patient_age = NA_character_,
    data_info = data_info42_1,
    study_id = study_id42_1,
    perturbation_category = perturbation_category42_1,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows42_1)
print(nrow(big_table))


# second tissue
perturbation42_2 <- rep("covid-19", nrow(df42))
tissue42_2 <- rep("lung", nrow(df42))
data_info42_2 <- rep("iRAP", nrow(df42))
study_id42_2 <- rep(42, nrow(df42))
perturbation_category42_2 <- rep("infectious", nrow(df42))
dataset_id <- rep(62, nrow(df42))

new_rows42_2 <- data.frame(
    gene_id = df42[[2]],
    baseMean = NA_character_,
    log2FoldChange = df42[[5]],
    pvalue = df42[[6]],
    FDR = NA_character_,
    perturbation = perturbation42_2,
    tissue = tissue42_2,
    avg_patient_age = NA_character_,
    data_info = data_info42_2,
    study_id = study_id42_2,
    perturbation_category = perturbation_category42_2,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows42_2)
print(nrow(big_table))


################
### study 43 ###
################
# omitted thrid entry in candidates --> this data may not be ideal here
# name: Dynamics of the human skeletal muscle transcriptome in response to exercise training - part 1
infile43 <- "~/work/ExpressionAtlasFiles/E-GEOD-60590-query-results.tsv"
df43 <- read.table(infile43, sep = "\t", skip = 4, header = FALSE)

perturbation43 <- rep("trained", nrow(df43))
tissue43 <- rep("skeletal_muscle", nrow(df43))
data_info43 <- rep("iRAP", nrow(df43))
study_id43 <- rep(43, nrow(df43))
perturbation_category43 <- rep("stress", nrow(df43))
dataset_id <- rep(63, nrow(df43))

new_rows43 <- data.frame(
    gene_id = df43[[2]],
    baseMean = NA_character_,
    log2FoldChange = df43[[3]],
    pvalue = df43[[4]],
    FDR = NA_character_,
    perturbation = perturbation43,
    tissue = tissue43,
    avg_patient_age = NA_character_,
    data_info = data_info43,
    study_id = study_id43,
    perturbation_category = perturbation_category43,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows43)
print(nrow(big_table))



################
### study 44 ###
################
# name: RNA-seq of peripheral blood monocytes in 5 non-smoking moderate to severe chronic periodontitis individuals
infile44 <- "~/work/ExpressionAtlasFiles/E-GEOD-61490-query-results.tsv"
df44 <- read.table(infile44, sep = "\t", skip = 4, header = FALSE)

perturbation44 <- rep("chronic_periodontitis", nrow(df44))
tissue44 <- rep("blood", nrow(df44))
data_info44 <- rep("iRAP", nrow(df44))
study_id44 <- rep(44, nrow(df44))
perturbation_category44 <- rep("autoimmune_inflammatory", nrow(df44))
dataset_id <- rep(64, nrow(df44))

new_rows44 <- data.frame(
    gene_id = df44[[2]],
    baseMean = NA_character_,
    log2FoldChange = df44[[3]],
    pvalue = df44[[4]],
    FDR = NA_character_,
    perturbation = perturbation44,
    tissue = tissue44,
    avg_patient_age = NA_character_,
    data_info = data_info44,
    study_id = study_id44,
    perturbation_category = perturbation_category44,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows44)
print(nrow(big_table))



################
### study 45 ###
################
# name: RNA-seq of peripheral blood from healthy controls and established relapsing-remitting multiple sclerosis patients
infile45 <- "~/work/ExpressionAtlasFiles/E-GEOD-66573-query-results.tsv"
df45 <- read.table(infile45, sep = "\t", skip = 4, header = FALSE)

perturbation45 <- rep("relapsing_remittent_multiple_sclerosis", nrow(df45))
tissue45 <- rep("blood", nrow(df45))
data_info45 <- rep("iRAP", nrow(df45))
study_id45 <- rep(45, nrow(df45))
perturbation_category45 <- rep("autoimmune_inflammatory", nrow(df45))
dataset_id <- rep(65, nrow(df45))

new_rows45 <- data.frame(
    gene_id = df45[[2]],
    baseMean = NA_character_,
    log2FoldChange = df45[[3]],
    pvalue = df45[[4]],
    FDR = NA_character_,
    perturbation = perturbation45,
    tissue = tissue45,
    avg_patient_age = NA_character_,
    data_info = data_info45,
    study_id = study_id45,
    perturbation_category = perturbation_category45,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows45)
print(nrow(big_table))



################
### study 46 ###
################
# name: RNA-seq of blood cells from 99 systemic lupus erythematosus patients and 18 healthy controls
infile46 <- "~/work/ExpressionAtlasFiles/E-GEOD-72509-query-results.tsv"
df46 <- read.table(infile46, sep = "\t", skip = 4, header = FALSE)

perturbation46 <- rep("systemic_lupus_erythematosus", nrow(df46))
tissue46 <- rep("blood", nrow(df46))
data_info46 <- rep("iRAP", nrow(df46))
study_id46 <- rep(46, nrow(df46))
perturbation_category46 <- rep("autoimmune_inflammatory", nrow(df46))
dataset_id <- rep(66, nrow(df46))

new_rows46 <- data.frame(
    gene_id = df46[[2]],
    baseMean = NA_character_,
    log2FoldChange = df46[[3]],
    pvalue = df46[[4]],
    FDR = NA_character_,
    perturbation = perturbation46,
    tissue = tissue46,
    avg_patient_age = NA_character_,
    data_info = data_info46,
    study_id = study_id46,
    perturbation_category = perturbation_category46,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows46)
print(nrow(big_table))

#print("test_completed")



################
### study 47 ###
################

# ask if data classification ok like this

# name: RNA-seq of 21 sessile serrated colon adenoma/polyps 10 hyperplastic polyps 10 adenomas 21 uninvolved colon and 20 control colon specimens
infile47 <- "~/work/ExpressionAtlasFiles/E-GEOD-76987-query-results.tsv"
df47 <- read.table(infile47, sep = "\t", skip = 4, header = FALSE)

perturbation47_1 <- rep("adenomatous_colon_polyp", nrow(df47))
tissue47_1 <- rep("colon", nrow(df47))
data_info47_1 <- rep("iRAP", nrow(df47))
study_id47_1 <- rep(47, nrow(df47))
perturbation_category47_1 <- rep("cancers", nrow(df47))
dataset_id <- rep(67, nrow(df47))

new_rows47_1 <- data.frame(
    gene_id = df47[[2]],
    baseMean = NA_character_,
    log2FoldChange = df47[[3]],
    pvalue = df47[[4]],
    FDR = NA_character_,
    perturbation = perturbation47_1,
    tissue = tissue47_1,
    avg_patient_age = NA_character_,
    data_info = data_info47_1,
    study_id = study_id47_1,
    perturbation_category = perturbation_category47_1,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows47_1)
print(nrow(big_table))


# second condition
perturbation47_2 <- rep("colon_adenocarcinoma", nrow(df47))
tissue47_2 <- rep("multiple", nrow(df47))
data_info47_2 <- rep("iRAP", nrow(df47))
study_id47_2 <- rep(47, nrow(df47))
perturbation_category47_2 <- rep("cancers", nrow(df47))
dataset_id <- rep(68, nrow(df47))

new_rows47_2 <- data.frame(
    gene_id = df47[[2]],
    baseMean = NA_character_,
    log2FoldChange = df47[[5]],
    pvalue = df47[[6]],
    FDR = NA_character_,
    perturbation = perturbation47_2,
    tissue = tissue47_2,
    avg_patient_age = NA_character_,
    data_info = data_info47_2,
    study_id = study_id47_2,
    perturbation_category = perturbation_category47_2,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows47_2)
print(nrow(big_table))


# third condition
perturbation47_3 <- rep("colon_hyperplastic_polyp", nrow(df47))
tissue47_3 <- rep("colon", nrow(df47))
data_info47_3 <- rep("iRAP", nrow(df47))
study_id47_3 <- rep(47, nrow(df47))
perturbation_category47_3 <- rep("cancers", nrow(df47))
dataset_id <- rep(69, nrow(df47))

new_rows47_3 <- data.frame(
    gene_id = df47[[2]],
    baseMean = NA_character_,
    log2FoldChange = df47[[7]],
    pvalue = df47[[8]],
    FDR = NA_character_,
    perturbation = perturbation47_3,
    tissue = tissue47_3,
    avg_patient_age = NA_character_,
    data_info = data_info47_3,
    study_id = study_id47_3,
    perturbation_category = perturbation_category47_3,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows47_3)
print(nrow(big_table))



################
### study 48 ###
################
# name: RNA-seq of human monocytes from subjects affected with multiple sclerosis
infile48 <- "~/work/ExpressionAtlasFiles/E-GEOD-77598-query-results.tsv"
df48 <- read.table(infile48, sep = "\t", skip = 4, header = FALSE)

perturbation48 <- rep("multiple_sclerosis", nrow(df48))
tissue48 <- rep("blood", nrow(df48))
data_info48 <- rep("iRAP", nrow(df48))
study_id48 <- rep(48, nrow(df48))
perturbation_category48 <- rep("autoimmune_inflammatory", nrow(df48))
dataset_id <- rep(70, nrow(df48))

new_rows48 <- data.frame(
    gene_id = df48[[2]],
    baseMean = NA_character_,
    log2FoldChange = df48[[3]],
    pvalue = df48[[4]],
    FDR = NA_character_,
    perturbation = perturbation48,
    tissue = tissue48,
    avg_patient_age = NA_character_,
    data_info = data_info48,
    study_id = study_id48,
    perturbation_category = perturbation_category48,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows48)
print(nrow(big_table))



################
### study 49 ###
################
# name: RNA-seq of three brain regions from schizophrenia and bipolar disorder patients and psychiatrically normal individuals
infile49 <- "~/work/ExpressionAtlasFiles/E-GEOD-78936-query-results.tsv"
df49 <- read.table(infile49, sep = "\t", skip = 4, header = FALSE)

perturbation49_1 <- rep("bipolar_disorder", nrow(df49))
tissue49_1 <- rep("Brodmann_area_11", nrow(df49))
data_info49_1 <- rep("iRAP", nrow(df49))
study_id49_1 <- rep(49, nrow(df49))
perturbation_category49_1 <- rep("psychological", nrow(df49))
dataset_id <- rep(71, nrow(df49))

new_rows49_1 <- data.frame(
    gene_id = df49[[2]],
    baseMean = NA_character_,
    log2FoldChange = df49[[3]],
    pvalue = df49[[4]],
    FDR = NA_character_,
    perturbation = perturbation49_1,
    tissue = tissue49_1,
    avg_patient_age = NA_character_,
    data_info = data_info49_1,
    study_id = study_id49_1,
    perturbation_category = perturbation_category49_1,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows49_1)
print(nrow(big_table))


# second tissue
perturbation49_2 <- rep("bipolar_disorder", nrow(df49))
tissue49_2 <- rep("Brodmann_area_24", nrow(df49))
data_info49_2 <- rep("iRAP", nrow(df49))
study_id49_2 <- rep(49, nrow(df49))
perturbation_category49_2 <- rep("psychological", nrow(df49))
dataset_id <- rep(72, nrow(df49))

new_rows49_2 <- data.frame(
    gene_id = df49[[2]],
    baseMean = NA_character_,
    log2FoldChange = df49[[5]],
    pvalue = df49[[6]],
    FDR = NA_character_,
    perturbation = perturbation49_2,
    tissue = tissue49_2,
    avg_patient_age = NA_character_,
    data_info = data_info49_2,
    study_id = study_id49_2,
    perturbation_category = perturbation_category49_2,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows49_2)
print(nrow(big_table))


# third tissue
perturbation49_3 <- rep("bipolar_disorder", nrow(df49))
tissue49_3 <- rep("Brodmann_area_9", nrow(df49))
data_info49_3 <- rep("iRAP", nrow(df49))
study_id49_3 <- rep(49, nrow(df49))
perturbation_category49_3 <- rep("psychological", nrow(df49))
dataset_id <- rep(73, nrow(df49))

new_rows49_3 <- data.frame(
    gene_id = df49[[2]],
    baseMean = NA_character_,
    log2FoldChange = df49[[7]],
    pvalue = df49[[8]],
    FDR = NA_character_,
    perturbation = perturbation49_3,
    tissue = tissue49_3,
    avg_patient_age = NA_character_,
    data_info = data_info49_3,
    study_id = study_id49_3,
    perturbation_category = perturbation_category49_3,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows49_3)
print(nrow(big_table))


# second condition first tissue
perturbation <- rep("schizophrenia", nrow(df49))
tissue <- rep("Brodmann_area_11", nrow(df49))
data_info <- rep("iRAP", nrow(df49))
study_id <- rep(49, nrow(df49))
perturbation_category <- rep("psychological", nrow(df49))
dataset_id <- rep(74, nrow(df49))

new_rows49_4 <- data.frame(
    gene_id = df49[[2]],
    baseMean = NA_character_,
    log2FoldChange = df49[[9]],
    pvalue = df49[[10]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows49_4)
print(nrow(big_table))


# second condition second tissue
perturbation <- rep("schizophrenia", nrow(df49))
tissue <- rep("Brodmann_area_24", nrow(df49))
data_info <- rep("iRAP", nrow(df49))
study_id <- rep(49, nrow(df49))
perturbation_category <- rep("psychological", nrow(df49))
dataset_id <- rep(75, nrow(df49))

new_rows49_5 <- data.frame(
    gene_id = df49[[2]],
    baseMean = NA_character_,
    log2FoldChange = df49[[9]],
    pvalue = df49[[10]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows49_5)
print(nrow(big_table))


# second condition first tissue
perturbation <- rep("schizophrenia", nrow(df49))
tissue <- rep("Brodmann_area_9", nrow(df49))
data_info <- rep("iRAP", nrow(df49))
study_id <- rep(49, nrow(df49))
perturbation_category <- rep("psychological", nrow(df49))
dataset_id <- rep(76, nrow(df49))

new_rows49_6 <- data.frame(
    gene_id = df49[[2]],
    baseMean = NA_character_,
    log2FoldChange = df49[[11]],
    pvalue = df49[[12]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows49_6)
print(nrow(big_table))



################
### study 50 ###
################
# name: RNA-seq of 134 patients undergoing bowel resection for inflammatory bowel disease and controls
infile50 <- "~/work/ExpressionAtlasFiles/E-GEOD-83687-query-results.tsv"
df50 <- read.table(infile50, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("crohns_disease", nrow(df50))
tissue <- rep("multiple", nrow(df50))
data_info <- rep("iRAP", nrow(df50))
study_id <- rep(50, nrow(df50))
perturbation_category <- rep("autoimmune_inflammatory", nrow(df50))
dataset_id <- rep(77, nrow(df50))

new_rows50_1 <- data.frame(
    gene_id = df50[[2]],
    baseMean = NA_character_,
    log2FoldChange = df50[[3]],
    pvalue = df50[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows50_1)
print(nrow(big_table))


# condition 2
perturbation <- rep("ulcerative_colitis", nrow(df50))
tissue <- rep("multiple", nrow(df50))
data_info <- rep("iRAP", nrow(df50))
study_id <- rep(50, nrow(df50))
perturbation_category <- rep("autoimmune_inflammatory", nrow(df50))
dataset_id <- rep(78, nrow(df50))

new_rows50_2 <- data.frame(
    gene_id = df50[[2]],
    baseMean = NA_character_,
    log2FoldChange = df50[[5]],
    pvalue = df50[[6]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows50_2)
print(nrow(big_table))


################
### study 51 ###
################
# name: RNA-seq of colorectal cancer primary tumor and adjacent colon tissue
infile51 <- "~/work/ExpressionAtlasFiles/E-GEOD-95132-query-results.tsv"
df51 <- read.table(infile51, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("colorectal_cancer", nrow(df51))
tissue <- rep("colon", nrow(df51))
data_info <- rep("iRAP", nrow(df51))
study_id <- rep(51, nrow(df51))
perturbation_category <- rep("cancers", nrow(df51))
dataset_id <- rep(79, nrow(df51))

new_rows51 <- data.frame(
    gene_id = df51[[2]],
    baseMean = NA_character_,
    log2FoldChange = df51[[3]],
    pvalue = df51[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows51)
print(nrow(big_table))


# ################
# ### study 51 ###
# ################
# # name: RNA-seq of colorectal cancer primary tumor and adjacent colon tissue
# infile51 <- "~/work/ExpressionAtlasFiles/E-GEOD-95132-query-results.tsv"
# df51 <- read.table(infile51, sep = "\t", skip = 4, header = FALSE)

# perturbation <- rep("colorectal_cancer", nrow(df51))
# tissue <- rep("colon", nrow(df51))
# data_info <- rep("iRAP", nrow(df51))
# study_id <- rep(51, nrow(df51))
# perturbation_category <- rep("cancers", nrow(df51))

# new_rows51 <- data.frame(
#     gene_id = df51[[2]],
#     baseMean = NA_character_,
#     log2FoldChange = df51[[3]],
#     pvalue = df51[[4]],
#     FDR = NA_character_,
#     perturbation = perturbation,
#     tissue = tissue,
#     avg_patient_age = NA_character_,
#     data_info = data_info,
#     study_id = study_id,
#     perturbation_category = perturbation_category
# )
# big_table <- rbind(big_table, new_rows51)
# print(nrow(big_table))



################
### study 52 ###
################
# name: Identification of A Blood-based 9-hub-gene Signature for Metabolic Syndrome by Machine Learning Algorithms and Integrated Bioinformatics Analysis
infile52 <- "~/work/ExpressionAtlasFiles/E-MTAB-10494-query-results.tsv"
df52 <- read.table(infile52, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("metabolic_syndrome", nrow(df52))
tissue <- rep("blood_plasma", nrow(df52))
data_info <- rep("iRAP", nrow(df52))
study_id <- rep(52, nrow(df52))
perturbation_category <- rep("cardiovascular_metabolic", nrow(df52))
dataset_id <- rep(80, nrow(df52))

new_rows52 <- data.frame(
    gene_id = df52[[2]],
    baseMean = NA_character_,
    log2FoldChange = df52[[3]],
    pvalue = df52[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows52)
print(nrow(big_table))



################
### study 53 ###
################
# name: A transcriptome analysis study with the focus on the role of long non-coding RNAs in Down syndrome subjects
infile53 <- "~/work/ExpressionAtlasFiles/E-MTAB-10604-query-results.tsv"
df53 <- read.table(infile53, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("down_syndrome", nrow(df53))
tissue <- rep("blood", nrow(df53))
data_info <- rep("iRAP", nrow(df53))
study_id <- rep(53, nrow(df53))
perturbation_category <- rep("autoimmune_inflammatory", nrow(df53))
dataset_id <- rep(81, nrow(df53))

new_rows53 <- data.frame(
    gene_id = df53[[2]],
    baseMean = NA_character_,
    log2FoldChange = df53[[3]],
    pvalue = df53[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows53)
print(nrow(big_table))



################
### study 54 ###
################
# name: Systems biology approaches reveal low-dose effects of nanoparticles
infile54 <- "~/work/ExpressionAtlasFiles/E-MTAB-2397-query-results.tsv"
df54 <- read.table(infile54, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("PAMAM-NH2", nrow(df54))
tissue <- rep("lung", nrow(df54))
data_info <- rep("iRAP", nrow(df54))
study_id <- rep(54, nrow(df54))
perturbation_category <- rep("stress", nrow(df54))
dataset_id <- rep(82, nrow(df54))

new_rows54_1 <- data.frame(
    gene_id = df54[[2]],
    baseMean = NA_character_,
    log2FoldChange = df54[[3]],
    pvalue = df54[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows54_1)
print(nrow(big_table))


# second condition
perturbation <- rep("PAMAM-OH", nrow(df54))
tissue <- rep("lung", nrow(df54))
data_info <- rep("iRAP", nrow(df54))
study_id <- rep(54, nrow(df54))
perturbation_category <- rep("stress", nrow(df54))
dataset_id <- rep(83, nrow(df54))

new_rows54_2 <- data.frame(
    gene_id = df54[[2]],
    baseMean = NA_character_,
    log2FoldChange = df54[[5]],
    pvalue = df54[[6]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows54_2)
print(nrow(big_table))



################
### study 55 ###
################
# name: Transcription profiling by 3'-end sequencing of whole blood from pancreatic ductal adenocarcinoma (PDAC) patients and healthy controls for PDAC diagnosis
infile55 <- "~/work/ExpressionAtlasFiles/E-MTAB-3823-query-results.tsv"
df55 <- read.table(infile55, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("pancreatic_ductal_adenocarcinoma", nrow(df55))
tissue <- rep("blood", nrow(df55))
data_info <- rep("iRAP", nrow(df55))
study_id <- rep(55, nrow(df55))
perturbation_category <- rep("cancers", nrow(df55))
dataset_id <- rep(84, nrow(df55))

new_rows55 <- data.frame(
    gene_id = df55[[2]],
    baseMean = NA_character_,
    log2FoldChange = df55[[3]],
    pvalue = df55[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows55)
print(nrow(big_table))



################
### study 56 ###
################
# name: Transcription profiling by high throughput sequencing of Zika virus-infected human brain organoids
infile56 <- "~/work/ExpressionAtlasFiles/E-MTAB-4811-query-results.tsv"
df56 <- read.table(infile56, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("zika_virus", nrow(df56))
tissue <- rep("brain", nrow(df56))
data_info <- rep("iRAP", nrow(df56))
study_id <- rep(56, nrow(df56))
perturbation_category <- rep("infectious", nrow(df56))
dataset_id <- rep(85, nrow(df56))

new_rows56 <- data.frame(
    gene_id = df56[[2]],
    baseMean = NA_character_,
    log2FoldChange = df56[[3]],
    pvalue = df56[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows56)
print(nrow(big_table))



################
### study 57 ###
################
# name: RNA-seq of whole blood samples from human visceral leishmaniasis compared to samples from healthy uninfected controls
infile57 <- "~/work/ExpressionAtlasFiles/E-MTAB-4902-query-results.tsv"
df57 <- read.table(infile57, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("visceral_Leishmaniasis", nrow(df57))
tissue <- rep("whole_blood", nrow(df57))
data_info <- rep("iRAP", nrow(df57))
study_id <- rep(57, nrow(df57))
perturbation_category <- rep("infectious", nrow(df57))
dataset_id <- rep(86, nrow(df57))

new_rows57 <- data.frame(
    gene_id = df57[[2]],
    baseMean = NA_character_,
    log2FoldChange = df57[[3]],
    pvalue = df57[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows57)
print(nrow(big_table))



################
### study 58 ###
################
# name: Whole-islet RNA-sequencing analysis of human pancreas from healthy individuals and type 2 diabetes patients
infile58 <- "~/work/ExpressionAtlasFiles/E-MTAB-5060-query-results.tsv"
df58 <- read.table(infile58, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("diabetes_2_mellitus", nrow(df58))
tissue <- rep("Langerhans_islets", nrow(df58))
data_info <- rep("iRAP", nrow(df58))
study_id <- rep(58, nrow(df58))
perturbation_category <- rep("cardiovascular_metabolic", nrow(df58))
dataset_id <- rep(87, nrow(df58))

new_rows58 <- data.frame(
    gene_id = df58[[2]],
    baseMean = NA_character_,
    log2FoldChange = df58[[3]],
    pvalue = df58[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows58)
print(nrow(big_table))



################
### study 59 ###
################
# name: Novel kinase fusion oncogenes in post-Chernobyl radiation-induced pediatric thyroid cancers
infile59 <- "~/work/ExpressionAtlasFiles/E-GEOD-48850-query-results.tsv"
df59 <- read.table(infile59, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("papillary_thyroid_carcinoma", nrow(df59))
tissue <- rep("thyroid_gland", nrow(df59))
data_info <- rep("iRAP", nrow(df59))
study_id <- rep(59, nrow(df59))
perturbation_category <- rep("cancers", nrow(df59))
dataset_id <- rep(88, nrow(df59))

new_rows59 <- data.frame(
    gene_id = df59[[2]],
    baseMean = NA_character_,
    log2FoldChange = df59[[3]],
    pvalue = df59[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows59)
print(nrow(big_table))


################
### study 60 ###
################
# name: Transcriptome analysis reveals differential splicing events in IPF lung tissue
infile60 <- "~/work/ExpressionAtlasFiles/E-GEOD-52463-query-results.tsv"
df60 <- read.table(infile60, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("idiopathic_pulmonary_fibrosis", nrow(df60))
tissue <- rep("lung", nrow(df60))
data_info <- rep("iRAP", nrow(df60))
study_id <- rep(60, nrow(df60))
perturbation_category <- rep("cardiovascular_metabolic", nrow(df60))
dataset_id <- rep(89, nrow(df60))

new_rows60 <- data.frame(
    gene_id = df60[[2]],
    baseMean = NA_character_,
    log2FoldChange = df60[[3]],
    pvalue = df60[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows60)
print(nrow(big_table))



# even more ExpressionAtlas data


################
### study 61 ###
################
# name: Neutrophils in systemic onset Juvenile Idiopathic Arthritis display sepsis-like features which can be reverted by IL-1 blockade
infile61 <- "~/work/ExpressionAtlasFiles/E-GEOD-103170-query-results.tsv"
df61 <- read.table(infile61, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("systemic-onset_juvenile_idiopathic_arthritis", nrow(df61))
tissue <- rep("blood", nrow(df61))
data_info <- rep("iRAP", nrow(df61))
study_id <- rep(61, nrow(df61))
perturbation_category <- rep("autoimmune_inflammatory", nrow(df61))
dataset_id <- rep(90, nrow(df61))

new_rows61 <- data.frame(
    gene_id = df61[[2]],
    baseMean = NA_character_,
    log2FoldChange = df61[[3]],
    pvalue = df61[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows61)
print(nrow(big_table))


################
### study 62 ###
################
# name: Comprehensive Analysis of Gene Expression Patterns in Friedreich’s Ataxia Fibroblasts by RNA Sequencing Reveals Altered Levels of Protein Synthesis Factors and Solute Carriers
infile62 <- "~/work/ExpressionAtlasFiles/E-GEOD-104288-query-results.tsv"
df62 <- read.table(infile62, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("friedreich_ataxia", nrow(df62))
tissue <- rep("skin", nrow(df62))
data_info <- rep("iRAP", nrow(df62))
study_id <- rep(62, nrow(df62))
perturbation_category <- rep("neurological_neurodegenerative", nrow(df62))
dataset_id <- rep(91, nrow(df62))

new_rows62 <- data.frame(
    gene_id = df62[[2]],
    baseMean = NA_character_,
    log2FoldChange = df62[[3]],
    pvalue = df62[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows62)
print(nrow(big_table))



################
### study 63 ###
################
# name: Whole Blood Transcriptome Profiling in Juvenile Idiopathic Arthritis and Inflammatory Bowel Disease
infile63 <- "~/work/ExpressionAtlasFiles/E-GEOD-112057-query-results.tsv"
df63 <- read.table(infile63, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("crohns_disease", nrow(df63))
tissue <- rep("blood", nrow(df63))
data_info <- rep("iRAP", nrow(df63))
study_id <- rep(63, nrow(df63))
perturbation_category <- rep("autoimmune_inflammatory", nrow(df63))
dataset_id <- rep(92, nrow(df63))

new_rows63 <- data.frame(
    gene_id = df63[[2]],
    baseMean = NA_character_,
    log2FoldChange = df63[[3]],
    pvalue = df63[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows63)
print(nrow(big_table))


# second perturbation
perturbation <- rep("oligoarticular_juvenile_idiopathic_arthritis", nrow(df63))
tissue <- rep("blood", nrow(df63))
data_info <- rep("iRAP", nrow(df63))
study_id <- rep(63, nrow(df63))
perturbation_category <- rep("autoimmune_inflammatory", nrow(df63))
dataset_id <- rep(93, nrow(df63))

new_rows63 <- data.frame(
    gene_id = df63[[2]],
    baseMean = NA_character_,
    log2FoldChange = df63[[5]],
    pvalue = df63[[6]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows63)
print(nrow(big_table))


# third perturbation
perturbation <- rep("polyarticular_juvenile_idiopathic_arthritis", nrow(df63))
tissue <- rep("blood", nrow(df63))
data_info <- rep("iRAP", nrow(df63))
study_id <- rep(63, nrow(df63))
perturbation_category <- rep("autoimmune_inflammatory", nrow(df63))
dataset_id <- rep(94, nrow(df63))

new_rows63 <- data.frame(
    gene_id = df63[[2]],
    baseMean = NA_character_,
    log2FoldChange = df63[[7]],
    pvalue = df63[[8]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows63)
print(nrow(big_table))


# fourth perturbation
perturbation <- rep("systemic-onset_juvenile_idiopathic_arthritis", nrow(df63))
tissue <- rep("blood", nrow(df63))
data_info <- rep("iRAP", nrow(df63))
study_id <- rep(63, nrow(df63))
perturbation_category <- rep("autoimmune_inflammatory", nrow(df63))
dataset_id <- rep(95, nrow(df63))

new_rows63 <- data.frame(
    gene_id = df63[[2]],
    baseMean = NA_character_,
    log2FoldChange = df63[[9]],
    pvalue = df63[[10]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows63)
print(nrow(big_table))


# fifth perturbation
perturbation <- rep("ulcerative_colitis", nrow(df63))
tissue <- rep("blood", nrow(df63))
data_info <- rep("iRAP", nrow(df63))
study_id <- rep(63, nrow(df63))
perturbation_category <- rep("autoimmune_inflammatory", nrow(df63))
dataset_id <- rep(96, nrow(df63))

new_rows63 <- data.frame(
    gene_id = df63[[2]],
    baseMean = NA_character_,
    log2FoldChange = df63[[11]],
    pvalue = df63[[12]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows63)
print(nrow(big_table))



################
### study 64 ###
################

# omit perturbaiton "bacterial disease" --> that is not specific enough

# name: Diagnosis of multisystem inflammatory syndrome in children (MIS-C) by a whole-blood transcriptional signature - differential analysis
infile64 <- "~/work/ExpressionAtlasFiles/E-CURD-149-query-results.tsv"
df64 <- read.table(infile64, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("multi-system_inflammatory_disease_in_children", nrow(df64))
tissue <- rep("blood", nrow(df64))
data_info <- rep("iRAP", nrow(df64))
study_id <- rep(64, nrow(df64))
perturbation_category <- rep("autoimmune_inflammatory", nrow(df64))
dataset_id <- rep(97, nrow(df64))

new_rows64 <- data.frame(
    gene_id = df64[[2]],
    baseMean = NA_character_,
    log2FoldChange = df64[[5]],
    pvalue = df64[[6]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows64)
print(nrow(big_table))



################
### study 65 ###
################
# name: Transcriptomic analysis of autistic brain reveals convergent molecular pathology [high-throughput sequence data]
infile65 <- "~/work/ExpressionAtlasFiles/E-GEOD-30573-query-results.tsv"
df65 <- read.table(infile65, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("autism", nrow(df65))
tissue <- rep("brain", nrow(df65))
data_info <- rep("iRAP", nrow(df65))
study_id <- rep(65, nrow(df65))
perturbation_category <- rep("developmental", nrow(df65))
dataset_id <- rep(98, nrow(df65))

new_rows65 <- data.frame(
    gene_id = df65[[2]],
    baseMean = NA_character_,
    log2FoldChange = df65[[3]],
    pvalue = df65[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows65)
print(nrow(big_table))



################
### study 66 ###
################
# name: RNA-seq of heart right ventricle from 22 patients with Tetralogy of Fallot and healthy individuals
infile66 <- "~/work/ExpressionAtlasFiles/E-GEOD-36761-query-results.tsv"
df66 <- read.table(infile66, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("tetralogy_of_fallot", nrow(df66))
tissue <- rep("multiple", nrow(df66))
data_info <- rep("iRAP", nrow(df66))
study_id <- rep(66, nrow(df66))
perturbation_category <- rep("cardiovascular_metabolic", nrow(df66))
dataset_id <- rep(99, nrow(df66))

new_rows66 <- data.frame(
    gene_id = df66[[2]],
    baseMean = NA_character_,
    log2FoldChange = df66[[3]],
    pvalue = df66[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows66)
print(nrow(big_table))



################
### study 67 ###
################

# maybe cut this one if enough data otherwise

# name: Transcription profiling by high throughput sequencing of human monocytes treated with synthetic cationic peptide IDR-1018
infile67 <- "~/work/ExpressionAtlasFiles/E-GEOD-40131-query-results.tsv"
df67 <- read.table(infile67, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("IDR-1018", nrow(df67))
tissue <- rep("blood", nrow(df67))
data_info <- rep("iRAP", nrow(df67))
study_id <- rep(67, nrow(df67))
perturbation_category <- rep("stress", nrow(df67))
dataset_id <- rep(100, nrow(df67))

new_rows67 <- data.frame(
    gene_id = df67[[2]],
    baseMean = NA_character_,
    log2FoldChange = df67[[3]],
    pvalue = df67[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows67)
print(nrow(big_table))




################
### study 68 ###
################
# name: miR-155 plays a crucial role in ALS and is an immune therapeutic target [RNA-Seq]
infile68 <- "~/work/ExpressionAtlasFiles/E-GEOD-52946-query-results.tsv"
df68 <- read.table(infile68, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("sporadic_ALS", nrow(df68))
tissue <- rep("spinal_cord", nrow(df68))
data_info <- rep("iRAP", nrow(df68))
study_id <- rep(68, nrow(df68))
perturbation_category <- rep("neurological_neurodegenerative", nrow(df68))
dataset_id <- rep(101, nrow(df68))

new_rows68 <- data.frame(
    gene_id = df68[[2]],
    baseMean = NA_character_,
    log2FoldChange = df68[[3]],
    pvalue = df68[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows68)
print(nrow(big_table))



################
### study 69 ###
################
# name: RNA-sequencing of the brain transcriptome implicates dysregulation of neuroplasticity
infile69 <- "~/work/ExpressionAtlasFiles/E-GEOD-53239-query-results.tsv"
df69 <- read.table(infile69, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("bipolar_disorder", nrow(df69))
tissue <- rep("dorsolateral_prefrontal_cortex", nrow(df69))
data_info <- rep("iRAP", nrow(df69))
study_id <- rep(69, nrow(df69))
perturbation_category <- rep("psychological", nrow(df69))
dataset_id <- rep(102, nrow(df69))


new_rows69 <- data.frame(
    gene_id = df69[[2]],
    baseMean = NA_character_,
    log2FoldChange = df69[[3]],
    pvalue = df69[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows69)
print(nrow(big_table))



################
### study 70 ###
################
# name: Transcription profiling by high throughput sequencing in osteoblast cultures from non-syndromic craniosynostosis bone
infile70 <- "~/work/ExpressionAtlasFiles/E-GEOD-55282-query-results.tsv"
df70 <- read.table(infile70, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("coronal_craniosynostosis", nrow(df70))
tissue <- rep("skull,long_bone", nrow(df70))
data_info <- rep("iRAP", nrow(df70))
study_id <- rep(70, nrow(df70))
perturbation_category <- rep("developmental", nrow(df70))
dataset_id <- rep(103, nrow(df70))

new_rows70 <- data.frame(
    gene_id = df70[[2]],
    baseMean = NA_character_,
    log2FoldChange = df70[[3]],
    pvalue = df70[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows70)
print(nrow(big_table))


# second perturbation
perturbation <- rep("lambdoid_craniosynostosis", nrow(df70))
tissue <- rep("skull,long_bone", nrow(df70))
data_info <- rep("iRAP", nrow(df70))
study_id <- rep(70, nrow(df70))
perturbation_category <- rep("developmental", nrow(df70))
dataset_id <- rep(104, nrow(df70))

new_rows70 <- data.frame(
    gene_id = df70[[2]],
    baseMean = NA_character_,
    log2FoldChange = df70[[5]],
    pvalue = df70[[6]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows70)
print(nrow(big_table))


# third perturbation
perturbation <- rep("metopic_craniosynostosis", nrow(df70))
tissue <- rep("skull,long_bone", nrow(df70))
data_info <- rep("iRAP", nrow(df70))
study_id <- rep(70, nrow(df70))
perturbation_category <- rep("developmental", nrow(df70))
dataset_id <- rep(105, nrow(df70))

new_rows70 <- data.frame(
    gene_id = df70[[2]],
    baseMean = NA_character_,
    log2FoldChange = df70[[7]],
    pvalue = df70[[8]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows70)
print(nrow(big_table))


# fourth perturbation
perturbation <- rep("metopic_craniosynostosis", nrow(df70))
tissue <- rep("sagittal,long_bone", nrow(df70))
data_info <- rep("iRAP", nrow(df70))
study_id <- rep(70, nrow(df70))
perturbation_category <- rep("developmental", nrow(df70))
dataset_id <- rep(106, nrow(df70))

new_rows70 <- data.frame(
    gene_id = df70[[2]],
    baseMean = NA_character_,
    log2FoldChange = df70[[9]],
    pvalue = df70[[10]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows70)
print(nrow(big_table))



################
### study 71 ###
################
# name: Transcription profiling by high throughput sequencing of cerebral cortex after cortical stroke in humans
#infile71 <- "~/work/ExpressionAtlasFiles/E-GEOD-55282-query-results.tsv"
infile71 <- "~/work/ExpressionAtlasFiles/E-GEOD-56267-query-results.tsv"
df71 <- read.table(infile71, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("cortical_ischemic_stroke", nrow(df71))
tissue <- rep("cerebral_cortex", nrow(df71))
data_info <- rep("iRAP", nrow(df71))
study_id <- rep(71, nrow(df71))
perturbation_category <- rep("cardiovascular_metabolic", nrow(df71))
dataset_id <- rep(107, nrow(df71))


new_rows71 <- data.frame(
    gene_id = df71[[2]],
    baseMean = NA_character_,
    log2FoldChange = df71[[3]],
    pvalue = df71[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows71)
print(nrow(big_table))



################
### study 72 ###
################
# name: Transcriptomics profiling of Alzheimer's disease reveal novel molecular targets
infile72 <- "~/work/ExpressionAtlasFiles/E-GEOD-67333-query-results.tsv"
df72 <- read.table(infile72, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("alzheimers", nrow(df72))
tissue <- rep("hippocampus", nrow(df72))
data_info <- rep("iRAP", nrow(df72))
study_id <- rep(72, nrow(df72))
perturbation_category <- rep("neurological_neurodegenerative", nrow(df72))
dataset_id <- rep(108, nrow(df72))

new_rows72 <- data.frame(
    gene_id = df72[[2]],
    baseMean = NA_character_,
    log2FoldChange = df72[[3]],
    pvalue = df72[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows72)
print(nrow(big_table))



################
### study 73 ###
################
# name: RNA-seq of myotonic dystrophic and control heart samples
infile73 <- "~/work/ExpressionAtlasFiles/E-GEOD-67812-query-results.tsv"
df73 <- read.table(infile73, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("myotonic_dystrophy", nrow(df73))
tissue <- rep("heart_left_ventricular", nrow(df73))
data_info <- rep("iRAP", nrow(df73))
study_id <- rep(73, nrow(df73))
perturbation_category <- rep("autoimmune_inflammatory", nrow(df73))
dataset_id <- rep(109, nrow(df73))

new_rows73 <- data.frame(
    gene_id = df73[[2]],
    baseMean = NA_character_,
    log2FoldChange = df73[[3]],
    pvalue = df73[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows73)
print(nrow(big_table))



################
### study 74 ###
################
# name: RNA sequencing of purified intestinal epithelial cells from paediatric biopsies including Inflammatory Bowel Disease and healthy controls
infile74 <- "~/work/ExpressionAtlasFiles/E-MTAB-5464-query-results.tsv"
df74 <- read.table(infile74, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("crohns_disease", nrow(df74))
tissue <- rep("ascending_colon", nrow(df74))
data_info <- rep("iRAP", nrow(df74))
study_id <- rep(74, nrow(df74))
perturbation_category <- rep("autoimmune_inflammatory", nrow(df74))
dataset_id <- rep(110, nrow(df74))

new_rows74 <- data.frame(
    gene_id = df74[[2]],
    baseMean = NA_character_,
    log2FoldChange = df74[[3]],
    pvalue = df74[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows74)
print(nrow(big_table))


# second tissue
perturbation <- rep("crohns_disease", nrow(df74))
tissue <- rep("sigmoid_colon", nrow(df74))
data_info <- rep("iRAP", nrow(df74))
study_id <- rep(74, nrow(df74))
perturbation_category <- rep("autoimmune_inflammatory", nrow(df74))
dataset_id <- rep(111, nrow(df74))

new_rows74 <- data.frame(
    gene_id = df74[[2]],
    baseMean = NA_character_,
    log2FoldChange = df74[[5]],
    pvalue = df74[[6]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows74)
print(nrow(big_table))


# third tissue
perturbation <- rep("crohns_disease", nrow(df74))
tissue <- rep("terminal_ileum", nrow(df74))
data_info <- rep("iRAP", nrow(df74))
study_id <- rep(74, nrow(df74))
perturbation_category <- rep("autoimmune_inflammatory", nrow(df74))
dataset_id <- rep(112, nrow(df74))

new_rows74 <- data.frame(
    gene_id = df74[[2]],
    baseMean = NA_character_,
    log2FoldChange = df74[[7]],
    pvalue = df74[[8]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows74)
print(nrow(big_table))


# other tissue, other condition
perturbation <- rep("ulcerative_colitis", nrow(df74))
tissue <- rep("ascending_colon", nrow(df74))
data_info <- rep("iRAP", nrow(df74))
study_id <- rep(74, nrow(df74))
perturbation_category <- rep("autoimmune_inflammatory", nrow(df74))
dataset_id <- rep(113, nrow(df74))

new_rows74 <- data.frame(
    gene_id = df74[[2]],
    baseMean = NA_character_,
    log2FoldChange = df74[[9]],
    pvalue = df74[[10]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows74)
print(nrow(big_table))


# other tissue, other condition
perturbation <- rep("ulcerative_colitis", nrow(df74))
tissue <- rep("sigmoid_colon", nrow(df74))
data_info <- rep("iRAP", nrow(df74))
study_id <- rep(74, nrow(df74))
perturbation_category <- rep("autoimmune_inflammatory", nrow(df74))
dataset_id <- rep(114, nrow(df74))

new_rows74 <- data.frame(
    gene_id = df74[[2]],
    baseMean = NA_character_,
    log2FoldChange = df74[[11]],
    pvalue = df74[[12]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows74)
print(nrow(big_table))


# other tissue, other condition
perturbation <- rep("ulcerative_colitis", nrow(df74))
tissue <- rep("terminal_ileum", nrow(df74))
data_info <- rep("iRAP", nrow(df74))
study_id <- rep(74, nrow(df74))
perturbation_category <- rep("autoimmune_inflammatory", nrow(df74))
dataset_id <- rep(115, nrow(df74))

new_rows74 <- data.frame(
    gene_id = df74[[2]],
    baseMean = NA_character_,
    log2FoldChange = df74[[13]],
    pvalue = df74[[14]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows74)
print(nrow(big_table))



################
### study 75 ###
################
# name: RNA seq experiment of Treg cells isolated from peripheral blood of patients with pulmonary sarcoidosis compared to Treg cells from peripheral blood of healthy individuals
infile75 <- "~/work/ExpressionAtlasFiles/E-MTAB-6158-query-results.tsv"
df75 <- read.table(infile75, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("pulmonary_sarcoidosis", nrow(df75))
tissue <- rep("blood", nrow(df75))
data_info <- rep("iRAP", nrow(df75))
study_id <- rep(75, nrow(df75))
perturbation_category <- rep("autoimmune_inflammatory", nrow(df75))
dataset_id <- rep(116, nrow(df75))

new_rows75 <- data.frame(
    gene_id = df75[[2]],
    baseMean = NA_character_,
    log2FoldChange = df75[[3]],
    pvalue = df75[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows75)
print(nrow(big_table))



################
### study 76 ###
################
# name: PSC-IBD mucosal biology
infile76 <- "~/work/ExpressionAtlasFiles/E-MTAB-7915-query-results.tsv"
df76 <- read.table(infile76, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("sclerosing_cholangitis", nrow(df76))
tissue <- rep("colon", nrow(df76))
data_info <- rep("iRAP", nrow(df76))
study_id <- rep(76, nrow(df76))
perturbation_category <- rep("autoimmune_inflammatory", nrow(df76))
dataset_id <- rep(117, nrow(df76))

new_rows76 <- data.frame(
    gene_id = df76[[2]],
    baseMean = NA_character_,
    log2FoldChange = df76[[3]],
    pvalue = df76[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows76)
print(nrow(big_table))


# seconf condition
perturbation <- rep("ulcerative_colitis", nrow(df76))
tissue <- rep("colon", nrow(df76))
data_info <- rep("iRAP", nrow(df76))
study_id <- rep(76, nrow(df76))
perturbation_category <- rep("autoimmune_inflammatory", nrow(df76))
dataset_id <- rep(118, nrow(df76))

new_rows76 <- data.frame(
    gene_id = df76[[2]],
    baseMean = NA_character_,
    log2FoldChange = df76[[5]],
    pvalue = df76[[6]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows76)
print(nrow(big_table))



################
### study 77 ###
################
# name: High throughput sequencing of polyA-RNAs in HIV treated patients and healthy controls
infile77 <- "~/work/ExpressionAtlasFiles/E-MTAB-8249-query-results.tsv"
df77 <- read.table(infile77, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("HIV", nrow(df77))
tissue <- rep("blood", nrow(df77))
data_info <- rep("iRAP", nrow(df77))
study_id <- rep(77, nrow(df77))
perturbation_category <- rep("infectious", nrow(df77))
dataset_id <- rep(119, nrow(df77))

new_rows77 <- data.frame(
    gene_id = df77[[2]],
    baseMean = NA_character_,
    log2FoldChange = df77[[3]],
    pvalue = df77[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows77)
print(nrow(big_table))



################
### study 78 ###
################
# name: RNA-seq comparing transcriptome of lymphoblastic cells from FAME patients and control individuals
infile78 <- "~/work/ExpressionAtlasFiles/E-MTAB-8301-query-results.tsv"
df78 <- read.table(infile78, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("benign_adult_familial_myoclonic_epilepsy", nrow(df78))
tissue <- rep("blood", nrow(df78))
data_info <- rep("iRAP", nrow(df78))
study_id <- rep(78, nrow(df78))
perturbation_category <- rep("neurological_neurodegenerative", nrow(df78))
dataset_id <- rep(120, nrow(df78))

new_rows78 <- data.frame(
    gene_id = df78[[2]],
    baseMean = NA_character_,
    log2FoldChange = df78[[3]],
    pvalue = df78[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows78)
print(nrow(big_table))



################
### study 79 ###
################
# name: Transcriptomics analysis of skeletal muscle in humans with heart failure
infile79 <- "~/work/ExpressionAtlasFiles/E-MTAB-8531-query-results.tsv"
df79 <- read.table(infile79, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("heart_failure", nrow(df79))
tissue <- rep("pectoralis_major", nrow(df79))
data_info <- rep("iRAP", nrow(df79))
study_id <- rep(79, nrow(df79))
perturbation_category <- rep("cardiovascular_metabolic", nrow(df79))
dataset_id <- rep(121, nrow(df79))

new_rows79 <- data.frame(
    gene_id = df79[[2]],
    baseMean = NA_character_,
    log2FoldChange = df79[[3]],
    pvalue = df79[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows79)
print(nrow(big_table))



################
### study 80 ###
################
# name: RNAseq on PBMC of three patients with Familial Hemophagocytic Lymphohistiocytosis Type 5 (FHL5) and three age and sex-matched controls
infile80 <- "~/work/ExpressionAtlasFiles/E-MTAB-8875-query-results.tsv"
df80 <- read.table(infile80, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("familial_hemophagocytic_lymphohistiocytosis_5", nrow(df80))
tissue <- rep("blood", nrow(df80))
data_info <- rep("iRAP", nrow(df80))
study_id <- rep(80, nrow(df80))
perturbation_category <- rep("neurological_neurodegenerative", nrow(df80))
dataset_id <- rep(122, nrow(df80))

new_rows80 <- data.frame(
    gene_id = df80[[2]],
    baseMean = NA_character_,
    log2FoldChange = df80[[3]],
    pvalue = df80[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows80)
print(nrow(big_table))



################
### study 81 ###
################
# name: Transcriptomics analysis of skeletal muscle in type 2 diabetes patients
infile81 <- "~/work/ExpressionAtlasFiles/E-MTAB-8917-query-results.tsv"
df81 <- read.table(infile81, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("diabetes_type_2_mellitus", nrow(df81))
tissue <- rep("pectoralis_major", nrow(df81))
data_info <- rep("iRAP", nrow(df81))
study_id <- rep(81, nrow(df81))
perturbation_category <- rep("cardiovascular_metabolic", nrow(df81))
dataset_id <- rep(123, nrow(df81))

new_rows81 <- data.frame(
    gene_id = df81[[2]],
    baseMean = NA_character_,
    log2FoldChange = df81[[3]],
    pvalue = df81[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows81)
print(nrow(big_table))



################
### study 82 ###
################
# name: Nuclear SLIC-CAGE of human cortical neurons from Cornelia de Lange Syndrome patients and control individuals
infile82 <- "~/work/ExpressionAtlasFiles/E-MTAB-9045-query-results.tsv"
df82 <- read.table(infile82, sep = "\t", skip = 4, header = FALSE)

perturbation <- rep("cornelia_de_lange_syndrome", nrow(df82))
tissue <- rep("prefrontal_cortex", nrow(df82))
data_info <- rep("iRAP", nrow(df82))
study_id <- rep(82, nrow(df82))
perturbation_category <- rep("neurological_neurodegenerative", nrow(df82))
dataset_id <- rep(124, nrow(df82))

new_rows82 <- data.frame(
    gene_id = df82[[2]],
    baseMean = NA_character_,
    log2FoldChange = df82[[3]],
    pvalue = df82[[4]],
    FDR = NA_character_,
    perturbation = perturbation,
    tissue = tissue,
    avg_patient_age = NA_character_,
    data_info = data_info,
    study_id = study_id,
    perturbation_category = perturbation_category,
    dataset_id = dataset_id
)
big_table <- rbind(big_table, new_rows82)
print(nrow(big_table))


# kick out any line with ensembl or other odd gene_ids (i think i saw an ensembl id in an hgnc column in one of the datasets i read)
big_table <- big_table[!grepl("ENSG0000", big_table$gene_id), ]

print(nrow(big_table))


# write to a file
readr::write_csv(big_table, "~/work/data/final_dataset.csv")
print("done")