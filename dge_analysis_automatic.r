library(dplyr)
library(limma)
library(edgeR)


listfile <- read.csv("~/work/material/sources_additional_data.txt", header = TRUE, sep = ",", strip.white = TRUE)



for (i in 1:nrow(listfile)){
    name <- listfile$name[i]
    #current <- listfile$filename[i]
    current <- trimws(listfile$filename[i])

    print(name)

    # now read it
    infile <- read.csv(paste0("~/work/material/", current),
                    header = TRUE,
                    sep = "\t",
                    check.names = FALSE)


    # Check the structure
    cat("Original dimensions:", dim(infile), "\n")
    cat("Column names (first 5):\n")
    print(colnames(infile)[1:5])
    cat("\nFirst few rows:\n")
    print(head(infile[, 1:5]))

    # NOW: Set the Ensembl_ID column as rownames and remove it from the data
    rownames(infile) <- infile$Ensembl_ID
    infile <- infile[, -1]  # Remove the Ensembl_ID column (first column)

    # Verify the fix worked
    cat("\n=== AFTER SETTING ENSEMBL IDs AS ROWNAMES ===\n")
    cat("New dimensions:", dim(infile), "\n")
    cat("Row names (gene IDs) - first 5:\n")
    print(rownames(infile)[1:5])
    cat("\nColumn names (sample IDs) - first 5:\n")
    print(colnames(infile)[1:5])

    # now lets see how many tumor and healthy samples there are
    # 01 means tumor
    # 11 means normal (both solid)
    cat("\n=== SAMPLE TYPE DISTRIBUTION ===\n")
    sample_types <- substr(colnames(infile), 14, 15)
    print(table(sample_types))


    #########################
    # 2: process for data ###
    #########################

    # prepare the dataframe --> classify the samples
    sample_info <- data.frame(
        sample_id = colnames(infile),
        sample_type_code = substr(colnames(infile), 14, 15),
        patient_id = substr(colnames(infile), 1, 12)
    ) %>%
        mutate(
            sample_type = case_when(
                sample_type_code == "01" ~ "Tumor",
                sample_type_code == "11" ~ "Normal",
                TRUE ~ "Other"
            )
        )

    # Check if all samples are Other --> thats usually a blood sample and uses other digits
    if (all(sample_info$sample_type == "Other")) {
        sample_info <- sample_info %>%
            mutate(
                sample_type = case_when(
                    sample_type_code == "03" ~ "Tumor",
                    sample_type_code == "10" ~ "Normal",
                    TRUE ~ "Other"
                )
            )
    }

    # now verify that this classification worked (should be the same numbers of each like at the top)
    cat("\nSample types classification:\n")
    print(table(sample_info$sample_type))

    # kick out everything thats not tumor or normal --> dont need that
    sample_info <- sample_info %>% filter(sample_type %in% c("Tumor", "Normal"))
    counts <- infile[, sample_info$sample_id]

    # Verify Ensembl IDs are preserved
    cat("\n=== VERIFICATION ===\n")
    cat("Counts matrix dimensions:", dim(counts), "\n")
    cat("First 5 gene IDs (should be Ensembl IDs):\n")
    print(rownames(counts)[1:5])

    # final numbers
    cat(sprintf("\nAnalyzing %d tumor vs %d normal samples\n", 
                sum(sample_info$sample_type == "Tumor"), 
                sum(sample_info$sample_type == "Normal")))



    ##########################
    ### 3: prepare for DGE ###
    ##########################

    dge <- DGEList(counts = counts, samples = sample_info, group = sample_info$sample_type)

    # filter by expression
    # keep <- filterByExpr(dge, group = dge$samples$group)
    # dge <- dge[keep, , keep.lib.sizes = FALSE]

    # cat(sprintf("Kept %d genes after filtering\n", sum(keep)))

    # TMM normalization
    dge <- calcNormFactors(dge)

    # design matrix
    design <- model.matrix(~0 + sample_type, data = sample_info)
    colnames(design) <- c("Normal", "Tumor")

    # Voom transformation
    v <- voom(dge, design, plot = TRUE)


    #############################
    ### 4: check data quality ###
    #############################

    # MDS plot --> see if there are any outliers

    # original output in ~/work/data/
    pdf(paste0("~/work/data/", name, "_MDS_plot.pdf"), width = 8, height = 6)
    #pdf("~/work/data/BRCA_MDS_plot.pdf", width = 8, height = 6)
    plotMDS(v, 
            labels = sample_info$sample_type,
            col = ifelse(sample_info$sample_type == "Tumor", "red", "blue"),
            main = paste0(name, ": Tumor vs Normal"))
    dev.off()


    #########################
    ### 5: DGE with Limma ###
    #########################

    fit <- lmFit(v, design)

    # Define contrast
    contrast_matrix <- makeContrasts(
        TumorVsNormal = Tumor - Normal,
        levels = design
    )

    # fit contrasts
    fit2 <- contrasts.fit(fit, contrast_matrix)
    fit2 <- eBayes(fit2)

    # Extract results
    results <- topTable(fit2,
                        coef = "TumorVsNormal",
                        number = Inf,
                        sort.by = "P")

    # Summary DE genes
    cat("\n=== DIFFERENTIAL EXPRESSION SUMMARY ===\n")
    summary(decideTests(fit2, p.value = 0.05, lfc = 1))



    ##############################
    ### 6: Save results as csv ###
    ##############################

    # The rownames now contain proper Ensembl IDs!
    cat("\nFirst 5 gene IDs in results:\n")
    print(rownames(results)[1:5])

    # Add Ensembl ID columns
    results$ensembl_id <- rownames(results)                      # Full ID with version (e.g., ENSG00000000003.15)
    results$ensembl_id_base <- sub("\\..*", "", rownames(results))  # Without version (e.g., ENSG00000000003)

    # Reorder columns to put Ensembl IDs first
    results_final <- results %>%
        select(ensembl_id, ensembl_id_base, logFC, AveExpr, t, P.Value, adj.P.Val, B)

    # Save all results
    write.csv(results_final,
            paste0("~/work/data/", name, "_TumorVsNormal_AllGenes.csv"),
            row.names = FALSE)

    cat("\n=== PREVIEW OF OUTPUT ===\n")
    print(head(results_final[, 1:6], 3))  # Show first 3 rows, first 6 columns

    print("done")

    # # Save significant genes only
    # sig_results <- results_final %>%
    #     filter(adj.P.Val < 0.05 & abs(logFC) > 1) %>%
    #     arrange(adj.P.Val)

    # write.csv(sig_results,
    #         "~/work/data/TCGA_BRCA_TumorVsNormal.csv",
    #         row.names = FALSE)
}
