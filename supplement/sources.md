# Sources of all used data


**this document presents an overview of the origins and types of datasets used**

-----------------------

There are three types of used datasets: **supplementary files from studies**, **TCGA datasets** and **ExpressionAtlas datasets**

-----------------------

### Study Supplementary Files

**study_name:** name of the study
**URL:** link to the studies publication
**origninal_name:** original name of the used file(s)
**used_name:** some files were renamed to have more descriptive names, these are the names used in the script **read_files_v2.r**
**study_id:** study_id used to identify the file from a dataset / study
**dataset_id:** dataset_id used to identify the condition in the following analyses (multiple per study_id possible)
**Description:** additional info like used sheets of an excel document

kick not used studies out of list

| study_name | URL | original_name | used_name | study_id | dataset_id | Description |
| ---- | ---- | ----- | ---- | ---- | ---- | ---- |
| RNA_sequencing_analysis_of_hepatocellular_carcinoma_identified_oxidative_phosphorylation_as_a_major_pathologic_feature | https://pmc.ncbi.nlm.nih.gov/articles/PMC9315135/#hep41945-sec-0016 | HEP4-6-2170-s005.xlsx | table1_total_DE_genes.xlsx | 1 | 1 | Table S1, sheet 1 |
| Transcriptome_analysis_of_human_heart_failure_reveals_dysregulated_cell_adhesion_in_dilated_cardiomyopathy_and_activated_immune_pathways_in_ischemic_heart_failure | https://link.springer.com/article/10.1186/s12864-018-5213-9#Sec34 | 12864_2018_5213_MOESM4_ESM.xlsx | 12864_2018_5213_MOESM4_ESM.xlsx | 2 | 2, 3 | Additional File 4 (Table S3), sheet 1 |
| Common gene expression signatures in Parkinson’s disease are driven by changes in cell composition | https://link.springer.com/article/10.1186/s40478-020-00932-7#Sec17 | 40478_2020_932_MOESM4_ESM.xlsx | complete_DE_results.xlsx | 4 | 4, 5 | Additional file 4, sheets 1 and 2 |
| Identification of epilepsy-associated neuronal subtypes and gene expression underlying epileptogenesis | https://www.nature.com/articles/s41467-020-18752-7#Sec40 | 41467_2020_18752_MOESM4_ESM.xlsx | full_data.xlsx | 5 | 6, 7 | Source Data File sheet 6 |
| RNA-seq and Network Analysis Reveal Unique Chemokine Activity Signatures in the Synovial Tissue of Patients With Rheumatoid Arthritis | https://www.frontiersin.org/journals/medicine/articles/10.3389/fmed.2022.799440/full#supplementary-material | data.xls | datafile.xlsx | 6 | 8 | full gene expression taken from https://github.com/dongyihe/rheumatoidarthritis/blob/main/extdata/data.xls xls manually converted to xlsx, sheet 1 |
| Profound gene expression changes in the epithelial monolayer of active ulcerative colitis and Crohn’s disease | https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0265189#sec021 | pone.0265189.s005.xlsx | IBDa_vs_Hc.xlsx | 7 | 9, 10, 11, 12, 13 | S1 File, sheets 1-5 |
| Identification of differentially expressed genes in non-small cell lung cancer | https://www.aging-us.com/article/102521/text | aging-v11i23-102521-supplementary-material-SD1.docx | aging-v11i23-102521-supplementary-material-SD1.docx | 9 | 17 | Supplementary Table 1 |
| RNA sequencing analyses reveal novel differentially expressed genes and pathways in pancreatic cancer | https://pmc.ncbi.nlm.nih.gov/articles/PMC5522086/#s5 | oncotarget-08-42537-s002.xlsx | oncotarget-08-42537-s002.xlsx | 10 | 18 | second table of supplementary tables |
| RNA editing regulates glutamatergic synapses in the frontal cortex of a molecular subtype of Amyotrophic Lateral Sclerosis | https://link.springer.com/article/10.1186/s10020-024-00863-2#Sec21 | 10020_2024_863_MOESM6_ESM.xlsx | 10020_2024_863_MOESM6_ESM.xlsx | 11 | 19 | sixth file of supplementary files |
| Brain macrophages acquire distinct transcriptomes in multiple sclerosis lesions and normal appearing white matter | https://link.springer.com/article/10.1186/s40478-021-01306-3#Sec29 | 40478_2021_1306_MOESM6_ESM.xlsx | 40478_2021_1306_MOESM6_ESM.xlsx | 12 | 20, 21 | sixth file of supplementary files, sheet 2 |
| A modular transcriptional signature identifies phenotypic heterogeneity of human tuberculosis infection | https://pmc.ncbi.nlm.nih.gov/articles/PMC6008327/#sec22 | 41467_2018_4579_MOESM3_ESM.xlsx | 41467_2018_4579_MOESM3_ESM.xlsx | 13 | 22 | supplementary data 1, sheet 1 |
| Unraveling transcriptomic signatures and dysregulated pathways in systemic lupus erythematosus across disease states | https://link.springer.com/article/10.1186/s13075-024-03327-4#Sec20 | 13075_2024_3327_MOESM1_ESM.xlsx | 13075_2024_3327_MOESM1_ESM.xlsx | 14 | 23, 24 | Additional File 1, sheets 1, 3 |
| Genome wide analysis of gene expression changes in skin from patients with type 2 diabetes | https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0225267#sec014 | pone.0225267.s002.xlsx | pone.0225267.s002.xlsx | 15 | 25 | File 2 supporting information, sheet 1 |
| Defining early changes in Alzheimer's disease from RNA sequencing of brain regions differentially affected by pathology | https://www.nature.com/articles/s41598-021-83872-z#Sec120 | 41598_2021_83872_MOESM3_ESM.xlsx | 41598_2021_83872_MOESM3_ESM.xlsx | 16 | 26, 27 | Supplementary tables 2, 4 sheet 3 in both |
| RNA-sequencing across three matched tissues reveals shared and tissue-specific gene expression and pathway signatures of COPD | https://link.springer.com/article/10.1186/s12931-019-1032-z#Sec14 | Table_S4.xls, Table_S5.xls, Table_S6.xls | S4_DGE_bronchial_epithelium.xlsx, S5_DGE_alveolar_macrophages.xlsx, S6_DGE_peripheral_blood.xlsx | 17 | 28, 29, 30 | Additional File 3 zip folder |
| Differentially Expressed Genes and Signature Pathways of Human Prostate Cancer | https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0145322#sec015 | pone.0145322.s004.xlsx | S4_Table.xlsx | 18 | 31 | S1 Table of Supporting Information, sheet 1 |
| Concordance between gene expression in peripheral whole blood and colonic tissue in children with inflammatory bowel disease | https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0222952#sec018 | pone.0222952.s003.xlsx, pone.0222952.s004.xlsx | colon_DEG.xlsx, peripheral_blood_DEG.xlsx | 19 | 32, 33 | S1, S2 Files of Supporting Information, sheets 1 |
| Gene expression profiling reveals potential prognostic biomarkers associated with the progression of heart failure | https://link.springer.com/article/10.1186/s13073-015-0149-z#Sec17 | 13073_2015_149_MOESM8_ESM.doc | DEGs_HF_vs_not_HF.docx | 20 | 34 | Additional File 8, converted doc -> docx |
| Celiac disease biomarkers identified by transcriptome analysis of small intestinal biopsies | https://pmc.ncbi.nlm.nih.gov/articles/PMC6208765/#Sec26 | 18_2018_2898_MOESM4_ESM.xlsx | 18_2018_2898_MOESM4_ESM.xlsx | 21 | 35 | supplementary material, sheet 1 |
| Transcriptional landscape of psoriasis identifies the involvement of IL36 and IL36RN | https://bmcgenomics.biomedcentral.com/articles/10.1186/s12864-015-1508-2#Sec16 | 12864_2015_1508_MOESM1_ESM.xlsx, 12864_2015_1508_MOESM3_ESM.xlsx | 12864_2015_1508_MOESM1_ESM.xlsx, 12864_2015_1508_MOESM3_ESM.xlsx | 22 | 36, 37 | Additional Files 1,2 , sheet 1 |
| Non-parametric combination analysis of multiple data types enables detection of novel regulatory mechanisms in T cells of multiple sclerosis patients | https://www.nature.com/articles/s41598-019-48493-7#Sec26 | 41598_2019_48493_MOESM4_ESM.xlsx | 41598_2019_48493_MOESM4_ESM.xlsx | 23 | 38, 39, 40, 41 | Supplementary Dataset 3, sheet 1 |
| Identification of key pathways and genes in carotid atherosclerosis through bioinformatics analysis of RNA-seq data | https://www.aging-us.com/article/202943/text | aging-v13i9-202943-supplementary-material-SD1.doc | aging-v13i9-202943-supplementary-material-SD1.docx | 24 | 42 | Supplementary Table 1 |
| Transcriptional landscape of myasthenia gravis revealed by weighted gene coexpression network analysis | https://www.aging-us.com/article/202943/text | Table1.xlsx | Table1.xlsx | 25 | 43 | supplementary material |


### TCGA datasets

All of the following datasets have been taken from the [xenabrowser](https://xenabrowser.net/datapages/) and were produced by the [GDC Pipeline](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/Expression_mRNA_Pipeline/).
The STAR counts were downloaded, (g)unzipped and used as inputs for the file **dge_analysis_automatic.r**,
which runs limma-voom to produce logFCs (and pvalues) for further analysis.

**datset_name:** name if the dataset
**URL:** link to the dataset
**original_name:** name of the used file (must be (g)unzipped after downloading)
**used_name:** name of the file produced by *dge_analysis_automatic.r* --> input for *read_files_v2.r*
**study_id:** study_id used to identify the file from a dataset / study
**dataset_id:** dataset_id used to identify the condition in the following analyses

| dataset_name | URL | original_name | used_name | study_id | dataset_id |
| ---- | ---- | ---- | ---- | ---- | ---- |
| BLCA | https://xenabrowser.net/datapages/?dataset=TCGA-BLCA.star_counts.tsv&host=https%3A%2F%2Fgdc.xenahubs.net&removeHub=https%3A%2F%2Fxena.treehouse.gi.ucsc.edu%3A443 | TCGA-BLCA.star_counts.tsv | BLCA_TumorVsNormal_AllGenes.csv | 26 | 44 |
| BRCA | https://xenabrowser.net/datapages/?host=https%3A%2F%2Fgdc.xenahubs.net&dataset=TCGA-BRCA.star_counts.tsv&allSamples=true&removeHub=https%3A%2F%2Fxena.treehouse.gi.ucsc.edu%3A443 | TCGA-BRCA.star_counts.tsv | BRCA_TumorVsNormal_AllGenes.csv | 27 | 45 |
| CHOL | https://xenabrowser.net/datapages/?dataset=TCGA-CHOL.star_counts.tsv&host=https%3A%2F%2Fgdc.xenahubs.net&removeHub=https%3A%2F%2Fxena.treehouse.gi.ucsc.edu%3A443 | TCGA-CHOL.star_counts.tsv | CHOL_TumorVsNormal_AllGenes.csv | 28 | 46 |
| COAD | https://xenabrowser.net/datapages/?dataset=TCGA-COAD.star_counts.tsv&host=https%3A%2F%2Fgdc.xenahubs.net&removeHub=https%3A%2F%2Fxena.treehouse.gi.ucsc.edu%3A443 | TCGA-COAD.star_counts.tsv | COAD_TumorVsNormal_AllGenes.csv | 29 | 47 |
| ESCA | https://xenabrowser.net/datapages/?dataset=TCGA-ESCA.star_counts.tsv&host=https%3A%2F%2Fgdc.xenahubs.net&removeHub=https%3A%2F%2Fxena.treehouse.gi.ucsc.edu%3A443 | TCGA-ESCA.star_counts.tsv | ESCA_TumorVsNormal_AllGenes.csv | 30 | 48 |
| GBM | https://xenabrowser.net/datapages/?dataset=TCGA-GBM.star_counts.tsv&host=https%3A%2F%2Fgdc.xenahubs.net&removeHub=https%3A%2F%2Fxena.treehouse.gi.ucsc.edu%3A443 | TCGA-GBM.star_counts.tsv | GBM_TumorVsNormal_AllGenes.csv | 31 | 49 |
| KIRP | https://xenabrowser.net/datapages/?dataset=TCGA-KIRP.star_counts.tsv&host=https%3A%2F%2Fgdc.xenahubs.net&removeHub=https%3A%2F%2Fxena.treehouse.gi.ucsc.edu%3A443 | TCGA-KIRP.star_counts.tsv | KIRP_TumorVsNormal_AllGenes.csv | 32 | 50 |
| LIHC | https://xenabrowser.net/datapages/?dataset=TCGA-LIHC.star_counts.tsv&host=https%3A%2F%2Fgdc.xenahubs.net&removeHub=https%3A%2F%2Fxena.treehouse.gi.ucsc.edu%3A443 | TCGA-LIHC.star_counts.tsv | LIHC_TumorVsNormal_AllGenes.csv | 33 | 51 |
| LUAD | https://xenabrowser.net/datapages/?dataset=TCGA-LUAD.star_counts.tsv&host=https%3A%2F%2Fgdc.xenahubs.net&removeHub=https%3A%2F%2Fxena.treehouse.gi.ucsc.edu%3A443 | TCGA-LUAD.star_counts.tsv | LUAD_TumorVsNormal_AllGenes.csv | 34 | 52 |
| PRAD | https://xenabrowser.net/datapages/?dataset=TCGA-PRAD.star_counts.tsv&host=https%3A%2F%2Fgdc.xenahubs.net&removeHub=https%3A%2F%2Fxena.treehouse.gi.ucsc.edu%3A443 | TCGA-PRAD.star_counts.tsv | PRAD_TumorVsNormal_AllGenes.csv | 35 | 53 |
| READ | https://xenabrowser.net/datapages/?host=https%3A%2F%2Fgdc.xenahubs.net&dataset=TCGA-READ.star_counts.tsv&allSamples=true&removeHub=https%3A%2F%2Fxena.treehouse.gi.ucsc.edu%3A443 | TCGA-READ.star_counts.tsv | READ_TumorVsNormal_AllGenes.csv | 36 | 54 |
| SARC | https://xenabrowser.net/datapages/?dataset=TCGA-SARC.star_counts.tsv&host=https%3A%2F%2Fgdc.xenahubs.net&removeHub=https%3A%2F%2Fxena.treehouse.gi.ucsc.edu%3A443 | TCGA-SARC.star_counts.tsv | SARC_TumorVsNormal_AllGenes.csv | 37 | 55 |
| STAD | https://xenabrowser.net/datapages/?dataset=TCGA-STAD.star_counts.tsv&host=https%3A%2F%2Fgdc.xenahubs.net&removeHub=https%3A%2F%2Fxena.treehouse.gi.ucsc.edu%3A443 | TCGA-STAD.star_counts.tsv | STAD_TumorVsNormal_AllGenes.csv | 38 | 56 |
| THCA | https://xenabrowser.net/datapages/?dataset=TCGA-THCA.star_counts.tsv&host=https%3A%2F%2Fgdc.xenahubs.net&removeHub=https%3A%2F%2Fxena.treehouse.gi.ucsc.edu%3A443 | TCGA-THCA.star_counts.tsv | THCA_TumorVsNormal_AllGenes.csv | 39 | 57 |
| UCEC | https://xenabrowser.net/datapages/?dataset=TCGA-UCEC.star_counts.tsv&host=https%3A%2F%2Fgdc.xenahubs.net&removeHub=https%3A%2F%2Fxena.treehouse.gi.ucsc.edu%3A443 | TCGA-UCEC.star_counts.tsv | UCEC_TumorVsNormal_AllGenes.csv | 40 | 58 |

### ExpressionAtlas datasets

All datasets here take gene symbols, logFC and pvalues from the tsv files, tissue and perturbation are taken from ExpressionAtlas experiment description.
study_id and dataset_id were assigned by me: study id means the study/dataset and dataset_id means the specific table as many studies have multiple tables or conditions.

**file structure ExpressionAtlas tsv files**

```tsv
# Expression Atlas
# Query: Genes matching: 'default query', specifically up/down differentially expressed in 2 comparisons  given the adjusted p-value cutoff 1 and log2-fold change cutoff 0 in experiment E-GEOD-75011
# Timestamp: Wed, 26-Nov-2025 00:12:30
Gene ID Gene Name       'allergic rhinitis' vs 'normal' .foldChange     'allergic rhinitis' vs 'normal'.pValue  'asthma' vs 'normal' .foldChange        'asthma' vs 'normal'.pValue
ENSG00000000003 TSPAN6  0.2     0.651374431722803       -0.1    0.790825089991803
ENSG00000000419 DPM1    0.1     0.940325796860601       -0.1    0.640494815196084
```

The example above shows how the input files look like. Here there are 2 conditions: allergic rhinitis and asthma, so two datasets are made from these.
This results in the file having one study_id and two dataset_ids (see the first entry of the table below)

**datset_name:** name if the dataset
**URL:** link to the dataset
**filename:** name of the used file (must be (g)unzipped after downloading download)
**study_id:** study_id used to identify the file from a dataset / study
**dataset_id:** dataset_id used to identify the condition in the following analyses (multiple per study_id possible)

| dataset_name | URL | filename | study_id | dataset_id |
| ---- | ----- | ----- | ---- | ---- |
| RNA-seq of Th2 cells from subjects with allergic asthma allergic rhinitis or healthy non-atopic subjects | https://www.ebi.ac.uk/gxa/experiments/E-GEOD-75011/Results | E-GEOD-75011-query-results.tsv | 41 | 59, 60 |
| Lung and colon transcriptome profiling of fatal COVID-19 cases,covid19 and 2 tissues vs controls | https://www.ebi.ac.uk/gxa/experiments/E-ENAD-46/Experiment%20Design | E-ENAD-46-query-results.tsv | 42 | 61, 62 |
| Dynamics of the human skeletal muscle transcriptome in response to exercise training - part 1 | https://www.ebi.ac.uk/gxa/experiments/E-GEOD-60590/Experiment%20Design | E-GEOD-60590-query-results.tsv | 43 | 63 |
| RNA-seq of peripheral blood monocytes in 5 non-smoking moderate to severe chronic periodontitis individuals | https://www.ebi.ac.uk/gxa/experiments/E-GEOD-61490/Experiment%20Design | E-GEOD-61490-query-results.tsv | 44 | 64 |
| RNA-seq of peripheral blood from healthy controls and established relapsing-remitting multiple sclerosis patients | https://www.ebi.ac.uk/gxa/experiments/E-GEOD-66573/Experiment%20Design | E-GEOD-66573-query-results.tsv | 45 | 65 |
| RNA-seq of blood cells from 99 systemic lupus erythematosus patients and 18 healthy controls | https://www.ebi.ac.uk/gxa/experiments/E-GEOD-72509/Experiment%20Design | E-GEOD-72509-query-results.tsv | 46 | 66 |
| RNA-seq of 21 sessile serrated colon adenoma/polyps 10 hyperplastic polyps 10 adenomas 21 uninvolved colon and 20 control colon specimens | https://www.ebi.ac.uk/gxa/experiments/E-GEOD-76987/Experiment%20Design | E-GEOD-76987-query-results.tsv | 47 | 67, 68, 69 |
| RNA-seq of human monocytes from subjects affected with multiple sclerosis | https://www.ebi.ac.uk/gxa/experiments/E-GEOD-77598/Experiment%20Design | E-GEOD-77598-query-results.tsv | 48 | 70 |
| RNA-seq of three brain regions from schizophrenia and bipolar disorder patients and psychiatrically normal individuals | https://www.ebi.ac.uk/gxa/experiments/E-GEOD-78936/Experiment%20Design | E-GEOD-78936-query-results.tsv | 49 | 71, 72, 73, 74, 75, 76 |
| RNA-seq of 134 patients undergoing bowel resection for inflammatory bowel disease and controls | https://www.ebi.ac.uk/gxa/experiments/E-GEOD-83687/Experiment%20Design | E-GEOD-83687-query-results.tsv | 50 | 77, 78 |
| RNA-seq of colorectal cancer primary tumor and adjacent colon tissue | https://www.ebi.ac.uk/gxa/experiments/E-GEOD-95132/Experiment%20Design | E-GEOD-95132-query-results.tsv | 51 | 79 |
| Identification of A Blood-based 9-hub-gene Signature for Metabolic Syndrome by Machine Learning Algorithms and Integrated Bioinformatics Analysis | https://www.ebi.ac.uk/gxa/experiments/E-MTAB-10494/Experiment%20Design | E-MTAB-10494-query-results.tsv | 52 | 80 |
| A transcriptome analysis study with the focus on the role of long non-coding RNAs in Down syndrome subjects | https://www.ebi.ac.uk/gxa/experiments/E-MTAB-10604/Experiment%20Design | E-MTAB-10604-query-results.tsv | 53 | 81 |
| Systems biology approaches reveal low-dose effects of nanoparticles | https://www.ebi.ac.uk/gxa/experiments/E-MTAB-2397/Experiment%20Design | E-MTAB-2397-query-results.tsv | 54 | 82, 83 |
| Transcription profiling by 3'-end sequencing of whole blood from pancreatic ductal adenocarcinoma (PDAC) patients and healthy controls for PDAC diagnosis | https://www.ebi.ac.uk/gxa/experiments/E-MTAB-3823/Experiment%20Design | E-MTAB-3823-query-results.tsv | 55 | 84 |
| Transcription profiling by high throughput sequencing of Zika virus-infected human brain organoids | https://www.ebi.ac.uk/gxa/experiments/E-MTAB-4811/Experiment%20Design | E-MTAB-4811-query-results.tsv | 56 | 85 |
| RNA-seq of whole blood samples from human visceral leishmaniasis compared to samples from healthy uninfected controls | https://www.ebi.ac.uk/gxa/experiments/E-MTAB-4902/Experiment%20Design | E-MTAB-4902-query-results.tsv | 57 | 86 |
| Whole-islet RNA-sequencing analysis of human pancreas from healthy individuals and type 2 diabetes patients | https://www.ebi.ac.uk/gxa/experiments/E-MTAB-5060/Experiment%20Design | E-MTAB-5060-query-results.tsv | 58 | 87 |
| Novel kinase fusion oncogenes in post-Chernobyl radiation-induced pediatric thyroid cancers | https://www.ebi.ac.uk/gxa/experiments/E-GEOD-48850/Experiment%20Design | E-GEOD-48850-query-results.tsv | 59 | 88 |
| Transcriptome analysis reveals differential splicing events in IPF lung tissue | https://www.ebi.ac.uk/gxa/experiments/E-GEOD-52463/Experiment%20Design | E-GEOD-52463-query-results.tsv | 60 | 89 |
| Neutrophils in systemic onset Juvenile Idiopathic Arthritis display sepsis-like features which can be reverted by IL-1 blockade | https://www.ebi.ac.uk/gxa/experiments/E-GEOD-103170/Experiment%20Design | E-GEOD-103170-query-results.tsv | 61 | 90 |
| Comprehensive Analysis of Gene Expression Patterns in Friedreich’s Ataxia Fibroblasts by RNA Sequencing Reveals Altered Levels of Protein Synthesis Factors and Solute Carriers | https://www.ebi.ac.uk/gxa/experiments/E-GEOD-104288/Experiment%20Design | E-GEOD-104288-query-results.tsv | 62 | 91 |
| Whole Blood Transcriptome Profiling in Juvenile Idiopathic Arthritis and Inflammatory Bowel Disease | https://www.ebi.ac.uk/gxa/experiments/E-GEOD-112057/Experiment%20Design | E-GEOD-112057-query-results.tsv | 63 | 92, 93, 94, 95, 96 |
| Diagnosis of multisystem inflammatory syndrome in children (MIS-C) by a whole-blood transcriptional signature - differential analysis | https://www.ebi.ac.uk/gxa/experiments/E-CURD-149/Experiment%20Design | E-CURD-149-query-results.tsv | 64 | 97 |
| Transcriptomic analysis of autistic brain reveals convergent molecular pathology [high-throughput sequence data] | https://www.ebi.ac.uk/gxa/experiments/E-GEOD-30573/Experiment%20Design | E-GEOD-30573-query-results.tsv | 65 | 98 |
| RNA-seq of heart right ventricle from 22 patients with Tetralogy of Fallot and healthy individuals | https://www.ebi.ac.uk/gxa/experiments/E-GEOD-36761/Experiment%20Design | E-GEOD-36761-query-results.tsv | 66 | 99 |
| Transcription profiling by high throughput sequencing of human monocytes treated with synthetic cationic peptide IDR-1018 | https://www.ebi.ac.uk/gxa/experiments/E-GEOD-40131/Experiment%20Design | E-GEOD-40131-query-results.tsv | 67 | 100 |
| miR-155 plays a crucial role in ALS and is an immune therapeutic target [RNA-Seq] | https://www.ebi.ac.uk/gxa/experiments/E-GEOD-52946/Experiment%20Design | E-GEOD-52946-query-results.tsv | 68 | 101 |
| RNA-sequencing of the brain transcriptome implicates dysregulation of neuroplasticity, circadian rhythms, and GTPase binding in bipolar disorder | https://www.ebi.ac.uk/gxa/experiments/E-GEOD-53239/Experiment%20Design | E-GEOD-53239-query-results.tsv | 69 | 102 |
| Transcription profiling by high throughput sequencing in osteoblast cultures from non-syndromic craniosynostosis bone | https://www.ebi.ac.uk/gxa/experiments/E-GEOD-55282/Experiment%20Design | E-GEOD-55282-query-results.tsv | 70 | 103, 104, 105, 106 |
| Transcription profiling by high throughput sequencing of cerebral cortex after cortical stroke in humans | https://www.ebi.ac.uk/gxa/experiments/E-GEOD-56267/Experiment%20Design | E-GEOD-56267-query-results.tsv | 71 | 107 |
| Transcriptomics profiling of Alzheimer's disease reveal novel molecular targets | https://www.ebi.ac.uk/gxa/experiments/E-GEOD-67333/Experiment%20Design | E-GEOD-67333-query-results.tsv | 72 | 108 |
| RNA-seq of myotonic dystrophic and control heart samples | https://www.ebi.ac.uk/gxa/experiments/E-GEOD-67812/Experiment%20Design | E-GEOD-67812-query-results.tsv | 73 | 109 |
| RNA sequencing of purified intestinal epithelial cells from paediatric biopsies including Inflammatory Bowel Disease and healthy controls | https://www.ebi.ac.uk/gxa/experiments/E-MTAB-5464/Experiment%20Design | E-MTAB-5464-query-results.tsv | 74 | 110, 111, 112, 113, 114, 115 |
| RNA seq experiment of Treg cells isolated from peripheral blood of patients with pulmonary sarcoidosis compared to Treg cells from peripheral blood of healthy individuals | https://www.ebi.ac.uk/gxa/experiments/E-MTAB-6158/Experiment%20Design | E-MTAB-6158-query-results.tsv | 75 | 116 |
| PSC-IBD mucosal biology | https://www.ebi.ac.uk/gxa/experiments/E-MTAB-7915/Experiment%20Design | E-MTAB-7915-query-results.tsv | 76 | 117, 118 |
| High throughput sequencing of polyA-RNAs in HIV treated patients and healthy controls | https://www.ebi.ac.uk/gxa/experiments/E-MTAB-8249/Experiment%20Design | E-MTAB-8249-query-results.tsv | 77 | 119 |
| RNA-seq comparing transcriptome of lymphoblastic cells from FAME patients and control individuals | https://www.ebi.ac.uk/gxa/experiments/E-MTAB-8301/Experiment%20Design | E-MTAB-8301-query-results.tsv | 78 | 120 |
| Transcriptomics analysis of skeletal muscle in humans with heart failure | https://www.ebi.ac.uk/gxa/experiments/E-MTAB-8531/Experiment%20Design | E-MTAB-8531-query-results.tsv | 79 | 121 |
| RNAseq on PBMC of three patients with Familial Hemophagocytic Lymphohistiocytosis Type 5 (FHL5) and three age and sex-matched controls | https://www.ebi.ac.uk/gxa/experiments/E-MTAB-8875/Experiment%20Design | E-MTAB-8875-query-results.tsv | 80 | 122 |
| Transcriptomics analysis of skeletal muscle in type 2 diabetes patients | https://www.ebi.ac.uk/gxa/experiments/E-MTAB-8917/Experiment%20Design | E-MTAB-8917-query-results.tsv | 81 | 123 |
| Nuclear SLIC-CAGE of human cortical neurons from Cornelia de Lange Syndrome patients and control individuals | https://www.ebi.ac.uk/gxa/experiments/E-MTAB-9045/Experiment%20Design | E-MTAB-9045-query-results.tsv | 82 | 124 |

