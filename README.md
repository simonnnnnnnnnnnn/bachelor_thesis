# README Bachelors Thesis

**Title:** Identification of underlying genes and biological processes in cellular responses across multiple diseases in _Homo sapiens_
**Author:** Simon Reuter
**Date:** 24.01.2026

---------------------------


### Introduction

In this thesis the goal was to find genes and biological processes that are key elements in cellular responses across perturbations,
so genes and processes that are not specific to a singular perturbation, category of perturbations (like cancers) or a type of tissue.
Instead genes and processes that are involved in responses regardless of the specific perturbation and tissue were to be discovered
in this thesis.
For this a large and diverse dataset of binary gene expression experiments was assembled from three main sources:
supplementary files of publications, TCGA datasets and ExpressionAtlas datasets.
These were then analyzed for core genes and processes.


### Usage of AI

Some scripts were produced with the aid of AI, especially for debugging and plotting.


### project structure

```bash
| work
  ---| data
  ---| material
  ---| studies
  ---| paper
       ---| chapters
       ---| figures
  ---| supplement
  ---| descriptive_statistics
  ---| ExpressionAtlasFiles
  ---| kegg
       ---| visualizations
  ---| go
       ---| visualizations
  ---| pfam
       ---| figures
  ---| gene_level
       ---| kegg
       ---| go
       ---| pfam
```

### Environment

All scripts were run on a virtual machine provided by the [German Network for Bioinformatics Infrastructure](denbi.de).
The used VM itself was hosted by SimpleVM and had the following characteristics:

**Flavor:** de.NBI medium (14VCPUs, 32 GB RAM, 50 GB root disk)
**Image:** ubuntu24.04 de.NBI (2025-10-29)

No external volumes were mounted to this VM.


### Setup VM

**access / data transfer**

The VM was accessed with the following command (provided by SimpleVM, private key must be created beforehand)

```bash
ssh -i /path/to/your/ssh/private/key ubuntu@129.70.51.6 -p 32037
```

Locally created scripts were- and can be transferred to the VM using rsync:

```bash
rsync -avu --progress -e "ssh -i ~/path/to/private/key -p 32037" ~/directory/you/want/to/synchronize/ ubuntu@129.70.51.6:directory/where/stuff/should/go/
```

Data may be retrieved with scp:

```bash
scp -i ~/path/to/private/key -P 32037 ubuntu@129.70.51.6:file/you/want.png ~/directory/where/file/should/go/
```

A complete list of all installed packages and their versions can be found in the installed_R_packages.csv in the supplement folder,
the file sessionInfo.txt in the same supplement folder has information about the R session used.
Further a renv lockfile (renv.lock) was created so that the exact environment can be reconstructed so that reproducibility is ensured
(also located in the supplement folder).

### Scripts

All scripts were run in the directory "work", consequently all paths match that. When using the renv.lock file to recreate the environment the scripts must be run there, otherwise there will be errors.



### Data

Data was taken from a variety of sources as I did not find a single database with the needed amount of data.
As only gene expression data stemming from an experiment with a clear binary design was used no single source had enough of this
specific kind of data.

A full list of all sources with precise details like URLs, infos about which of the supplementary files and sheets in xlsx files are used
is provided in the sources.md file in the supplement folder.

The dataset which all following analyses rely upon was created with the script **read_files_v2.r**.
This file reads all the individual datasets and concatenates them to produce the file **final_dataset.csv**.
The individual datasets are located in their folders as outlined in the project structure.

**Input:** data files from 82 studies and datasets
**Output:** final_dataset.csv, in the data/ directory
**Output directory:** ~/work/data
**used script:** read_files_v2.r


#### Download guide

As I am not the owner of the used data the source data will not be uploaded to GitLab, consequently some directories remain empty or have very few files inside them. They are included, so that the necessary directory structure to reproduce the results is already there, reducing the sources of errors.
Instead the data can be taken from their original sources (as long as the owners of it keep it publicly available).
This section describes where each downloaded dataset (sources may be taken from the file **sources.md** in the supplement folder) must be placed so that the scripts run without issue.
The script read_files_v2.r should only be run when all steps outlined here have been completed.

**study supplementary**
For the study supplementary files, some downloaded files were renamed to be more descriptive. All files must be named according to their **used_name** as displayed in sources.md
Further all study supplementary files must be saved in their own directory which must be named (**study_name**) as displayed in sources.md
All these directories must be subdirectories of the directory **studies** (shown above)

**TCGA datasets**

All TCGA datasets are downloaded as gzipped files, they must be gunzipped and saved in the **material** directory so that they match the **used_name** entries in sources.md, then the script dge_analysis_automatic.r must be run (in the work directory) which produces the gene expression files used in the following analyses.

**ExpressionAtlas datasets**
All Datasets downladed from the ExpressionAtlas must be placed in the directory **ExpressionAtlasFiles** and be gunzipped as they are downloaded with the .gz extension, so that the file then matches the name found in the column **filename** in sources.md


### descriptive statistics

The script descriptive_statistics.r was used to get some initial, descriptive statistics. The ECDF plots found in the appendix of the thesis (final_thesis.pdf) and the Figures 1 - 3 in the thesis were all created using this script.

**Input:** final_dataset.csv
**Output:** descriptive plots in the descriptive_statistics/ directory
**Output directory:** ~/work/descriptive_statistics
**used script:** descriptive_statistics.r

### core genes

The core genes were determined using two different scoring functions in two scripts.
These scripts take the created datasets as an input and produce csv files with scores assigned by the scoring functions.
These scores represent the "core-ness" of a gene, in following analyses the top entries of the resulting files are used.

#### metric-based scoring

This scoring method uses a scoring function utilizing conventional metrics, hence the name.
The created dataset final_dataset.csv is used as the input, the main result is the file bootstrap_gene_stability.csv, which holds the aggregated results after all iterations are complete
Additionally the file bootstrap_all_iterations.csv is created which holds the results of all individual iterations.
Additionally some plots are created to visualize the findings:

1) rank stability for top genes across iterations: bootstrap_rank_stability.png
2) Distribution of mean ranks vs standard deviation: bootstrap_stability_scatter.png
3) Presence frequency histogram: bootstrap_presence_histogram.png
4) presence and effect across tissue perturbation combinations: bootstrap_top10_tissue_perturbation_stability.png
5) effect size across tissue perturbation combinations: bootstrap_top10_tissue_perturbation_heatmap.png

**Input:** final_dataset.csv
**Output:** bootstrap_gene_stability.csv, bootstrap_all_iterations.csv, plots
**Output directory:** ~/work/gene_level
**used script:** bootstrap_gene_analysis.r


#### geometric scoring

This scoring method uses a geometric approach and was therefore named "geometric".
The created dataset final_dataset.csv is used as the input, the main result is the file bootstrap_geometric_gene_stability.csv, which holds the aggregated results after all iterations are complete
Additionally the file bootstrap_all_iterations.csv is created which holds the results of all individual iterations.
Additionally some plots are created to visualize the findings:

1) rank stability for top genes across iterations: bootstrap_rank_stability.png
2) Distribution of mean ranks vs standard deviation: bootstrap_stability_scatter.png
3) Presence frequency histogram: bootstrap_presence_histogram.png
4) presence and effect across tissue perturbation combinations: bootstrap_top10_tissue_perturbation_stability.png
5) effect size across tissue perturbation combinations: bootstrap_top10_tissue_perturbation_heatmap.png

**Input:** final_dataset.csv
**Output:** bootstrap_geometric_gene_stability.csv, bootstrap_all_iterations.csv, plots
**Output directory:** ~/work/gene_level
**used script:** bgootstrap_geometric_gene_analysis.r


#### KEGG enrichment

This script produces kegg enrichments for a set of core genes (paths must be changed to switch between analiyzed gene sets).
It takes either the file bootstrap_gene_stability.csv or bootstrap_geometric_gene_stability.csv as an input.
Additionally it takes the whole dataset as an input to use as the universe (final_dataset.csv).

Consequently the resulting files were renamed according to the used scoring method:
metric based uses the base name while for the geometric scoring method "geometric" is inserted into the name.

The output are three files: first the full results found by this analysis: core_genes_ora_bootstrap_aggregated.csv,
the high confidence results: geometric_core_genes_ora_bootstrap_high_confidence_lowered.csv (here with a lowered threshold),
and a plot if results are found, that shows the pathways by their stability (presence across folds)

**Input:** final_dataset.csv, bootstrap_gene_stability.csv (or bootstrap_geometric_gene_stability.csv)
**Output:** core_genes_ora_bootstrap_aggregated.csv (metric-based version), geometric_core_genes_ora_bootstrap_high_confidence_lowered.csv (geometric version), core_genes_bootstrap_stability.png
**Output directory:** ~/work/gene_level/kegg
**used script:** core_kegg_enrichments.r


#### GO enrichment

This script produces GO enrichments for a set of core genes (paths must be changed to switch between analiyzed gene sets).
It takes either the file bootstrap_gene_stability.csv or bootstrap_geometric_gene_stability.csv as an input.
Additionally it takes the whole dataset as an input to use as the universe (final_dataset.csv).

As the used file does exactly the same as the script core_kegg_enrichments, the naming patters are the same.

The output are three files: first the full results found by this analysis: core_genes_go_bp_level3_bootstrap_aggregated.csv,
the high confidence results: geometric_core_genes_go_bb_level3_bootstrap_high_confidence.csv,
and a plot if results are found, that shows the pathways by their stability (presence across folds)

**Input:** final_dataset.csv, bootstrap_gene_stability.csv (or bootstrap_geometric_gene_stability.csv)
**Output:** core_genes_go_bp_level3_bootstrap_aggregated.csv (metric-based version), geometric_core_genes_go_bp_level3_bootstrap_high_confidence.csv (geometric version), core_genes_bootstrap_stability.png
**Output directory:** ~/work/gene_level/go
**used script:** core_go_enrichments.r


#### PFAM enrichment

This script produces PFAM enrichments for a set of core genes (paths must be changed to switch between analiyzed gene sets).
It takes either the file bootstrap_gene_stability.csv or bootstrap_geometric_gene_stability.csv as an input.
Additionally it takes the whole dataset as an input to use as the universe (final_dataset.csv).

As the other two enrichments the naming pattern is the same.

The output are three files: first the full results found by this analysis: core_genes_pfam_bootstrap_aggregated.csv,
the high confidence results: geometric_core_genes_pfam_bootstrap_high_confidence.csv,
and a plot if results are found, that shows the pathways by their stability (presence across folds)

**Input:** final_dataset.csv, bootstrap_gene_stability.csv (or bootstrap_geometric_gene_stability.csv)
**Output:** core_genes_pfam_bootstrap_aggregated.csv (metric-based version), geometric_core_genes_pfam_bootstrap_high_confidence.csv (geometric version), core_genes_bootstrap_stability.png
**Output directory:** ~/work/gene_level/pfam
**used script:** core_pfam_enrichments.r


#### comparison of both scoring functions

The scoring functions are compared using the ranks they assigned to each gene. The Spearman correlation coefficient was calculated between these ranks.
Additionally plots were generated to visualize the results.

The resulting plots are:

1) Hexbin plot: shows the density of the rank overlaps
2) density plot: 2D density plot of the spearman correlation

**Input:** bootstrap_gene_stability.csv, bootstrap_geometric_gene_stability.csv
**Output:** spearman_correlation_hexbin.png, spearman_correlation_density.png
**Output directory:** ~/work/gene_level/
**used script:** compare_gene_methods.r


**Enrichment comparison**

No script was needed to compare the enrichments as there were so few, they were just manually looked up in [AmiGO 2](https://amigo.geneontology.org/amigo/) and [InterPro](https://www.ebi.ac.uk/interpro/entry/InterPro/#table).


### Hub genes

The hub gene analysis was done for the results of the metric-based core gene analysis and the geometric core gene analysis, consequently for each run a different set of core genes were used.
Further the whole dataset was used as a secondary input to get access to the logFCs for the core genes.
The hub gene analysis makes use of the [ARACNE](https://link.springer.com/article/10.1186/1471-2105-7-S1-S7) algorithm.

As this analysis can be run for the results of the metric-based core gene analysis as well as the geometric core gene analysis, input and output paths must be adjusted accordingly as the script itself does not handle that, there is no recognition of a nameing pattern.
The outputs are named accordingly: the results generated from the metric-based input use the base name while the results generated from geometric core genes use the word "geometric" as an addition to the filename.

Outputs:
1) list of edges resulting from ARACNE
2) hub genes determined by ARACNE: aracne_hub_genes_1000_improved.csv, this file contains the top 1000 hub genes found (the 1000 input core genes ordered degree)
3) full aracne network: aracne_network_improved.png
4) filtered aracne network (keeping only the top 10% of edges): aracne_network_filtered_improved.png
5) network with hubs highlighted: aracne_hubs_improved.png

**Input:** final_dataset.csv, bootstrap_gene_stability.csv (or bootstrap_geometric_gene_stability.csv)
**Output:** aracne_edge_list_1000_improved.csv, aracne_hub_genes_1000_improved.csv, aracne_network_improved.png, aracne_network_filtered_improved.png, aracne_hubs_improved.png
**Output directory:** ~/work/gene_level/
**used script:** aracne_v2.r


### Full Dataset Enrichment

The full dataset enrichment is an enrichment of all individual datasets and progressive aggregation using three consensi.
First $N$ 80% subsets are created (at the dataset level), so that each subset has 80% of the total datasets making up the created dataset in final_dataset.csv,
these subsets are then broken down into their individual subsets which are enriched using clusterProfiler::GSEA, fgsea::fgseaMultilevel, limma::cameraPR and clusterProfiler::enricher.
The enrichments of the individual subsets are aggregated between the 4 methods with the **first consensus**, this first consensus has 3 options to accept a pathway, term or family:

1) optimistic: the minimum of the 4 p-values (produced by the 4 enrichment methods) found must be lower then 0.05
2) conservative: the highest of the 4 p-values must be lower than 0.05
3) ensemble: 3 out of the 4 p-values must be lower than 0.05


Following this, the **second consensus** uses Fishers combined probability to sythesize all the p-values produced for each enrichment for each pathway.
Then the results of all the $N$ folds are aggregated and pathways with an adjusted p-value lower than 0.05 from fishers combined probability test are accepted as high confidence results (which are the only results that are used).

Finally a **third consensus** is done because for each of the analyses described above, only one first consensus option can be used at a time, therefore there are three files with high confidence results for KEGG, GO and PFAM, each using a different first consensus option.
These three files are then aggregated using the third consensus to get the final list of the most consistenly enriched pathways across the entire assembled dataset.


#### KEGG

The analysis is split into two parts:

1) The stability analysis using $N$ 80% subsets and aggregating all of their results, creating one resulting file with high confidence enrichments (using one first consensus option)
2) The third consensus, combining three runs (mpre precisely their results) with different first consensus options


##### first part

Since three first consensus options can be used, the naming pattern reflects that: the option "optimistic" uses just the base name, the others use "conservative" or "ensemble" in addition to the base name.
The files do not automatically change the first consensus pattern, this has to be done manually.

Three outputs are generated:
1) All results with no significance filtering: cv_combined_results.csv
2) results filtered for adjusted p-value from fishers combined probability test: cv_high_confidence_pathways.csv
3) pathway stability across folds: cv_pathway_stability.csv
4) fold assignments: cv_fold_assignments.csv


**Input:** final_dataset.csv
**Output:** cv_combined_results.csv, cv_high_confidence_pathways.csv (only this result is used in the further analysis), cv_pathway_stability.csv, cv_fold_assignments.csv
**Output directory:** ~/work/kegg/
**used scripts:** bootstrap_kegg.r, kegg_v2.r (kegg_v2.r holds all the functions, while bootstrap_kegg.r is the executed file that organized the stability analysis and splits the dataset into $N$ 80% subsets and aggregates the results)


##### second part

The second part handles the third consensus, therefore all three runs for the first part must have taken place before, the script tries to read the following files:

1) cv_high_confidence_pathways.csv
2) cv_high_confidence_pathways_conservative.csv
3) cv_high_confidence_pathways_ensemble.csv


Produced outputs:
1) all aggregated results: third_consensus_aggregated_all_pathways.csv
2) pathways found with all three first consensus options (found in all three input files): third_consensus_terms_in_all_files.csv
3) high confidence results (in this case the same as the aggregated results as both are sorted by number of files a pathway appears in and mean combined rank, so the best results are simply at the top of the list): third_consensus_high_confidence_pathways.csv
4) individual results per file: use the name pattern "third_consensus_term_rankings.csv"
5) cross file rankings: third_consensus_all_rankings_by_file.csv


**Input:** cv_high_confidence_pathways.csv, cv_high_confidence_pathways_conservative.csv, cv_high_confidence_pathways_ensemble.csv
**Output:** third_consensus_aggregated_all_pathways.csv, third_consensus_terms_in_all_files.csv, third_consensus_high_confidence_pathways.csv (this is the only used result), third_consensus_term_rankings.csv (three versions), third_consensus_all_rankings_by_file.csv
**Output directory:** ~/work/kegg/
**used script:** kegg_third_consensus.r


##### Visualization

Finally the results of the third consensus were visualized using the script kegg_third_vis_v2.r

**Input:** third_consensus_high_confidence_pathways.csv
**Output:** top10_pathways_compared.png, dotplot_significance.png, heatmap_ranks.png, volcano_plot.png
**Output directory:** ~/work/kegg/visualizations/
**used script:** kegg_third_vis_v2.r



#### GO

The analysis is split into two parts:

1) The stability analysis using $N$ 80% subsets and aggregating all of their results, creating one resulting file with high confidence enrichments (using one first consensus option)
2) The third consensus, combining three runs (mpre precisely their results) with different first consensus options


##### first part

Since three first consensus options can be used, the naming pattern reflects that: the option "optimistic" uses just the base name, the others use "conservative" or "ensemble" in addition to the base name.
The files do not automatically change the first consensus pattern, this has to be done manually.

Three outputs are generated:
1) All results with no significance filtering: cv_combined_results.csv
2) results filtered for adjusted p-value from fishers combined probability test: cv_high_confidence_pathways.csv
3) pathway stability across folds: cv_pathway_stability.csv
4) fold assignments: cv_fold_assignments.csv


**Input:** final_dataset.csv
**Output:** cv_combined_results.csv, cv_high_confidence_pathways.csv (only this result is used in the further analysis), cv_pathway_stability.csv, cv_fold_assignments.csv
**Output directory:** ~/work/go/
**used scripts:** bootstrap_go.r, go_v2.r (go_v2.r holds all the functions, while bootstrap_go.r is the executed file that organized the stability analysis and splits the dataset into $N$ 80% subsets and aggregates the results)


##### second part

The second part handles the third consensus, therefore all three runs for the first part must have taken place before, the script tries to read the following files:

1) cv_high_confidence_pathways.csv
2) cv_high_confidence_pathways_conservative.csv
3) cv_high_confidence_pathways_ensemble.csv


Produced outputs:
1) all aggregated results: third_consensus_aggregated_all_pathways.csv
2) pathways found with all three first consensus options (found in all three input files): third_consensus_terms_in_all_files.csv
3) high confidence results (in this case the same as the aggregated results as both are sorted by number of files a pathway appears in and mean combined rank, so the best results are simply at the top of the list): third_consensus_high_confidence_terms.csv
4) individual results per file: use the name pattern "third_consensus_term_rankings.csv"
5) cross file rankings: third_consensus_all_rankings_by_file.csv


**Input:** cv_high_confidence_pathways.csv, cv_high_confidence_pathways_conservative.csv, cv_high_confidence_pathways_ensemble.csv
**Output:** third_consensus_aggregated_all_terms.csv, third_consensus_terms_in_all_files.csv, third_consensus_high_confidence_terms.csv (this is the only used result), third_consensus_term_rankings.csv (three versions), third_consensus_all_rankings_by_file.csv
**Output directory:** ~/work/go/
**used script:** go_third_consensus.r


##### Visualization

Finally the results of the third consensus were visualized using the script kegg_third_vis_v2.r

**Input:** third_consensus_high_confidence_terms.csv
**Output:** top10_pathways_compared.png, dotplot_significance.png, heatmap_ranks.png, volcano_plot.png
**Output directory:** ~/work/go/visualizations/
**used script:** go_third_vis_v2.r



#### PFAM

The analysis is split into two parts:

1) The stability analysis using $N$ 80% subsets and aggregating all of their results, creating one resulting file with high confidence enrichments (using one first consensus option)
2) The third consensus, combining three runs (mpre precisely their results) with different first consensus options


##### first part

Since three first consensus options can be used, the naming pattern reflects that: the option "optimistic" uses just the base name, the others use "conservative" or "ensemble" in addition to the base name.
The files do not automatically change the first consensus pattern, this has to be done manually.

Three outputs are generated:
1) All results with no significance filtering: cv_combined_results.csv
2) results filtered for adjusted p-value from fishers combined probability test: cv_high_confidence_pathways.csv
3) pathway stability across folds: cv_pathway_stability.csv
4) fold assignments: cv_fold_assignments.csv


**Input:** final_dataset.csv
**Output:** cv_combined_results.csv, cv_high_confidence_pathways.csv (only this result is used in the further analysis), cv_pathway_stability.csv, cv_fold_assignments.csv
**Output directory:** ~/work/pfam/
**used scripts:** bootstrap_pfam.r, pfam_v2.r (pfam_v2.r holds all the functions, while bootstrap_pfam.r is the executed file that organized the stability analysis and splits the dataset into $N$ 80% subsets and aggregates the results)


##### second part

The second part handles the third consensus, therefore all three runs for the first part must have taken place before, the script tries to read the following files:

1) cv_high_confidence_pathways.csv
2) cv_high_confidence_pathways_conservative.csv
3) cv_high_confidence_pathways_ensemble.csv


Produced outputs:
1) all aggregated results: third_consensus_aggregated_all_families.csv
2) pathways found with all three first consensus options (found in all three input files): third_consensus_families_in_all_files.csv
3) high confidence results (in this case the same as the aggregated results as both are sorted by number of files a pathway appears in and mean combined rank, so the best results are simply at the top of the list): third_consensus_high_confidence_families.csv
4) individual results per file: use the name pattern "third_consensus_family_rankings.csv"
5) cross file rankings: third_consensus_all_rankings_by_file.csv


**Input:** cv_high_confidence_pathways.csv, cv_high_confidence_pathways_conservative.csv, cv_high_confidence_pathways_ensemble.csv
**Output:** third_consensus_aggregated_all_families.csv, third_consensus_families_in_all_files.csv, third_consensus_high_confidence_families.csv (this is the only used result), third_consensus_family_rankings.csv (three versions), third_consensus_all_rankings_by_file.csv
**Output directory:** ~/work/pfam/
**used script:** pfam_third_consensus.r


##### Visualization

Finally the results of the third consensus were visualized using the script kegg_third_vis_v2.r

**Input:** third_consensus_high_confidence_terms.csv
**Output:** top10_pathways_compared.png, dotplot_significance.png, heatmap_ranks.png, volcano_plot.png
**Output directory:** ~/work/pfam/figures/
**used script:** pfam_third_vis_v2.r



### Comparison of Enrichments


#### KEGG

Here the enrichments of both core gene sets are compared to the full dataset enrichment. the presence of the pathways found in the core gene enrichments in the full dataset enrichment is evaluated, as well as the position they are found at in it.

**Input:** third_consensus_high_confidence_pathways.csv, core_genes_ora_bootstrap_high_confidence_lowered.csv, geometric_core_genes_ora_bootstrap_high_confidence_lowered.csv
**Output:** geometric_enrichment_comparison.csv, enrichment_comparison.csv
**Output directory:** ~/work/gene_level/kegg/
**used script:** compare_kegg_enrichments.r


#### GO

Here the enrichments of both core gene sets are compared to the full dataset enrichment. the presence of the pathways found in the core gene enrichments in the full dataset enrichment is evaluated, as well as the position they are found at in it.

**Input:** third_consensus_high_confidence_terms.csv, core_genes_ora_bootstrap_high_confidence_lowered.csv, geometric_core_genes_ora_bootstrap_high_confidence_lowered.csv
**Output:** geometric_enrichment_comparison.csv, custom_enrichment_comparison.csv (this is the result of the metric-based version)
**Output directory:** ~/work/gene_level/go/
**used script:** compare_go_enrichments.r


#### PFAM

Here the enrichments of both core gene sets are compared to the full dataset enrichment. the presence of the pathways found in the core gene enrichments in the full dataset enrichment is evaluated, as well as the position they are found at in it.

**Input:** third_consensus_high_confidence_families.csv, core_genes_ora_bootstrap_high_confidence_lowered.csv, geometric_core_genes_ora_bootstrap_high_confidence_lowered.csv
**Output:** geometric_enrichment_comparison.csv, custom_enrichment_comparison.csv (this is the result of the metric-based version)
**Output directory:** ~/work/gene_level/pfam/
**used script:** compare_pfam_enrichments.r



### tracing hub gene candidate

The found candidate for a hub gene was traced through the dataset with the script tracer.r
It only displays the mean absolute logFC of HMCN2 and the times it is found across the dataset.


### Results

Only the results that were actually used for the thesis are included in this repository, files that the scripts may produce but were ultimately not used will not be included here.
This includes csv files that were filtered for various characteristics I did not need in the end, the same applies to plots.




