# Analysis scripts

Scripts that produce the results and tables of the paper. Each script reads its input files from the folder it is run in. The names of the input and output files are listed at the top of each script (sections `INPUT`, `OUTPUT` and `PARAMETERS`). 

Python 3 packages: `pandas`, `numpy`, `scipy`, `scikit-learn`, `statsmodels`, `openpyxl`. R packages: `vegan`, `DESeq2`, `MASS`, `indicspecies`, `permute`, `readxl`, `readr`, `dplyr`, `tidyr`, `purrr`, `tibble`.

| Folder | Script | Description | Figures | Suppl. Tables |
|---|---|---|---|---|
| `chapter_1` | `extract_unique_lineages_from_the_taxonomy_file.py` | Splits the lineage of every vOTU into taxonomic ranks | – | 2a |
|  | `calculate_vOTU_richness_Shannon_diversity.py` | vOTU richness and Shannon diversity per sample | 2a, 2b | – |
|  | `temporal_turnover.py` | Longest run of consecutive months each vOTU is detected in, and number of months and samples each vOTU is detected in | 2c, 2d | 3a, 3b, 3c |
| `chapter_2` | `calculate_Bray-Curtis_distances_NMDS.py` | Bray-Curtis dissimilarity and NMDS ordination | 3a | – |
|  | `PERMANOVA_one-way_blocked_all_and_pairwise.R` | PERMANOVA for location and timepoint, each blocked by the other, all and pairwise | 3b | 5a, 5b |
|  | `calculate_centroid_dispersion.R` | Distances between location centroids and dispersion of each location in the NMDS | 3a | 4a, 4b |
| `chapter_3` | `categorize_US_EFF_vOTUs_presence_absence.py` | Finds vOTUs exclusive to upstream or to the effluent and sorts them into persisting, recurring and disappearing | 4 | 7a, 7b, 7c |
|  | `exclusive_vOTU_overlaps_for_upset_plot.py` | Number of vOTUs shared exactly between each combination of locations, per month | 4 | 6 |
|  | `calculate_abundance_change_per_month.R` | DESeq2-normalised abundance change of upstream- and effluent-derived vOTUs between the source and DS2 | 4 | 8a, 8b |
|  | `compare_disappearing_vOTUs_Wilcoxon_test.py` | Compares the share of disappearing vOTUs between effluent- and upstream-derived vOTUs (paired Wilcoxon test) | – | – |
|  | `fit_deseq2_distance_flow_model.R` | Per-vOTU negative binomial model of abundance as a function of distance, river flow and their interaction | Suppl. 1 | 9c, 9d |
|  | `summarize_and_compare_deseq2_distance_flow_models.py` | Summarises the models and compares upstream- and effluent-derived vOTUs (Mann-Whitney U test) | Suppl. 1 | 9a, 9b |
| `chapter_4` | `sum_viral_reads_and_tpm_per_sample.py` | Sums TPM per sample for DNA viral families, RNA viral families, unclassified *Caudoviricetes* and other unclassified vOTUs | 5a, 5b | 1b |
|  | `IndVal_locations.R` | Indicator species analysis: vOTUs associated with one location or a combination of locations | 5c | 11a, 11b |
|  | `Fisher_significance_test_IndVal_locations.R` | Fisher's exact test: which taxa are enriched among the indicator vOTUs of each group | 5d | 11c |
|  | `RNA_DNA_bubble_plots.py` | Sums TPM per viral family, month and location, for DNA and RNA viruses | Suppl. 2 | 10b |
| `chapter_5` | `Bray-Curtis_dissimilarity_harmonic_regression.py` | Pairwise Bray-Curtis dissimilarity against time difference; harmonic regression with a permutation test | 6a | 12a |
|  | `detect_seasonally_recurring_vOTUs.py` | Finds vOTUs detected in the same few months in both years | 6b | 12b |
|  | `Fisher_enrichment_test_seasonally_recurring_vOTUs.R` | Fisher's exact test: which taxa are enriched among the seasonally recurring vOTUs, and monthly detections of the enriched taxa | 6c, 6d, Suppl. 3 | 12c |
| `chapter_6` | `calculate_distance_to_centroids.R` | Distance of each sample to the centroid of its location (betadisper) | – | 13 |
|  | `calculate_number_and_abundance_of_unique_vs_non_unique_vOTUs.py` | Number and TPM of vOTUs detected at only one timepoint (unique) and at several timepoints (non-unique) per sample | 7b | 14a |
|  | `sum_TPM_per_RNA_viral_family.py` | Sums TPM per RNA viral family | 7c | 14b |
| `rarefaction` | `run_rarefaction.py` | Rarefaction of vOTU richness per sample and slope of the last 10 % of each curve | Suppl. 5 | – |

Figure 1, Supplementary Figure 4 and Supplementary Tables 1a, 1c, 10a, 15 and 16 were not produced by these scripts.

