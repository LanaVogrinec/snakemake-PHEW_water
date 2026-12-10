This directory contains the files that define which samples the workflow runs on.
The content  of the files:
- config.yaml contains path to the files in this directory and to the mmseqs2 database nr_db (must always be set to the local copy). 
- sample IDs and associated metadata are defined in the file sample_metadata.tsv. 
- samples.tsv contains a list of sample ids for river and wastewater samples. 
- nkis.tsv contains a list of negative control IDs
- carryovers.tsv contains a list of carry-over control ids.
- all_samples.tsv contains a list of all ids (samples, negative controls, carry over controls). 
- carry-over_matches.tsv contains a list of carry-overs and the samples that were processed on the same column (needed for the remove_control_reads.smk)

