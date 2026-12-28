# Snakemake pipeline for the analysis of river and wastewater viromes

Code for the analysis of river and wastewater viromes described in:

> *A seasonally dynamic river virome is continuously shaped by wastewater input.* Authors: Lana Vogrinec, Maja Ferle, Živa Lengar, Špela Erèulj, Katarina Baènik, Marjetka Levstek, Ion Gutiérrez-Aguirre, Carolyn M. Malmstrom, Denis Kutnjak

The repository contains (1) a Snakemake workflow starting from raw sequencing reads and producing a table of viral operational taxonomic units (vOTUs) and their per-sample abundances, (2) the analysis scripts that produce the results and tables of the paper, and (3) the scripts used to create the figures.

**Terminology.** A vOTU is a cluster of viral contigs that fit pre-defined identity and aligned fraction criteria. In the code and in the output tables, vOTUs are called "clusters" (column `cluster_id`). Each vOTU is represented by its longest contig (column `rep_contig`).

**Location codes.** `US` = upstream, `DS1` = downstream 1, `DS2` = downstream 2, `EFF` = effluent, `INF` = influent.

## Repository structure

```
config/              sample lists and settings of the workflow
resources/           adapter file used for trimming
workflow/            Snakefile, rules, conda environments, helper scripts
analysis_scripts/    analysis scripts, one folder per part of the paper
  chapter_1/         richness, diversity, temporal turnover
  chapter_2/         community composition (Bray-Curtis, NMDS, PERMANOVA)
  chapter_3/         fate of effluent- and upstream-derived vOTUs along the river
  chapter_4/         viral composition and indicator vOTUs
  chapter_5/         seasonal recurrence
  chapter_6/         unique vOTUs and RNA viral families
  rarefaction/       rarefaction analysis
figure_scripts/      one script per figure
supplementary_files/ Supplementary Tables 1-16 (Excel)
```

## 1. Snakemake workflow

### Requirements

- [Snakemake](https://snakemake.readthedocs.io) (tested with 9.3.0) and conda or mamba. All other tools are installed automatically by Snakemake from the environment files in `pipeline/workflow/envs/`.
- A local copy of the MMseqs2 `nr` database. Set its path in `pipeline/config/config.yaml` (`nr_db`).

Install Snakemake, for example with:

```
mamba create -c conda-forge -c bioconda --name snakemake snakemake
conda activate snakemake
```

### Input

- Paired-end Illumina reads for every sample, in `pipeline/resources/<sample_id>/<sample_id>_1.fq.gz` and `<sample_id>_2.fq.gz`. The raw reads are available at ENA (PRJEB131720).
- `pipeline/resources/TruSeq3-PE.fa`: Illumina adapter sequences.
- Sample lists in `pipeline/config/` (see [`pipeline/config/README.md`](pipeline/config/README.md)): `samples.tsv` (river and wastewater samples), `nkis.tsv` (negative controls), `carryovers.tsv` (carry-over controls), `carry-over_matches.tsv` (which carry-over controls go with which samples) and `sample_metadata.tsv` (sample metadata).

### Run

```
git clone https://github.com/LanaVogrinec/REPOSITORY_NAME
cd REPOSITORY_NAME/pipeline
snakemake -n                                  # dry run
snakemake --use-conda --cores 60 -k -p        # run
```

Results are written to `pipeline/results/`. The two final files are `results/merged/tpm_long.tsv` (TPM of every vOTU in every sample) and `results/merged/presence_absence_long.tsv`. They are the main input of the downstream analysis scripts.

### Steps

Per sample:

1. Trim Illumina adapters and low-quality bases (Trimmomatic, `trimmomatic.smk`).
2. Trim the adapters of the sequence-independent amplification primers (cutadapt, `cutadapt.smk`).
3. Assemble the reads (metaSPAdes, `spades.smk`).
4. Rename the contigs so that they start with the sample name (`rename_contigs.smk`).
5. Assign taxonomy to each contig by comparison with the `nr` database (MMseqs2 `taxonomy`, `mmseqs2.smk`) and convert the result to a table (`mmseqs2_tsv.smk`).

All samples together:

6. Merge the contigs and the taxonomy of all samples (`merge_contigs.smk`, `merge_taxonomy.smk`).
7. Keep the contigs classified as *Viruses* (`extract_viral_contigs.smk`) that are at least 500 nt long (`filter_viral_contigs_length.smk`).
8. Compare all viral contigs with each other (BLASTN all-vs-all, `blast.smk`, `sort_remove_self.smk`).
9. Keep the pairs with at least 90 % average nucleotide identity (ANI) and an aligned fraction (AF) of at least 0.85 (`filter_edges.smk`).
10. Cluster the contigs into vOTUs with the Leiden algorithm on the resulting network (`clustering.smk`) and add the taxonomy of each contig (`merge_taxonomy_clusters.smk`).
11. Split vOTUs that combine contigs of different high-level taxonomic groups (realm, kingdom, phylum, class, order), one rank at a time (`dehybridize_clusters.smk`).
12. Choose the longest contig of each vOTU as its representative (`select_reps.smk`).

Per sample:

13. Map the reads of each sample to the representative contigs (BBMap, minimum identity 90 %, `bbmap_to_reps.smk`).
14. Keep the reads that map with at least 95 % identity and 95 % aligned fraction, and count them (CoverM, `coverm.smk`).
15. Calculate the breadth of coverage of every representative contig (`calculate_breadth.smk`).

All samples together:

16. Merge the read counts of samples and controls (`merge_reads_samples.smk`, `merge_reads_controls.smk`) and merge the breadth tables (`merge_breadth.smk`).
17. Subtract the reads found in the carry-over controls from the matching samples (`remove_control_reads.smk`).
18. Keep a vOTU in a sample only if it has at least 2 reads and at least 25 % breadth of coverage (`filter_reads.smk`).
19. Calculate TPM and presence/absence for every vOTU in every sample (`calculate_tpm.smk`).

## Data availability

- Raw sequencing reads: ENA, project accession PRJEB131720.
- Supplementary Tables 1-16: `supplementary_files/`.

## Citation

If you use this code, please cite this repository (see: CITATION.cff). The associated paper is currently in preparation. 

