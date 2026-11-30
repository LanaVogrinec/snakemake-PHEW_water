rule merge_reads_samples_all_contigs:
    input:
        reps = RESULTS_DIR + "/merged/cluster_representatives_filtered_length.tsv",
        coverm = expand(
            RESULTS_DIR + "/{sample_ID}/06_{sample_ID}_coverm_bbmap.tsv.gz",
            sample_ID=sample_ids
        )
    output:
        RESULTS_DIR + "/merged/reps_read_counts_samples_all_contigs.tsv"
    log:
        logO = "logs/merge_read_counts/merge_read_counts_samples_all_contigs.log",
        logE = "logs/merge_read_counts/merge_read_counts_samples_all_contigs.err.log"
    conda:
        "../envs/core_env.yaml"
    shell:
        """
        python workflow/scripts/merge_read_counts_all_contigs.py \
            --viral-reps {input.reps} \
            --files {input.coverm} \
            --sample-names {sample_ids} \
            --out {output} \
            > {log.logO} 2> {log.logE}
        """