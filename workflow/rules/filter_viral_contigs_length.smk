rule filter_viral_contigs_length:
    input:
        viral_fasta = RESULTS_DIR + "/merged/viral_contigs.fasta"
    output:
        filtered_fasta = RESULTS_DIR + "/merged/viral_contigs_filtered_length.fasta",
        stats          = RESULTS_DIR + "/merged/viral_contigs_filtered_length_stats.tsv"
    params:
        min_len = 500
    log:
        logO = "logs/filter_viral_contigs_length/filter_viral_contigs_length.log",
        logE = "logs/filter_viral_contigs_length/filter_viral_contigs_length.err.log"
    conda:
        "../envs/core_env.yaml"
    shell:
        """
        python workflow/scripts/filter_viral_contigs_length.py \
          --fasta {input.viral_fasta} \
          --out-fasta {output.filtered_fasta} \
          --stats {output.stats} \
          --min-len {params.min_len} \
          > {log.logO} 2> {log.logE}
        """