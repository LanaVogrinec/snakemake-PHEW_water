rule calculate_tpm:
    input:
        counts = RESULTS_DIR + "/merged/reps_read_counts_samples_filtered.tsv"
    output:
        tpm_long = RESULTS_DIR + "/merged/tpm_long.tsv",
        pa_long   = RESULTS_DIR + "/merged/presence_absence_long.tsv"
    log:
        logO = "logs/calculate_tpm/calculate_tpm.log",
        logE = "logs/calculate_tpm/calculate_tpm.err.log"
    conda:
        "../envs/core_env.yaml"
    shell:
        """
        python workflow/scripts/calculate_tpm.py \
            --input {input.counts} \
            --output_tpm {output.tpm_long} \
            --output_pa {output.pa_long} \
            > {log.logO} 2> {log.logE}
        """
