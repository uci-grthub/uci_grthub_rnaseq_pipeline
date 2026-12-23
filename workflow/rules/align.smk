# HISAT2 alignment, coordinate sorting and duplicate marking, in one stream.


# Rule 2: HISAT2 alignment, one run per library over all of its lanes (HISAT2
# takes comma-separated lists for -1/-2, kept in the same lane order). HISAT2
# writes mates next to each other, so fixmate needs no name sort first, and
# only the final BAM is written to disk.
rule hisat2_align:
    input:
        r1=lane_files(f"{OUTPUT_DIR}/trimmed/{{sample}}_trimmed_1P.fq.gz"),
        r2=lane_files(f"{OUTPUT_DIR}/trimmed/{{sample}}_trimmed_2P.fq.gz"),
    output:
        markdup_bam=f"{OUTPUT_DIR}/hisat2_alignment/{{library}}_align_sorted_markdup.bam",
        markdup_bai=f"{OUTPUT_DIR}/hisat2_alignment/{{library}}_align_sorted_markdup.bam.bai",
        metrics=f"{OUTPUT_DIR}/hisat2_alignment/{{library}}_markdup_metrics.txt",
        summary=f"{OUTPUT_DIR}/hisat2_alignment/alignment_summary/{{library}}_summary.align",
    log:
        "logs/hisat2_align/{library}.log",
    benchmark:
        "benchmarks/hisat2_align/{library}.tsv"
    envmodules:
        "hisat2/2.2.1",
        "samtools/1.15.1",
    threads: 8
    resources:
        mem_mb=24000,
        cpus=config["params"]["cpus"],
    params:
        hisat2_index=lambda wildcards: library_ref(wildcards.library, "hisat2_index"),
        summary_path=f"{OUTPUT_DIR}/hisat2_alignment/alignment_summary",
        tmp_prefix=f"{OUTPUT_DIR}/hisat2_alignment/{{library}}_tmp",
        r1_list=lambda wildcards, input: ",".join(input.r1),
        r2_list=lambda wildcards, input: ",".join(input.r2),
        env=pixi_env("tools", has_modules=True),
    shell:
        """
        exec 2>{log}
        {params.env}

        hisat2 -p {threads} -t --qc-filter --rna-strandness {config[params][hisat2][rna_strandness]} \
            --summary-file {output.summary} \
            -x {params.hisat2_index} --dta-cufflinks \
            --rg-id {wildcards.library} --rg SM:{wildcards.library} \
            --rg LB:{wildcards.library} --rg PL:ILLUMINA \
            -1 {params.r1_list} -2 {params.r2_list} \
            | samtools fixmate -m -u -@ 2 - - \
            | samtools sort -u -@ 4 -T {params.tmp_prefix}.sort - \
            | samtools markdup -@ 4 -T {params.tmp_prefix}.markdup \
                -f {output.metrics} - {output.markdup_bam}
        samtools index -@ {threads} {output.markdup_bam}
        """
