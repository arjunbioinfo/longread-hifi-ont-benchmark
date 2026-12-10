def get_input_bam(wildcards):
    return SAMPLES[wildcards.sample]["input_bam"]


def get_minimap_preset(wildcards):
    platform = SAMPLES[wildcards.sample]["platform"]
    return "map-hifi" if platform == "hifi" else "map-ont"


rule align_long_reads:
    """Align PacBio HiFi or ONT reads to GRCh38 preserving MM/ML methylation tags."""
    input:
        bam=get_input_bam,
        ref=config["reference"]["fasta"],
    output:
        bam="work/align/{sample}.aligned.bam",
        bai="work/align/{sample}.aligned.bam.bai",
    params:
        preset=get_minimap_preset,
    threads: config["params"]["threads"]
    conda:
        "../envs/align_qc.yaml"
    log:
        "logs/align/{sample}.log",
    shell:
        """
        samtools fastq -T MM,ML,Mm,Ml {input.bam} 2> {log} \
            | minimap2 -ax {params.preset} -y --MD -t {threads} {input.ref} - 2>> {log} \
            | samtools sort -@ {threads} -o {output.bam} - 2>> {log}
        samtools index -@ {threads} {output.bam} 2>> {log}
        """


rule nanoplot_qc:
    """Generate long-read QC metrics (read length N50, Q-score distribution)."""
    input:
        bam="work/align/{sample}.aligned.bam",
        bai="work/align/{sample}.aligned.bam.bai",
    output:
        html="work/qc/{sample}/NanoPlot-report.html",
        stats="work/qc/{sample}/NanoStats.txt",
    params:
        outdir="work/qc/{sample}",
    threads: 4
    conda:
        "../envs/align_qc.yaml"
    log:
        "logs/qc/{sample}_nanoplot.log",
    shell:
        """
        NanoPlot --bam {input.bam} -o {params.outdir} -t {threads} --plots dot &> {log}
        """


rule mosdepth_coverage:
    """Compute per-chromosome and window coverage statistics."""
    input:
        bam="work/align/{sample}.aligned.bam",
        bai="work/align/{sample}.aligned.bam.bai",
    output:
        summary="work/qc/{sample}/{sample}.mosdepth.summary.txt",
    params:
        prefix="work/qc/{sample}/{sample}",
    threads: 4
    conda:
        "../envs/align_qc.yaml"
    log:
        "logs/qc/{sample}_mosdepth.log",
    shell:
        """
        mosdepth -t {threads} --no-per-base --fast-mode {params.prefix} {input.bam} &> {log}
        """
