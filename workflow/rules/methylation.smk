rule extract_5mc_methylation:
    """Extract CpG 5mC methylation pileups from native long-read modBAMs using modkit."""
    input:
        bam="work/phasing/{sample}/{sample}.haplotagged.bam",
        bai="work/phasing/{sample}/{sample}.haplotagged.bam.bai",
        ref=config["reference"]["fasta"],
    output:
        bed="work/methylation/{sample}.cpg_5mc.bedMethyl",
    threads: config["params"]["threads"]
    conda:
        "../envs/methylation.yaml"
    log:
        "logs/methylation/{sample}_modkit.log",
    shell:
        """
        modkit pileup \
            --cpg \
            --ref {input.ref} \
            --combine-strands \
            --threads {threads} \
            {input.bam} {output.bed} &> {log}
        """


rule compare_cpg_methylation:
    """Compute cross-platform CpG 5mC correlation (PacBio HiFi vs. ONT R10.4.1)."""
    input:
        hifi="work/methylation/HG002_hifi.cpg_5mc.bedMethyl",
        ont="work/methylation/HG002_ont.cpg_5mc.bedMethyl",
    output:
        tsv="work/methylation/hifi_vs_ont_cpg_concordance.tsv",
    params:
        min_cov=config["params"]["methylation"]["min_coverage"],
    conda:
        "../envs/benchmark.yaml"
    log:
        "logs/methylation/cpg_concordance.log",
    shell:
        """
        python3 scripts/compare_cpg_methylation.py \
            --hifi {input.hifi} \
            --ont {input.ont} \
            --min-cov {params.min_cov} \
            --out {output.tsv} &> {log}
        """
