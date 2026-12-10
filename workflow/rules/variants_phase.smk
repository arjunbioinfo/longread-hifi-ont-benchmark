def get_clair3_platform(wildcards):
    return "hifi" if SAMPLES[wildcards.sample]["platform"] == "hifi" else "ont"


def get_clair3_model(wildcards):
    if SAMPLES[wildcards.sample]["platform"] == "hifi":
        return config["params"]["clair3"]["hifi_model"]
    return config["params"]["clair3"]["ont_model"]


rule clair3_small_variants:
    """Call germline SNVs and indels with platform-specific Clair3 models."""
    input:
        bam="work/align/{sample}.aligned.bam",
        bai="work/align/{sample}.aligned.bam.bai",
        ref=config["reference"]["fasta"],
    output:
        vcf="work/variants/clair3/{sample}/merge_output.vcf.gz",
        tbi="work/variants/clair3/{sample}/merge_output.vcf.gz.tbi",
    params:
        outdir="work/variants/clair3/{sample}",
        platform=get_clair3_platform,
        model=get_clair3_model,
        region=config["region"],
    threads: config["params"]["threads"]
    conda:
        "../envs/variants.yaml"
    log:
        "logs/variants/{sample}_clair3.log",
    shell:
        """
        run_clair3.sh \
            --bam_fn={input.bam} \
            --ref_fn={input.ref} \
            --threads={threads} \
            --platform={params.platform} \
            --model_path="${{CONDA_PREFIX}}/bin/models/{params.model}" \
            --ctg_name={params.region} \
            --output={params.outdir} &> {log}
        """


rule whatshap_phase_and_haplotag:
    """Phase small variants and haplotag aligned long reads with HP/PS tags."""
    input:
        vcf="work/variants/clair3/{sample}/merge_output.vcf.gz",
        bam="work/align/{sample}.aligned.bam",
        bai="work/align/{sample}.aligned.bam.bai",
        ref=config["reference"]["fasta"],
    output:
        phased_vcf="work/phasing/{sample}/{sample}.phased.vcf.gz",
        phased_tbi="work/phasing/{sample}/{sample}.phased.vcf.gz.tbi",
        hap_bam="work/phasing/{sample}/{sample}.haplotagged.bam",
        hap_bai="work/phasing/{sample}/{sample}.haplotagged.bam.bai",
        stats="work/phasing/{sample}/{sample}.whatshap.stats.tsv",
    threads: 4
    conda:
        "../envs/variants.yaml"
    log:
        "logs/phasing/{sample}_whatshap.log",
    shell:
        """
        whatshap phase --reference {input.ref} --ignore-read-groups \
            -o {output.phased_vcf} {input.vcf} {input.bam} &> {log}
        tabix -p vcf {output.phased_vcf} 2>> {log}
        whatshap stats --tsv={output.stats} {output.phased_vcf} >> {log} 2>&1
        whatshap haplotag --reference {input.ref} --ignore-read-groups \
            --output-threads {threads} -o {output.hap_bam} \
            {output.phased_vcf} {input.bam} >> {log} 2>&1
        samtools index -@ {threads} {output.hap_bam} 2>> {log}
        """


rule sniffles2_sv:
    """Call phased structural variants (>= 50 bp) using Sniffles2."""
    input:
        bam="work/phasing/{sample}/{sample}.haplotagged.bam",
        bai="work/phasing/{sample}/{sample}.haplotagged.bam.bai",
        ref=config["reference"]["fasta"],
    output:
        vcf="work/variants/sv/{sample}_sniffles2.vcf.gz",
        tbi="work/variants/sv/{sample}_sniffles2.vcf.gz.tbi",
    params:
        minsvlen=config["params"]["sv_min_length"],
    threads: config["params"]["threads"]
    conda:
        "../envs/variants.yaml"
    log:
        "logs/variants/{sample}_sniffles2.log",
    shell:
        """
        sniffles \
            --input {input.bam} \
            --vcf {output.vcf} \
            --reference {input.ref} \
            --minsvlen {params.minsvlen} \
            --phase \
            --threads {threads} &> {log}
        tabix -f -p vcf {output.vcf} 2>> {log}
        """


rule cutesv_sv:
    """Call structural variants (>= 50 bp) using cuteSV with platform-tuned settings."""
    input:
        bam="work/phasing/{sample}/{sample}.haplotagged.bam",
        bai="work/phasing/{sample}/{sample}.haplotagged.bam.bai",
        ref=config["reference"]["fasta"],
    output:
        vcf="work/variants/sv/{sample}_cutesv.vcf.gz",
        tbi="work/variants/sv/{sample}_cutesv.vcf.gz.tbi",
    params:
        workdir="work/variants/sv/tmp_cutesv_{sample}",
        minsvlen=config["params"]["sv_min_length"],
        extra=lambda wc: (
            "--max_cluster_bias_INS 1000 --diff_ratio_merging_INS 0.9 "
            "--max_cluster_bias_DEL 1000 --diff_ratio_merging_DEL 0.5"
            if SAMPLES[wc.sample]["platform"] == "hifi"
            else "--max_cluster_bias_INS 100 --diff_ratio_merging_INS 0.3 "
            "--max_cluster_bias_DEL 100 --diff_ratio_merging_DEL 0.3"
        ),
    threads: config["params"]["threads"]
    conda:
        "../envs/variants.yaml"
    log:
        "logs/variants/{sample}_cutesv.log",
    shell:
        """
        mkdir -p {params.workdir}
        cuteSV {input.bam} {input.ref} {params.workdir}/raw.vcf {params.workdir} \
            --threads {threads} \
            --min_size {params.minsvlen} \
            --genotype \
            {params.extra} &> {log}
        bgzip -c {params.workdir}/raw.vcf > {output.vcf}
        tabix -f -p vcf {output.vcf} 2>> {log}
        """
