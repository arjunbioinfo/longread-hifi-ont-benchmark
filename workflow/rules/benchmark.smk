rule truvari_sv_benchmark:
    """Benchmark structural variant calls against the GIAB HG002 CMRG SV truth set."""
    input:
        vcf="work/variants/sv/{sample}_{caller}.vcf.gz",
        tbi="work/variants/sv/{sample}_{caller}.vcf.gz.tbi",
        truth_vcf=config["truth_sets"]["cmrg_sv_vcf"],
        truth_bed=config["truth_sets"]["cmrg_sv_bed"],
        ref=config["reference"]["fasta"],
    output:
        summary="work/benchmark/truvari/{sample}_{caller}/summary.json",
    params:
        outdir="work/benchmark/truvari/{sample}_{caller}",
        refdist=config["params"]["truvari"]["refdist"],
        pctsize=config["params"]["truvari"]["pctsize"],
        pctseq=config["params"]["truvari"]["pctseq"],
        sizemin=config["params"]["truvari"]["sizemin"],
        sizemax=config["params"]["truvari"]["sizemax"],
    conda:
        "../envs/benchmark.yaml"
    log:
        "logs/benchmark/truvari_{sample}_{caller}.log",
    shell:
        """
        rm -rf {params.outdir}
        truvari bench \
            -b {input.truth_vcf} \
            -c {input.vcf} \
            -f {input.ref} \
            --includebed {input.truth_bed} \
            --passonly \
            --refdist {params.refdist} \
            --pctsize {params.pctsize} \
            --pctseq {params.pctseq} \
            --sizemin {params.sizemin} \
            --sizemax {params.sizemax} \
            -o {params.outdir} &> {log}
        """


rule happy_small_variant_benchmark:
    """Benchmark small variant calls (SNVs & indels) against GIAB HG002 v4.2.1."""
    input:
        vcf="work/phasing/{sample}/{sample}.phased.vcf.gz",
        truth_vcf=config["truth_sets"]["small_v421_vcf"],
        truth_bed=config["truth_sets"]["small_v421_bed"],
        ref=config["reference"]["fasta"],
    output:
        summary="work/benchmark/happy/{sample}/{sample}.summary.csv",
    params:
        prefix="work/benchmark/happy/{sample}/{sample}",
    threads: 4
    conda:
        "../envs/benchmark.yaml"
    log:
        "logs/benchmark/happy_{sample}.log",
    shell:
        """
        mkdir -p $(dirname {params.prefix})
        hap.py \
            {input.truth_vcf} \
            {input.vcf} \
            -f {input.truth_bed} \
            -r {input.ref} \
            -o {params.prefix} \
            --threads {threads} \
            --engine=vcfeval &> {log}
        """


rule summarize_and_plot:
    """Aggregate QC, phasing, SV, SNV/indel, and 5mC metrics into tables and figures."""
    input:
        mosdepth=expand("work/qc/{sample}/{sample}.mosdepth.summary.txt", sample=SAMPLE_IDS),
        phasing=expand("work/phasing/{sample}/{sample}.whatshap.stats.tsv", sample=SAMPLE_IDS),
        truvari=expand(
            "work/benchmark/truvari/{sample}_{caller}/summary.json",
            sample=SAMPLE_IDS,
            caller=SV_CALLERS,
        ),
        happy=expand(
            "work/benchmark/happy/{sample}/{sample}.summary.csv",
            sample=SAMPLE_IDS,
        ),
        meth="work/methylation/hifi_vs_ont_cpg_concordance.tsv",
    output:
        table="results/tables/benchmark_summary.csv",
        figure="results/figures/platform_benchmark_overview.png",
    conda:
        "../envs/benchmark.yaml"
    log:
        "logs/benchmark/summarize_and_plot.log",
    shell:
        """
        python3 scripts/summarize_and_plot.py \
            --work-dir work \
            --outdir results &> {log}
        """
