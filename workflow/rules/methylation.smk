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
        python3 - << 'EOF' 2> {log}
import pandas as pd
import numpy as np

cols = ["chrom", "start", "end", "mod", "score", "strand", "tstart", "tend", "rgb", "cov", "pct_mod"]
hifi = pd.read_csv("{input.hifi}", sep="\t", header=None, usecols=range(11), names=cols)
ont = pd.read_csv("{input.ont}", sep="\t", header=None, usecols=range(11), names=cols)

min_cov = int({params.min_cov})
hifi = hifi[hifi["cov"] >= min_cov][["chrom", "start", "pct_mod"]].rename(columns={"pct_mod": "hifi_pct"})
ont = ont[ont["cov"] >= min_cov][["chrom", "start", "pct_mod"]].rename(columns={"pct_mod": "ont_pct"})

merged = pd.merge(hifi, ont, on=["chrom", "start"], how="inner")
r = float(merged["hifi_pct"].corr(merged["ont_pct"])) if len(merged) > 1 else float("nan")
rmse = float(np.sqrt(np.mean((merged["hifi_pct"] - merged["ont_pct"]) ** 2))) if len(merged) > 0 else float("nan")

out = pd.DataFrame([{{
    "n_shared_cpgs": len(merged),
    "min_coverage": min_cov,
    "pearson_r": round(r, 4),
    "rmse_pct": round(rmse, 4),
}}])
out.to_csv("{output.tsv}", sep="\t", index=False)
EOF
        """
