# longread-hifi-ont-benchmark

A reproducible **Snakemake** workflow for end-to-end analysis and cross-platform benchmarking of **PacBio HiFi (Revio)** and **Oxford Nanopore (ONT R10.4.1 / LSK114)** long-read human WGS data using public **Genome in a Bottle (GIAB) HG002** (`NA24385`) datasets.

## Scope & Analytical Capabilities

The workflow targets **GRCh38 chromosome 20** and the **273 Challenging Medically Relevant Genes (CMRG)** so the full pipeline stays practical to run while benchmarking directly against GIAB ground truth:

1. **Read & Alignment QC**: Read-length N50, Q-score distribution, mapping rate, and coverage uniformity (`NanoPlot`, `minimap2`, `samtools`, `mosdepth`).
2. **Small Variant Calling & Haplotype Phasing**: Platform-specific `Clair3` models followed by `WhatsHap` phasing and BAM haplotagging (`HP`/`PS` tags).
3. **Structural Variant (SV) Discovery**: Multi-caller SV detection (`Sniffles2` and `cuteSV`) on haplotagged alignments (`>= 50 bp`).
4. **Native 5mC DNA Methylation**: CpG methylation pileups from native long-read `MM`/`ML` tags via `modkit` with cross-platform Pearson correlation and RMSE.
5. **Ground-Truth Benchmarking**: `Truvari bench` (GIAB CMRG SV v1.00) and `hap.py` with `vcfeval` (GIAB v4.2.1 small variants), summarized into tables and multi-panel figures.

## Public Data Sources

- **PacBio HiFi Revio HG002**: NCBI GIAB FTP (`PacBio_HiFi-Revio_20231031`) and HPRC/MARBL AWS S3 (`s3://human-pangenomics/T2T/scratch/HG002/`).
- **ONT R10.4.1 LSK114 HG002**: Oxford Nanopore Open Data on AWS S3 (`s3://ont-open-data/`).
- **Truth Sets**: NCBI GIAB HG002 `NISTv4.2.1` (GRCh38) and `CMRG_v1.00` (GRCh38 SmallVariant & StructuralVariant).

## Quickstart

```bash
# 1. Preview download steps without writing files
bash scripts/fetch_chr20_subset.sh --dry-run

# 2. Fetch GRCh38 chr20 reference and GIAB truth sets
bash scripts/fetch_chr20_subset.sh --truth-only

# 3. Inspect the Snakemake DAG
snakemake --cores 8 --use-conda -n

# 4. Run end-to-end
snakemake --cores 8 --use-conda

# 5. Run the synthetic test suite & CI validation locally (no large downloads)
python3 scripts/generate_synthetic_test.py --outdir tests/synthetic_data
python3 -m unittest discover -s tests -v
snakemake --configfile config/config.ci.yaml --cores 2 -n

# 6. Test the reporting and plotting script immediately (synthetic CI smoke-test)
python3 scripts/summarize_and_plot.py --demo --outdir results
```

## Benchmark Results

Generate real GIAB HG002 PacBio HiFi vs. ONT R10.4.1 results with zero local disk via **Actions -> Run Real GIAB HG002 Benchmark -> Run workflow** (streams a 10 Mb `chr20` slice directly on GitHub's Linux runner, runs `samtools stats`, `mosdepth`, `Sniffles2`, `cuteSV`, `Truvari`, and `modkit`, and commits updated tables and figures to `results/`):

![PacBio HiFi vs. ONT R10.4.1 Benchmark Overview](results/figures/platform_benchmark_overview.png)
