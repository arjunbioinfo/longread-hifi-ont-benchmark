# PacBio HiFi vs. Oxford Nanopore: Long-Read WGS, SV & 5mC Methylation Benchmark

A reproducible **Snakemake** workflow for end-to-end analysis and cross-platform benchmarking of **PacBio HiFi (Revio)** and **Oxford Nanopore (ONT R10.4.1 / LSK114)** long-read human WGS data using public **Genome in a Bottle (GIAB) HG002** (`NA24385`) datasets.

## Scope & Analytical Capabilities

The workflow targets **GRCh38 chromosome 20** and the **273 Challenging Medically Relevant Genes (CMRG)** so the full pipeline stays practical to run while benchmarking directly against GIAB ground truth:

1. **Read & Alignment QC**: Read-length distribution, base quality, mapping rate, and in-region depth (`NanoPlot`, `minimap2`, `samtools stats`, `mosdepth`).
2. **Small Variant Calling & Haplotype Phasing**: Platform-specific `Clair3` models followed by `WhatsHap` phasing and BAM haplotagging (`HP`/`PS` tags).
3. **Structural Variant (SV) Discovery**: Multi-caller SV detection (`Sniffles2` and `cuteSV`) on long-read alignments (`>= 50 bp`).
4. **Native 5mC DNA Methylation**: CpG methylation pileups from native long-read `MM`/`ML` tags via `modkit` with cross-platform Pearson correlation and RMSE (when `MM`/`ML` tags are present in input modBAMs).
5. **Ground-Truth Benchmarking**: `Truvari bench` (`--refdist 1000 --pctsize 0.7 --pctseq 0.7`) and `hap.py` with `vcfeval` (GIAB v4.2.1 small variants), summarized into tables and multi-panel figures.

## Observed Results (Real GIAB HG002 — `chr20:10000000-20000000`)

Generated directly from public NCBI GIAB PacBio HiFi Revio and AWS ONT Open Data R10.4.1 reads via GitHub Actions (`Run Real GIAB HG002 Benchmark`):

### Platform Read & Alignment QC (`results/tables/hg002_platform_qc.csv`)

| Platform | Mapped Reads | Mean Read Length | Max Read Length | Mean Base Quality | Mean In-Region Depth |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **PacBio HiFi (Revio)** | 30,960 | 16.7 kb | 40.4 kb | Q37.7 | 51.69× |
| **ONT R10.4.1 (SUP)** | 27,005 | 19.9 kb | 838.2 kb | Q36.2 | 53.41× |

### Structural Variant Calls & Truvari Concordance (`results/tables/hg002_sv_concordance.csv`)

Evaluated with `truvari bench --passonly --refdist 1000 --pctsize 0.7 --pctseq 0.7 --sizemin 50 --sizemax 50000` against PacBio HiFi `Sniffles2` as the cross-platform reference set:

| Platform | SV Caller | DEL | INS | Other | Total SVs | Precision | Recall | F1 |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **PacBio HiFi** | `Sniffles2` | 19 | 36 | 2 | **57** | 1.0000 *(ref)* | 1.0000 *(ref)* | **1.0000** |
| **ONT R10.4.1** | `Sniffles2` | 18 | 35 | 1 | **54** | 0.9630 | 0.9123 | **0.9369** |
| **PacBio HiFi** | `cuteSV` | 18 | 31 | 3 | **52** | 0.9808 | 0.8947 | **0.9358** |
| **ONT R10.4.1** | `cuteSV` | 18 | 38 | 2 | **58** | 0.9138 | 0.9298 | **0.9217** |

![PacBio HiFi vs. ONT R10.4.1 Benchmark Overview](results/figures/platform_benchmark_overview.png)

## Public Data Sources

- **PacBio HiFi Revio HG002**: NCBI GIAB FTP (`PacBio_HiFi-Revio_20231031`) and HPRC/MARBL AWS S3 (`s3://human-pangenomics/T2T/scratch/HG002/`).
- **ONT R10.4.1 LSK114 HG002**: Oxford Nanopore Open Data on AWS S3 (`s3://ont-open-data/`).
- **Truth Sets**: NCBI GIAB HG002 `NISTv4.2.1` (GRCh38) and `CMRG_v1.00` (GRCh38 SmallVariant & StructuralVariant).

## Quickstart

```bash
# 1. Preview download steps without writing files
bash scripts/fetch_chr20_subset.sh --dry-run

# 2. Fetch GRCh38 chr20 reference, GIAB truth sets, and streamed HG002 chr20 reads
bash scripts/fetch_chr20_subset.sh --region chr20

# 3. Inspect the Snakemake DAG
snakemake --cores 8 --use-conda -n

# 4. Run end-to-end
snakemake --cores 8 --use-conda

# 5. Run the synthetic test suite & CI validation locally (no large downloads)
python3 scripts/generate_synthetic_test.py --outdir tests/synthetic_data
python3 -m unittest discover -s tests -v
snakemake --configfile config/config.ci.yaml --cores 2 -n
```
