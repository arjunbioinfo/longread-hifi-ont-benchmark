#!/usr/bin/env bash
set -euo pipefail

# Download GRCh38 chr20, GIAB HG002 truth sets (v4.2.1 & CMRG v1.00),
# and stream public PacBio HiFi & ONT R10.4.1 chr20 BAM slices directly
# over HTTPS using samtools remote range requests (no full WGS download).

REGION="chr20"
DRY_RUN=false
TRUTH_ONLY=false

# Verified public HG002 GRCh38 endpoints (override via env vars if desired)
HIFI_URL="${HIFI_URL:-https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/PacBio_HiFi-Revio_20231031/HG002_PacBio-HiFi-Revio_20231031_48x_GRCh38-GIABv3.bam}"
ONT_URL="${ONT_URL:-https://ont-open-data.s3.amazonaws.com/giab_2023.05/analysis/hg002/sup/PAO83395.pass.cram}"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --region)
      REGION="$2"
      shift 2
      ;;
    --dry-run)
      DRY_RUN=true
      shift
      ;;
    --truth-only)
      TRUTH_ONLY=true
      shift
      ;;
    -h|--help)
      echo "Usage: $0 [--region chr20] [--truth-only] [--dry-run]"
      exit 0
      ;;
    *)
      echo "Unknown option: $1" >&2
      exit 1
      ;;
  esac
done

run_cmd() {
  if [[ "$DRY_RUN" == true ]]; then
    echo "[DRY-RUN] $*"
  else
    echo "[RUN] $*"
    eval "$@"
  fi
}

mkdir -p data/ref data/truth data/reads

GIAB_BASE="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release"
REF_URL="${GIAB_BASE}/references/GRCh38/GCA_000001405.15_GRCh38_no_alt_analysis_set.fasta.gz"
V421_DIR="${GIAB_BASE}/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38"
CMRG_SV_DIR="${GIAB_BASE}/AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/StructuralVariant"

echo "==> 1. Fetching GRCh38 reference and extracting ${REGION}"
run_cmd "curl -fL -o data/ref/GRCh38_no_alt.fa.gz '${REF_URL}'"
run_cmd "samtools faidx data/ref/GRCh38_no_alt.fa.gz ${REGION} > data/ref/GRCh38_chr20.fa"
run_cmd "samtools faidx data/ref/GRCh38_chr20.fa"

echo "==> 2. Fetching GIAB HG002 v4.2.1 and CMRG v1.00 truth sets"
run_cmd "curl -fL -o data/truth/HG002_v4.2.1.vcf.gz '${V421_DIR}/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz'"
run_cmd "curl -fL -o data/truth/HG002_v4.2.1.vcf.gz.tbi '${V421_DIR}/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi'"
run_cmd "curl -fL -o data/truth/HG002_v4.2.1.bed '${V421_DIR}/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed'"

run_cmd "bcftools view -r ${REGION} -Oz -o data/truth/HG002_GRCh38_1_22_v4.2.1_benchmark.chr20.vcf.gz data/truth/HG002_v4.2.1.vcf.gz"
run_cmd "tabix -p vcf data/truth/HG002_GRCh38_1_22_v4.2.1_benchmark.chr20.vcf.gz"
run_cmd "awk '\$1==\"${REGION}\"' data/truth/HG002_v4.2.1.bed > data/truth/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.chr20.bed"

run_cmd "curl -fL -o data/truth/HG002_CMRG_SV.vcf.gz '${CMRG_SV_DIR}/HG002_GRCh38_CMRG_SV_v1.00.vcf.gz'"
run_cmd "curl -fL -o data/truth/HG002_CMRG_SV.vcf.gz.tbi '${CMRG_SV_DIR}/HG002_GRCh38_CMRG_SV_v1.00.vcf.gz.tbi'"
run_cmd "curl -fL -o data/truth/HG002_CMRG_SV.bed '${CMRG_SV_DIR}/HG002_GRCh38_CMRG_SV_v1.00.bed'"

run_cmd "bcftools view -r ${REGION} -Oz -o data/truth/HG002_GRCh38_CMRG_SV_v1.00.chr20.vcf.gz data/truth/HG002_CMRG_SV.vcf.gz"
run_cmd "tabix -p vcf data/truth/HG002_GRCh38_CMRG_SV_v1.00.chr20.vcf.gz"
run_cmd "awk '\$1==\"${REGION}\"' data/truth/HG002_CMRG_SV.bed > data/truth/HG002_GRCh38_CMRG_SV_v1.00.chr20.bed"

if [[ "$TRUTH_ONLY" == true ]]; then
  echo "Done (--truth-only)."
  exit 0
fi

echo "==> 3. Streaming ${REGION} slice of PacBio HiFi Revio HG002 BAM"
run_cmd "samtools view -@ 4 -b '${HIFI_URL}' ${REGION} > data/reads/HG002_hifi.chr20.bam"
run_cmd "samtools index -@ 4 data/reads/HG002_hifi.chr20.bam"

echo "==> 4. Streaming ${REGION} slice of ONT R10.4.1 SUP HG002 CRAM (with 5mC tags) -> BAM"
run_cmd "samtools view -@ 4 -b -T data/ref/GRCh38_no_alt.fa.gz '${ONT_URL}' ${REGION} > data/reads/HG002_ont.chr20.bam"
run_cmd "samtools index -@ 4 data/reads/HG002_ont.chr20.bam"

echo "Done! Ready to run: snakemake --cores 8 --use-conda"
