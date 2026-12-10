#!/usr/bin/env bash
set -euo pipefail

# Download GRCh38 chr20, GIAB HG002 truth sets (v4.2.1 & CMRG v1.00),
# and stream public PacBio HiFi & ONT R10.4.1 chr20 BAM subsets.

REGION="chr20"
DRY_RUN=false
TRUTH_ONLY=false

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
CMRG_SMALL_DIR="${GIAB_BASE}/AshkenazimTrio/HG002_NA24385_son/CMRG_v1.00/GRCh38/SmallVariant"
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

echo "==> 3. Streaming ${REGION} reads from public PacBio HiFi & ONT R10.4.1 repositories"
cat << 'NOTE'
To stream aligned chr20 BAM slices directly without downloading full WGS BAMs:
  1. PacBio HiFi Revio HG002 (NCBI GIAB FTP / HPRC S3):
     aws s3 ls --no-sign-request s3://human-pangenomics/T2T/scratch/HG002/
     samtools view -b <HIFI_BAM_URL> chr20 > data/reads/HG002_hifi.chr20.bam
     samtools index data/reads/HG002_hifi.chr20.bam

  2. Oxford Nanopore R10.4.1 LSK114 HG002 (ONT Open Data AWS S3):
     aws s3 ls --no-sign-request s3://ont-open-data/
     samtools view -b <ONT_MODBAM_URL> chr20 > data/reads/HG002_ont.chr20.bam
     samtools index data/reads/HG002_ont.chr20.bam
NOTE
