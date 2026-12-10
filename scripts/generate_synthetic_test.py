#!/usr/bin/env python3
"""Generate a lightweight, valid synthetic long-read test dataset (HiFi + ONT).

Creates a 20 kb synthetic reference (`chr20_syn`), aligned SAM (and indexed BAM
if samtools is available) for PacBio HiFi and ONT R10.4.1 with realistic read
lengths, Q-scores, heterozygous SNVs, a 150 bp heterozygous deletion, and valid
MM/ML 5mC methylation tags, plus matching truth VCF/BED files for CI testing.
"""

from __future__ import annotations

import argparse
import gzip
import random
import shutil
import subprocess
from pathlib import Path


def make_reference(length: int = 20_000, seed: int = 42) -> str:
    rng = random.Random(seed)
    bases = ["A", "C", "G", "T"]
    weights = [0.29, 0.21, 0.21, 0.29]
    seq = rng.choices(bases, weights=weights, k=length)
    # Seed a few CpG dinucleotides in a promoter-like island (5000..6000)
    for pos in range(5000, 6000, 15):
        seq[pos] = "C"
        seq[pos + 1] = "G"
    return "".join(seq)


def mutate_haplotype(ref: str, snps: dict[int, str], del_start: int, del_len: int) -> str:
    chars = list(ref)
    for pos, alt in snps.items():
        chars[pos] = alt
    del chars[del_start : del_start + del_len]
    return "".join(chars)


def build_mm_ml_tags(seq: str, rng: random.Random, meth_prob: float = 0.75) -> tuple[str, str]:
    """Create valid SAM MM:Z and ML:B:C tags for CpG cytosines on the forward strand."""
    c_positions = [i for i, b in enumerate(seq) if b == "C"]
    cpg_c_indices = [
        idx for idx, pos in enumerate(c_positions)
        if pos + 1 < len(seq) and seq[pos + 1] == "G"
    ]
    if not cpg_c_indices:
        return "MM:Z:C+m.;", "ML:B:C"

    deltas = []
    probs = []
    prev_c_idx = -1
    for c_idx in cpg_c_indices:
        deltas.append(str(c_idx - prev_c_idx - 1))
        prev_c_idx = c_idx
        p = int(min(255, max(0, rng.gauss(225 if rng.random() < meth_prob else 25, 15))))
        probs.append(str(p))

    mm = f"MM:Z:C+m.,{','.join(deltas)};"
    ml = f"ML:B:C,{','.join(probs)}"
    return mm, ml


def write_sam(
    sam_path: Path,
    chrom: str,
    ref: str,
    snps: dict[int, str],
    del_start: int,
    del_len: int,
    platform: str,
    n_reads: int,
    seed: int,
) -> None:
    rng = random.Random(seed)
    ref_len = len(ref)
    q_char = "I" if platform == "hifi" else "6"  # Q40 for HiFi, Q21 for ONT
    read_len = 3500 if platform == "hifi" else 5000

    with sam_path.open("w") as out:
        out.write("@HD\tVN:1.6\tSO:coordinate\n")
        out.write(f"@SQ\tSN:{chrom}\tLN:{ref_len}\n")
        out.write(f"@RG\tID:{platform}\tSM:HG002\tPL:{'PACBIO' if platform == 'hifi' else 'ONT'}\n")

        records = []
        for i in range(n_reads):
            hap = i % 2  # Alternate haplotype 0 (ref) and haplotype 1 (alt)
            start = rng.randint(0, ref_len - read_len - del_len - 10)
            end = start + read_len

            if hap == 1 and start < del_start and end > del_start + del_len:
                # Read spans the heterozygous deletion
                left_len = del_start - start
                right_len = end - (del_start + del_len)
                seq_list = list(ref[start:del_start] + ref[del_start + del_len : end])
                for pos, alt in snps.items():
                    if start <= pos < del_start:
                        seq_list[pos - start] = alt
                    elif del_start + del_len <= pos < end:
                        seq_list[pos - start - del_len] = alt
                seq = "".join(seq_list)
                cigar = f"{left_len}M{del_len}D{right_len}M"
            else:
                seq_list = list(ref[start:end])
                if hap == 1:
                    for pos, alt in snps.items():
                        if start <= pos < end:
                            seq_list[pos - start] = alt
                seq = "".join(seq_list)
                cigar = f"{len(seq)}M"

            qual = q_char * len(seq)
            mm_tag, ml_tag = build_mm_ml_tags(seq, rng)
            qname = f"HG002_{platform}_read_{i:04d}"
            pos_1based = start + 1
            records.append((pos_1based, f"{qname}\t0\t{chrom}\t{pos_1based}\t60\t{cigar}\t*\t0\t0\t{seq}\t{qual}\tRG:Z:{platform}\t{mm_tag}\t{ml_tag}\n"))

        records.sort(key=lambda r: r[0])
        for _, line in records:
            out.write(line)


def write_truth_files(
    truth_dir: Path,
    chrom: str,
    ref: str,
    snps: dict[int, str],
    del_start: int,
    del_len: int,
) -> None:
    truth_dir.mkdir(parents=True, exist_ok=True)
    ref_len = len(ref)

    # Small variant truth VCF (gzipped)
    small_vcf = truth_dir / "HG002_syn_small_truth.vcf.gz"
    with gzip.open(small_vcf, "wt") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write(f"##contig=<ID={chrom},length={ref_len}>\n")
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n")
        for pos, alt in sorted(snps.items()):
            fh.write(f"{chrom}\t{pos + 1}\t.\t{ref[pos]}\t{alt}\t50\tPASS\t.\tGT\t0|1\n")

    (truth_dir / "HG002_syn_small_truth.bed").write_text(f"{chrom}\t100\t{ref_len - 100}\n")

    # SV truth VCF (gzipped)
    sv_vcf = truth_dir / "HG002_syn_sv_truth.vcf.gz"
    del_ref = ref[del_start - 1 : del_start + del_len]
    del_alt = ref[del_start - 1]
    with gzip.open(sv_vcf, "wt") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write(f"##contig=<ID={chrom},length={ref_len}>\n")
        fh.write('##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">\n')
        fh.write('##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Difference in length">\n')
        fh.write('##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n')
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n")
        fh.write(
            f"{chrom}\t{del_start}\tSYN_DEL_1\t{del_ref}\t{del_alt}\t60\tPASS\t"
            f"SVTYPE=DEL;SVLEN=-{del_len};END={del_start + del_len}\tGT\t0|1\n"
        )

    (truth_dir / "HG002_syn_sv_truth.bed").write_text(f"{chrom}\t100\t{ref_len - 100}\n")


def maybe_convert_to_bam(sam_path: Path, bam_path: Path) -> bool:
    if shutil.which("samtools") is None:
        return False
    subprocess.run(["samtools", "view", "-bS", "-o", str(bam_path), str(sam_path)], check=True)
    subprocess.run(["samtools", "index", str(bam_path)], check=True)
    return True


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, default=Path("tests/synthetic_data"))
    parser.add_argument("--chrom", type=str, default="chr20_syn")
    parser.add_argument("--n-reads", type=int, default=80)
    args = parser.parse_args()

    ref_dir = args.outdir / "ref"
    reads_dir = args.outdir / "reads"
    truth_dir = args.outdir / "truth"
    for d in (ref_dir, reads_dir, truth_dir):
        d.mkdir(parents=True, exist_ok=True)

    ref = make_reference(length=20_000, seed=42)
    ref_fa = ref_dir / f"{args.chrom}.fa"
    with ref_fa.open("w") as fh:
        fh.write(f">{args.chrom}\n")
        for i in range(0, len(ref), 80):
            fh.write(ref[i : i + 80] + "\n")

    if shutil.which("samtools"):
        subprocess.run(["samtools", "faidx", str(ref_fa)], check=True)

    # Known heterozygous SNPs (0-based positions) and 150 bp heterozygous deletion
    alt_map = {"A": "G", "G": "A", "C": "T", "T": "C"}
    snp_positions = [2500, 5200, 8100, 12400, 16800]
    snps = {pos: alt_map[ref[pos]] for pos in snp_positions}
    del_start, del_len = 10_000, 150

    for platform, seed in (("hifi", 101), ("ont", 202)):
        sam_path = reads_dir / f"HG002_{platform}.syn.sam"
        bam_path = reads_dir / f"HG002_{platform}.syn.bam"
        write_sam(sam_path, args.chrom, ref, snps, del_start, del_len, platform, args.n_reads, seed)
        converted = maybe_convert_to_bam(sam_path, bam_path)
        status = f"BAM ({bam_path})" if converted else f"SAM ({sam_path}, samtools not found)"
        print(f"Generated {platform}: {status}")

    write_truth_files(truth_dir, args.chrom, ref, snps, del_start, del_len)
    print(f"Synthetic test dataset written to {args.outdir}")


if __name__ == "__main__":
    main()
