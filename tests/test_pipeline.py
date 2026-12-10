"""Unit and integration tests for synthetic data generation and benchmark summarization."""

from __future__ import annotations

import gzip
import json
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
GEN_SCRIPT = REPO_ROOT / "scripts" / "generate_synthetic_test.py"
PLOT_SCRIPT = REPO_ROOT / "scripts" / "summarize_and_plot.py"


def cigar_query_length(cigar: str) -> int:
    """Compute query-consuming CIGAR length (M, I, S, =, X)."""
    return sum(int(n) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar) if op in "MIS=X")


class TestSyntheticPipeline(unittest.TestCase):
    def test_synthetic_generator_creates_valid_sam_and_truth(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            outdir = Path(tmp) / "syn"
            subprocess.run(
                [sys.executable, str(GEN_SCRIPT), "--outdir", str(outdir), "--n-reads", "40"],
                check=True,
            )

            # Verify reference FASTA
            ref_fa = outdir / "ref" / "chr20_syn.fa"
            self.assertTrue(ref_fa.exists())
            lines = [ln.strip() for ln in ref_fa.read_text().splitlines() if ln.strip()]
            self.assertEqual(lines[0], ">chr20_syn")
            self.assertEqual(len("".join(lines[1:])), 20_000)

            # Verify SAM files have valid CIGAR/SEQ lengths and MM/ML tags
            for platform in ("hifi", "ont"):
                sam = outdir / "reads" / f"HG002_{platform}.syn.sam"
                self.assertTrue(sam.exists())
                read_count = 0
                del_count = 0
                for line in sam.read_text().splitlines():
                    if line.startswith("@"):
                        continue
                    fields = line.split("\t")
                    cigar, seq, qual = fields[5], fields[9], fields[10]
                    self.assertEqual(cigar_query_length(cigar), len(seq))
                    self.assertEqual(len(seq), len(qual))
                    self.assertIn("MM:Z:C+m.", line)
                    self.assertIn("ML:B:C", line)
                    if "150D" in cigar:
                        del_count += 1
                    read_count += 1
                self.assertEqual(read_count, 40)
                self.assertGreater(del_count, 0, f"Expected reads spanning 150 bp DEL in {platform}")

            # Verify truth VCFs
            with gzip.open(outdir / "truth" / "HG002_syn_small_truth.vcf.gz", "rt") as fh:
                snp_records = [ln for ln in fh if not ln.startswith("#")]
            self.assertEqual(len(snp_records), 5)

            with gzip.open(outdir / "truth" / "HG002_syn_sv_truth.vcf.gz", "rt") as fh:
                sv_records = [ln for ln in fh if not ln.startswith("#")]
            self.assertEqual(len(sv_records), 1)
            self.assertIn("SVTYPE=DEL;SVLEN=-150", sv_records[0])

    def test_summarize_real_work_dir_parsing(self) -> None:
        try:
            import matplotlib  # noqa: F401
            import pandas  # noqa: F401
        except ImportError:
            self.skipTest("pandas/matplotlib not installed in local system Python")

        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp) / "work"
            outdir = Path(tmp) / "results"

            for sample, f1 in (("HG002_hifi", 0.96), ("HG002_ont", 0.94)):
                for caller in ("sniffles2", "cutesv"):
                    tdir = work / "benchmark" / "truvari" / f"{sample}_{caller}"
                    tdir.mkdir(parents=True)
                    (tdir / "summary.json").write_text(
                        json.dumps({"precision": f1, "recall": f1, "f1": f1, "TP-base": 100, "FP": 4, "FN": 4})
                    )

                hdir = work / "benchmark" / "happy" / sample
                hdir.mkdir(parents=True)
                (hdir / f"{sample}.summary.csv").write_text(
                    "Type,Filter,METRIC.Precision,METRIC.Recall,METRIC.F1_Score\n"
                    f"SNP,PASS,0.999,0.998,{0.9985 if 'hifi' in sample else 0.9975}\n"
                    f"INDEL,PASS,0.991,0.990,{0.9905 if 'hifi' in sample else 0.9620}\n"
                )

            subprocess.run(
                [sys.executable, str(PLOT_SCRIPT), "--work-dir", str(work), "--outdir", str(outdir)],
                check=True,
            )
            self.assertTrue((outdir / "tables" / "benchmark_summary.csv").stat().st_size > 0)
            self.assertTrue((outdir / "figures" / "platform_benchmark_overview.png").stat().st_size > 0)


if __name__ == "__main__":
    unittest.main()
