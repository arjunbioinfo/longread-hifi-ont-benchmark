#!/usr/bin/env python3
"""Filter SAM stream from stdin to drop @SQ headers and SA:Z entries for unknown contigs."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fai", type=Path, required=True, help="Reference FASTA .fai index")
    args = parser.parse_args()

    valid = {ln.split("\t")[0] for ln in args.fai.read_text().splitlines() if ln.strip()}

    for line in sys.stdin:
        if line.startswith("@"):
            if line.startswith("@SQ\t"):
                sn = next((f[3:] for f in line.rstrip().split("\t")[1:] if f.startswith("SN:")), "")
                if sn not in valid:
                    continue
            sys.stdout.write(line)
            continue

        parts = line.rstrip("\n").split("\t")
        new_tags = []
        for tag in parts[11:]:
            if tag.startswith("SA:Z:"):
                entries = [e for e in tag[5:].split(";") if e and e.split(",")[0] in valid]
                if entries:
                    new_tags.append("SA:Z:" + ";".join(entries) + ";")
            else:
                new_tags.append(tag)
        sys.stdout.write("\t".join(parts[:11] + new_tags) + "\n")


if __name__ == "__main__":
    main()
