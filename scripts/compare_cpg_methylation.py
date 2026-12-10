#!/usr/bin/env python3
"""Compute cross-platform CpG 5mC correlation (PacBio HiFi vs. ONT R10.4.1)."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hifi", type=Path, required=True)
    parser.add_argument("--ont", type=Path, required=True)
    parser.add_argument("--min-cov", type=int, default=10)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    cols = ["chrom", "start", "end", "mod", "score", "strand", "tstart", "tend", "rgb", "cov", "pct_mod"]
    hifi = pd.read_csv(args.hifi, sep="\t", header=None, usecols=range(11), names=cols)
    ont = pd.read_csv(args.ont, sep="\t", header=None, usecols=range(11), names=cols)

    hifi = hifi[hifi["cov"] >= args.min_cov][["chrom", "start", "pct_mod"]].rename(columns={"pct_mod": "hifi_pct"})
    ont = ont[ont["cov"] >= args.min_cov][["chrom", "start", "pct_mod"]].rename(columns={"pct_mod": "ont_pct"})

    merged = pd.merge(hifi, ont, on=["chrom", "start"], how="inner")
    r = float(merged["hifi_pct"].corr(merged["ont_pct"])) if len(merged) > 1 else float("nan")
    rmse = float(np.sqrt(np.mean((merged["hifi_pct"] - merged["ont_pct"]) ** 2))) if len(merged) > 0 else float("nan")

    out = pd.DataFrame(
        [
            {
                "n_shared_cpgs": len(merged),
                "min_coverage": args.min_cov,
                "pearson_r": round(r, 4),
                "rmse_pct": round(rmse, 4),
            }
        ]
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
