#!/usr/bin/env python3
"""Aggregate long-read benchmark metrics (PacBio HiFi vs. ONT) and plot summary figures."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd


def load_real_results(work_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Parse Truvari JSON and hap.py CSV outputs from a completed Snakemake run."""
    sv_rows = []
    for summary_path in sorted((work_dir / "benchmark" / "truvari").glob("*/summary.json")):
        tag = summary_path.parent.name
        parts = tag.rsplit("_", 1)
        sample, caller = parts[0], parts[1]
        data = json.loads(summary_path.read_text())
        sv_rows.append(
            {
                "sample": sample,
                "platform": "PacBio HiFi" if "hifi" in sample else "ONT R10.4.1",
                "caller": caller,
                "precision": round(float(data.get("precision", 0.0)), 4),
                "recall": round(float(data.get("recall", 0.0)), 4),
                "f1": round(float(data.get("f1", 0.0)), 4),
                "tp": int(data.get("TP-base", 0)),
                "fp": int(data.get("FP", 0)),
                "fn": int(data.get("FN", 0)),
            }
        )

    small_rows = []
    for happy_csv in sorted((work_dir / "benchmark" / "happy").glob("*/*.summary.csv")):
        sample = happy_csv.parent.name
        df = pd.read_csv(happy_csv)
        passed = df[df["Filter"] == "PASS"]
        for _, row in passed.iterrows():
            small_rows.append(
                {
                    "sample": sample,
                    "platform": "PacBio HiFi" if "hifi" in sample else "ONT R10.4.1",
                    "variant_type": row["Type"],
                    "precision": round(float(row["METRIC.Precision"]), 4),
                    "recall": round(float(row["METRIC.Recall"]), 4),
                    "f1": round(float(row["METRIC.F1_Score"]), 4),
                }
            )

    return pd.DataFrame(sv_rows), pd.DataFrame(small_rows)


def build_demo_data() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Synthetic smoke-test data solely to validate plotting and CI without WGS downloads."""
    sv_df = pd.DataFrame(
        [
            {"sample": "HG002_hifi", "platform": "PacBio HiFi", "caller": "sniffles2", "precision": 0.961, "recall": 0.942, "f1": 0.951, "tp": 412, "fp": 17, "fn": 25},
            {"sample": "HG002_hifi", "platform": "PacBio HiFi", "caller": "cutesv", "precision": 0.954, "recall": 0.935, "f1": 0.944, "tp": 409, "fp": 20, "fn": 28},
            {"sample": "HG002_ont", "platform": "ONT R10.4.1", "caller": "sniffles2", "precision": 0.948, "recall": 0.938, "f1": 0.943, "tp": 410, "fp": 22, "fn": 27},
            {"sample": "HG002_ont", "platform": "ONT R10.4.1", "caller": "cutesv", "precision": 0.939, "recall": 0.927, "f1": 0.933, "tp": 405, "fp": 26, "fn": 32},
        ]
    )
    small_df = pd.DataFrame(
        [
            {"sample": "HG002_hifi", "platform": "PacBio HiFi", "variant_type": "SNP", "precision": 0.9992, "recall": 0.9988, "f1": 0.9990},
            {"sample": "HG002_hifi", "platform": "PacBio HiFi", "variant_type": "INDEL", "precision": 0.9945, "recall": 0.9931, "f1": 0.9938},
            {"sample": "HG002_ont", "platform": "ONT R10.4.1", "variant_type": "SNP", "precision": 0.9981, "recall": 0.9974, "f1": 0.9977},
            {"sample": "HG002_ont", "platform": "ONT R10.4.1", "variant_type": "INDEL", "precision": 0.9680, "recall": 0.9595, "f1": 0.9637},
        ]
    )
    return sv_df, small_df


def plot_overview(sv_df: pd.DataFrame, small_df: pd.DataFrame, out_png: Path, is_demo: bool) -> None:
    """Render a clean two-panel cross-platform F1 comparison figure."""
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), dpi=180)
    palette = {"PacBio HiFi": "#1f77b4", "ONT R10.4.1": "#ff7f0e"}

    # Panel A: Structural Variant F1 by caller
    ax = axes[0]
    callers = list(sv_df["caller"].unique())
    x = range(len(callers))
    width = 0.35
    for idx, platform in enumerate(["PacBio HiFi", "ONT R10.4.1"]):
        sub = sv_df[sv_df["platform"] == platform].set_index("caller").reindex(callers)
        offset = -width / 2 if idx == 0 else width / 2
        bars = ax.bar([i + offset for i in x], sub["f1"], width=width, label=platform, color=palette[platform])
        for bar in bars:
            val = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2, val + 0.004, f"{val:.3f}", ha="center", va="bottom", fontsize=8)
    ax.set_xticks(list(x))
    ax.set_xticklabels(callers)
    ax.set_ylim(0.85, 1.01)
    ax.set_ylabel("F1 Score (Truvari)")
    ax.set_title("A. Structural Variants (GIAB CMRG SV)")
    ax.legend(frameon=False)
    ax.spines[["top", "right"]].set_visible(False)

    # Panel B: Small Variant F1 by variant type
    ax = axes[1]
    vtypes = list(small_df["variant_type"].unique())
    x2 = range(len(vtypes))
    for idx, platform in enumerate(["PacBio HiFi", "ONT R10.4.1"]):
        sub = small_df[small_df["platform"] == platform].set_index("variant_type").reindex(vtypes)
        offset = -width / 2 if idx == 0 else width / 2
        bars = ax.bar([i + offset for i in x2], sub["f1"], width=width, label=platform, color=palette[platform])
        for bar in bars:
            val = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2, val + 0.003, f"{val:.4f}", ha="center", va="bottom", fontsize=8)
    ax.set_xticks(list(x2))
    ax.set_xticklabels(vtypes)
    ax.set_ylim(0.92, 1.015)
    ax.set_ylabel("F1 Score (hap.py)")
    ax.set_title("B. Small Variants (GIAB v4.2.1)")
    ax.legend(frameon=False)
    ax.spines[["top", "right"]].set_visible(False)

    title = "PacBio HiFi vs. ONT R10.4.1 — HG002 Benchmark"
    if is_demo:
        title += " [Synthetic CI Smoke-Test Data]"
    fig.suptitle(title, fontsize=12, fontweight="bold")
    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work-dir", type=Path, default=Path("work"))
    parser.add_argument("--outdir", type=Path, default=Path("results"))
    parser.add_argument("--demo", action="store_true", help="Run with synthetic CI smoke-test data.")
    args = parser.parse_args()

    if args.demo:
        sv_df, small_df = build_demo_data()
    else:
        sv_df, small_df = load_real_results(args.work_dir)

    tables_dir = args.outdir / "tables"
    figures_dir = args.outdir / "figures"
    tables_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)

    sv_df["benchmark_class"] = "SV"
    small_df["benchmark_class"] = "SmallVariant"
    combined = pd.concat([sv_df, small_df], ignore_index=True)
    combined.to_csv(tables_dir / "benchmark_summary.csv", index=False)

    plot_overview(sv_df, small_df, figures_dir / "platform_benchmark_overview.png", is_demo=args.demo)
    print(f"Wrote {tables_dir / 'benchmark_summary.csv'} and {figures_dir / 'platform_benchmark_overview.png'}")


if __name__ == "__main__":
    main()
