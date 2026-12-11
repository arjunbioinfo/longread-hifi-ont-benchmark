#!/usr/bin/env python3
"""Parse real GIAB HG002 HiFi & ONT outputs (QC, SVs, Truvari, 5mC) and render figures."""

from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def parse_samtools_stats(path: Path) -> dict[str, float]:
    metrics: dict[str, float] = {}
    for line in path.read_text().splitlines():
        if not line.startswith("SN\t"):
            continue
        parts = line.split("\t")
        if len(parts) < 3:
            continue
        key = parts[1].rstrip(":")
        try:
            metrics[key] = float(parts[2])
        except ValueError:
            pass
    return metrics


def parse_mosdepth_mean(path: Path, chrom: str) -> float:
    df = pd.read_csv(path, sep="\t")
    for target in (f"{chrom}_region", "total_region", chrom, "total"):
        row = df[df["chrom"] == target]
        if not row.empty:
            return float(row["mean"].iloc[0])
    return 0.0


def count_sv_types(vcf_path: Path) -> dict[str, int]:
    counts = {"DEL": 0, "INS": 0, "OTHER": 0, "TOTAL": 0}
    opener = gzip.open if str(vcf_path).endswith(".gz") else open
    with opener(vcf_path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 8:
                continue
            if fields[6] not in ("PASS", "."):
                continue
            info = fields[7]
            svtype = "OTHER"
            for item in info.split(";"):
                if item.startswith("SVTYPE="):
                    val = item.split("=", 1)[1]
                    svtype = val if val in ("DEL", "INS") else "OTHER"
                    break
            counts[svtype] += 1
            counts["TOTAL"] += 1
    return counts


def load_cpg_bedmethyl(path: Path, min_cov: int) -> pd.DataFrame:
    if not path.exists() or path.stat().st_size == 0:
        return pd.DataFrame(columns=["chrom", "start", "pct_mod"])
    cols = ["chrom", "start", "end", "mod", "score", "strand", "tstart", "tend", "rgb", "cov", "pct_mod"]
    df = pd.read_csv(path, sep="\t", header=None, usecols=range(11), names=cols)
    df = df[(df["mod"] == "m") & (df["cov"] >= min_cov)][["chrom", "start", "pct_mod"]].copy()
    return df


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work-dir", type=Path, default=None)
    parser.add_argument("--from-tables", type=Path, default=None, help="Re-render figure directly from existing results/tables CSVs.")
    parser.add_argument("--outdir", type=Path, default=Path("results"))
    parser.add_argument("--region", type=str, default="chr20:10000000-20000000")
    parser.add_argument("--min-cov", type=int, default=10)
    args = parser.parse_args()

    chrom = args.region.split(":")[0]
    tables_dir = args.outdir / "tables"
    figures_dir = args.outdir / "figures"
    tables_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)

    if args.from_tables is not None:
        qc_df = pd.read_csv(args.from_tables / "hg002_platform_qc.csv")
        sv_df = pd.read_csv(args.from_tables / "hg002_sv_concordance.csv")
        hifi_meth = pd.DataFrame(columns=["chrom", "start", "pct_mod"])
        ont_meth = pd.DataFrame(columns=["chrom", "start", "pct_mod"])
        merged_meth = pd.DataFrame(columns=["chrom", "start", "hifi_pct", "ont_pct"])
        r_val, rmse_val = float("nan"), float("nan")
    else:
        if args.work_dir is None:
            raise SystemExit("Provide either --work-dir or --from-tables")
        # 1. QC Summary Table (in-region depth from mosdepth --by region.bed)
        qc_rows = []
        for sample, label in (("HG002_hifi", "PacBio HiFi"), ("HG002_ont", "ONT R10.4.1")):
            st = parse_samtools_stats(args.work_dir / "qc" / f"{sample}.samtools.stats.txt")
            depth = parse_mosdepth_mean(args.work_dir / "qc" / f"{sample}.mosdepth.summary.txt", chrom)
            qc_rows.append(
                {
                    "sample": sample,
                    "platform": label,
                    "region": args.region,
                    "reads_mapped": int(st.get("reads mapped", 0)),
                    "avg_read_length_bp": round(st.get("average length", 0.0), 1),
                    "max_read_length_bp": int(st.get("maximum length", 0)),
                    "avg_base_quality": round(st.get("average quality", 0.0), 1),
                    "mean_depth_x": round(depth, 2),
                }
            )
        qc_df = pd.DataFrame(qc_rows)
        qc_df.to_csv(tables_dir / "hg002_platform_qc.csv", index=False)

        # 2. Structural Variant Counts + Truvari Concordance
        sv_rows = []
        for sample, label in (("HG002_hifi", "PacBio HiFi"), ("HG002_ont", "ONT R10.4.1")):
            for caller in ("sniffles2", "cutesv"):
                vcf = args.work_dir / "sv" / f"{sample}_{caller}.vcf.gz"
                c = count_sv_types(vcf) if vcf.exists() else {"DEL": 0, "INS": 0, "OTHER": 0, "TOTAL": 0}
                truvari_json = args.work_dir / "truvari" / f"{sample}_{caller}_vs_hifi_sniffles2" / "summary.json"
                prec = rec = f1 = float("nan")
                if sample == "HG002_hifi" and caller == "sniffles2":
                    prec = rec = f1 = 1.0
                elif truvari_json.exists():
                    td = json.loads(truvari_json.read_text())
                    prec = round(float(td.get("precision", 0.0)), 4)
                    rec = round(float(td.get("recall", 0.0)), 4)
                    f1 = round(float(td.get("f1", 0.0)), 4)
                sv_rows.append(
                    {
                        "sample": sample,
                        "platform": label,
                        "caller": caller,
                        "del_count": c["DEL"],
                        "ins_count": c["INS"],
                        "other_count": c["OTHER"],
                        "total_svs": c["TOTAL"],
                        "truvari_precision_vs_hifi_sniffles2": prec,
                        "truvari_recall_vs_hifi_sniffles2": rec,
                        "truvari_f1_vs_hifi_sniffles2": f1,
                    }
                )
        sv_df = pd.DataFrame(sv_rows)
        sv_df.to_csv(tables_dir / "hg002_sv_concordance.csv", index=False)
        sv_df.to_csv(tables_dir / "benchmark_summary.csv", index=False)

        # 3. Native 5mC CpG Methylation Concordance
        hifi_meth = load_cpg_bedmethyl(args.work_dir / "meth" / "HG002_hifi.cpg_5mc.bedMethyl", args.min_cov)
        ont_meth = load_cpg_bedmethyl(args.work_dir / "meth" / "HG002_ont.cpg_5mc.bedMethyl", args.min_cov)
        merged_meth = pd.merge(
            hifi_meth.rename(columns={"pct_mod": "hifi_pct"}),
            ont_meth.rename(columns={"pct_mod": "ont_pct"}),
            on=["chrom", "start"],
            how="inner",
        )
        if len(merged_meth) > 1:
            r_val = float(merged_meth["hifi_pct"].corr(merged_meth["ont_pct"]))
            rmse_val = float(np.sqrt(np.mean((merged_meth["hifi_pct"] - merged_meth["ont_pct"]) ** 2)))
        else:
            r_val, rmse_val = float("nan"), float("nan")

        meth_summary = pd.DataFrame(
            [
                {
                    "region": args.region,
                    "min_coverage": args.min_cov,
                    "n_hifi_cpgs": len(hifi_meth),
                    "n_ont_cpgs": len(ont_meth),
                    "n_shared_cpgs": len(merged_meth),
                    "pearson_r": round(r_val, 4) if not np.isnan(r_val) else None,
                    "rmse_pct": round(rmse_val, 2) if not np.isnan(rmse_val) else None,
                }
            ]
        )
        meth_summary.to_csv(tables_dir / "hg002_cpg_methylation.csv", index=False)

    # 4. Three-Panel Publication Figure
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8), dpi=180)
    palette = {"PacBio HiFi": "#1f77b4", "ONT R10.4.1": "#ff7f0e"}

    # Panel A: Read Length, Base Quality & In-Region Depth
    ax = axes[0]
    platforms = qc_df["platform"].tolist()
    x = np.arange(len(platforms))
    bars = ax.bar(x, qc_df["avg_read_length_bp"] / 1000.0, color=[palette[p] for p in platforms], width=0.52)
    for bar, (_, row) in zip(bars, qc_df.iterrows()):
        h = bar.get_height()
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            h + 0.4,
            f"{h:.1f} kb\n(Q{row['avg_base_quality']:.1f}, {row['mean_depth_x']:.1f}×)",
            ha="center",
            va="bottom",
            fontsize=8.5,
        )
    ax.set_xticks(x)
    ax.set_xticklabels(platforms)
    ax.set_ylabel("Mean Read Length (kb)")
    ax.set_ylim(0, max(qc_df["avg_read_length_bp"].max() / 1000.0 * 1.38, 5.0))
    ax.set_title("A. Read Length, Quality & In-Region Depth")
    ax.spines[["top", "right"]].set_visible(False)

    # Panel B: Structural Variants (DEL & INS) + Truvari F1
    ax = axes[1]
    labels = [f"{r['platform']}\n({r['caller']})" for _, r in sv_df.iterrows()]
    xb = np.arange(len(labels))
    ax.bar(xb, sv_df["del_count"], label="DEL", color="#2b5c8f", width=0.55)
    ax.bar(xb, sv_df["ins_count"], bottom=sv_df["del_count"], label="INS", color="#e07a5f", width=0.55)
    for idx, row in sv_df.iterrows():
        tot = row["del_count"] + row["ins_count"]
        if idx == 0:
            f1_txt = "\n(ref set)"
        elif pd.notna(row["truvari_f1_vs_hifi_sniffles2"]):
            f1_txt = f"\nF1={row['truvari_f1_vs_hifi_sniffles2']:.3f}"
        else:
            f1_txt = ""
        ax.text(idx, tot + max(tot * 0.03, 1), f"{tot}{f1_txt}", ha="center", va="bottom", fontsize=8)
    ax.set_xticks(xb)
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel("PASS SVs (≥50 bp)")
    ax.set_ylim(0, max((sv_df["del_count"] + sv_df["ins_count"]).max() * 1.32, 10))
    ax.set_title("B. Structural Variants & Truvari Concordance")
    ax.legend(frameon=False, loc="upper right")
    ax.spines[["top", "right"]].set_visible(False)

    # Panel C: Native 5mC CpG Methylation (Cross-platform Hexbin OR Single-Platform Bimodal Profile)
    ax = axes[2]
    if len(merged_meth) >= 10:
        hb = ax.hexbin(
            merged_meth["hifi_pct"],
            merged_meth["ont_pct"],
            gridsize=30,
            cmap="viridis",
            mincnt=1,
            bins="log",
        )
        fig.colorbar(hb, ax=ax, label="log10(CpG count)")
        ax.plot([0, 100], [0, 100], "--", color="red", linewidth=1, alpha=0.7)
        ax.text(
            0.04,
            0.94,
            f"n = {len(merged_meth):,} CpGs (≥{args.min_cov}×)\nPearson r = {r_val:.3f}\nRMSE = {rmse_val:.1f}%",
            transform=ax.transAxes,
            va="top",
            fontsize=8.5,
            bbox={"boxstyle": "round,pad=0.3", "facecolor": "white", "alpha": 0.85, "edgecolor": "#ccc"},
        )
        ax.set_xlim(0, 100)
        ax.set_ylim(0, 100)
        ax.set_xlabel("PacBio HiFi 5mC (%)")
        ax.set_ylabel("ONT R10.4.1 5mC (%)")
        ax.set_title("C. Native 5mC CpG Concordance")
    elif len(ont_meth) >= 10 or len(hifi_meth) >= 10:
        active_df = ont_meth if len(ont_meth) >= len(hifi_meth) else hifi_meth
        active_label = "ONT R10.4.1" if len(ont_meth) >= len(hifi_meth) else "PacBio HiFi"
        ax.hist(active_df["pct_mod"], bins=25, range=(0, 100), color=palette[active_label], edgecolor="white", alpha=0.88)
        hypo = float((active_df["pct_mod"] < 20).mean() * 100)
        hyper = float((active_df["pct_mod"] > 80).mean() * 100)
        ax.text(
            0.04,
            0.94,
            f"{active_label} native 5mC\nn = {len(active_df):,} CpGs (≥{args.min_cov}×)\n<20% (hypo): {hypo:.1f}%\n>80% (hyper): {hyper:.1f}%",
            transform=ax.transAxes,
            va="top",
            fontsize=8.5,
            bbox={"boxstyle": "round,pad=0.3", "facecolor": "white", "alpha": 0.85, "edgecolor": "#ccc"},
        )
        ax.set_xlim(0, 100)
        ax.set_xlabel("CpG 5mC Methylation (%)")
        ax.set_ylabel("CpG Site Count")
        ax.set_title(f"C. Native 5mC Profile ({active_label})")
    else:
        # Plot real Truvari Precision, Recall, and F1 comparison across callsets
        comp = sv_df.iloc[1:].reset_index(drop=True)
        xc = np.arange(len(comp))
        w = 0.25
        ax.bar(xc - w, comp["truvari_precision_vs_hifi_sniffles2"], width=w, label="Precision", color="#1f77b4")
        ax.bar(xc, comp["truvari_recall_vs_hifi_sniffles2"], width=w, label="Recall", color="#ff7f0e")
        ax.bar(xc + w, comp["truvari_f1_vs_hifi_sniffles2"], width=w, label="F1", color="#2ca02c")
        for i, row in comp.iterrows():
            ax.text(i + w, row["truvari_f1_vs_hifi_sniffles2"] + 0.008, f"{row['truvari_f1_vs_hifi_sniffles2']:.3f}", ha="center", va="bottom", fontsize=8)
        ax.set_xticks(xc)
        ax.set_xticklabels([f"{r['platform']}\n({r['caller']})" for _, r in comp.iterrows()], fontsize=8)
        ax.set_ylim(0.80, 1.03)
        ax.set_ylabel("Truvari Score (vs. HiFi Sniffles2)")
        ax.set_title("C. Cross-Platform SV Precision / Recall / F1")
        ax.legend(frameon=False, loc="lower right")
    ax.spines[["top", "right"]].set_visible(False)

    fig.suptitle(f"GIAB HG002 Real Data Benchmark ({args.region}) — PacBio HiFi vs. ONT R10.4.1", fontsize=12.5, fontweight="bold")
    fig.tight_layout()
    out_png = figures_dir / "platform_benchmark_overview.png"
    fig.savefig(out_png, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved real HG002 benchmark tables and figure to {args.outdir}")


if __name__ == "__main__":
    main()
