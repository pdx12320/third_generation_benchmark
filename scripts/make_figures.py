#!/usr/bin/env python3
"""Create readable PDF/PNG QC and concordance figures from validated tables."""

import argparse
import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from benchmark_utils import install_idempotently, open_text


TOOLS = ["bambu", "flair", "isoquant"]
COLORS = {"bambu": "#4C78A8", "flair": "#F58518", "isoquant": "#54A24B"}


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bam-qc", required=True, type=Path)
    p.add_argument("--completion", required=True, type=Path)
    p.add_argument("--pairwise", required=True, type=Path)
    p.add_argument("--disagreement", required=True, type=Path)
    p.add_argument("--features", required=True, type=Path)
    p.add_argument("--output-dir", required=True, type=Path)
    p.add_argument("--tmp-dir", required=True, type=Path)
    p.add_argument("--max-scatter-points", type=int, default=50000)
    return p.parse_args(argv)


def save(fig, output_dir, tmp_dir, stem):
    fig.tight_layout()
    for suffix in ("pdf", "png"):
        path = output_dir / (stem + "." + suffix)
        tmp = tmp_dir / (stem + ".tmp." + str(__import__("os").getpid()) + "." + suffix)
        metadata = {"CreationDate": None, "ModDate": None} if suffix == "pdf" else None
        fig.savefig(str(tmp), format=suffix, dpi=180, bbox_inches="tight", metadata=metadata)
        install_idempotently(tmp, path)
    plt.close(fig)


def bam_qc(args):
    rows = list(csv.DictReader(args.bam_qc.open("rt", encoding="utf-8"), delimiter="\t"))
    labels = [x["accession"] for x in rows]
    primary = np.asarray([float(x["primary_mapped_alignments"]) for x in rows]) / 1e6
    supplementary = np.asarray([float(x["supplementary_alignments"]) for x in rows]) / 1e6
    unmapped = np.asarray([float(x["unmapped_primary_alignments"]) for x in rows]) / 1e6
    fig, ax = plt.subplots(figsize=(11, 5))
    x = np.arange(len(rows))
    ax.bar(x, primary, label="primary mapped", color="#4C78A8")
    ax.bar(x, supplementary, bottom=primary, label="supplementary", color="#F58518")
    ax.bar(x, unmapped, bottom=primary + supplementary, label="unmapped primary", color="#E45756")
    ax.set_xticks(x); ax.set_xticklabels(labels, rotation=70, ha="right", fontsize=7)
    ax.set_ylabel("Alignments (millions)"); ax.set_title("BAM alignment overview")
    ax.legend(frameon=False)
    save(fig, args.output_dir, args.tmp_dir, "bam_qc_overview")


def completion_figure(args):
    rows = list(csv.DictReader(args.completion.open("rt", encoding="utf-8"), delimiter="\t"))
    samples = []
    for row in rows:
        key = "{}:{}".format(row["study_id"], row["sample_id"])
        if key not in samples:
            samples.append(key)
    matrix = np.zeros((len(samples), len(TOOLS)))
    status_value = {"missing": 0, "partial": 0.5, "invalid": -1, "complete": 1}
    for row in rows:
        i = samples.index("{}:{}".format(row["study_id"], row["sample_id"]))
        j = TOOLS.index(row["tool"])
        matrix[i, j] = status_value.get(row["status"], -1)
    fig, ax = plt.subplots(figsize=(5, max(5, len(samples) * 0.28)))
    ax.imshow(matrix, aspect="auto", vmin=-1, vmax=1, cmap="RdYlGn")
    ax.set_xticks(range(3)); ax.set_xticklabels(TOOLS)
    ax.set_yticks(range(len(samples))); ax.set_yticklabels(samples, fontsize=7)
    ax.set_title("Sample × tool computational completion")
    save(fig, args.output_dir, args.tmp_dir, "sample_tool_completion")


def load_overall_pairwise(path):
    rows = []
    with path.open("rt", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["analysis_level"] == "transcript" and row["pseudocount_method"] == "fixed_0.1_cpm":
                rows.append(row)
    return rows


def pairwise_figures(args):
    rows = load_overall_pairwise(args.pairwise)
    detected = defaultdict(list)
    corr = defaultdict(list)
    iso = defaultdict(list)
    for row in rows:
        detected[row["tool_a"]].append(float(row["detected_a"]))
        detected[row["tool_b"]].append(float(row["detected_b"]))
        if row["spearman_log1p_cpm"] != "NA":
            corr[(row["tool_a"], row["tool_b"])].append(float(row["spearman_log1p_cpm"]))
        if row["isoform_fraction_spearman"] != "NA":
            iso[(row["tool_a"], row["tool_b"])].append(float(row["isoform_fraction_spearman"]))
    fig, ax = plt.subplots(figsize=(6, 4))
    values = [np.median(detected[x]) if detected[x] else 0 for x in TOOLS]
    ax.bar(TOOLS, values, color=[COLORS[x] for x in TOOLS])
    ax.set_ylabel("Median detected transcripts"); ax.set_title("Detected primary-universe transcripts")
    save(fig, args.output_dir, args.tmp_dir, "detected_transcripts_by_tool")
    matrix = np.eye(3)
    for (left, right), values in corr.items():
        i, j = TOOLS.index(left), TOOLS.index(right)
        matrix[i, j] = matrix[j, i] = np.median(values)
    fig, ax = plt.subplots(figsize=(5, 4))
    image = ax.imshow(matrix, vmin=0, vmax=1, cmap="viridis")
    ax.set_xticks(range(3)); ax.set_xticklabels(TOOLS)
    ax.set_yticks(range(3)); ax.set_yticklabels(TOOLS)
    for i in range(3):
        for j in range(3):
            ax.text(j, i, "{:.2f}".format(matrix[i, j]), ha="center", va="center", color="white" if matrix[i, j] < .6 else "black")
    ax.set_title("Median pairwise Spearman (log1p CPM)"); fig.colorbar(image, ax=ax)
    save(fig, args.output_dir, args.tmp_dir, "pairwise_spearman_heatmap")
    labels, distributions = [], []
    for pair in sorted(iso):
        labels.append("{}–{}".format(*pair)); distributions.append(iso[pair])
    fig, ax = plt.subplots(figsize=(7, 4))
    if distributions:
        ax.boxplot(distributions, labels=labels, showfliers=False)
    ax.set_ylabel("Isoform-fraction Spearman"); ax.set_title("Within-gene isoform-fraction concordance")
    save(fig, args.output_dir, args.tmp_dir, "isoform_fraction_concordance")


def disagreement_figures(args):
    scatter_x, scatter_y = [], []
    aggregate = defaultdict(lambda: defaultdict(list))
    feature_values = {}
    with open_text(args.features, "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            feature_values[row["canonical_transcript_id"]] = (
                float(row["transcript_length"]), float(row["exon_count"]),
                float(row["gene_isoform_count"]), None if row["unique_junction_fraction"] == "NA" else float(row["unique_junction_fraction"]),
            )
    with open_text(args.disagreement, "rt") as handle:
        for row_number, row in enumerate(csv.DictReader(handle, delimiter="\t")):
            y = float(row["absolute_log2_abundance_difference"])
            if len(scatter_x) < args.max_scatter_points:
                scatter_x.append(math.log10(float(row["cpm_a"]) + 0.1))
                scatter_y.append(math.log10(float(row["cpm_b"]) + 0.1))
            features = feature_values.get(row["canonical_transcript_id"])
            if not features:
                continue
            length, exons, isoforms, unique = features
            aggregate["transcript_length"][int(math.log10(max(length, 1)) * 4) / 4.0].append(y)
            aggregate["exon_count"][min(int(exons), 20)].append(y)
            aggregate["gene_isoform_count"][min(int(isoforms), 30)].append(y)
            if unique is not None:
                aggregate["unique_junction_fraction"][round(unique, 1)].append(y)
    fig, ax = plt.subplots(figsize=(5, 5))
    ax.scatter(scatter_x, scatter_y, s=2, alpha=0.15, rasterized=True)
    lo = min(scatter_x + scatter_y); hi = max(scatter_x + scatter_y)
    ax.plot([lo, hi], [lo, hi], linestyle="--", color="black", linewidth=1)
    ax.set_xlabel("log10(CPM tool A + 0.1)"); ax.set_ylabel("log10(CPM tool B + 0.1)")
    ax.set_title("Pairwise log-abundance sample")
    save(fig, args.output_dir, args.tmp_dir, "pairwise_log_abundance_scatter")
    stems = {
        "transcript_length": "disagreement_vs_transcript_length",
        "exon_count": "disagreement_vs_exon_count",
        "gene_isoform_count": "disagreement_vs_gene_isoform_count",
        "unique_junction_fraction": "disagreement_vs_unique_junction_fraction",
    }
    xlabels = {
        "transcript_length": "log10 transcript length bin",
        "exon_count": "Exon count (20 = 20+)",
        "gene_isoform_count": "Gene isoform count (30 = 30+)",
        "unique_junction_fraction": "Unique junction fraction",
    }
    for feature, stem in stems.items():
        keys = sorted(aggregate[feature])
        medians = [np.median(aggregate[feature][x]) for x in keys]
        fig, ax = plt.subplots(figsize=(6, 4))
        ax.plot(keys, medians, marker="o", linewidth=1)
        ax.set_xlabel(xlabels[feature]); ax.set_ylabel("Median absolute log2 CPM difference")
        ax.set_title("Structure-associated disagreement (descriptive)")
        save(fig, args.output_dir, args.tmp_dir, stem)
    fig, ax = plt.subplots(figsize=(7, 2.5))
    ax.axis("off")
    ax.text(0.5, 0.5, "Replicate stability not estimable:\nlocal replicate identifiers are blank.",
            ha="center", va="center", fontsize=12)
    save(fig, args.output_dir, args.tmp_dir, "replicate_stability_by_tool")


def main(argv=None):
    args = parse_args(argv)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    args.tmp_dir.mkdir(parents=True, exist_ok=True)
    bam_qc(args)
    completion_figure(args)
    pairwise_figures(args)
    disagreement_figures(args)
    print("figures_created\t{}".format(11 * 2))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print("ERROR: {}".format(exc), file=sys.stderr)
        sys.exit(1)
