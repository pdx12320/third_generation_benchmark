#!/usr/bin/env python3
"""Fit transparent gene-clustered models of structure-associated disagreement."""

import argparse
import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

from benchmark_utils import install_idempotently, make_tmp_path, open_text


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--features", required=True, type=Path)
    p.add_argument("--disagreement", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--report", required=True, type=Path)
    p.add_argument("--tmp-dir", required=True, type=Path)
    return p.parse_args(argv)


def number(value):
    if value in ("", "NA", "nan", "NaN", "."):
        return None
    result = float(value)
    return result if math.isfinite(result) else None


def load_features(path):
    features = {}
    with open_text(path, "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            features[row["canonical_transcript_id"]] = {
                "gene_id": row["gene_id"],
                "log_transcript_length": math.log(max(float(row["transcript_length"]), 1.0)),
                "exon_count": float(row["exon_count"]),
                "log_gene_isoform_count": math.log(max(float(row["gene_isoform_count"]), 1.0)),
                "unique_junction_fraction": number(row["unique_junction_fraction"]),
                "maximum_exon_chain_similarity_with_sibling": number(row["maximum_exon_chain_similarity_with_sibling"]),
                "single_exon_transcript": 1.0 if row["single_exon_transcript"] == "yes" else 0.0,
            }
    return features


def categories(path):
    studies, pairs = set(), set()
    with open_text(path, "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            studies.add(row["study_id"])
            pairs.add("{}_vs_{}".format(row["tool_a"], row["tool_b"]))
    return sorted(studies), sorted(pairs)


def design_names(model, studies, pairs):
    names = ["intercept", "log_transcript_length", "exon_count", "log_gene_isoform_count",
             "unique_junction_fraction", "unique_junction_fraction_missing",
             "maximum_exon_chain_similarity_with_sibling", "sibling_similarity_missing",
             "single_exon_transcript"]
    names.extend("study[{}]".format(x) for x in studies[1:])
    names.extend("tool_pair[{}]".format(x) for x in pairs[1:])
    if model == "structure_plus_abundance":
        names.extend(["log1p_mean_cpm", "abundance_low_lt1", "abundance_medium_1_to_lt10", "abundance_high_ge10"])
    return names


def design(row, feature, model, studies, pairs):
    unique = feature["unique_junction_fraction"]
    similarity = feature["maximum_exon_chain_similarity_with_sibling"]
    values = [
        1.0, feature["log_transcript_length"], feature["exon_count"], feature["log_gene_isoform_count"],
        0.0 if unique is None else unique, 1.0 if unique is None else 0.0,
        0.0 if similarity is None else similarity, 1.0 if similarity is None else 0.0,
        feature["single_exon_transcript"],
    ]
    values.extend(1.0 if row["study_id"] == x else 0.0 for x in studies[1:])
    pair = "{}_vs_{}".format(row["tool_a"], row["tool_b"])
    values.extend(1.0 if pair == x else 0.0 for x in pairs[1:])
    if model == "structure_plus_abundance":
        abundance = float(row["mean_cpm"])
        values.extend([
            math.log1p(abundance),
            1.0 if 0 < abundance < 1 else 0.0,
            1.0 if 1 <= abundance < 10 else 0.0,
            1.0 if abundance >= 10 else 0.0,
        ])
    return np.asarray(values, dtype=float)


def first_pass(path, features, model, studies, pairs):
    names = design_names(model, studies, pairs)
    xtx = np.zeros((len(names), len(names)), dtype=float)
    xty = np.zeros(len(names), dtype=float)
    n = missing = 0
    clusters = set()
    with open_text(path, "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            feature = features.get(row["canonical_transcript_id"])
            if feature is None or not row["gene_id"]:
                missing += 1
                continue
            y = float(row["absolute_log2_abundance_difference"])
            x = design(row, feature, model, studies, pairs)
            xtx += np.outer(x, x)
            xty += x * y
            n += 1
            clusters.add(row["gene_id"])
    if n <= len(names):
        raise ValueError("Insufficient rows for {}: {}".format(model, n))
    beta = np.linalg.pinv(xtx).dot(xty)
    return names, xtx, beta, n, missing, len(clusters)


def clustered_covariance(path, features, model, studies, pairs, xtx, beta, n, cluster_count):
    scores = defaultdict(lambda: np.zeros(len(beta), dtype=float))
    sse = 0.0
    with open_text(path, "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            feature = features.get(row["canonical_transcript_id"])
            if feature is None or not row["gene_id"]:
                continue
            x = design(row, feature, model, studies, pairs)
            residual = float(row["absolute_log2_abundance_difference"]) - float(x.dot(beta))
            scores[row["gene_id"]] += x * residual
            sse += residual * residual
    meat = np.zeros_like(xtx)
    for score in scores.values():
        meat += np.outer(score, score)
    bread = np.linalg.pinv(xtx)
    p = len(beta)
    correction = 1.0
    if cluster_count > 1 and n > p:
        correction = (cluster_count / float(cluster_count - 1)) * ((n - 1) / float(n - p))
    covariance = correction * bread.dot(meat).dot(bread)
    se = np.sqrt(np.maximum(np.diag(covariance), 0.0))
    rmse = math.sqrt(sse / n)
    return se, rmse


def write_install(path, text, tmp_dir):
    tmp = make_tmp_path(path, tmp_dir)
    try:
        with tmp.open("wt", encoding="utf-8", newline="") as handle:
            handle.write(text)
        return install_idempotently(tmp, path)
    finally:
        if tmp.exists():
            tmp.unlink()


def main(argv=None):
    args = parse_args(argv)
    features = load_features(args.features)
    studies, pairs = categories(args.disagreement)
    output = ["model\toutcome\tterm\testimate\tcluster_robust_se\tci95_low\tci95_high\tn_rows\tn_gene_clusters\tmissing_rows\trmse\tnotes\n"]
    report_models = []
    for model in ("structure_only", "structure_plus_abundance"):
        names, xtx, beta, n, missing, clusters = first_pass(args.disagreement, features, model, studies, pairs)
        se, rmse = clustered_covariance(args.disagreement, features, model, studies, pairs, xtx, beta, n, clusters)
        for name, estimate, stderr in zip(names, beta, se):
            output.append("{}\tabsolute_pairwise_log2_cpm_difference\t{}\t{:.10g}\t{:.10g}\t{:.10g}\t{:.10g}\t{}\t{}\t{}\t{:.10g}\tGene-clustered sandwich covariance; study and tool-pair fixed effects.\n".format(
                model, name, estimate, stderr, estimate - 1.96 * stderr, estimate + 1.96 * stderr,
                n, clusters, missing, rmse))
        report_models.append((model, n, clusters, missing, rmse))
    table_state = write_install(args.output, "".join(output), args.tmp_dir)
    report = """# Structure-associated cross-tool disagreement

## Scope

The outcome is absolute pairwise log2 CPM difference, not quantification error. No claim is made that a structural feature makes a tool more accurate. The biological samples lack transcript-level truth.

## Models

Two prespecified linear models were fitted: (A) structure-only and (B) structure plus mean cross-tool abundance. Both include study and tool-pair fixed effects. Standard errors use a gene-clustered sandwich covariance so repeated samples/tool pairs and sibling isoforms are not treated as independent.

Missing coordinate features were not silently set to observed zero: single-exon junction fraction and no-sibling similarity use explicit missing indicators alongside zero-valued placeholders. Model summaries: {summaries}.

## Interpretation

Effect direction and 95% cluster-robust intervals are reported in the output table. Comparison of structure-only with abundance-adjusted estimates is essential because low abundance is a major confounder. These are associations with disagreement, not accuracy effects.
""".format(summaries="; ".join("{}: n={}, genes={}, missing={}, RMSE={:.4g}".format(*x) for x in report_models))
    report_state = write_install(args.report, report, args.tmp_dir)
    print("{}\t{}".format(table_state, args.output.resolve()))
    print("{}\t{}".format(report_state, args.report.resolve()))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print("ERROR: {}".format(exc), file=sys.stderr)
        sys.exit(1)
