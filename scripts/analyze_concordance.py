#!/usr/bin/env python3
"""Analyze cross-tool concordance on primary known, unambiguous transcript mappings."""

import argparse
import csv
import itertools
import math
import statistics
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import pearsonr, spearmanr

from benchmark_utils import deterministic_gzip_text, install_idempotently, make_tmp_path, open_text, tsv_writer


PAIR_COLUMNS = [
    "study_id", "dataset_id", "sample_id", "tool_a", "tool_b", "analysis_level",
    "abundance_bin", "pseudocount_method", "pseudocount_cpm", "common_transcript_universe",
    "transcripts_compared", "detected_a", "detected_b", "detected_both",
    "zero_nonzero_disagreement", "spearman_log1p_cpm", "pearson_log1p_cpm",
    "median_absolute_log2_difference", "mean_absolute_log2_difference",
    "gene_spearman_log1p_cpm", "gene_pearson_log1p_cpm",
    "isoform_fraction_spearman", "mean_gene_js_divergence",
]
DISAGREEMENT_COLUMNS = [
    "study_id", "dataset_id", "sample_id", "tool_a", "tool_b",
    "canonical_transcript_id", "gene_id", "cpm_a", "cpm_b", "mean_cpm",
    "signed_log2_abundance_difference", "absolute_log2_abundance_difference",
    "zero_nonzero_disagreement", "across_tool_log2_cpm_sd", "pseudocount_cpm",
]


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mapping", required=True, type=Path)
    p.add_argument("--sample-manifest", required=True, type=Path)
    p.add_argument("--bambu-root", required=True, type=Path)
    p.add_argument("--flair-root", required=True, type=Path)
    p.add_argument("--isoquant-root", required=True, type=Path)
    p.add_argument("--pairwise-output", required=True, type=Path)
    p.add_argument("--disagreement-output", required=True, type=Path)
    p.add_argument("--replicate-output", required=True, type=Path)
    p.add_argument("--report", required=True, type=Path)
    p.add_argument("--tmp-dir", required=True, type=Path)
    p.add_argument("--fixed-pseudocount", type=float, default=0.1)
    return p.parse_args(argv)


def load_samples(path):
    by_study = defaultdict(list)
    with path.open("rt", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            by_study[row["study_id"]].append(row)
    return by_study


def load_primary_mappings(path):
    mappings = defaultdict(dict)
    reverse_canonical = defaultdict(set)
    with open_text(path, "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["transcript_universe"] != "reference_known_unambiguous":
                continue
            if row["ambiguous"] != "no" or not row["canonical_transcript_id"]:
                continue
            key = (row["study_id"], row["tool"])
            canonical = row["canonical_transcript_id"]
            if canonical in reverse_canonical[key]:
                raise ValueError("Reverse-duplicate primary mapping in {} {}: {}".format(key[0], key[1], canonical))
            mappings[key][row["tool_transcript_id"]] = (canonical, row["gene_id"])
            reverse_canonical[key].add(canonical)
    return mappings


def matrix_path(tool, study, args):
    if tool == "bambu":
        return args.bambu_root / study / "counts_transcript.txt", 2
    if tool == "flair":
        return args.flair_root / study / (study + "_Quant.counts.tsv"), 1
    return args.isoquant_root / study / "OUT" / "OUT.transcript_grouped_file_name_counts.tsv", 1


def load_counts(tool, study, raw_mapping, args):
    path, id_columns = matrix_path(tool, study, args)
    data = {}
    with path.open("rt", encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        samples = header[id_columns:]
        if tool == "flair":
            suffix = "_{}_none".format(study)
            samples = [x[:-len(suffix)] if x.endswith(suffix) else x for x in samples]
        library = np.zeros(len(samples), dtype=float)
        for line_number, row in enumerate(reader, 2):
            if len(row) != len(header):
                raise ValueError("Wrong field count in {} line {}".format(path, line_number))
            values = np.asarray([float(x) for x in row[id_columns:]], dtype=float)
            if not np.all(np.isfinite(values)) or np.any(values < 0):
                raise ValueError("Invalid count in {} line {}".format(path, line_number))
            library += values
            mapped = raw_mapping.get(row[0])
            if mapped:
                canonical, gene = mapped
                if canonical in data:
                    raise ValueError("Duplicate canonical abundance in {} {}: {}".format(tool, study, canonical))
                data[canonical] = (gene, values)
    if np.any(library <= 0):
        raise ValueError("Non-positive library sum in {} {}: {}".format(tool, study, library))
    cpm = {tid: (gene, values * 1e6 / library) for tid, (gene, values) in data.items()}
    return samples, cpm


def safe_correlation(function, left, right):
    if len(left) < 3 or np.std(left) == 0 or np.std(right) == 0:
        return "NA"
    value = function(left, right)[0]
    return "NA" if not np.isfinite(value) else "{:.8g}".format(value)


def js_divergence(left, right):
    left = np.asarray(left, dtype=float)
    right = np.asarray(right, dtype=float)
    if left.sum() <= 0 or right.sum() <= 0:
        return None
    left, right = left / left.sum(), right / right.sum()
    middle = 0.5 * (left + right)
    kl_left = sum(x * math.log(x / m, 2) for x, m in zip(left, middle) if x > 0)
    kl_right = sum(x * math.log(x / m, 2) for x, m in zip(right, middle) if x > 0)
    return 0.5 * (kl_left + kl_right)


def abundance_bin(mean_cpm):
    if mean_cpm == 0:
        return "zero"
    if mean_cpm < 1:
        return "low_lt1_cpm"
    if mean_cpm < 10:
        return "medium_1_to_lt10_cpm"
    return "high_ge10_cpm"


def pair_metrics(study, dataset, sample, tool_a, tool_b, ids, values_a, values_b, genes,
                 pseudocount, method, level="transcript", bin_name="all"):
    left = np.asarray(values_a, dtype=float)
    right = np.asarray(values_b, dtype=float)
    log_left, log_right = np.log1p(left), np.log1p(right)
    absolute = np.abs(np.log2((left + pseudocount) / (right + pseudocount)))
    gene_left, gene_right = defaultdict(float), defaultdict(float)
    gene_members = defaultdict(list)
    for i, tid in enumerate(ids):
        gene = genes[tid]
        gene_left[gene] += left[i]
        gene_right[gene] += right[i]
        gene_members[gene].append(i)
    gene_ids = sorted(gene_left)
    gl = np.asarray([gene_left[x] for x in gene_ids])
    gr = np.asarray([gene_right[x] for x in gene_ids])
    frac_left, frac_right, js = [], [], []
    for gene in gene_ids:
        indexes = gene_members[gene]
        lvals, rvals = left[indexes], right[indexes]
        if lvals.sum() > 0 and rvals.sum() > 0:
            frac_left.extend(lvals / lvals.sum())
            frac_right.extend(rvals / rvals.sum())
            if len(indexes) >= 2:
                value = js_divergence(lvals, rvals)
                if value is not None:
                    js.append(value)
    return {
        "study_id": study, "dataset_id": dataset, "sample_id": sample,
        "tool_a": tool_a, "tool_b": tool_b, "analysis_level": level,
        "abundance_bin": bin_name, "pseudocount_method": method,
        "pseudocount_cpm": "{:.8g}".format(pseudocount),
        "common_transcript_universe": "intersection_of_primary_level_1_to_3_mappings",
        "transcripts_compared": len(ids), "detected_a": int(np.sum(left > 0)),
        "detected_b": int(np.sum(right > 0)), "detected_both": int(np.sum((left > 0) & (right > 0))),
        "zero_nonzero_disagreement": int(np.sum((left > 0) != (right > 0))),
        "spearman_log1p_cpm": safe_correlation(spearmanr, log_left, log_right),
        "pearson_log1p_cpm": safe_correlation(pearsonr, log_left, log_right),
        "median_absolute_log2_difference": "{:.8g}".format(float(np.median(absolute))),
        "mean_absolute_log2_difference": "{:.8g}".format(float(np.mean(absolute))),
        "gene_spearman_log1p_cpm": safe_correlation(spearmanr, np.log1p(gl), np.log1p(gr)),
        "gene_pearson_log1p_cpm": safe_correlation(pearsonr, np.log1p(gl), np.log1p(gr)),
        "isoform_fraction_spearman": safe_correlation(spearmanr, np.asarray(frac_left), np.asarray(frac_right)),
        "mean_gene_js_divergence": "NA" if not js else "{:.8g}".format(float(np.mean(js))),
    }


def write_text_idempotent(path, tmp_dir, text):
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
    if args.fixed_pseudocount <= 0:
        raise ValueError("Fixed pseudocount must be positive")
    samples_by_study = load_samples(args.sample_manifest)
    mappings = load_primary_mappings(args.mapping)
    tmp_pair = make_tmp_path(args.pairwise_output, args.tmp_dir)
    tmp_disagreement = make_tmp_path(args.disagreement_output, args.tmp_dir)
    study_common = {}
    pair_rows = disagreement_rows = 0
    try:
        with tmp_pair.open("wt", encoding="utf-8", newline="") as pair_handle, deterministic_gzip_text(tmp_disagreement) as disagreement_handle:
            pair_writer = tsv_writer(pair_handle, PAIR_COLUMNS)
            disagreement_writer = tsv_writer(disagreement_handle, DISAGREEMENT_COLUMNS)
            pair_writer.writeheader()
            disagreement_writer.writeheader()
            for study in sorted(samples_by_study):
                loaded = {}
                for tool in ("bambu", "flair", "isoquant"):
                    loaded[tool] = load_counts(tool, study, mappings[(study, tool)], args)
                common = sorted(set.intersection(*(set(loaded[tool][1]) for tool in loaded)))
                if not common:
                    raise ValueError("No common primary transcript mappings for {}".format(study))
                study_common[study] = len(common)
                genes = {tid: loaded["isoquant"][1][tid][0] for tid in common}
                sample_index = {tool: {sample: i for i, sample in enumerate(loaded[tool][0])} for tool in loaded}
                dataset_by_sample = {x["sample_id"]: x["dataset_id"] for x in samples_by_study[study]}
                for sample in sorted(dataset_by_sample):
                    arrays = {}
                    for tool in loaded:
                        if sample not in sample_index[tool]:
                            raise ValueError("Sample {} absent from {} {} matrix".format(sample, tool, study))
                        idx = sample_index[tool][sample]
                        arrays[tool] = np.asarray([loaded[tool][1][tid][1][idx] for tid in common])
                    across_sd = np.std(np.vstack([
                        np.log2(arrays[tool] + args.fixed_pseudocount) for tool in ("bambu", "flair", "isoquant")
                    ]), axis=0, ddof=0)
                    for tool_a, tool_b in itertools.combinations(("bambu", "flair", "isoquant"), 2):
                        left, right = arrays[tool_a], arrays[tool_b]
                        positives = np.concatenate((left[left > 0], right[right > 0]))
                        half_min = float(np.min(positives) / 2.0) if len(positives) else args.fixed_pseudocount
                        for method, pseudocount in (("fixed_0.1_cpm", args.fixed_pseudocount),
                                                    ("half_minimum_nonzero", half_min)):
                            pair_writer.writerow(pair_metrics(
                                study, dataset_by_sample[sample], sample, tool_a, tool_b,
                                common, left, right, genes, pseudocount, method))
                            pair_rows += 1
                        means = (left + right) / 2.0
                        bins = np.asarray([abundance_bin(x) for x in means])
                        for bin_name in ("zero", "low_lt1_cpm", "medium_1_to_lt10_cpm", "high_ge10_cpm"):
                            indexes = np.where(bins == bin_name)[0]
                            if len(indexes) >= 3:
                                ids_bin = [common[i] for i in indexes]
                                pair_writer.writerow(pair_metrics(
                                    study, dataset_by_sample[sample], sample, tool_a, tool_b,
                                    ids_bin, left[indexes], right[indexes], genes,
                                    args.fixed_pseudocount, "fixed_0.1_cpm", "abundance_stratum", bin_name))
                                pair_rows += 1
                        signed = np.log2((left + args.fixed_pseudocount) / (right + args.fixed_pseudocount))
                        for i, tid in enumerate(common):
                            disagreement_writer.writerow({
                                "study_id": study, "dataset_id": dataset_by_sample[sample], "sample_id": sample,
                                "tool_a": tool_a, "tool_b": tool_b, "canonical_transcript_id": tid,
                                "gene_id": genes[tid], "cpm_a": "{:.12g}".format(left[i]),
                                "cpm_b": "{:.12g}".format(right[i]), "mean_cpm": "{:.12g}".format(means[i]),
                                "signed_log2_abundance_difference": "{:.12g}".format(signed[i]),
                                "absolute_log2_abundance_difference": "{:.12g}".format(abs(signed[i])),
                                "zero_nonzero_disagreement": "yes" if (left[i] > 0) != (right[i] > 0) else "no",
                                "across_tool_log2_cpm_sd": "{:.12g}".format(across_sd[i]),
                                "pseudocount_cpm": args.fixed_pseudocount,
                            })
                            disagreement_rows += 1
        pair_state = install_idempotently(tmp_pair, args.pairwise_output)
        disagreement_state = install_idempotently(tmp_disagreement, args.disagreement_output)
    finally:
        for path in (tmp_pair, tmp_disagreement):
            if path.exists():
                path.unlink()
    replicate_text = "study_id\tdataset_id\ttool\treplicate_a\treplicate_b\tmetric\tvalue\tstatus\tnotes\n"
    replicate_text += "NA\tNA\tNA\tNA\tNA\tNA\tNA\tnot_estimable\tReplicate identifiers are blank in local metadata; no replicate relationship was assumed.\n"
    replicate_state = write_text_idempotent(args.replicate_output, args.tmp_dir, replicate_text)
    report = """# Real-data cross-tool concordance

## Scientific scope

These biological data do not provide validated transcript-level ground truth. Results are therefore called cross-tool concordance, disagreement, and (where metadata permits) replicate stability. Agreement is not accuracy, and the majority or mean of tools is not biological truth.

## Primary universe

The analysis uses, within each study, the intersection of transcripts mapped unambiguously by mapping levels 1–3 for all three tools. This is a category-B mapped/filtered comparison, not raw category-A fixed-catalog quantification. Study-specific common-transcript counts were: {counts}.

## Abundance and pseudocounts

Counts were converted independently for each tool/sample to CPM using the full positive library sum. Pairwise log differences were evaluated with fixed 0.1 CPM and half the minimum nonzero CPM in each comparison. Raw counts, reported TPM/CPM, and recomputed CPM remain distinct fields.

## Replicate limitation

Local replicate fields are blank. Samples were not assumed to be replicates merely because they share a study or condition, so replicate-stability metrics are reported as not estimable.

## Outputs

- Pairwise metric rows: {pair_rows}.
- Transcript/sample/tool-pair disagreement rows: {disagreement_rows}.
""".format(counts=", ".join("{}={}".format(k, study_common[k]) for k in sorted(study_common)),
           pair_rows=pair_rows, disagreement_rows=disagreement_rows)
    report_state = write_text_idempotent(args.report, args.tmp_dir, report)
    for state, path in ((pair_state, args.pairwise_output), (disagreement_state, args.disagreement_output),
                        (replicate_state, args.replicate_output), (report_state, args.report)):
        print("{}\t{}".format(state, path.resolve()))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print("ERROR: {}".format(exc), file=sys.stderr)
        sys.exit(1)
