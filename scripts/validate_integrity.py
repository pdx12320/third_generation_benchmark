#!/usr/bin/env python3
"""Validate standardized abundance/mapping outputs and create Phase 5 QC tables."""

import argparse
import csv
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

from benchmark_utils import install_idempotently, make_tmp_path, open_text


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sample-manifest", required=True, type=Path)
    p.add_argument("--standardized-abundance", required=True, type=Path)
    p.add_argument("--mapping-summary", required=True, type=Path)
    p.add_argument("--completion-output", required=True, type=Path)
    p.add_argument("--coverage-output", required=True, type=Path)
    p.add_argument("--validation-output", required=True, type=Path)
    p.add_argument("--report", required=True, type=Path)
    p.add_argument("--tmp-dir", required=True, type=Path)
    return p.parse_args(argv)


def install_text(tmp, output, text):
    with tmp.open("wt", encoding="utf-8", newline="") as handle:
        handle.write(text)
    return install_idempotently(tmp, output)


def main(argv=None):
    args = parse_args(argv)
    samples = []
    with args.sample_manifest.open("rt", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            samples.append(row)
    expected = {(x["study_id"], x["sample_id"], tool) for x in samples for tool in ("bambu", "flair", "isoquant")}
    stats = defaultdict(lambda: {"rows": 0, "sum": 0.0, "zeros": 0, "min": None, "max": None,
                                 "negative": 0, "nonfinite": 0, "known_primary": 0})
    with open_text(args.standardized_abundance, "rt") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"study_id", "sample_id", "tool", "count_raw", "transcript_id_raw",
                    "transcript_universe", "canonical_transcript_id"}
        if not required.issubset(set(reader.fieldnames or [])):
            raise ValueError("Standardized abundance lacks columns: {}".format(sorted(required - set(reader.fieldnames or []))))
        for line_number, row in enumerate(reader, 2):
            key = (row["study_id"], row["sample_id"], row["tool"])
            if key not in expected:
                raise ValueError("Unexpected sample/tool at line {}: {}".format(line_number, key))
            value = float(row["count_raw"])
            entry = stats[key]
            entry["rows"] += 1
            if not math.isfinite(value):
                entry["nonfinite"] += 1
                continue
            if value < 0:
                entry["negative"] += 1
            entry["sum"] += value
            entry["zeros"] += value == 0
            entry["min"] = value if entry["min"] is None else min(entry["min"], value)
            entry["max"] = value if entry["max"] is None else max(entry["max"], value)
            if row["transcript_universe"] == "reference_known_unambiguous" and row["canonical_transcript_id"]:
                entry["known_primary"] += 1

    mapping_counts = Counter()
    with args.mapping_summary.open("rt", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            mapping_counts[(row["tool"], row["study_id"], row["transcript_universe"])] += int(row["transcripts"])

    completion_lines = ["study_id\tdataset_id\tsample_id\ttool\tstatus\ttranscript_rows\tlibrary_sum\tnotes\n"]
    validation_lines = ["study_id\tsample_id\ttool\trows\tlibrary_sum\tzero_rows\tmin_count\tmax_count\tnegative_values\tnonfinite_values\tprimary_known_rows\tstatus\n"]
    complete = missing = invalid = 0
    dataset = {(x["study_id"], x["sample_id"]): x["dataset_id"] for x in samples}
    for key in sorted(expected):
        entry = stats.get(key)
        if entry is None or entry["rows"] == 0:
            status, note = "missing", "No standardized abundance rows"
            missing += 1
            entry = {"rows": 0, "sum": 0, "zeros": 0, "min": None, "max": None,
                     "negative": 0, "nonfinite": 0, "known_primary": 0}
        elif entry["negative"] or entry["nonfinite"] or entry["sum"] <= 0:
            status, note = "invalid", "Negative/non-finite value or non-positive library sum"
            invalid += 1
        else:
            status, note = "complete", "Validated count-like abundance"
            complete += 1
        study, sample, tool = key
        completion_lines.append("{}\t{}\t{}\t{}\t{}\t{}\t{:.12g}\t{}\n".format(
            study, dataset[(study, sample)], sample, tool, status, entry["rows"], entry["sum"], note))
        validation_lines.append("{}\t{}\t{}\t{}\t{:.12g}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(
            study, sample, tool, entry["rows"], entry["sum"], entry["zeros"],
            "NA" if entry["min"] is None else entry["min"], "NA" if entry["max"] is None else entry["max"],
            entry["negative"], entry["nonfinite"], entry["known_primary"], status))

    coverage_lines = ["tool\tstudy_id\ttotal_catalog_transcripts\treference_known_unambiguous\tknown_plus_terminal_tolerance\tdiscovered_or_novel\tambiguous_or_unmapped\tprimary_fraction\n"]
    for tool in ("bambu", "flair", "isoquant"):
        for study in sorted({x["study_id"] for x in samples}):
            values = {u: mapping_counts[(tool, study, u)] for u in (
                "reference_known_unambiguous", "known_plus_terminal_tolerance",
                "discovered_or_novel", "ambiguous_or_unmapped")}
            total = sum(values.values())
            fraction = float(values["reference_known_unambiguous"]) / total if total else 0.0
            coverage_lines.append("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.8g}\n".format(
                tool, study, total, values["reference_known_unambiguous"],
                values["known_plus_terminal_tolerance"], values["discovered_or_novel"],
                values["ambiguous_or_unmapped"], fraction))

    matrix_header = ["sample_id"] + ["{}_{}".format(tool, study) for study in [] for tool in []]
    report = [
        "# Data integrity\n\n",
        "## Validation result\n\n",
        "- Expected sample-tool combinations: {}.\n".format(len(expected)),
        "- Complete: {}; missing: {}; invalid: {}.\n".format(complete, missing, invalid),
        "- Count-like values were checked for negativity, finiteness, and positive library sums.\n",
        "- Parser-level duplicate transcript and sample-column checks were completed before this phase.\n\n",
        "## Sample × tool matrix\n\n",
        "| Study | Sample | Bambu | FLAIR | IsoQuant |\n|---|---|---|---|---|\n",
    ]
    for sample_row in samples:
        study, sample = sample_row["study_id"], sample_row["sample_id"]
        statuses = []
        for tool in ("bambu", "flair", "isoquant"):
            entry = stats.get((study, sample, tool))
            if not entry or not entry["rows"]:
                statuses.append("missing")
            elif entry["negative"] or entry["nonfinite"] or entry["sum"] <= 0:
                statuses.append("invalid")
            else:
                statuses.append("complete")
        report.append("| {} | {} | {} | {} | {} |\n".format(study, sample, *statuses))
    report.extend([
        "\n## Interpretation\n\n",
        "Completeness is computational, not evidence of transcript-level accuracy. Primary cross-tool analyses must additionally restrict to unambiguous known-reference mappings and compatible samples.\n",
    ])

    outputs = [
        (args.completion_output, "".join(completion_lines)),
        (args.coverage_output, "".join(coverage_lines)),
        (args.validation_output, "".join(validation_lines)),
        (args.report, "".join(report)),
    ]
    states = []
    for output, text in outputs:
        tmp = make_tmp_path(output, args.tmp_dir)
        try:
            states.append((install_text(tmp, output, text), output))
        finally:
            if tmp.exists():
                tmp.unlink()
    for state, output in states:
        print("{}\t{}".format(state, output.resolve()))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print("ERROR: {}".format(exc), file=sys.stderr)
        sys.exit(1)
