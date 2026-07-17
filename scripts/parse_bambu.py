#!/usr/bin/env python3
"""Validate and convert Bambu transcript matrices to a raw long table."""

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

from benchmark_utils import deterministic_gzip_text, install_idempotently, make_tmp_path, parse_number, tsv_writer


COLUMNS = [
    "study_id", "dataset_id", "sample_id", "tool", "tool_version", "tool_mode",
    "transcript_id_raw", "gene_id_raw", "abundance_type", "abundance_value_raw",
    "source_file", "reference_build", "annotation_source", "completion_status",
]
MATRICES = [
    ("counts_transcript.txt", "estimated_count"),
    ("uniqueCounts_transcript.txt", "unique_count"),
    ("fullLengthCounts_transcript.txt", "full_length_count"),
    ("CPM_transcript.txt", "cpm_reported"),
]


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", required=True, type=Path, help="Directory containing Study*/")
    p.add_argument("--sample-manifest", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--log", required=True, type=Path)
    p.add_argument("--tmp-dir", required=True, type=Path)
    p.add_argument("--study", action="append", help="Restrict to one/more studies (pilot)")
    p.add_argument("--tool-version", default="not_found")
    p.add_argument("--reference-build", default="GRCh38")
    p.add_argument("--annotation-source", default="GENCODE v49 plus Bambu study-specific extension")
    p.add_argument("--include-supplemental-long", action="store_true",
                   help="Also expand unique/full-length/reported-CPM values into the raw long table")
    return p.parse_args(argv)


def load_samples(path):
    mapping = {}
    by_study = {}
    with path.open("rt", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            key = (row["study_id"], row["sample_id"])
            if key in mapping:
                raise ValueError("Duplicate sample manifest key: {} {}".format(*key))
            mapping[key] = row
            by_study.setdefault(row["study_id"], set()).add(row["sample_id"])
    return mapping, by_study


def main(argv=None):
    args = parse_args(argv)
    sample_map, expected = load_samples(args.sample_manifest)
    studies = sorted(args.study or expected)
    tmp_output = make_tmp_path(args.output, args.tmp_dir)
    tmp_log = make_tmp_path(args.log, args.tmp_dir)
    summaries = []
    total_values = 0
    try:
        with deterministic_gzip_text(tmp_output) as out_handle:
            writer = tsv_writer(out_handle, COLUMNS)
            writer.writeheader()
            for study in studies:
                study_dir = args.root / study
                if not study_dir.is_dir():
                    raise RuntimeError("Missing Bambu study directory: {}".format(study_dir))
                found_samples = None
                for filename, abundance_type in MATRICES:
                    source = study_dir / filename
                    if not source.is_file() or source.stat().st_size == 0:
                        raise RuntimeError("Missing/empty required Bambu matrix: {}".format(source))
                    seen = set()
                    row_count = fractional = 0
                    with source.open("rt", encoding="utf-8") as handle:
                        reader = csv.reader(handle, delimiter="\t")
                        header = next(reader, None)
                        if not header or len(header) < 3 or header[:2] != ["TXNAME", "GENEID"]:
                            raise ValueError("Ambiguous Bambu header in {}: {}".format(source, header))
                        samples = header[2:]
                        if len(samples) != len(set(samples)):
                            raise ValueError("Duplicate Bambu sample columns in {}".format(source))
                        if set(samples) != expected.get(study, set()):
                            raise ValueError(
                                "Bambu samples differ from manifest for {}: observed={}, expected={}".format(
                                    study, sorted(samples), sorted(expected.get(study, set()))
                                )
                            )
                        if found_samples is not None and samples != found_samples:
                            raise ValueError("Bambu matrix sample order differs within {}".format(study))
                        found_samples = samples
                        for line_number, fields in enumerate(reader, 2):
                            if len(fields) != len(header):
                                raise ValueError("Wrong field count in {} line {}".format(source, line_number))
                            tid, gid = fields[:2]
                            if not tid:
                                raise ValueError("Blank transcript ID in {} line {}".format(source, line_number))
                            if tid in seen:
                                raise ValueError("Duplicate transcript ID in {}: {}".format(source, tid))
                            seen.add(tid)
                            row_count += 1
                            for sample, raw in zip(samples, fields[2:]):
                                value = parse_number(raw, source, line_number, sample)
                                if value is None:
                                    raise ValueError("Missing Bambu value in {} line {}".format(source, line_number))
                                if not value.is_integer():
                                    fractional += 1
                                if abundance_type == "estimated_count" or args.include_supplemental_long:
                                    manifest_row = sample_map[(study, sample)]
                                    writer.writerow({
                                        "study_id": study, "dataset_id": manifest_row["dataset_id"],
                                        "sample_id": sample, "tool": "bambu", "tool_version": args.tool_version,
                                        "tool_mode": "study_specific_extended_catalog", "transcript_id_raw": tid,
                                        "gene_id_raw": gid, "abundance_type": abundance_type,
                                        "abundance_value_raw": raw, "source_file": str(source.resolve()),
                                        "reference_build": args.reference_build,
                                        "annotation_source": args.annotation_source, "completion_status": "complete",
                                    })
                                    total_values += 1
                    summaries.append((study, filename, row_count, len(samples), fractional))
        with tmp_log.open("wt", encoding="utf-8") as handle:
            handle.write("tool\tstudy_id\tfile\ttranscripts\tsamples\tfractional_values\n")
            for row in summaries:
                handle.write("bambu\t{}\t{}\t{}\t{}\t{}\n".format(*row))
            handle.write("# total_long_values\t{}\n".format(total_values))
            handle.write("# supplemental_long_expansion\t{}\n".format(
                "enabled" if args.include_supplemental_long else "disabled; values validated and retained in source/standardized columns"
            ))
        out_state = install_idempotently(tmp_output, args.output)
        log_state = install_idempotently(tmp_log, args.log)
    finally:
        for path in (tmp_output, tmp_log):
            if path.exists():
                path.unlink()
    print("{}\t{}".format(out_state, args.output.resolve()))
    print("{}\t{}".format(log_state, args.log.resolve()))
    print("long_values\t{}".format(total_values))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print("ERROR: {}".format(exc), file=sys.stderr)
        sys.exit(1)
