#!/usr/bin/env python3
"""Validate and convert FLAIR study quantify matrices to a raw long table."""

import argparse
import csv
import re
import sys
from pathlib import Path

from benchmark_utils import deterministic_gzip_text, install_idempotently, make_tmp_path, parse_number, tsv_writer


COLUMNS = [
    "study_id", "dataset_id", "sample_id", "tool", "tool_version", "tool_mode",
    "transcript_id_raw", "gene_id_raw", "abundance_type", "abundance_value_raw",
    "source_file", "reference_build", "annotation_source", "completion_status",
]
GENE_SUFFIX = re.compile(r"_(ENSG\d+(?:\.\d+)?)$")


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", required=True, type=Path)
    p.add_argument("--sample-manifest", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--log", required=True, type=Path)
    p.add_argument("--tmp-dir", required=True, type=Path)
    p.add_argument("--study", action="append", help="Restrict to one/more studies (pilot)")
    p.add_argument("--tool-version", default="not_found")
    p.add_argument("--reference-build", default="GRCh38")
    p.add_argument("--annotation-source", default="FLAIR study master collapsed catalog")
    return p.parse_args(argv)


def load_samples(path):
    mapping, expected = {}, {}
    with path.open("rt", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            mapping[(row["study_id"], row["sample_id"])] = row
            expected.setdefault(row["study_id"], set()).add(row["sample_id"])
    return mapping, expected


def normalize_sample(column, study):
    suffix = "_{}_none".format(study)
    if not column.endswith(suffix):
        raise ValueError("FLAIR sample column lacks expected suffix {}: {}".format(suffix, column))
    return column[:-len(suffix)]


def main(argv=None):
    args = parse_args(argv)
    sample_map, expected = load_samples(args.sample_manifest)
    studies = sorted(args.study or expected)
    tmp_output = make_tmp_path(args.output, args.tmp_dir)
    tmp_log = make_tmp_path(args.log, args.tmp_dir)
    summaries, total_values = [], 0
    try:
        with deterministic_gzip_text(tmp_output) as out_handle:
            writer = tsv_writer(out_handle, COLUMNS)
            writer.writeheader()
            for study in studies:
                study_dir = args.root / study
                preferred = study_dir / (study + "_Quant.counts.tsv")
                candidates = sorted(study_dir.glob("*Quant*.counts.tsv"))
                if preferred.is_file():
                    source = preferred
                elif len(candidates) == 1:
                    source = candidates[0]
                else:
                    raise RuntimeError("Ambiguous/missing FLAIR quantify matrix for {}: {}".format(study, candidates))
                bed = study_dir / (study + "_Master.bed")
                if not bed.is_file() or bed.stat().st_size == 0:
                    raise RuntimeError("Missing FLAIR transcript catalog: {}".format(bed))
                seen, row_count = set(), 0
                with source.open("rt", encoding="utf-8") as handle:
                    reader = csv.reader(handle, delimiter="\t")
                    header = next(reader, None)
                    if not header or len(header) < 2 or header[0].lower() not in ("ids", "id"):
                        raise ValueError("Ambiguous FLAIR header in {}: {}".format(source, header))
                    samples = [normalize_sample(x, study) for x in header[1:]]
                    if len(samples) != len(set(samples)) or set(samples) != expected.get(study, set()):
                        raise ValueError("FLAIR samples differ from manifest for {}: {}".format(study, samples))
                    for line_number, fields in enumerate(reader, 2):
                        if len(fields) != len(header):
                            raise ValueError("Wrong field count in {} line {}".format(source, line_number))
                        tid = fields[0]
                        if not tid or tid in seen:
                            raise ValueError("Blank/duplicate FLAIR ID in {} line {}: {}".format(source, line_number, tid))
                        seen.add(tid)
                        row_count += 1
                        match = GENE_SUFFIX.search(tid)
                        gid = match.group(1) if match else ""
                        for sample, raw in zip(samples, fields[1:]):
                            value = parse_number(raw, source, line_number, sample)
                            if value is None:
                                raise ValueError("Missing FLAIR count in {} line {}".format(source, line_number))
                            manifest_row = sample_map[(study, sample)]
                            writer.writerow({
                                "study_id": study, "dataset_id": manifest_row["dataset_id"],
                                "sample_id": sample, "tool": "flair", "tool_version": args.tool_version,
                                "tool_mode": "collapse_plus_quantify_study_master", "transcript_id_raw": tid,
                                "gene_id_raw": gid, "abundance_type": "count",
                                "abundance_value_raw": raw, "source_file": str(source.resolve()),
                                "reference_build": args.reference_build,
                                "annotation_source": args.annotation_source, "completion_status": "complete",
                            })
                            total_values += 1
                summaries.append((study, source.name, bed.name, row_count, len(samples)))
        with tmp_log.open("wt", encoding="utf-8") as handle:
            handle.write("tool\tstudy_id\tmatrix\tcatalog\ttranscripts\tsamples\n")
            for row in summaries:
                handle.write("flair\t{}\t{}\t{}\t{}\t{}\n".format(*row))
            handle.write("# total_long_values\t{}\n".format(total_values))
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
