#!/usr/bin/env python3
"""Validate and convert IsoQuant annotated/discovered matrices to raw long form."""

import argparse
import csv
import sys
from pathlib import Path

from benchmark_utils import deterministic_gzip_text, install_idempotently, make_tmp_path, parse_number, tsv_writer


COLUMNS = [
    "study_id", "dataset_id", "sample_id", "tool", "tool_version", "tool_mode",
    "transcript_id_raw", "gene_id_raw", "abundance_type", "abundance_value_raw",
    "source_file", "reference_build", "annotation_source", "completion_status",
]


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", required=True, type=Path)
    p.add_argument("--sample-manifest", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--log", required=True, type=Path)
    p.add_argument("--tmp-dir", required=True, type=Path)
    p.add_argument("--study", action="append", help="Restrict to one/more studies (pilot)")
    p.add_argument("--tool-version", default="3.12.2")
    p.add_argument("--reference-build", default="GRCh38")
    p.add_argument("--annotation-source", default="GENCODE v49 plus IsoQuant discovery")
    p.add_argument("--include-discovered", action="store_true",
                   help="Also parse discovered-catalog matrices; primary annotated matrices are always parsed")
    return p.parse_args(argv)


def load_samples(path):
    mapping, expected = {}, {}
    with path.open("rt", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            mapping[(row["study_id"], row["sample_id"])] = row
            expected.setdefault(row["study_id"], set()).add(row["sample_id"])
    return mapping, expected


def choose_matrix(out_dir, filename):
    preferred = out_dir / filename
    if preferred.is_file() and preferred.stat().st_size:
        return preferred
    pattern = "*" + filename.split(".", 1)[-1]
    candidates = [x for x in out_dir.glob(pattern) if ".linear." not in x.name]
    if len(candidates) != 1:
        raise RuntimeError("Ambiguous/missing IsoQuant matrix {}: {}".format(filename, candidates))
    return candidates[0]


def parse_matrix(source, study, mode, abundance_type, expected_samples, sample_map, writer,
                 tool_version, reference_build, annotation_source):
    seen, row_count, total_values = set(), 0, 0
    with source.open("rt", encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, None)
        if not header or len(header) < 2 or header[0] not in ("gene_id", "transcript_id"):
            raise ValueError("Ambiguous IsoQuant matrix header in {}: {}".format(source, header))
        samples = header[1:]
        if len(samples) != len(set(samples)) or set(samples) != expected_samples:
            raise ValueError("IsoQuant samples differ from manifest for {}: {}".format(study, samples))
        for line_number, fields in enumerate(reader, 2):
            if len(fields) != len(header):
                raise ValueError("Wrong field count in {} line {}".format(source, line_number))
            tid = fields[0]
            if not tid or tid in seen:
                raise ValueError("Blank/duplicate IsoQuant ID in {} line {}: {}".format(source, line_number, tid))
            seen.add(tid)
            row_count += 1
            for sample, raw in zip(samples, fields[1:]):
                value = parse_number(raw, source, line_number, sample)
                if value is None:
                    raise ValueError("Missing IsoQuant value in {} line {}".format(source, line_number))
                manifest_row = sample_map[(study, sample)]
                writer.writerow({
                    "study_id": study, "dataset_id": manifest_row["dataset_id"],
                    "sample_id": sample, "tool": "isoquant", "tool_version": tool_version,
                    "tool_mode": mode, "transcript_id_raw": tid, "gene_id_raw": "",
                    "abundance_type": abundance_type, "abundance_value_raw": raw,
                    "source_file": str(source.resolve()), "reference_build": reference_build,
                    "annotation_source": annotation_source,
                    "completion_status": "complete",
                })
                total_values += 1
    return row_count, len(samples), total_values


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
                out_dir = args.root / study / "OUT"
                if not out_dir.is_dir():
                    raise RuntimeError("Missing IsoQuant output directory: {}".format(out_dir))
                specs = [
                    ("OUT.transcript_grouped_file_name_counts.tsv", "annotation_guided_with_discovery", "count"),
                    ("OUT.transcript_grouped_file_name_tpm.tsv", "annotation_guided_with_discovery", "tpm"),
                ]
                if args.include_discovered:
                    specs.extend([
                        ("OUT.discovered_transcript_grouped_file_name_counts.tsv", "discovered_catalog", "count"),
                        ("OUT.discovered_transcript_grouped_file_name_tpm.tsv", "discovered_catalog", "tpm"),
                    ])
                for filename, mode, abundance_type in specs:
                    source = choose_matrix(out_dir, filename)
                    rows, samples, values = parse_matrix(
                        source, study, mode, abundance_type, expected.get(study, set()), sample_map, writer,
                        args.tool_version, args.reference_build, args.annotation_source
                    )
                    summaries.append((study, source.name, mode, abundance_type, rows, samples))
                    total_values += values
        with tmp_log.open("wt", encoding="utf-8") as handle:
            handle.write("tool\tstudy_id\tfile\tmode\tabundance_type\ttranscripts\tsamples\n")
            for row in summaries:
                handle.write("isoquant\t{}\t{}\t{}\t{}\t{}\t{}\n".format(*row))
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
