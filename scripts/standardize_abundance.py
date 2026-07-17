#!/usr/bin/env python3
"""Create one standardized count/TPM record per transcript, sample, and tool."""

import argparse
import csv
import gzip
import itertools
import re
import sys
from collections import defaultdict
from pathlib import Path

from benchmark_utils import deterministic_gzip_text, install_idempotently, make_tmp_path, open_text, parse_number, tsv_writer


COLUMNS = [
    "study_id", "dataset_id", "sample_id", "tool", "tool_version", "tool_mode",
    "transcript_id_raw", "canonical_transcript_id", "gene_id_raw", "gene_id",
    "count_raw", "cpm_recomputed", "tpm_reported", "unique_count_raw",
    "full_length_count_raw", "cpm_reported_by_tool", "isoform_fraction", "is_zero",
    "is_known_transcript", "mapping_status", "transcript_universe", "source_file",
]
GENE_SUFFIX = re.compile(r"_(ENSG\d+(?:\.\d+)?)$")


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mapping", required=True, type=Path)
    p.add_argument("--sample-manifest", required=True, type=Path)
    p.add_argument("--tool-run-manifest", required=True, type=Path)
    p.add_argument("--bambu-root", required=True, type=Path)
    p.add_argument("--flair-root", required=True, type=Path)
    p.add_argument("--isoquant-root", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--tmp-dir", required=True, type=Path)
    return p.parse_args(argv)


def load_metadata(sample_manifest, tool_manifest):
    sample_rows = {}
    with sample_manifest.open("rt", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            sample_rows[(row["study_id"], row["sample_id"])] = row
    tool_rows = {}
    with tool_manifest.open("rt", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            tool_rows[(row["tool"].lower(), row["study_id"], row["sample_id"])] = row
    return sample_rows, tool_rows


def mapping_groups(path):
    with open_text(path, "rt") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for key, rows in itertools.groupby(reader, key=lambda x: (x["tool"], x["study_id"])):
            group = {row["tool_transcript_id"]: row for row in rows}
            yield key, group


def read_matrix(path):
    handle = Path(path).open("rt", encoding="utf-8")
    reader = csv.reader(handle, delimiter="\t")
    header = next(reader, None)
    if not header or len(header) < 2:
        handle.close()
        raise ValueError("Malformed matrix: {}".format(path))
    return handle, header, reader


def first_pass(path, id_columns, study, samples, mapping):
    library = [0.0] * len(samples)
    genes = defaultdict(lambda: [0.0] * len(samples))
    handle, header, reader = read_matrix(path)
    try:
        observed = header[id_columns:]
        if observed != samples:
            raise ValueError("Sample order mismatch in {}: {} != {}".format(path, observed, samples))
        for line_number, row in enumerate(reader, 2):
            if len(row) != len(header):
                raise ValueError("Wrong field count in {} line {}".format(path, line_number))
            tid = row[0]
            map_row = mapping.get(tid)
            if map_row is None:
                raise ValueError("Transcript missing from mapping for {} {}: {}".format(study, path, tid))
            raw_gene = row[1] if id_columns == 2 else infer_gene(tid)
            gene = map_row["gene_id"] or raw_gene
            values = [parse_number(x, path, line_number, samples[i]) for i, x in enumerate(row[id_columns:])]
            if any(x is None for x in values):
                raise ValueError("Missing count in {} line {}".format(path, line_number))
            for i, value in enumerate(values):
                library[i] += value
                if gene:
                    genes[gene][i] += value
    finally:
        handle.close()
    if any(value <= 0 for value in library):
        raise ValueError("Non-positive library sum in {}: {}".format(path, library))
    return library, genes


def infer_gene(tid):
    match = GENE_SUFFIX.search(tid)
    return match.group(1) if match else ""


def common_row(tool, study, sample, tid, raw_gene, count_raw, mapping, library_sum,
               gene_sum, sample_rows, tool_rows, source_file):
    map_row = mapping[tid]
    gene = map_row["gene_id"] or raw_gene
    tool_meta = tool_rows.get((tool, study, sample), {})
    return {
        "study_id": study, "dataset_id": sample_rows[(study, sample)]["dataset_id"],
        "sample_id": sample, "tool": tool, "tool_version": tool_meta.get("version", "not_found"),
        "tool_mode": tool_meta.get("mode", "not_found"), "transcript_id_raw": tid,
        "canonical_transcript_id": map_row["canonical_transcript_id"], "gene_id_raw": raw_gene,
        "gene_id": gene, "count_raw": count_raw,
        "cpm_recomputed": "{:.12g}".format(float(count_raw) * 1e6 / library_sum),
        "tpm_reported": "NA", "unique_count_raw": "NA", "full_length_count_raw": "NA",
        "cpm_reported_by_tool": "NA",
        "isoform_fraction": "NA" if not gene or gene_sum <= 0 else "{:.12g}".format(float(count_raw) / gene_sum),
        "is_zero": "yes" if float(count_raw) == 0 else "no",
        "is_known_transcript": "yes" if map_row["canonical_transcript_id"] else "no",
        "mapping_status": map_row["mapping_method"], "transcript_universe": map_row["transcript_universe"],
        "source_file": str(Path(source_file).resolve()),
    }


def process_bambu(study, mapping, args, sample_rows, tool_rows, writer):
    paths = [args.bambu_root / study / name for name in (
        "counts_transcript.txt", "uniqueCounts_transcript.txt", "fullLengthCounts_transcript.txt", "CPM_transcript.txt")]
    handles_readers = [read_matrix(path) for path in paths]
    try:
        headers = [x[1] for x in handles_readers]
        if any(header != headers[0] for header in headers[1:]) or headers[0][:2] != ["TXNAME", "GENEID"]:
            raise ValueError("Bambu matrix headers differ in {}".format(study))
        samples = headers[0][2:]
    finally:
        for handle, header, reader in handles_readers:
            handle.close()
    library, genes = first_pass(paths[0], 2, study, samples, mapping)
    handles_readers = [read_matrix(path) for path in paths]
    rows = 0
    try:
        readers = [x[2] for x in handles_readers]
        sentinel = object()
        for row_number, group in enumerate(itertools.zip_longest(*readers, fillvalue=sentinel), 2):
            if sentinel in group:
                raise ValueError("Bambu matrices have different row counts in {}".format(study))
            tids = [row[0] for row in group]
            genes_raw = [row[1] for row in group]
            if len(set(tids)) != 1 or len(set(genes_raw)) != 1:
                raise ValueError("Bambu matrices differ at {} row {}".format(study, row_number))
            tid, raw_gene = tids[0], genes_raw[0]
            for i, sample in enumerate(samples):
                count_raw = group[0][i + 2]
                row = common_row("bambu", study, sample, tid, raw_gene, count_raw, mapping,
                                 library[i], genes[ mapping[tid]["gene_id"] or raw_gene ][i],
                                 sample_rows, tool_rows, paths[0])
                row["unique_count_raw"] = group[1][i + 2]
                row["full_length_count_raw"] = group[2][i + 2]
                row["cpm_reported_by_tool"] = group[3][i + 2]
                writer.writerow(row)
                rows += 1
    finally:
        for handle, header, reader in handles_readers:
            handle.close()
    return rows


def process_flair(study, mapping, args, sample_rows, tool_rows, writer):
    path = args.flair_root / study / (study + "_Quant.counts.tsv")
    handle, header, reader = read_matrix(path)
    handle.close()
    suffix = "_{}_none".format(study)
    samples = [x[:-len(suffix)] if x.endswith(suffix) else x for x in header[1:]]
    # First-pass helper expects the normalized names in the physical header, so do it here explicitly.
    library = [0.0] * len(samples)
    genes = defaultdict(lambda: [0.0] * len(samples))
    handle, header, reader = read_matrix(path)
    try:
        for line_number, fields in enumerate(reader, 2):
            tid = fields[0]
            raw_gene = infer_gene(tid)
            if tid not in mapping:
                raise ValueError("FLAIR transcript missing mapping: {} {}".format(study, tid))
            gene = mapping[tid]["gene_id"] or raw_gene
            for i, raw in enumerate(fields[1:]):
                value = parse_number(raw, path, line_number, samples[i])
                library[i] += value
                if gene:
                    genes[gene][i] += value
    finally:
        handle.close()
    if any(x <= 0 for x in library):
        raise ValueError("Non-positive FLAIR library sum in {}".format(study))
    rows = 0
    handle, header, reader = read_matrix(path)
    try:
        for fields in reader:
            tid = fields[0]
            raw_gene = infer_gene(tid)
            gene = mapping[tid]["gene_id"] or raw_gene
            for i, sample in enumerate(samples):
                row = common_row("flair", study, sample, tid, raw_gene, fields[i + 1], mapping,
                                 library[i], genes[gene][i] if gene else 0,
                                 sample_rows, tool_rows, path)
                writer.writerow(row)
                rows += 1
    finally:
        handle.close()
    return rows


def process_isoquant(study, mapping, args, sample_rows, tool_rows, writer):
    count_path = args.isoquant_root / study / "OUT" / "OUT.transcript_grouped_file_name_counts.tsv"
    tpm_path = args.isoquant_root / study / "OUT" / "OUT.transcript_grouped_file_name_tpm.tsv"
    handle, header, reader = read_matrix(count_path)
    handle.close()
    samples = header[1:]
    library, genes = first_pass(count_path, 1, study, samples, mapping)
    count_tuple = read_matrix(count_path)
    tpm_tuple = read_matrix(tpm_path)
    rows = 0
    try:
        if count_tuple[1] != tpm_tuple[1]:
            raise ValueError("IsoQuant count/TPM headers differ in {}".format(study))
        sentinel = object()
        for row_number, pair in enumerate(itertools.zip_longest(count_tuple[2], tpm_tuple[2], fillvalue=sentinel), 2):
            if sentinel in pair or pair[0][0] != pair[1][0]:
                raise ValueError("IsoQuant count/TPM rows differ in {} row {}".format(study, row_number))
            tid = pair[0][0]
            gene = mapping[tid]["gene_id"]
            for i, sample in enumerate(samples):
                row = common_row("isoquant", study, sample, tid, gene, pair[0][i + 1], mapping,
                                 library[i], genes[gene][i] if gene else 0,
                                 sample_rows, tool_rows, count_path)
                row["tpm_reported"] = pair[1][i + 1]
                writer.writerow(row)
                rows += 1
    finally:
        count_tuple[0].close()
        tpm_tuple[0].close()
    return rows


def main(argv=None):
    args = parse_args(argv)
    sample_rows, tool_rows = load_metadata(args.sample_manifest, args.tool_run_manifest)
    tmp = make_tmp_path(args.output, args.tmp_dir)
    total = 0
    try:
        with deterministic_gzip_text(tmp) as handle:
            writer = tsv_writer(handle, COLUMNS)
            writer.writeheader()
            for (tool, study), mapping in mapping_groups(args.mapping):
                if tool == "bambu":
                    total += process_bambu(study, mapping, args, sample_rows, tool_rows, writer)
                elif tool == "flair":
                    total += process_flair(study, mapping, args, sample_rows, tool_rows, writer)
                elif tool == "isoquant":
                    total += process_isoquant(study, mapping, args, sample_rows, tool_rows, writer)
                else:
                    raise ValueError("Unsupported tool in mapping: {}".format(tool))
        state = install_idempotently(tmp, args.output)
    finally:
        if tmp.exists():
            tmp.unlink()
    print("{}\t{}".format(state, args.output.resolve()))
    print("rows\t{}".format(total))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print("ERROR: {}".format(exc), file=sys.stderr)
        sys.exit(1)
