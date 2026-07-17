#!/usr/bin/env python3
"""Build a canonical transcript table from a fixed reference GTF."""

import argparse
import csv
import gzip
import hashlib
import os
import re
import shutil
import sys
from collections import Counter
from pathlib import Path


QUOTED_ATTRIBUTE = re.compile(r'(\S+)\s+"([^"]*)";')
VERSION_SUFFIX = re.compile(r"\.\d+$")


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gtf", required=True, type=Path, help="Canonical reference GTF")
    parser.add_argument("--output", required=True, type=Path, help="Output .tsv.gz")
    parser.add_argument("--tmp-dir", required=True, type=Path, help="Disposable working directory")
    parser.add_argument(
        "--source-annotation", default="GENCODE v49 (Ensembl 115)",
        help="Provenance label stored in every row",
    )
    return parser.parse_args()


def parse_attributes(text):
    return dict(QUOTED_ATTRIBUTE.findall(text))


def unversion(identifier):
    return VERSION_SUFFIX.sub("", identifier)


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def install_idempotently(tmp_path, output):
    output.parent.mkdir(parents=True, exist_ok=True)
    if output.exists():
        if output.stat().st_size == tmp_path.stat().st_size and sha256(output) == sha256(tmp_path):
            tmp_path.unlink()
            return "unchanged"
        raise RuntimeError(
            "Refusing to overwrite non-identical output: {}. Reconcile it explicitly.".format(output)
        )
    os.replace(str(tmp_path), str(output))
    return "created"


def load_gtf(gtf):
    transcripts = {}
    order = []
    exon_length = Counter()
    exon_count = Counter()
    with gtf.open("r", encoding="utf-8", errors="strict") as handle:
        for line_number, line in enumerate(handle, 1):
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise ValueError("GTF line {} does not have 9 columns".format(line_number))
            chrom, source, feature, start, end, score, strand, frame, attr_text = fields
            if feature not in ("transcript", "exon"):
                continue
            attrs = parse_attributes(attr_text)
            transcript_id = attrs.get("transcript_id")
            if not transcript_id:
                raise ValueError("Missing transcript_id at GTF line {}".format(line_number))
            if feature == "transcript":
                if transcript_id in transcripts:
                    raise ValueError("Duplicate transcript feature: {}".format(transcript_id))
                gene_id = attrs.get("gene_id")
                if not gene_id:
                    raise ValueError("Missing gene_id for {}".format(transcript_id))
                transcripts[transcript_id] = {
                    "canonical_transcript_id": transcript_id,
                    "raw_reference_transcript_id": transcript_id,
                    "raw_reference_transcript_id_unversioned": unversion(transcript_id),
                    "gene_id": gene_id,
                    "gene_name": attrs.get("gene_name", "NA") or "NA",
                    "chromosome": chrom,
                    "strand": strand,
                    "transcript_start": int(start),
                    "transcript_end": int(end),
                    "biotype": attrs.get("transcript_type", attrs.get("gene_type", "NA")) or "NA",
                    "source_annotation": "",
                }
                order.append(transcript_id)
            else:
                exon_start = int(start)
                exon_end = int(end)
                if exon_end < exon_start:
                    raise ValueError("Negative exon length at GTF line {}".format(line_number))
                exon_length[transcript_id] += exon_end - exon_start + 1
                exon_count[transcript_id] += 1
    missing_transcript_features = sorted(set(exon_count) - set(transcripts))
    if missing_transcript_features:
        raise ValueError(
            "Exons reference {} transcript IDs without transcript features; first: {}".format(
                len(missing_transcript_features), missing_transcript_features[0]
            )
        )
    no_exons = [transcript_id for transcript_id in order if exon_count[transcript_id] == 0]
    if no_exons:
        raise ValueError("{} transcript features have no exons; first: {}".format(len(no_exons), no_exons[0]))
    return transcripts, order, exon_length, exon_count


def write_table(tmp_path, transcripts, order, exon_length, exon_count, source_annotation):
    unversioned_counts = Counter(
        transcripts[transcript_id]["raw_reference_transcript_id_unversioned"]
        for transcript_id in order
    )
    columns = [
        "canonical_transcript_id",
        "raw_reference_transcript_id",
        "raw_reference_transcript_id_unversioned",
        "unversioned_id_ambiguous",
        "gene_id",
        "gene_name",
        "chromosome",
        "strand",
        "transcript_start",
        "transcript_end",
        "transcript_length",
        "exon_count",
        "biotype",
        "source_annotation",
    ]
    with tmp_path.open("wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as compressed:
            with open_text(compressed) as text:
                writer = csv.DictWriter(
                    text, fieldnames=columns, delimiter="\t", lineterminator="\n"
                )
                writer.writeheader()
                for transcript_id in order:
                    row = dict(transcripts[transcript_id])
                    unversioned_id = row["raw_reference_transcript_id_unversioned"]
                    row["unversioned_id_ambiguous"] = (
                        "yes" if unversioned_counts[unversioned_id] > 1 else "no"
                    )
                    row["transcript_length"] = exon_length[transcript_id]
                    row["exon_count"] = exon_count[transcript_id]
                    row["source_annotation"] = source_annotation
                    writer.writerow(row)


class open_text:
    """Text wrapper that flushes without closing the underlying gzip stream twice."""

    def __init__(self, binary_handle):
        import io
        self.wrapper = io.TextIOWrapper(binary_handle, encoding="utf-8", newline="")

    def __enter__(self):
        return self.wrapper

    def __exit__(self, exc_type, exc, traceback):
        self.wrapper.flush()
        self.wrapper.detach()


def main():
    args = parse_args()
    gtf = args.gtf.resolve()
    output = args.output.resolve()
    tmp_dir = args.tmp_dir.resolve()
    if not gtf.is_file() or gtf.stat().st_size == 0:
        raise RuntimeError("GTF is missing or empty: {}".format(gtf))
    if output.suffix != ".gz":
        raise RuntimeError("Output must end in .gz: {}".format(output))
    tmp_dir.mkdir(parents=True, exist_ok=True)
    tmp_path = tmp_dir / (output.name + ".tmp.{}".format(os.getpid()))
    if tmp_path.exists():
        raise RuntimeError("Temporary path already exists: {}".format(tmp_path))
    try:
        transcripts, order, exon_length, exon_count = load_gtf(gtf)
        write_table(
            tmp_path, transcripts, order, exon_length, exon_count,
            args.source_annotation,
        )
        state = install_idempotently(tmp_path, output)
    finally:
        if tmp_path.exists():
            tmp_path.unlink()
    unversioned_counts = Counter(unversion(x) for x in order)
    ambiguous = sum(1 for count in unversioned_counts.values() if count > 1)
    print("{}\t{}".format(state, output))
    print("transcripts\t{}".format(len(order)))
    print("genes\t{}".format(len(set(transcripts[x]["gene_id"] for x in order))))
    print("ambiguous_unversioned_ids\t{}".format(ambiguous))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print("ERROR: {}".format(exc), file=sys.stderr)
        sys.exit(1)
