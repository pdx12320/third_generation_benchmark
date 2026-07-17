#!/usr/bin/env python3
"""Extract coordinate- and sequence-based transcript structure features."""

import argparse
import bisect
import csv
import mmap
import os
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

from benchmark_utils import (
    deterministic_gzip_text,
    install_idempotently,
    make_tmp_path,
    parse_gtf_attributes,
    tsv_writer,
)


FEATURE_COLUMNS = [
    "canonical_transcript_id", "gene_id", "gene_name", "chromosome", "strand",
    "transcript_length", "exon_count", "intron_count", "mean_exon_length",
    "median_exon_length", "min_exon_length", "max_exon_length",
    "mean_intron_length", "median_intron_length", "min_intron_length",
    "max_intron_length", "gc_fraction", "gene_isoform_count",
    "relative_length_within_gene", "shared_tss_count", "shared_pas_count",
    "unique_exon_count", "unique_junction_count", "total_junction_count",
    "unique_junction_fraction", "maximum_shared_junction_fraction_with_sibling",
    "maximum_exon_chain_similarity_with_sibling", "single_exon_transcript",
    "intron_retention_candidate", "transcript_biotype", "cds_length",
    "five_prime_utr_length", "three_prime_utr_length",
]


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gtf", required=True, type=Path)
    parser.add_argument("--fasta", required=True, type=Path)
    parser.add_argument("--fai", type=Path, help="FASTA index; defaults to FASTA + .fai")
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--tmp-dir", required=True, type=Path)
    parser.add_argument("--limit-genes", type=int, default=None,
                        help="Test-only: stop after this many complete genes")
    return parser.parse_args(argv)


def merge_intervals(intervals):
    if not intervals:
        return []
    merged = []
    for start, end in sorted(set(intervals)):
        if not merged or start > merged[-1][1] + 1:
            merged.append([start, end])
        elif end > merged[-1][1]:
            merged[-1][1] = end
    return [(x[0], x[1]) for x in merged]


def interval_length(intervals):
    return sum(end - start + 1 for start, end in merge_intervals(intervals))


def summary(values):
    if not values:
        return ("NA", "NA", "NA", "NA")
    return (
        "{:.6g}".format(float(sum(values)) / len(values)),
        "{:.6g}".format(statistics.median(values)),
        min(values), max(values),
    )


class IndexedFasta(object):
    """Read indexed FASTA intervals without a third-party dependency."""

    def __init__(self, fasta, fai):
        self.handle = Path(fasta).open("rb")
        self.mm = mmap.mmap(self.handle.fileno(), 0, access=mmap.ACCESS_READ)
        self.index = {}
        with Path(fai).open("rt", encoding="utf-8") as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 5:
                    raise ValueError("Malformed FAI line: {}".format(line.rstrip()))
                self.index[fields[0]] = tuple(int(x) for x in fields[1:5])

    def close(self):
        self.mm.close()
        self.handle.close()

    def fetch(self, chrom, start, end):
        """Fetch a 1-based closed interval and return uppercase bytes."""
        if chrom not in self.index:
            raise KeyError("Contig absent from FASTA index: {}".format(chrom))
        length, offset, line_bases, line_width = self.index[chrom]
        if start < 1 or end < start or end > length:
            raise ValueError("Invalid FASTA interval {}:{}-{}".format(chrom, start, end))
        pos0 = start - 1
        remaining = end - start + 1
        pieces = []
        while remaining:
            within = pos0 % line_bases
            take = min(remaining, line_bases - within)
            byte_pos = offset + (pos0 // line_bases) * line_width + within
            pieces.append(self.mm[byte_pos:byte_pos + take])
            pos0 += take
            remaining -= take
        return b"".join(pieces).upper()


def load_gtf(path, limit_genes=None):
    transcripts = {}
    gene_order = []
    seen_genes = set()
    last_gene = None
    complete_gene_count = 0
    with Path(path).open("rt", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise ValueError("GTF line {} does not have 9 columns".format(line_number))
            chrom, source, feature, start, end, score, strand, frame, attrs_text = fields
            if feature not in ("transcript", "exon", "CDS", "five_prime_utr", "three_prime_utr"):
                continue
            attrs = parse_gtf_attributes(attrs_text)
            tid = attrs.get("transcript_id")
            gid = attrs.get("gene_id")
            if not tid or not gid:
                raise ValueError("Missing transcript_id/gene_id at GTF line {}".format(line_number))
            if last_gene is not None and gid != last_gene and gid not in seen_genes:
                complete_gene_count += 1
                if limit_genes is not None and complete_gene_count >= limit_genes:
                    break
            last_gene = gid
            if gid not in seen_genes:
                seen_genes.add(gid)
                gene_order.append(gid)
            record = transcripts.get(tid)
            if record is None:
                record = {
                    "tid": tid, "gene_id": gid, "gene_name": attrs.get("gene_name", "NA") or "NA",
                    "chromosome": chrom, "strand": strand,
                    "biotype": attrs.get("transcript_type", attrs.get("gene_type", "NA")) or "NA",
                    "exons": [], "cds": [], "five_utr": [], "three_utr": [],
                }
                transcripts[tid] = record
            elif record["gene_id"] != gid or record["chromosome"] != chrom or record["strand"] != strand:
                raise ValueError("Inconsistent GTF identity for {} at line {}".format(tid, line_number))
            interval = (int(start), int(end))
            if interval[1] < interval[0]:
                raise ValueError("Negative interval at GTF line {}".format(line_number))
            if feature == "exon":
                record["exons"].append(interval)
            elif feature == "CDS":
                record["cds"].append(interval)
            elif feature == "five_prime_utr":
                record["five_utr"].append(interval)
            elif feature == "three_prime_utr":
                record["three_utr"].append(interval)
    by_gene = defaultdict(list)
    for record in transcripts.values():
        record["exons"] = merge_intervals(record["exons"])
        if not record["exons"]:
            raise ValueError("Transcript has no exons: {}".format(record["tid"]))
        record["length"] = interval_length(record["exons"])
        record["junctions"] = [
            (record["exons"][i][1], record["exons"][i + 1][0])
            for i in range(len(record["exons"]) - 1)
        ]
        by_gene[record["gene_id"]].append(record)
    return transcripts, by_gene, [g for g in gene_order if g in by_gene]


def pairwise_maxima(records):
    n = len(records)
    max_exon = [None] * n
    max_junction = [None] * n
    if n == 1:
        return max_exon, max_junction
    exon_sets = [set(x["exons"]) for x in records]
    junction_sets = [set(x["junctions"]) for x in records]
    exon_inverted = defaultdict(list)
    junction_inverted = defaultdict(list)
    for i in range(n):
        for token in exon_sets[i]:
            exon_inverted[token].append(i)
        for token in junction_sets[i]:
            junction_inverted[token].append(i)
    exon_intersections = Counter()
    junction_intersections = Counter()
    for members in exon_inverted.values():
        for left_pos in range(len(members)):
            for right_pos in range(left_pos + 1, len(members)):
                exon_intersections[(members[left_pos], members[right_pos])] += 1
    for members in junction_inverted.values():
        for left_pos in range(len(members)):
            for right_pos in range(left_pos + 1, len(members)):
                junction_intersections[(members[left_pos], members[right_pos])] += 1
    max_exon = [0.0] * n
    for (i, j), intersection in exon_intersections.items():
        union = len(exon_sets[i]) + len(exon_sets[j]) - intersection
        similarity = float(intersection) / union if union else 1.0
        max_exon[i] = max(max_exon[i], similarity)
        max_exon[j] = max(max_exon[j], similarity)
    for (i, j), intersection in junction_intersections.items():
        if junction_sets[i]:
            value = float(intersection) / len(junction_sets[i])
            max_junction[i] = max(value, max_junction[i] or 0.0)
        if junction_sets[j]:
            value = float(intersection) / len(junction_sets[j])
            max_junction[j] = max(value, max_junction[j] or 0.0)
    for i in range(n):
        if junction_sets[i] and max_junction[i] is None:
            max_junction[i] = 0.0
    return max_exon, max_junction


def retention_candidates(records):
    intron_owners = defaultdict(set)
    for i, record in enumerate(records):
        for intron in record["junctions"]:
            intron_owners[intron].add(i)
    starts = sorted((intron[0], intron[1], owners) for intron, owners in intron_owners.items())
    start_values = [x[0] for x in starts]
    result = []
    for i, record in enumerate(records):
        candidate = False
        for exon_start, exon_end in record["exons"]:
            upper = bisect.bisect_right(start_values, exon_end)
            lower = bisect.bisect_left(start_values, exon_start)
            for intron_start, intron_end, owners in starts[lower:upper]:
                if intron_end <= exon_end and any(owner != i for owner in owners):
                    candidate = True
                    break
            if candidate:
                break
        result.append(candidate)
    return result


def format_float(value):
    return "NA" if value is None else "{:.8g}".format(value)


def build_rows(by_gene, gene_order, fasta):
    for gid in gene_order:
        records = sorted(by_gene[gid], key=lambda x: x["tid"])
        exon_counts = Counter(exon for record in records for exon in set(record["exons"]))
        junction_counts = Counter(j for record in records for j in set(record["junctions"]))
        tss_counts = Counter(
            record["exons"][0][0] if record["strand"] == "+" else record["exons"][-1][1]
            for record in records
        )
        pas_counts = Counter(
            record["exons"][-1][1] if record["strand"] == "+" else record["exons"][0][0]
            for record in records
        )
        longest = max(record["length"] for record in records)
        max_exon, max_junction = pairwise_maxima(records)
        retention = retention_candidates(records)
        for i, record in enumerate(records):
            exons = record["exons"]
            exon_lengths = [end - start + 1 for start, end in exons]
            intron_lengths = [right[0] - left[1] - 1 for left, right in zip(exons, exons[1:])]
            exon_mean, exon_median, exon_min, exon_max = summary(exon_lengths)
            intron_mean, intron_median, intron_min, intron_max = summary(intron_lengths)
            gc = 0
            acgt = 0
            for start, end in exons:
                seq = fasta.fetch(record["chromosome"], start, end)
                gc += seq.count(b"G") + seq.count(b"C")
                acgt += gc_count_valid(seq)
            tss = exons[0][0] if record["strand"] == "+" else exons[-1][1]
            pas = exons[-1][1] if record["strand"] == "+" else exons[0][0]
            unique_junctions = sum(junction_counts[x] == 1 for x in record["junctions"])
            total_junctions = len(record["junctions"])
            yield {
                "canonical_transcript_id": record["tid"], "gene_id": gid,
                "gene_name": record["gene_name"], "chromosome": record["chromosome"],
                "strand": record["strand"], "transcript_length": record["length"],
                "exon_count": len(exons), "intron_count": total_junctions,
                "mean_exon_length": exon_mean, "median_exon_length": exon_median,
                "min_exon_length": exon_min, "max_exon_length": exon_max,
                "mean_intron_length": intron_mean, "median_intron_length": intron_median,
                "min_intron_length": intron_min, "max_intron_length": intron_max,
                "gc_fraction": "NA" if acgt == 0 else "{:.8g}".format(float(gc) / acgt),
                "gene_isoform_count": len(records),
                "relative_length_within_gene": "{:.8g}".format(float(record["length"]) / longest),
                "shared_tss_count": tss_counts[tss] - 1, "shared_pas_count": pas_counts[pas] - 1,
                "unique_exon_count": sum(exon_counts[x] == 1 for x in set(exons)),
                "unique_junction_count": unique_junctions, "total_junction_count": total_junctions,
                "unique_junction_fraction": "NA" if total_junctions == 0 else "{:.8g}".format(float(unique_junctions) / total_junctions),
                "maximum_shared_junction_fraction_with_sibling": format_float(max_junction[i]),
                "maximum_exon_chain_similarity_with_sibling": format_float(max_exon[i]),
                "single_exon_transcript": "yes" if len(exons) == 1 else "no",
                "intron_retention_candidate": "yes" if retention[i] else "no",
                "transcript_biotype": record["biotype"],
                "cds_length": interval_length(record["cds"]) if record["cds"] else "NA",
                "five_prime_utr_length": interval_length(record["five_utr"]) if record["five_utr"] else "NA",
                "three_prime_utr_length": interval_length(record["three_utr"]) if record["three_utr"] else "NA",
            }


def gc_count_valid(seq):
    return seq.count(b"A") + seq.count(b"C") + seq.count(b"G") + seq.count(b"T")


def main(argv=None):
    args = parse_args(argv)
    fasta_path = args.fasta.resolve()
    fai_path = (args.fai or Path(str(args.fasta) + ".fai")).resolve()
    gtf_path = args.gtf.resolve()
    output = args.output.resolve()
    for path, label in ((gtf_path, "GTF"), (fasta_path, "FASTA"), (fai_path, "FAI")):
        if not path.is_file() or path.stat().st_size == 0:
            raise RuntimeError("{} missing or empty: {}".format(label, path))
    if output.suffix != ".gz":
        raise RuntimeError("Output must end in .gz: {}".format(output))
    tmp_path = make_tmp_path(output, args.tmp_dir)
    fasta = None
    row_count = 0
    try:
        transcripts, by_gene, gene_order = load_gtf(gtf_path, args.limit_genes)
        fasta = IndexedFasta(fasta_path, fai_path)
        with deterministic_gzip_text(tmp_path) as handle:
            writer = tsv_writer(handle, FEATURE_COLUMNS)
            writer.writeheader()
            for row in build_rows(by_gene, gene_order, fasta):
                writer.writerow(row)
                row_count += 1
        state = install_idempotently(tmp_path, output)
    finally:
        if fasta is not None:
            fasta.close()
        if tmp_path.exists():
            tmp_path.unlink()
    print("{}\t{}".format(state, output))
    print("transcripts\t{}".format(row_count))
    print("genes\t{}".format(len(gene_order)))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print("ERROR: {}".format(exc), file=sys.stderr)
        sys.exit(1)
