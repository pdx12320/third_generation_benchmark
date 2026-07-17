#!/usr/bin/env python3
"""Map Bambu, FLAIR, and IsoQuant transcript catalogs to a fixed reference."""

import argparse
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

from benchmark_utils import deterministic_gzip_text, install_idempotently, make_tmp_path, parse_gtf_attributes, tsv_writer, unversion


COLUMNS = [
    "tool", "study_id", "tool_transcript_id", "canonical_transcript_id", "gene_id",
    "mapping_method", "mapping_confidence", "number_of_candidates", "terminal_difference_5p",
    "terminal_difference_3p", "ambiguous", "exclusion_reason", "transcript_universe",
]


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reference-gtf", required=True, type=Path)
    p.add_argument("--bambu-root", required=True, type=Path)
    p.add_argument("--flair-root", required=True, type=Path)
    p.add_argument("--isoquant-root", required=True, type=Path)
    p.add_argument("--sample-manifest", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--summary", required=True, type=Path)
    p.add_argument("--tmp-dir", required=True, type=Path)
    p.add_argument("--terminal-tolerance", type=int, default=20)
    p.add_argument("--study", action="append", help="Restrict to one/more studies (pilot)")
    return p.parse_args(argv)


def load_gtf_catalog(path):
    records = {}
    with Path(path).open("rt", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise ValueError("GTF line {} in {} does not have 9 fields".format(line_number, path))
            chrom, source, feature, start, end, score, strand, frame, attrs_text = fields
            if feature not in ("transcript", "exon"):
                continue
            attrs = parse_gtf_attributes(attrs_text)
            tid = attrs.get("transcript_id")
            if not tid:
                raise ValueError("Missing transcript_id in {} line {}".format(path, line_number))
            rec = records.setdefault(tid, {
                "tid": tid, "gene_id": attrs.get("gene_id", ""), "chrom": chrom,
                "strand": strand, "exons": [],
            })
            if rec["chrom"] != chrom or rec["strand"] != strand:
                raise ValueError("Inconsistent catalog coordinates for {} in {}".format(tid, path))
            if feature == "exon":
                rec["exons"].append((int(start), int(end)))
    for tid, rec in records.items():
        rec["exons"] = tuple(sorted(set(rec["exons"])))
        if not rec["exons"]:
            raise ValueError("Transcript {} has no exons in {}".format(tid, path))
        rec["junctions"] = tuple(
            (rec["exons"][i][1], rec["exons"][i + 1][0])
            for i in range(len(rec["exons"]) - 1)
        )
    return records


def load_bed_catalog(path):
    records = {}
    with Path(path).open("rt", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                raise ValueError("BED12 line {} in {} has fewer than 12 fields".format(line_number, path))
            chrom, chrom_start, chrom_end, tid = fields[:4]
            strand = fields[5]
            block_count = int(fields[9])
            sizes = [int(x) for x in fields[10].rstrip(",").split(",") if x]
            starts = [int(x) for x in fields[11].rstrip(",").split(",") if x]
            if len(sizes) != block_count or len(starts) != block_count:
                raise ValueError("BED12 block mismatch in {} line {}".format(path, line_number))
            base = int(chrom_start)
            exons = tuple((base + offset + 1, base + offset + size) for size, offset in zip(sizes, starts))
            if tid in records:
                raise ValueError("Duplicate BED transcript ID in {}: {}".format(path, tid))
            records[tid] = {"tid": tid, "gene_id": "", "chrom": chrom, "strand": strand,
                            "exons": exons, "junctions": tuple((exons[i][1], exons[i + 1][0]) for i in range(len(exons) - 1))}
    return records


def load_matrix_ids(path):
    ids = []
    with Path(path).open("rt", encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, None)
        if not header or len(header) < 2:
            raise ValueError("Malformed abundance matrix: {}".format(path))
        for line_number, row in enumerate(reader, 2):
            if len(row) != len(header):
                raise ValueError("Wrong field count in {} line {}".format(path, line_number))
            ids.append(row[0])
    if len(ids) != len(set(ids)):
        raise ValueError("Duplicate transcript IDs in matrix: {}".format(path))
    return ids


def reference_indexes(reference):
    unversioned = defaultdict(list)
    exon = defaultdict(list)
    intron = defaultdict(list)
    for tid, rec in reference.items():
        unversioned[unversion(tid)].append(tid)
        exon[(rec["chrom"], rec["strand"], rec["exons"])].append(tid)
        if rec["junctions"]:
            intron[(rec["chrom"], rec["strand"], rec["junctions"])].append(tid)
    return unversioned, exon, intron


def terminal_differences(tool_rec, ref_rec):
    if tool_rec["strand"] == "+":
        return (tool_rec["exons"][0][0] - ref_rec["exons"][0][0],
                tool_rec["exons"][-1][1] - ref_rec["exons"][-1][1])
    return (ref_rec["exons"][-1][1] - tool_rec["exons"][-1][1],
            ref_rec["exons"][0][0] - tool_rec["exons"][0][0])


def compatible_terminal_exons(tool_rec, ref_rec):
    left_a, right_a = tool_rec["exons"][0], tool_rec["exons"][-1]
    left_b, right_b = ref_rec["exons"][0], ref_rec["exons"][-1]
    return max(left_a[0], left_b[0]) <= min(left_a[1], left_b[1]) and max(right_a[0], right_b[0]) <= min(right_a[1], right_b[1])


def result_row(tool, study, tid, candidates, method, confidence, reference, tool_rec=None,
               exclusion="", universe="reference_known_unambiguous"):
    ambiguous = len(candidates) > 1
    canonical = candidates[0] if len(candidates) == 1 else ""
    gene = reference[canonical]["gene_id"] if canonical else ""
    diff5 = diff3 = "NA"
    if canonical and tool_rec is not None:
        diff5, diff3 = terminal_differences(tool_rec, reference[canonical])
    if ambiguous:
        universe = "ambiguous_or_unmapped"
        exclusion = exclusion or "multiple_reference_candidates"
        confidence = "ambiguous"
    return {
        "tool": tool, "study_id": study, "tool_transcript_id": tid,
        "canonical_transcript_id": canonical, "gene_id": gene,
        "mapping_method": method, "mapping_confidence": confidence,
        "number_of_candidates": len(candidates), "terminal_difference_5p": diff5,
        "terminal_difference_3p": diff3, "ambiguous": "yes" if ambiguous else "no",
        "exclusion_reason": exclusion, "transcript_universe": universe,
    }


def map_one(tool, study, tid, tool_rec, reference, unversioned_index, exon_index, intron_index, tolerance):
    if tid in reference:
        return result_row(tool, study, tid, [tid], "exact_reference_id", "primary", reference, tool_rec)
    unv = unversioned_index.get(unversion(tid), [])
    if unv:
        return result_row(tool, study, tid, unv, "unambiguous_version_normalized_id", "primary", reference, tool_rec)
    if tool_rec is None:
        return result_row(tool, study, tid, [], "unmapped", "none", reference,
                          exclusion="no_catalog_coordinates_and_no_id_match", universe="ambiguous_or_unmapped")
    exact = exon_index.get((tool_rec["chrom"], tool_rec["strand"], tool_rec["exons"]), [])
    if exact:
        return result_row(tool, study, tid, exact, "exact_exon_chain", "primary", reference, tool_rec)
    if tool_rec["junctions"]:
        candidates = [x for x in intron_index.get((tool_rec["chrom"], tool_rec["strand"], tool_rec["junctions"]), [])
                      if compatible_terminal_exons(tool_rec, reference[x])]
        if candidates:
            row = result_row(tool, study, tid, candidates, "exact_intron_chain_compatible_terminals",
                             "secondary", reference, tool_rec, universe="ambiguous_or_unmapped")
            if len(candidates) == 1:
                d5, d3 = terminal_differences(tool_rec, reference[candidates[0]])
                if abs(d5) <= tolerance and abs(d3) <= tolerance:
                    row["mapping_method"] = "exact_intron_chain_terminal_tolerance_{}nt".format(tolerance)
                    row["mapping_confidence"] = "secondary_tolerance"
                    row["transcript_universe"] = "known_plus_terminal_tolerance"
                else:
                    row["exclusion_reason"] = "terminal_difference_exceeds_{}nt".format(tolerance)
            return row
    return result_row(tool, study, tid, [], "no_reference_match", "novel", reference, tool_rec,
                      exclusion="not_in_primary_reference", universe="discovered_or_novel")


def studies_from_manifest(path):
    studies = []
    with path.open("rt", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["study_id"] not in studies:
                studies.append(row["study_id"])
    return sorted(studies)


def main(argv=None):
    args = parse_args(argv)
    studies = sorted(args.study or studies_from_manifest(args.sample_manifest))
    reference = load_gtf_catalog(args.reference_gtf)
    unversioned_index, exon_index, intron_index = reference_indexes(reference)
    tmp_output = make_tmp_path(args.output, args.tmp_dir)
    tmp_summary = make_tmp_path(args.summary, args.tmp_dir)
    counts = Counter()
    try:
        with deterministic_gzip_text(tmp_output) as handle:
            writer = tsv_writer(handle, COLUMNS)
            writer.writeheader()
            for tool in ("bambu", "flair", "isoquant"):
                for study in studies:
                    if tool == "bambu":
                        catalog = load_gtf_catalog(args.bambu_root / study / "extended_annotations.gtf")
                        ids = sorted(catalog)
                    elif tool == "flair":
                        catalog = load_bed_catalog(args.flair_root / study / (study + "_Master.bed"))
                        ids = sorted(catalog)
                    else:
                        matrix = args.isoquant_root / study / "OUT" / "OUT.transcript_grouped_file_name_counts.tsv"
                        discovered_matrix = args.isoquant_root / study / "OUT" / "OUT.discovered_transcript_grouped_file_name_counts.tsv"
                        ids = sorted(set(load_matrix_ids(matrix)) | set(load_matrix_ids(discovered_matrix)))
                        catalog = load_gtf_catalog(args.isoquant_root / study / "OUT" / "OUT.transcript_models.gtf")
                    group_rows = []
                    for tid in ids:
                        row = map_one(tool, study, tid, catalog.get(tid), reference, unversioned_index,
                                      exon_index, intron_index, args.terminal_tolerance)
                        group_rows.append(row)
                    reverse_counts = Counter(
                        row["canonical_transcript_id"] for row in group_rows
                        if row["canonical_transcript_id"] and row["transcript_universe"] == "reference_known_unambiguous"
                    )
                    for row in group_rows:
                        canonical = row["canonical_transcript_id"]
                        if canonical and row["transcript_universe"] == "reference_known_unambiguous" and reverse_counts[canonical] > 1:
                            row["canonical_transcript_id"] = ""
                            row["gene_id"] = ""
                            row["mapping_confidence"] = "ambiguous"
                            row["ambiguous"] = "yes"
                            row["exclusion_reason"] = "multiple_tool_transcripts_map_same_reference"
                            row["transcript_universe"] = "ambiguous_or_unmapped"
                        writer.writerow(row)
                        counts[(tool, study, row["mapping_method"], row["transcript_universe"], row["ambiguous"])] += 1
        with tmp_summary.open("wt", encoding="utf-8") as handle:
            handle.write("tool\tstudy_id\tmapping_method\ttranscript_universe\tambiguous\ttranscripts\n")
            for key in sorted(counts):
                handle.write("{}\t{}\t{}\t{}\t{}\t{}\n".format(*(key + (counts[key],))))
        out_state = install_idempotently(tmp_output, args.output)
        summary_state = install_idempotently(tmp_summary, args.summary)
    finally:
        for path in (tmp_output, tmp_summary):
            if path.exists():
                path.unlink()
    print("{}\t{}".format(out_state, args.output.resolve()))
    print("{}\t{}".format(summary_state, args.summary.resolve()))
    print("reference_transcripts\t{}".format(len(reference)))
    print("mapped_catalog_rows\t{}".format(sum(counts.values())))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print("ERROR: {}".format(exc), file=sys.stderr)
        sys.exit(1)
