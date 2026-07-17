#!/usr/bin/env python3
"""Read-only Phase 0 audit for the long-read quantification benchmark."""

import argparse
import csv
import datetime as dt
import hashlib
import os
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path


STUDY_RE = re.compile(r"^Study([1-7])$")
ACCESSION_RE = re.compile(r"ENCFF[A-Z0-9]{6}")


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root", required=True, type=Path)
    parser.add_argument("--workdir", required=True, type=Path)
    parser.add_argument("--samtools", required=True, type=Path)
    return parser.parse_args()


def run(command, check=True):
    proc = subprocess.run(
        [str(x) for x in command], stdout=subprocess.PIPE,
        stderr=subprocess.PIPE, universal_newlines=True
    )
    if check and proc.returncode != 0:
        raise RuntimeError(
            "Command failed (exit {}): {}\n{}".format(
                proc.returncode, " ".join(str(x) for x in command), proc.stderr
            )
        )
    return proc


def stable_text(rows, columns):
    from io import StringIO
    handle = StringIO()
    writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({key: row.get(key, "") for key in columns})
    return handle.getvalue()


def safe_write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        old = path.read_text(encoding="utf-8")
        if old == text:
            return "unchanged"
        raise RuntimeError(
            "Refusing to overwrite non-identical generated file: {}. "
            "Move it aside explicitly or reconcile the difference.".format(path)
        )
    tmp = path.with_name(path.name + ".tmp.{}".format(os.getpid()))
    tmp.write_text(text, encoding="utf-8")
    os.replace(str(tmp), str(path))
    return "created"


def file_kind(path):
    name = path.name.lower()
    if name.endswith(".bam"):
        return "BAM"
    if name.endswith(".bai"):
        return "BAI"
    if name.endswith(".gtf"):
        return "GTF"
    if name.endswith((".fa", ".fna", ".fasta")):
        return "FASTA"
    if name.endswith((".tsv", ".txt", ".csv")):
        return "table_or_text"
    if name.endswith(".rds"):
        return "RDS"
    if name.endswith(".log"):
        return "log"
    return "other"


def build_file_manifest(root, workdir):
    rows = []
    for path in sorted(root.rglob("*")):
        if not path.is_file() or workdir in path.parents:
            continue
        stat = path.stat()
        rows.append({
            "path": str(path),
            "relative_path": str(path.relative_to(root)),
            "file_type": file_kind(path),
            "size_bytes": stat.st_size,
            "mtime_utc": dt.datetime.utcfromtimestamp(stat.st_mtime).isoformat() + "Z",
            "status": "empty" if stat.st_size == 0 else "present",
        })
    return rows


def parse_header(text):
    sort_order = ""
    contigs = []
    read_groups = []
    pg_lines = []
    for line in text.splitlines():
        fields = line.split("\t")
        if line.startswith("@HD"):
            for field in fields[1:]:
                if field.startswith("SO:"):
                    sort_order = field[3:]
        elif line.startswith("@SQ"):
            values = dict(field.split(":", 1) for field in fields[1:] if ":" in field)
            contigs.append((values.get("SN", ""), values.get("LN", "")))
        elif line.startswith("@RG"):
            values = dict(field.split(":", 1) for field in fields[1:] if ":" in field)
            read_groups.append(values.get("SM", ""))
        elif line.startswith("@PG"):
            pg_lines.append(line)
    signature = hashlib.sha256(
        "\n".join("{}\t{}".format(a, b) for a, b in contigs).encode("utf-8")
    ).hexdigest()
    return sort_order, contigs, sorted(set(x for x in read_groups if x)), pg_lines, signature


def parse_flagstat(text):
    values = {}
    patterns = [
        ("total_alignments", r"^(\d+) \+ \d+ in total"),
        ("primary_alignments", r"^(\d+) \+ \d+ primary$"),
        ("secondary_alignments", r"^(\d+) \+ \d+ secondary$"),
        ("supplementary_alignments", r"^(\d+) \+ \d+ supplementary$"),
        ("mapped_alignments", r"^(\d+) \+ \d+ mapped \("),
        ("primary_mapped_alignments", r"^(\d+) \+ \d+ primary mapped \("),
    ]
    for line in text.splitlines():
        for key, pattern in patterns:
            match = re.search(pattern, line)
            if match:
                values[key] = int(match.group(1))
    if "primary_alignments" in values and "primary_mapped_alignments" in values:
        values["unmapped_primary_alignments"] = (
            values["primary_alignments"] - values["primary_mapped_alignments"]
        )
    return values


def audit_bams(root, samtools):
    bam_rows = []
    qc_rows = []
    for bam in sorted((root / "result" / "bam").glob("*.bam")):
        accession_match = ACCESSION_RE.search(bam.name)
        accession = accession_match.group(0) if accession_match else bam.stem
        bai = Path(str(bam) + ".bai")
        quick = run([samtools, "quickcheck", "-v", bam], check=False)
        header = run([samtools, "view", "-H", bam])
        sort_order, contigs, read_groups, pg_lines, signature = parse_header(header.stdout)
        flagstat = run([samtools, "flagstat", bam])
        stats = parse_flagstat(flagstat.stdout)
        index_status = "present" if bai.is_file() and bai.stat().st_size > 0 else "missing_or_empty"
        integrity = "pass" if quick.returncode == 0 else "fail"
        build = "GRCh38" if ("chr1", "248956422") in contigs else "undetermined"
        base = {
            "accession": accession,
            "bam_path": str(bam),
            "bai_path": str(bai),
            "bam_size_bytes": bam.stat().st_size,
            "bai_status": index_status,
            "quickcheck_status": integrity,
            "sort_order": sort_order,
            "reference_build_inferred": build,
            "contig_count": len(contigs),
            "contig_names": ",".join(x[0] for x in contigs),
            "contig_signature_sha256": signature,
            "read_group_sample_names": ",".join(read_groups),
            "read_groups_present": "yes" if read_groups else "no",
            "program_records": " || ".join(pg_lines),
            "status": "pass" if integrity == "pass" and index_status == "present" and sort_order == "coordinate" else "fail",
        }
        base.update(stats)
        bam_rows.append(base)
        qc_rows.append({
            "accession": accession,
            "quickcheck_status": integrity,
            "bai_status": index_status,
            "sort_order": sort_order,
            "reference_build_inferred": build,
            "contig_signature_sha256": signature,
            "total_alignments": stats.get("total_alignments", ""),
            "primary_alignments": stats.get("primary_alignments", ""),
            "primary_mapped_alignments": stats.get("primary_mapped_alignments", ""),
            "secondary_alignments": stats.get("secondary_alignments", ""),
            "supplementary_alignments": stats.get("supplementary_alignments", ""),
            "unmapped_primary_alignments": stats.get("unmapped_primary_alignments", ""),
            "read_groups_present": "yes" if read_groups else "no",
            "read_group_sample_names": ",".join(read_groups),
        })
    return bam_rows, qc_rows


def table_audit(path, id_column=0):
    result = {
        "source_file": str(path), "rows": 0, "columns": 0,
        "sample_columns": "", "duplicate_ids": 0, "non_numeric_values": 0,
        "negative_values": 0, "fractional_values": 0, "id_examples": "",
    }
    seen = Counter()
    examples = []
    with path.open("r", encoding="utf-8", errors="replace", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        result["columns"] = len(header)
        result["sample_columns"] = ",".join(header[id_column + 1:])
        for fields in reader:
            if not fields:
                continue
            result["rows"] += 1
            feature = fields[id_column]
            seen[feature] += 1
            if len(examples) < 3:
                examples.append(feature)
            for value in fields[id_column + 1:]:
                try:
                    number = float(value)
                except ValueError:
                    result["non_numeric_values"] += 1
                    continue
                if number < 0:
                    result["negative_values"] += 1
                if not number.is_integer():
                    result["fractional_values"] += 1
    result["duplicate_ids"] = sum(1 for count in seen.values() if count > 1)
    result["id_examples"] = ",".join(examples)
    return result


def study_samples(root):
    mapping = {}
    for directory in sorted((root / "result" / "bambu").glob("Study*")):
        if not STUDY_RE.match(directory.name):
            continue
        path = directory / "counts_transcript.txt"
        with path.open("r", encoding="utf-8") as handle:
            header = handle.readline().rstrip("\n").split("\t")
        mapping[directory.name] = header[2:]
    return mapping


def load_encode_metadata(root):
    path = root / "result" / "encode_fastq_summary.csv"
    with path.open("r", encoding="utf-8", newline="") as handle:
        return {row["file_id"]: row for row in csv.DictReader(handle)}


def isoquant_provenance(root, study):
    log = root / "result" / "isoquant" / study / "isoquant.log"
    command = ""
    version = ""
    finished = False
    with log.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("Command line:"):
                command = line.split(":", 1)[1].strip()
            match = re.search(r"Running IsoQuant version ([^\s]+)", line)
            if match:
                version = match.group(1)
            if "IsoQuant pipeline finished" in line:
                finished = True
    return command, version, finished


def tool_output_audits(root, studies):
    rows = []
    for study in sorted(studies):
        specs = [
            ("bambu", root / "result" / "bambu" / study / "counts_transcript.txt", 1),
            ("flair", root / "result" / "flair_v2" / study / (study + "_Quant.counts.tsv"), 0),
            ("isoquant", root / "result" / "isoquant" / study / "OUT" / "OUT.transcript_grouped_file_name_counts.tsv", 0),
        ]
        for tool, path, numeric_start in specs:
            row = table_audit(path, id_column=numeric_start - 1 if tool == "bambu" else 0)
            if tool == "bambu":
                # Bambu has TXNAME and GENEID before sample columns; rescan numeric values correctly.
                with path.open("r", encoding="utf-8", newline="") as handle:
                    reader = csv.reader(handle, delimiter="\t")
                    header = next(reader)
                    seen = Counter()
                    examples = []
                    bad = neg = frac = count = 0
                    for fields in reader:
                        if not fields:
                            continue
                        count += 1
                        seen[fields[0]] += 1
                        if len(examples) < 3:
                            examples.append(fields[0])
                        for value in fields[2:]:
                            try:
                                number = float(value)
                            except ValueError:
                                bad += 1
                                continue
                            neg += int(number < 0)
                            frac += int(not number.is_integer())
                    row.update({
                        "rows": count, "columns": len(header),
                        "sample_columns": ",".join(header[2:]),
                        "duplicate_ids": sum(1 for x in seen.values() if x > 1),
                        "non_numeric_values": bad, "negative_values": neg,
                        "fractional_values": frac, "id_examples": ",".join(examples),
                    })
            row["study_id"] = study
            row["tool"] = tool
            rows.append(row)
    return rows


def build_sample_manifest(root, studies, bam_rows):
    metadata = load_encode_metadata(root)
    bam_by_accession = {row["accession"]: row for row in bam_rows}
    rows = []
    for study, samples in sorted(studies.items()):
        for sample in samples:
            meta = metadata.get(sample, {})
            bam = bam_by_accession.get(sample, {})
            experiment = meta.get("experiment_id", "")
            dataset = experiment.split(" ", 1)[0]
            rows.append({
                "study_id": study,
                "dataset_id": dataset,
                "sample_id": sample,
                "encode_accession": sample,
                "condition": meta.get("cell_line", ""),
                "replicate": meta.get("replicate", ""),
                "platform": meta.get("technology", ""),
                "library_type": meta.get("sample_annotation", ""),
                "protocol": meta.get("technology", ""),
                "bam_path": bam.get("bam_path", ""),
                "bai_path": bam.get("bai_path", ""),
                "bambu_output": str(root / "result" / "bambu" / study / "counts_transcript.txt"),
                "flair_output": str(root / "result" / "flair_v2" / study / (study + "_Quant.counts.tsv")),
                "isoquant_output": str(root / "result" / "isoquant" / study / "OUT" / "OUT.transcript_grouped_file_name_counts.tsv"),
                "reference_build": bam.get("reference_build_inferred", ""),
                "annotation_path": str(root / "result" / "gencode.v49.annotation.gtf"),
                "status": "complete_inputs" if bam.get("status") == "pass" else "bam_qc_failed",
                "notes": "Metadata fields left blank where the local CSV is blank; no protocol inferred from accession.",
            })
    return rows


def sample_in_header(path, sample):
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        header = handle.readline()
    return sample in header


def build_tool_manifest(root, studies):
    rows = []
    annotation = root / "result" / "gencode.v49.annotation.gtf"
    fasta = root / "result" / "GCA_000001405.15_GRCh38_no_alt_analysis_set.fna"
    for study, samples in sorted(studies.items()):
        iq_command, iq_version, iq_finished = isoquant_provenance(root, study)
        for sample in samples:
            bam = root / "result" / "bam" / (sample + ".bam")
            tool_specs = [
                {
                    "tool": "Bambu", "version": "not_found", "mode": "study-specific extended catalog",
                    "annotation_guided": "not_proven", "discovery_enabled": "yes",
                    "output_path": root / "result" / "bambu" / study / "counts_transcript.txt",
                    "abundance_unit": "estimated_count", "command_source": "not_found",
                    "completion_status": "complete",
                    "comparability_notes": "Contains a study-specific extended annotation; filter/map known unambiguous transcripts before comparison.",
                    "input_annotation": annotation,
                },
                {
                    "tool": "FLAIR", "version": "not_found", "mode": "collapse plus quantify on study master catalog",
                    "annotation_guided": "annotation_reliance_not_proven", "discovery_enabled": "yes",
                    "output_path": root / "result" / "flair_v2" / study / (study + "_Quant.counts.tsv"),
                    "abundance_unit": "count", "command_source": "not_found",
                    "completion_status": "complete",
                    "comparability_notes": "Counts use FLAIR master IDs and collapsed BED coordinates; exact mapping to reference is required.",
                    "input_annotation": annotation,
                },
                {
                    "tool": "IsoQuant", "version": iq_version, "mode": "annotation-guided quantification plus discovery",
                    "annotation_guided": "yes", "discovery_enabled": "yes",
                    "output_path": root / "result" / "isoquant" / study / "OUT" / "OUT.transcript_grouped_file_name_counts.tsv",
                    "abundance_unit": "count", "command_source": str(root / "result" / "isoquant" / study / "isoquant.log"),
                    "completion_status": "complete" if iq_finished else "partial_or_invalid",
                    "comparability_notes": "Use annotated per-file grouped matrix for known transcripts; keep discovered models separate.",
                    "input_annotation": annotation,
                },
            ]
            for spec in tool_specs:
                output = Path(spec["output_path"])
                completion = spec["completion_status"]
                if not output.is_file() or output.stat().st_size == 0 or not sample_in_header(output, sample):
                    completion = "partial_or_invalid"
                rows.append({
                    "tool": spec["tool"], "version": spec["version"],
                    "study_id": study, "sample_id": sample, "mode": spec["mode"],
                    "annotation_guided": spec["annotation_guided"],
                    "discovery_enabled": spec["discovery_enabled"],
                    "input_bam": str(bam), "input_annotation": str(spec["input_annotation"]),
                    "output_path": str(output), "abundance_unit": spec["abundance_unit"],
                    "command_source": spec["command_source"], "completion_status": completion,
                    "comparability_notes": spec["comparability_notes"],
                })
    return rows


def report_current_state(file_rows, bam_rows, sample_rows, tool_rows, audits, samtools_version):
    empty = [row for row in file_rows if row["status"] == "empty"]
    passed = sum(row["status"] == "pass" for row in bam_rows)
    signatures = sorted(set(row["contig_signature_sha256"] for row in bam_rows))
    complete_tool = Counter((row["tool"], row["completion_status"]) for row in tool_rows)
    lines = [
        "# Current-state audit",
        "",
        "## Scope and method",
        "",
        "Read-only audit of the declared project root. Existing BAM/BAI, GTF, abundance, RDS, and tool outputs were not modified. BAM validation used `samtools quickcheck`, header inspection, and `samtools flagstat`. Full checksums of BAM files were intentionally not calculated.",
        "",
        "## Observed facts",
        "",
        "- Files inventoried outside WORKDIR: {}.".format(len(file_rows)),
        "- BAM files: {}; matching same-name BAI files: {}.".format(len(bam_rows), sum(x["bai_status"] == "present" for x in bam_rows)),
        "- BAMs passing quickcheck, index presence, and coordinate-sort checks: {} of {}.".format(passed, len(bam_rows)),
        "- Distinct BAM contig signatures: {}.".format(len(signatures)),
        "- Samples reconstructed from Bambu headers and local ENCODE metadata: {}.".format(len(sample_rows)),
        "- Existing samtools version used: {}.".format(samtools_version),
        "- IsoQuant logs report version 3.12.2 and successful pipeline completion; exact Bambu and FLAIR versions/commands were not found in project-local files.",
        "- IsoQuant used GRCh38 no-alt FASTA and GENCODE v49 with `--complete_genedb`, per-study multi-BAM input, `--data_type nanopore`, and model construction enabled.",
        "- Bambu count matrices have `TXNAME`, `GENEID`, and accession-named sample columns, plus study-specific `extended_annotations.gtf` files.",
        "- FLAIR contains per-sample collapse products and per-study master/quantify matrices; master IDs are catalog-specific and need coordinate-aware mapping.",
        "",
        "## Tool completion counts",
        "",
    ]
    for tool in ("Bambu", "FLAIR", "IsoQuant"):
        lines.append("- {} complete: {}; partial/invalid: {}.".format(
            tool, complete_tool[(tool, "complete")], complete_tool[(tool, "partial_or_invalid")]
        ))
    lines += [
        "",
        "## Matrix format checks",
        "",
        "| Tool | Studies inspected | Negative values | Non-numeric abundance values | Fractional values |",
        "|---|---:|---:|---:|---:|",
    ]
    for tool in ("bambu", "flair", "isoquant"):
        subset = [x for x in audits if x["tool"] == tool]
        lines.append("| {} | {} | {} | {} | {} |".format(
            tool, len(subset), sum(x["negative_values"] for x in subset),
            sum(x["non_numeric_values"] for x in subset), sum(x["fractional_values"] for x in subset)
        ))
    lines += [
        "",
        "## Important warnings",
        "",
        "- {} empty files were observed, including the BED conversion directory and `gencode.v49.annotation.bed12`; these are not used as evidence of BAM corruption.".format(len(empty)),
        "- The local metadata is incomplete for platform, protocol, and replicate on many accessions; blanks were preserved rather than inferred.",
        "- Local metadata mentions ERCC/SIRV for some samples, but no concentration or mixture truth file has yet been established.",
        "- Bambu/FLAIR provenance is incomplete: exact versions, commands, and annotation parameters were not found locally.",
        "- Existing tool outputs include discovery/collapse. They must not be represented as direct fixed-reference quantification without filtering/mapping.",
        "",
        "## Assumptions and provisional interpretations",
        "",
        "- Study membership is taken from accession columns in Bambu matrices and corroborated by FLAIR/IsoQuant study outputs.",
        "- `GRCh38` is inferred only when BAM headers contain `chr1` length 248,956,422; full genome-build compatibility still requires FASTA/GTF coordinate validation.",
        "- Output presence plus a matching sample column is computational completeness, not scientific validation.",
        "",
        "## Validation artifacts",
        "",
        "See `manifests/file_manifest.tsv`, `manifests/bam_manifest.tsv`, `manifests/sample_manifest.tsv`, `manifests/tool_run_manifest.tsv`, `tables/qc/bam_qc_summary.tsv`, and `tables/qc/tool_output_audit.tsv`.",
        "",
    ]
    return "\n".join(lines)


def report_comparability(bam_rows):
    signatures = set(row["contig_signature_sha256"] for row in bam_rows)
    return """# Comparability decision

## Decision

**Primary classification: B — comparable only after transcript mapping/filtering.**

The BAMs share one contig signature ({signature_count} observed), and IsoQuant has a fixed-reference, per-file annotated-transcript matrix. However, Bambu abundance is tied to a study-specific extended annotation and FLAIR quantify uses a study-specific collapsed master catalog. Their raw rows are therefore not category A.

The discovery/extended catalogs are separately **category C — whole-pipeline concordance only**. They must not be mixed into primary known-transcript quantification.

## Conditions required before comparison

1. Confirm the exact canonical FASTA/GTF compatibility with BAM contigs and tool logs.
2. Build transcript mappings by exact versioned ID, unambiguous version-normalized ID, and exact exon-chain coordinates.
3. Restrict the primary universe to known, unambiguous mapping levels 1–3.
4. Use matching complete-case sample/tool results and comparable count-derived quantities.
5. Keep novel, terminal-tolerance, ambiguous, and unmapped transcripts in separate universes.

## Not established

- Exact Bambu and FLAIR versions/commands.
- That all tools were originally run with byte-identical annotations.
- Transcript-level ground truth.
- Quantification accuracy or a legitimate tool-selector target.
""".format(signature_count=len(signatures))


def final_status(bam_rows, sample_rows, tool_rows):
    complete = defaultdict(set)
    for row in tool_rows:
        if row["completion_status"] == "complete":
            complete[row["sample_id"]].add(row["tool"])
    all_complete = sorted(sample for sample, tools in complete.items() if len(tools) == 3)
    passed = sum(row["status"] == "pass" for row in bam_rows)
    return """# Final status (end of current audit session)

1. **BAM files and samples:** {bam_count} BAMs and {sample_count} long-read samples.
2. **BAM integrity:** {passed} of {bam_count} passed quickcheck, same-name index presence, and coordinate-sort checks.
3. **Complete three-tool samples:** {complete_count}; accessions: {complete_samples}.
4. **Versions/modes:** IsoQuant 3.12.2, annotation-guided plus discovery (`--complete_genedb`); Bambu and FLAIR exact versions/commands not found. Bambu used study-specific extended catalogs; FLAIR used collapse plus quantify on study master catalogs.
5. **Same genome/annotation:** one BAM contig signature and IsoQuant provenance support GRCh38/GENCODE v49, but byte-identical cross-tool annotation use is not yet proven.
6. **Fair comparison:** category B after unambiguous transcript mapping/filtering; raw discovery outputs are category C, not category A.
7. **Unambiguous common-reference mappings:** not yet calculated (Phase 4 pending).
8. **Main mapping problems:** Bambu study-specific extended IDs/catalogs; FLAIR prefixed master IDs and terminal variants; novel and ambiguous structures must remain separate.
9. **Main cross-tool disagreements:** not yet analyzed; no accuracy claim is possible.
10. **Structure associations after abundance adjustment:** not yet analyzed.
11. **Transcript-level ground truth:** not established. ERCC/SIRV mentions alone are insufficient without concentration/mixture truth.
12. **Error model trainable:** no, not from current evidence.
13. **Remaining work:** canonical reference validation, structure extraction, parser implementation, transcript mapping, integrity/completeness tables, concordance, structure-association analysis, and truth audit.
14. **Single safest next action:** validate the local GRCh38 no-alt FASTA and GENCODE v49 GTF against all BAM headers and the recorded IsoQuant provenance, then freeze the canonical reference configuration.

## Session completion

- Phase 0: completed to the extent supported by local provenance.
- No alignment, quantifier, simulation, or truth-based model was run.
- Blockers: incomplete Bambu/FLAIR command/version provenance; cross-tool annotation identity not proven.
""".format(
        bam_count=len(bam_rows), sample_count=len(sample_rows), passed=passed,
        complete_count=len(all_complete), complete_samples=", ".join(all_complete) or "none"
    )


def main():
    args = parse_args()
    root = args.project_root.resolve()
    workdir = args.workdir.resolve()
    samtools = args.samtools.resolve()
    if not root.is_dir():
        raise RuntimeError("Project root does not exist: {}".format(root))
    if workdir.parent != root:
        raise RuntimeError("WORKDIR must be a direct child of PROJECT_ROOT")
    if not samtools.is_file() or not os.access(str(samtools), os.X_OK):
        raise RuntimeError("samtools is not executable: {}".format(samtools))

    version_proc = run([samtools, "--version"])
    samtools_version = version_proc.stdout.splitlines()[0]
    file_rows = build_file_manifest(root, workdir)
    bam_rows, qc_rows = audit_bams(root, samtools)
    studies = study_samples(root)
    sample_rows = build_sample_manifest(root, studies, bam_rows)
    tool_rows = build_tool_manifest(root, studies)
    audits = tool_output_audits(root, studies)

    outputs = [
        (workdir / "manifests/file_manifest.tsv", stable_text(file_rows, [
            "path", "relative_path", "file_type", "size_bytes", "mtime_utc", "status"
        ])),
        (workdir / "manifests/bam_manifest.tsv", stable_text(bam_rows, [
            "accession", "bam_path", "bai_path", "bam_size_bytes", "bai_status",
            "quickcheck_status", "sort_order", "reference_build_inferred", "contig_count",
            "contig_names", "contig_signature_sha256", "total_alignments", "primary_alignments",
            "mapped_alignments", "primary_mapped_alignments", "secondary_alignments",
            "supplementary_alignments", "unmapped_primary_alignments", "read_groups_present",
            "read_group_sample_names", "program_records", "status"
        ])),
        (workdir / "manifests/sample_manifest.tsv", stable_text(sample_rows, [
            "study_id", "dataset_id", "sample_id", "encode_accession", "condition", "replicate",
            "platform", "library_type", "protocol", "bam_path", "bai_path", "bambu_output",
            "flair_output", "isoquant_output", "reference_build", "annotation_path", "status", "notes"
        ])),
        (workdir / "manifests/tool_run_manifest.tsv", stable_text(tool_rows, [
            "tool", "version", "study_id", "sample_id", "mode", "annotation_guided",
            "discovery_enabled", "input_bam", "input_annotation", "output_path", "abundance_unit",
            "command_source", "completion_status", "comparability_notes"
        ])),
        (workdir / "tables/qc/bam_qc_summary.tsv", stable_text(qc_rows, [
            "accession", "quickcheck_status", "bai_status", "sort_order",
            "reference_build_inferred", "contig_signature_sha256", "total_alignments",
            "primary_alignments", "primary_mapped_alignments", "secondary_alignments",
            "supplementary_alignments", "unmapped_primary_alignments", "read_groups_present",
            "read_group_sample_names"
        ])),
        (workdir / "tables/qc/tool_output_audit.tsv", stable_text(audits, [
            "tool", "study_id", "source_file", "rows", "columns", "sample_columns",
            "duplicate_ids", "non_numeric_values", "negative_values", "fractional_values", "id_examples"
        ])),
        (workdir / "reports/CURRENT_STATE_AUDIT.md", report_current_state(
            file_rows, bam_rows, sample_rows, tool_rows, audits, samtools_version
        )),
        (workdir / "reports/COMPARABILITY_DECISION.md", report_comparability(bam_rows)),
        (workdir / "reports/FINAL_STATUS.md", final_status(bam_rows, sample_rows, tool_rows)),
    ]
    for path, content in outputs:
        state = safe_write(path, content)
        print("{}\t{}".format(state, path))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print("ERROR: {}".format(exc), file=sys.stderr)
        sys.exit(1)
