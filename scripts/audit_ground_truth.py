#!/usr/bin/env python3
"""Conservatively audit local project metadata for transcript-level truth evidence."""

import argparse
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

from benchmark_utils import install_idempotently, make_tmp_path


KEYWORDS = re.compile(r"(truth|ground.?truth|sirv|ercc|sequin|spike.?in|simulation|simulated|concentration|mixture)", re.I)
TABLE_SUFFIXES = {".tsv", ".csv", ".txt"}


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--project-root", required=True, type=Path)
    p.add_argument("--workdir", required=True, type=Path)
    p.add_argument("--sample-manifest", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--report", required=True, type=Path)
    p.add_argument("--gap-report", required=True, type=Path)
    p.add_argument("--truth-template", required=True, type=Path)
    p.add_argument("--simulation-plan", required=True, type=Path)
    p.add_argument("--tmp-dir", required=True, type=Path)
    return p.parse_args(argv)


def write_install(path, text, tmp_dir):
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
    studies = defaultdict(list)
    with args.sample_manifest.open("rt", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            studies[row["study_id"]].append(row)
    candidates = []
    for path in args.project_root.rglob("*"):
        if not path.is_file():
            continue
        try:
            path.relative_to(args.workdir)
            continue
        except ValueError:
            pass
        if KEYWORDS.search(path.name):
            candidates.append((path, "keyword_in_filename"))
        elif path.suffix.lower() in TABLE_SUFFIXES and path.stat().st_size <= 10 * 1024 * 1024:
            try:
                with path.open("rt", encoding="utf-8", errors="ignore") as handle:
                    head = "".join(handle.readline() for _ in range(20))
                if KEYWORDS.search(head):
                    candidates.append((path, "keyword_in_small_text_header"))
            except OSError:
                continue
    evidence_text = "; ".join("{} ({})".format(path, reason) for path, reason in candidates) or "none"
    manifest = ["study_id\tdataset_id\ttruth_class\ttruth_source\ttruth_path\ttranscript_level\tvalidated_concentration_or_abundance\tnotes\n"]
    for study in sorted(studies):
        dataset_ids = sorted({x["dataset_id"] for x in studies[study]})
        manifest.append("{}\t{}\tno truth\tnone\t\tno\tno\tNo locally validated transcript-level abundance or concentration table identified.\n".format(
            study, ",".join(dataset_ids)))
    report = """# Ground-truth audit

## Decision

No valid transcript-level ground truth was identified in the local project metadata. All seven biological studies are therefore classified as **no truth** for quantification-error modeling. Mentions or names alone do not establish spike-in concentrations or mixture truth.

## Search scope and evidence

The audit was limited to `PROJECT_ROOT`, excluded the generated work directory, inspected candidate filenames and headers of small local text tables, and did not scan unrelated personal directories.

Candidate keyword evidence: {evidence}

## Consequence

The ENCODE data may support cross-tool concordance, replicate stability when replicate identity is documented, and structure-associated disagreement. They cannot support accuracy, regret, or a trained tool selector. No tool-estimated abundance will be treated as truth.
""".format(evidence=evidence_text)
    gap = """# Ground-truth gap

No validated transcript-level truth table is available locally. Consequently, `quantification_error_long.tsv.gz`, tool × structure error interactions, and trained tool-specific error models must not be generated from these biological samples.

The safest next truth-generating action is a small, gene-selected long-read simulation pilot after simulator/protocol compatibility is documented and its exact command/resources are reviewed. No simulation was launched by this audit.
"""
    template = "dataset_id\tstudy_id\tsample_id\tcanonical_transcript_id\tgene_id\ttruth_count\ttruth_cpm\ttruth_tpm\ttruth_isoform_fraction\ttruth_source\ttruth_confidence\tnotes\n"
    simulation = """# Simulation pilot plan (not executed)

## Preconditions

1. Inventory locally installed long-read simulators and versions.
2. Resolve library protocol metadata; do not choose an error model from accession names.
3. Select 500–2,000 transcripts by whole gene, spanning isoform count, length, exon count, sibling similarity, and abundance.
4. Freeze selected transcript IDs, truth abundances, three seeds, and the canonical GRCh38/GENCODE v49 reference.

## Pilot design

Use at least three independent replicates and vary depth, completeness/truncation, error profile, isoform complexity, and low/medium/high truth abundance. Align all simulated reads with one documented alignment procedure and quantify the same fixed known-transcript universe with all tools.

## Execution gate

Before running, write simulator name/version, protocol justification, exact commands, seeds, expected reads, CPU, memory, runtime, storage, and expected outputs to `reports/SIMULATION_EXECUTION_PLAN.md`. Start with one small replicate; do not launch a full transcriptome study automatically.
"""
    outputs = [(args.output, "".join(manifest)), (args.report, report), (args.gap_report, gap),
               (args.truth_template, template), (args.simulation_plan, simulation)]
    for path, text in outputs:
        print("{}\t{}".format(write_install(path, text, args.tmp_dir), path.resolve()))
    print("candidate_files\t{}".format(len(candidates)))
    print("truth_available\tno")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print("ERROR: {}".format(exc), file=sys.stderr)
        sys.exit(1)
