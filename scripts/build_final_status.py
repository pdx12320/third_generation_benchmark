#!/usr/bin/env python3
"""Build the final evidence-backed status report from completed benchmark outputs."""

import argparse
import csv
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

from benchmark_utils import install_idempotently, make_tmp_path, open_text


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workdir", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--tmp-dir", required=True, type=Path)
    return p.parse_args(argv)


def read_tsv(path, compressed=False):
    with open_text(path, "rt") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def fmt_median(values, digits=3):
    return "NA" if not values else ("{:.%df}" % digits).format(statistics.median(values))


def main(argv=None):
    args = parse_args(argv)
    w = args.workdir
    bam = read_tsv(w / "manifests/bam_manifest.tsv")
    completion = read_tsv(w / "tables/qc/sample_tool_completion.tsv")
    tool_runs = read_tsv(w / "manifests/tool_run_manifest.tsv")
    mapping_summary = read_tsv(w / "tables/qc/transcript_mapping_summary.tsv")
    pairwise = read_tsv(w / "tables/standardized/pairwise_concordance.tsv")
    associations = read_tsv(w / "tables/standardized/structure_disagreement_associations.tsv")
    truth = read_tsv(w / "manifests/ground_truth_manifest.tsv")

    sample_tools = defaultdict(dict)
    for row in completion:
        sample_tools[(row["study_id"], row["sample_id"])][row["tool"]] = row["status"]
    triple = sorted(sample for (study, sample), tools in sample_tools.items()
                    if all(tools.get(tool) == "complete" for tool in ("bambu", "flair", "isoquant")))

    versions_modes = defaultdict(set)
    for row in tool_runs:
        versions_modes[row["tool"]].add((row["version"], row["mode"]))
    version_text = "; ".join("{}: {}".format(tool, ", ".join("{} / {}".format(*x) for x in sorted(values)))
                              for tool, values in sorted(versions_modes.items()))

    primary = Counter()
    universe = Counter()
    for row in mapping_summary:
        count = int(row["transcripts"])
        universe[(row["tool"], row["study_id"], row["transcript_universe"])] += count
        if row["transcript_universe"] == "reference_known_unambiguous":
            primary[(row["tool"], row["study_id"])] += count
    primary_text = "; ".join("{} {}={}".format(tool, study, count)
                             for (tool, study), count in sorted(primary.items()))

    overall = [row for row in pairwise if row["analysis_level"] == "transcript" and row["pseudocount_method"] == "fixed_0.1_cpm"]
    common = defaultdict(list)
    concordance = defaultdict(lambda: defaultdict(list))
    for row in overall:
        common[row["study_id"]].append(int(row["transcripts_compared"]))
        pair = "{}–{}".format(row["tool_a"], row["tool_b"])
        if row["spearman_log1p_cpm"] != "NA":
            concordance[pair]["rho"].append(float(row["spearman_log1p_cpm"]))
        concordance[pair]["absdiff"].append(float(row["median_absolute_log2_difference"]))
        concordance[pair]["zero"].append(float(row["zero_nonzero_disagreement"]))
    common_text = "; ".join("{}={}".format(study, int(statistics.median(values))) for study, values in sorted(common.items()))
    disagreement_text = "; ".join(
        "{} median Spearman={:.3f}, median absolute log2 difference={:.3f}, median zero/nonzero disagreements={:.0f}".format(
            pair, statistics.median(values["rho"]), statistics.median(values["absdiff"]), statistics.median(values["zero"]))
        for pair, values in sorted(concordance.items()) if values["rho"])

    adjusted = [row for row in associations if row["model"] == "structure_plus_abundance" and row["term"] in {
        "log_transcript_length", "exon_count", "log_gene_isoform_count", "unique_junction_fraction",
        "maximum_exon_chain_similarity_with_sibling", "single_exon_transcript"}]
    association_text = "; ".join("{} β={} (95% CI {} to {})".format(
        row["term"], row["estimate"], row["ci95_low"], row["ci95_high"]) for row in adjusted)

    mapping_problems = Counter()
    with open_text(w / "tables/standardized/transcript_id_mapping.tsv.gz", "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["exclusion_reason"]:
                mapping_problems[row["exclusion_reason"]] += 1
    mapping_problem_text = "; ".join("{}={}".format(k, v) for k, v in mapping_problems.most_common(8)) or "none"

    truth_available = any(row["transcript_level"] == "yes" and row["validated_concentration_or_abundance"] == "yes" for row in truth)
    report = """# Final status

## Answers to the required questions

1. **BAM files and samples:** {bam_count} BAMs representing {sample_count} samples.
2. **BAM integrity:** {bam_pass} of {bam_count} passed quickcheck, index-presence, and coordinate-sort checks.
3. **Complete Bambu/FLAIR/IsoQuant samples:** {triple_count}; {triple_samples}.
4. **Versions and modes:** {versions_modes}.
5. **Genome and annotation compatibility:** all BAMs and recorded IsoQuant commands use the same 195-contig GRCh38 no-alt genome; the canonical annotation is GENCODE v49. Byte-identical Bambu/FLAIR annotation provenance was not found, so compatibility is enforced by explicit mapping rather than assumed.
6. **Fair-comparison decision:** category **B**, comparable only after transcript mapping/filtering. Raw discovery/extended-catalog results remain category **C**, whole-pipeline concordance only; they are not category A.
7. **Unambiguous common-reference mappings:** per tool/study primary counts are {primary_counts}. The all-three-tool common primary universe per study is {common_counts}.
8. **Main transcript-ID/mapping problems:** {mapping_problems}.
9. **Main cross-tool disagreements:** {disagreement}.
10. **Structure associations after abundance adjustment:** {associations}. These are associations with disagreement, not accuracy.
11. **Valid transcript-level truth:** {truth_status}. No tool agreement, majority vote, or short-read concordance was treated as truth.
12. **Legitimate error model:** {model_status} The biological ENCODE samples were not used to train a tool selector.
13. **Remaining work:** obtain or generate validated transcript-level truth; resolve protocol metadata; review a simulator/protocol match; write `SIMULATION_EXECUTION_PLAN.md`; run only a small simulation pilot before any full benchmark. Truth-based error tables, tool × structure error interactions, and tool-specific error models remain gated.
14. **Single safest next action:** review and approve a small gene-selected simulation execution plan using the frozen GRCh38/GENCODE v49 reference, after a compatible simulator and library error model are identified.

## Completed phases

Phases 0–8 are complete to the extent supported by local data. No alignment, Bambu, FLAIR, IsoQuant, simulation, or truth-based model was rerun. Phase 9 execution and Phases 10–12 remain truth-gated.

## Important interpretation

Real-data results measure concordance, disagreement, and structure-associated disagreement. They do not measure quantification accuracy. Replicate stability was not estimated because local replicate identifiers were blank and no replicate relationship was assumed.
""".format(
        bam_count=len(bam), sample_count=len(sample_tools), bam_pass=sum(x["status"] == "pass" for x in bam),
        triple_count=len(triple), triple_samples=", ".join(triple), versions_modes=version_text,
        primary_counts=primary_text, common_counts=common_text, mapping_problems=mapping_problem_text,
        disagreement=disagreement_text, associations=association_text,
        truth_status="available" if truth_available else "not available",
        model_status="trainable" if truth_available else "not trainable",
    )
    tmp = make_tmp_path(args.output, args.tmp_dir)
    try:
        with tmp.open("wt", encoding="utf-8") as handle:
            handle.write(report)
        state = install_idempotently(tmp, args.output)
    finally:
        if tmp.exists():
            tmp.unlink()
    print("{}\t{}".format(state, args.output.resolve()))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print("ERROR: {}".format(exc), file=sys.stderr)
        sys.exit(1)
