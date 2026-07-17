#!/usr/bin/env python3
"""Define truth-gated tool-error model schemas and gene-grouped split assignments."""

import argparse
import json
import random
import sys
from pathlib import Path

from benchmark_utils import install_idempotently, make_tmp_path


SCHEMAS = {
    "gene_grouped_splits": ["dataset_id", "study_id", "gene_id", "fold", "split_role", "seed"],
    "predicted_tool_errors": [
        "dataset_id", "sample_id", "canonical_transcript_id", "gene_id", "model",
        "predicted_error_bambu", "predicted_error_flair", "predicted_error_isoquant",
        "recommended_tool", "preference_status", "preference_tolerance", "fold",
    ],
    "tool_selector_evaluation": [
        "model", "validation_scheme", "held_out_dataset", "metric", "value", "n_transcripts", "n_genes",
    ],
}


def gene_grouped_folds(gene_ids, n_splits=5, seed=20260716):
    """Return gene->fold; a gene can occur in exactly one fold."""
    if n_splits < 2:
        raise ValueError("n_splits must be at least 2")
    genes = sorted(set(gene_ids))
    if len(genes) < n_splits:
        raise ValueError("Fewer genes than folds")
    rng = random.Random(seed)
    rng.shuffle(genes)
    assignment = {gene: index % n_splits for index, gene in enumerate(genes)}
    if set(assignment) != set(genes):
        raise AssertionError("Gene assignment failed")
    return assignment


def assert_no_gene_leakage(train_genes, test_genes):
    overlap = set(train_genes) & set(test_genes)
    if overlap:
        raise ValueError("Gene leakage between train and test: {}".format(sorted(overlap)[:5]))


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--schema-only", action="store_true",
                   help="Write output schemas without training; required when truth is unavailable")
    p.add_argument("--schema-output", type=Path)
    p.add_argument("--error-table", type=Path)
    p.add_argument("--tmp-dir", required=True, type=Path)
    p.add_argument("--seed", type=int, default=20260716)
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    if args.schema_only:
        if args.schema_output is None:
            raise ValueError("--schema-output is required with --schema-only")
        tmp = make_tmp_path(args.schema_output, args.tmp_dir)
        try:
            with tmp.open("wt", encoding="utf-8") as handle:
                json.dump({"truth_required": True, "fixed_random_seed": args.seed, "schemas": SCHEMAS},
                          handle, indent=2, sort_keys=True)
                handle.write("\n")
            state = install_idempotently(tmp, args.schema_output)
        finally:
            if tmp.exists():
                tmp.unlink()
        print("{}\t{}".format(state, args.schema_output.resolve()))
        return
    if args.error_table is None or not args.error_table.is_file():
        raise RuntimeError("A valid truth-based quantification_error_long table is required; refusing to train")
    raise RuntimeError(
        "Truth table supplied, but model fitting is intentionally gated pending dataset-held-out design review. "
        "No biological-data model was trained."
    )


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print("ERROR: {}".format(exc), file=sys.stderr)
        sys.exit(1)
