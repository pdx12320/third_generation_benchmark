#!/usr/bin/env python3
"""Combine validated tool-specific raw long tables without changing values."""

import argparse
import csv
import sys
from pathlib import Path

from benchmark_utils import deterministic_gzip_text, install_idempotently, make_tmp_path, open_text


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", required=True, action="append", type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--tmp-dir", required=True, type=Path)
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    tmp = make_tmp_path(args.output, args.tmp_dir)
    expected_header = None
    rows = 0
    try:
        with deterministic_gzip_text(tmp) as out:
            writer = None
            for source in args.input:
                with open_text(source, "rt") as handle:
                    reader = csv.DictReader(handle, delimiter="\t")
                    if expected_header is None:
                        expected_header = reader.fieldnames
                        writer = csv.DictWriter(out, fieldnames=expected_header, delimiter="\t", lineterminator="\n")
                        writer.writeheader()
                    elif reader.fieldnames != expected_header:
                        raise ValueError("Header mismatch in {}".format(source))
                    for row in reader:
                        writer.writerow(row)
                        rows += 1
        state = install_idempotently(tmp, args.output)
    finally:
        if tmp.exists():
            tmp.unlink()
    print("{}\t{}".format(state, args.output.resolve()))
    print("rows\t{}".format(rows))


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print("ERROR: {}".format(exc), file=sys.stderr)
        sys.exit(1)
