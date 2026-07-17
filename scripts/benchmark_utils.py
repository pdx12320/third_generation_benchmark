#!/usr/bin/env python3
"""Shared, dependency-light utilities for the structure-aware benchmark."""

import csv
import gzip
import hashlib
import io
import os
import re
from pathlib import Path


QUOTED_ATTRIBUTE = re.compile(r'(\S+)\s+"([^"]*)";')
VERSION_SUFFIX = re.compile(r"\.\d+$")
NA_VALUES = {"", "NA", "NaN", "nan", ".", "None", "none"}


def parse_gtf_attributes(text):
    """Return quoted GTF attributes without modifying identifier versions."""
    return dict(QUOTED_ATTRIBUTE.findall(text))


def unversion(identifier):
    """Remove a terminal dot-number version only; preserve the raw ID elsewhere."""
    return VERSION_SUFFIX.sub("", identifier or "")


def open_text(path, mode="rt"):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(str(path), mode, encoding=None if "b" in mode else "utf-8")
    return path.open(mode, encoding=None if "b" in mode else "utf-8")


def deterministic_gzip_text(path, compresslevel=1):
    """Context manager for deterministic gzip text; level 1 favors streaming speed."""
    raw = Path(path).open("wb")
    gz = gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=compresslevel)
    buffered = io.BufferedWriter(gz, buffer_size=4 * 1024 * 1024)
    text = io.TextIOWrapper(buffered, encoding="utf-8", newline="")

    class Context(object):
        def __enter__(self):
            return text

        def __exit__(self, exc_type, exc, tb):
            try:
                text.flush()
                text.detach()
                buffered.close()
                gz.close()
            finally:
                raw.close()

    return Context()


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def install_idempotently(tmp_path, output_path):
    """Install a new output, or verify an existing output is byte-identical."""
    tmp_path = Path(tmp_path)
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if output_path.exists():
        if output_path.stat().st_size == tmp_path.stat().st_size:
            if sha256(output_path) == sha256(tmp_path):
                tmp_path.unlink()
                return "unchanged"
        raise RuntimeError(
            "Refusing to overwrite non-identical output: {}. Reconcile explicitly.".format(
                output_path
            )
        )
    os.replace(str(tmp_path), str(output_path))
    return "created"


def make_tmp_path(output_path, tmp_dir):
    output_path = Path(output_path).resolve()
    tmp_dir = Path(tmp_dir).resolve()
    tmp_dir.mkdir(parents=True, exist_ok=True)
    path = tmp_dir / (output_path.name + ".tmp.{}".format(os.getpid()))
    if path.exists():
        raise RuntimeError("Temporary path already exists: {}".format(path))
    return path


def parse_number(value, source, row_number, column):
    if value in NA_VALUES:
        return None
    try:
        number = float(value)
    except ValueError:
        raise ValueError(
            "Non-numeric value in {} row {} column {}: {!r}".format(
                source, row_number, column, value
            )
        )
    if number != number or number in (float("inf"), float("-inf")):
        raise ValueError(
            "Non-finite value in {} row {} column {}: {!r}".format(
                source, row_number, column, value
            )
        )
    if number < 0:
        raise ValueError(
            "Negative abundance in {} row {} column {}: {}".format(
                source, row_number, column, number
            )
        )
    return number


def tsv_writer(handle, columns):
    return csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
