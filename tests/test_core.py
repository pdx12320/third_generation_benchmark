#!/usr/bin/env python3
"""Lightweight regression tests for benchmark parsing, mapping, and split safety."""

import csv
import gzip
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from benchmark_utils import unversion
from extract_transcript_features import IndexedFasta, build_rows, load_gtf
from map_transcripts_to_reference import map_one, reference_indexes
from parse_bambu import main as bambu_main
from parse_flair import main as flair_main
from parse_isoquant import main as isoquant_main
from train_tool_error_models import assert_no_gene_leakage, gene_grouped_folds


class CoreTests(unittest.TestCase):
    def test_transcript_id_normalization(self):
        self.assertEqual(unversion("ENST0001.12"), "ENST0001")
        self.assertEqual(unversion("FLAIR.abc"), "FLAIR.abc")

    def test_feature_fixture(self):
        transcripts, by_gene, order = load_gtf(ROOT / "tests/data/artificial.gtf")
        fasta = IndexedFasta(ROOT / "tests/data/artificial.fa", ROOT / "tests/data/artificial.fa.fai")
        try:
            rows = {x["canonical_transcript_id"]: x for x in build_rows(by_gene, order, fasta)}
        finally:
            fasta.close()
        self.assertEqual(rows["TX1.1"]["single_exon_transcript"], "yes")
        self.assertEqual(rows["TX2C.1"]["intron_retention_candidate"], "yes")
        self.assertEqual(rows["TX2B.1"]["unique_junction_count"], 1)

    def test_exact_mapping_and_ambiguity(self):
        reference = {
            "TX1.1": {"tid": "TX1.1", "gene_id": "G1", "chrom": "chrT", "strand": "+",
                      "exons": ((1, 10),), "junctions": ()},
            "TX1.2": {"tid": "TX1.2", "gene_id": "G1", "chrom": "chrT", "strand": "+",
                      "exons": ((20, 30),), "junctions": ()},
        }
        unv, exon, intron = reference_indexes(reference)
        exact = map_one("x", "S", "TX1.1", None, reference, unv, exon, intron, 20)
        self.assertEqual(exact["canonical_transcript_id"], "TX1.1")
        ambiguous = map_one("x", "S", "TX1", None, reference, unv, exon, intron, 20)
        self.assertEqual(ambiguous["ambiguous"], "yes")
        self.assertEqual(ambiguous["canonical_transcript_id"], "")
        tool_record = {"tid": "NOVEL", "gene_id": "", "chrom": "chrT", "strand": "+",
                       "exons": ((1, 10),), "junctions": ()}
        coordinate = map_one("x", "S", "NOVEL", tool_record, reference, unv, exon, intron, 20)
        self.assertEqual(coordinate["mapping_method"], "exact_exon_chain")
        self.assertEqual(coordinate["canonical_transcript_id"], "TX1.1")

    def write_manifest(self, root):
        path = root / "samples.tsv"
        path.write_text(
            "study_id\tdataset_id\tsample_id\nStudy1\tD1\tS1\nStudy1\tD1\tS2\n", encoding="utf-8")
        return path

    def test_three_matrix_parsers(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            tmp = root / "tmp"; tmp.mkdir()
            manifest = self.write_manifest(root)
            bdir = root / "bambu/Study1"; bdir.mkdir(parents=True)
            matrix = "TXNAME\tGENEID\tS1\tS2\nTX1.1\tG1\t1\t2\nNOVEL1\tG1\t0.5\t0\n"
            for name in ("counts_transcript.txt", "uniqueCounts_transcript.txt",
                         "fullLengthCounts_transcript.txt", "CPM_transcript.txt"):
                (bdir / name).write_text(matrix, encoding="utf-8")
            bambu_out = root / "bambu.tsv.gz"
            bambu_main(["--root", str(root / "bambu"), "--sample-manifest", str(manifest),
                        "--output", str(bambu_out), "--log", str(root / "bambu.log"), "--tmp-dir", str(tmp)])
            with gzip.open(str(bambu_out), "rt") as handle:
                self.assertEqual(sum(1 for _ in handle) - 1, 4)

            fdir = root / "flair/Study1"; fdir.mkdir(parents=True)
            (fdir / "Study1_Quant.counts.tsv").write_text(
                "ids\tS1_Study1_none\tS2_Study1_none\n1_TX1.1_G1\t1\t2\n", encoding="utf-8")
            (fdir / "Study1_Master.bed").write_text(
                "chrT\t0\t10\t1_TX1.1_G1\t1000\t+\t0\t10\t0\t1\t10,\t0,\n", encoding="utf-8")
            flair_out = root / "flair.tsv.gz"
            flair_main(["--root", str(root / "flair"), "--sample-manifest", str(manifest),
                        "--output", str(flair_out), "--log", str(root / "flair.log"), "--tmp-dir", str(tmp)])
            with gzip.open(str(flair_out), "rt") as handle:
                self.assertEqual(sum(1 for _ in handle) - 1, 2)

            idir = root / "isoquant/Study1/OUT"; idir.mkdir(parents=True)
            iq = "gene_id\tS1\tS2\nTX1.1\t1\t2\n"
            for name in ("OUT.transcript_grouped_file_name_counts.tsv", "OUT.transcript_grouped_file_name_tpm.tsv",
                         "OUT.discovered_transcript_grouped_file_name_counts.tsv", "OUT.discovered_transcript_grouped_file_name_tpm.tsv"):
                (idir / name).write_text(iq, encoding="utf-8")
            iq_out = root / "isoquant.tsv.gz"
            isoquant_main(["--root", str(root / "isoquant"), "--sample-manifest", str(manifest),
                           "--include-discovered", "--output", str(iq_out),
                           "--log", str(root / "iq.log"), "--tmp-dir", str(tmp)])
            with gzip.open(str(iq_out), "rt") as handle:
                self.assertEqual(sum(1 for _ in handle) - 1, 8)

    def test_gene_grouped_split_leakage_guard(self):
        assignment = gene_grouped_folds(["G1", "G1", "G2", "G3", "G4", "G5"], 3, 17)
        train = [gene for gene, fold in assignment.items() if fold != 0]
        test = [gene for gene, fold in assignment.items() if fold == 0]
        assert_no_gene_leakage(train, test)
        with self.assertRaises(ValueError):
            assert_no_gene_leakage(["G1", "G2"], ["G2", "G3"])


if __name__ == "__main__":
    unittest.main()
