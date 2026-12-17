"""Test the verifier's failure behaviour on disposable copies of the tree.

Run: python3 -m unittest discover -s tests -p test_verification.py -v
"""
import csv
import hashlib
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]


def refresh_existing_checksums(root):
    manifest = root / "SHA256SUMS.txt"
    lines = []
    for line in manifest.read_text().splitlines():
        if line.strip():
            name = line[66:]
            lines.append(hashlib.sha256((root / name).read_bytes()).hexdigest() + "  " + name)
    manifest.write_text("\n".join(lines) + "\n")


def mutate_tsv(path, field, delta):
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields, rows = reader.fieldnames, list(reader)
    rows[0][field] = str(float(rows[0][field]) + delta)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


class VerificationRegressionTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="virome_failure_test_")
        self.addCleanup(self.temporary.cleanup)
        self.copy = Path(self.temporary.name) / "repo"
        shutil.copytree(ROOT, self.copy,
                        ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc", "work"))

    def verify(self):
        return subprocess.run([sys.executable, "-I", str(self.copy / "scripts/verify_repository.py")],
                              cwd=self.copy, capture_output=True, text=True, timeout=120)

    def assert_failed(self, result):
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertNotIn("ALL CHECKS PASSED", result.stdout)

    def test_unmodified_copy_passes(self):
        result = self.verify()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("ALL CHECKS PASSED", result.stdout)

    def test_checksum_mismatch_fails(self):
        path = self.copy / "README.md"
        path.write_text(path.read_text() + "\nDeliberate checksum test.\n")
        result = self.verify()
        self.assert_failed(result)
        self.assertIn("Checksum mismatch", result.stderr)

    def test_grouping_mismatch_fails_after_checksums_are_updated(self):
        mutate_tsv(self.copy / "data/grouping/component_members.tsv", "length_nt", 1)
        refresh_existing_checksums(self.copy)
        result = self.verify()
        self.assert_failed(result)
        self.assertIn("Grouping mismatch", result.stderr)

    def test_final_nucleotide_mismatch_fails_after_checksums_are_updated(self):
        path = self.copy / "data/results/deposited_sequences.fasta"
        lines = path.read_text().splitlines()
        for i, line in enumerate(lines):
            if line and not line.startswith(">"):
                lines[i] = ("A" if line[0] != "A" else "C") + line[1:]
                break
        path.write_text("\n".join(lines) + "\n")
        refresh_existing_checksums(self.copy)
        self.assert_failed(self.verify())

    def test_final_metric_mismatch_fails_after_checksums_are_updated(self):
        mutate_tsv(self.copy / "data/results/final_metrics.tsv", "mean_depth_mapq20", 1)
        refresh_existing_checksums(self.copy)
        self.assert_failed(self.verify())


if __name__ == "__main__":
    unittest.main()
