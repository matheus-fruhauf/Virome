"""Software tests for the phylogeny helpers; every fixture here is synthetic."""
from __future__ import annotations
import importlib.util
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from Bio import Phylo

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("midpoint_test_helper", ROOT / "scripts/utils/root_mrbayes_midpoint.py")
MIDPOINT = importlib.util.module_from_spec(spec)
spec.loader.exec_module(MIDPOINT)


class PhylogenyTests(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory(prefix="virome_phylogeny_test_")
        self.work = Path(self.directory.name)

    def tearDown(self):
        self.directory.cleanup()

    def run_script(self, relative, *arguments, expected=0, env=None):
        result = subprocess.run(
            [sys.executable, str(ROOT / relative), *map(str, arguments)],
            capture_output=True, text=True, env=env)
        self.assertEqual(result.returncode, expected, result.stderr + result.stdout)
        return result

    def write_fasta(self, path, n=21):
        records = [("SAMPLE_Hubei62_NODE_281_RdRP", "ACDEFGHIKLMN")]
        records += [(f"T{i:02d}", "ACDEFGHIKLMN") for i in range(1, n)]
        path.write_text("".join(f">{name}\n{seq}\n" for name, seq in records))
        return path

    def tree(self):
        return Phylo.read(io.StringIO(
            "((A:0.123456789,B:0.2)0.9123456789:0.4,"
            "(C:0.1,D:0.1)0.77:0.2,E:1.2);"), "newick")

    def test_midpoint_preserves_splits_support_and_distances(self):
        source = self.tree()
        before = MIDPOINT.support_by_split(source)
        derived = MIDPOINT.midpoint_copy(source)
        self.assertEqual(MIDPOINT.support_by_split(derived), before)
        self.assertEqual(MIDPOINT.nontrivial_splits(source), MIDPOINT.nontrivial_splits(derived))
        self.assertLess(MIDPOINT.validate_preserved(source, derived), 1e-12)
        self.assertEqual(MIDPOINT.support_by_split(source), before)
        self.assertFalse(source.rooted)
        self.assertTrue(derived.rooted)

    def test_nexus_translation_annotations_and_serialization(self):
        source = self.work / "source.con.tre"
        source.write_text(
            "#NEXUS\nbegin trees;\n"
            "translate 1 A, 2 'B name', 3 C, 4 D, 5 E;\n"
            "tree con_all_compat = [&U] "
            "((1:0.123456789,2:0.2)[&prob=0.9123456789,prob_stddev=0.001]:0.4,"
            "(3:0.1,4:0.1)[&prob=0.77]:0.2,5:1.2);\nend;\n")
        output, validation = self.work / "rooted.nwk", self.work / "validation.tsv"
        self.run_script("scripts/utils/root_mrbayes_midpoint.py",
                        source, output, validation, "--expected-taxa", 5)
        original, rooted = MIDPOINT.read_tree(source), MIDPOINT.read_tree(output)
        self.assertIn("B name", MIDPOINT.tip_names(rooted))
        self.assertLess(MIDPOINT.validate_preserved(original, rooted), 1e-12)
        self.assertIn("split_support_preserved\ttrue", validation.read_text())
        self.assertIn("0.9123456789", output.read_text())
        self.assertNotIn("prob_stddev", output.read_text())
        self.assertIn("prob_stddev", source.read_text())

    def test_generic_helper_accepts_21_tips_without_old_focal_clade(self):
        path = self.work / "star21.nwk"
        path.write_text("(" + ",".join(f"T{i:02d}:{i / 20}" for i in range(1, 22)) + ");\n")
        output, validation = self.work / "out.nwk", self.work / "check.tsv"
        self.run_script("scripts/utils/root_mrbayes_midpoint.py",
                        path, output, validation, "--expected-taxa", 21)
        self.assertEqual(len(MIDPOINT.tip_names(MIDPOINT.read_tree(output))), 21)
        self.run_script("scripts/utils/root_mrbayes_midpoint.py",
                        path, self.work / "bad.nwk", self.work / "bad.tsv",
                        "--expected-taxa", 19, expected=2)
        self.assertFalse((self.work / "bad.nwk").exists())

    def test_invalid_lengths_and_conflicting_support_are_rejected(self):
        missing = Phylo.read(io.StringIO("(A:0.1,B:0.2,C);"), "newick")
        with self.assertRaisesRegex(ValueError, "branch lengths"):
            MIDPOINT.midpoint_copy(missing)
        conflict = Phylo.read(io.StringIO(
            "((A:0.1,B:0.2)0.9:0.3,(C:0.1,D:0.2)0.8:0.3);"), "newick")
        with self.assertRaisesRegex(ValueError, "Conflicting support"):
            MIDPOINT.midpoint_copy(conflict)
        zero = Phylo.read(io.StringIO("(A:0,B:0,C:0);"), "newick")
        with self.assertRaisesRegex(ValueError, "positive"):
            MIDPOINT.midpoint_copy(zero)

    def test_nexus_builder_preserves_settings_and_checks_count(self):
        alignment = self.write_fasta(self.work / "alignment.faa")
        nexus, validation = self.work / "analysis.nex", self.work / "validation.tsv"
        self.run_script("scripts/build_rdrp_nexus_ntax.py",
                        alignment, nexus, validation, "--expected-taxa", 21)
        text = nexus.read_text()
        for expected in (
            "ntax=21 nchar=12", "seed=20260731 swapseed=20260731",
            "lset rates=invgamma", "prset aamodelpr=mixed", "ngen=1000000",
            "nruns=2", "nchains=4", "temp=0.2", "samplefreq=100",
            "sump relburnin=yes burninfrac=0.25",
            "sumt contype=allcompat relburnin=yes burninfrac=0.25"):
            self.assertIn(expected, text)
        self.run_script("scripts/build_rdrp_nexus_ntax.py",
                        alignment, self.work / "bad.nex", self.work / "bad.tsv",
                        "--expected-taxa", 19, expected=2)
        self.assertFalse((self.work / "bad.nex").exists())

    def test_crop_rejects_duplicate_or_ragged_alignment(self):
        source, output = self.work / "aln.faa", self.work / "cropped.faa"
        source.write_text(">S\n--ACD--\n>R\nTTACDTT\n")
        self.run_script("scripts/utils/crop_alignment_to_sample.py", source, "S", output)
        self.assertEqual(output.read_text(), ">S\nACD\n>R\nACD\n")
        source.write_text(">S\nACD\n>S\nACD\n")
        output.unlink()
        result = subprocess.run([sys.executable, str(ROOT / "scripts/utils/crop_alignment_to_sample.py"),
                                 str(source), "S", str(output)], capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Duplicate", result.stderr)
        self.assertFalse(output.exists())
        source.write_text(">S\nACD\n>R\nAC\n")
        result = subprocess.run([sys.executable, str(ROOT / "scripts/utils/crop_alignment_to_sample.py"),
                                 str(source), "S", str(output)], capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Ragged", result.stderr)

    def test_runner_help_missing_input_and_missing_executable(self):
        runner = ROOT / "scripts/hubei62_mrbayes_21taxa.sh"
        result = subprocess.run(["bash", str(runner), "--help"], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0)
        output = self.work / "not_created"
        result = subprocess.run(["bash", str(runner), str(self.work / "absent.faa"), str(output)],
                                capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(output.exists())
        raw = self.write_fasta(self.work / "raw21.faa")
        env = dict(os.environ, PYTHON_BIN=sys.executable, MAFFT_BIN=str(self.work / "missing_mafft"))
        result = subprocess.run(["bash", str(runner), str(raw), str(output)],
                                capture_output=True, text=True, env=env)
        self.assertEqual(result.returncode, 127, result.stderr)
        self.assertIn("Required executable not found", result.stderr)
        self.assertFalse(output.exists())

    def test_renderer_preserves_source_and_uses_current_style(self):
        tree_path = self.work / "rooted.nwk"
        tree = MIDPOINT.midpoint_copy(self.tree())
        Phylo.write(tree, tree_path, "newick", format_confidence="%.15g", format_branch_length="%.15g")
        original = tree_path.read_bytes()
        labels = self.work / "labels.tsv"
        labels.write_text(
            "sequence_id\tlabel\trole\nA\tA reference virus\treference\n"
            "B\tB study sequence\tstudy\nC\tC reference virus\tother\n"
            "D\tD reference virus\tother\nE\tE reference virus\tother\n")
        self.run_script("scripts/render_hubei62_21taxa_article_layout.py",
                        tree_path, labels, self.work / "preview", "--expected-taxa", 5)
        self.assertEqual(tree_path.read_bytes(), original)
        audit = json.loads((self.work / "preview.render.json").read_text())
        self.assertFalse(audit["midpoint_rooting_performed"])
        self.assertEqual(audit["tip_count"], 5)
        self.assertEqual(audit["branches_and_ordinary_text"], "#000000")
        self.assertEqual(audit["support_fontsize_pt"], 8)
        text = (self.work / "preview.svg").read_text()
        xml = ET.fromstring(text)
        branch_groups = [node for node in xml.iter() if node.attrib.get("id", "").startswith("branch-")]
        self.assertGreater(len(branch_groups), 0)
        for group in branch_groups:
            for path in group.iter("{http://www.w3.org/2000/svg}path"):
                self.assertIn("stroke: #000000", path.attrib.get("style", ""))
        self.assertIn("#c62828", text)
        self.assertIn("#1565c0", text)
        self.assertNotIn("#6a1fb3", text)
        self.assertNotIn("Bayesian RdRP phylogeny", text)
        self.assertIn("0.1 substitutions/site", text)
        for extension in ("png", "pdf", "svg"):
            self.assertGreater((self.work / ("preview." + extension)).stat().st_size, 1000)

    def test_renderer_rejects_different_support_tree(self):
        tree_path, source_path = self.work / "tree.nwk", self.work / "wrong.nwk"
        Phylo.write(self.tree(), tree_path, "newick")
        source_path.write_text("((A:0.1,C:0.1)0.9:0.4,(B:0.2,D:0.1)0.8:0.2,E:1.2);")
        labels = self.work / "labels.tsv"
        labels.write_text("sequence_id\tlabel\trole\n" + "".join(f"{x}\t{x}\tother\n" for x in "ABCDE"))
        self.run_script("scripts/render_hubei62_21taxa_article_layout.py",
                        tree_path, labels, self.work / "wrong",
                        "--support-tree", source_path, "--expected-taxa", 5, expected=2)
        self.assertFalse((self.work / "wrong.png").exists())


if __name__ == "__main__":
    unittest.main()
