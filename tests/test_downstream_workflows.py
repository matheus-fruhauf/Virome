"""Regression tests for path handling, schema checks and failure paths.

External programs are replaced by stubs, so these tests exercise the stage
plumbing rather than tool output.
"""
import csv
import os
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
CHECK = runpy.run_path(str(ROOT / 'scripts/check_final_dereplication.py'))['check']
DEPTH = runpy.run_path(str(ROOT / 'scripts/coverage_inputs.py'))['load_depth_by_group']


class DereplicationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        self.fasta = self.base / 'test.fasta'
        self.fasta.write_text('>a\n' + 'A' * 100 + '\n>b\n' + 'C' * 200 + '\n')
        self.table = self.base / 'hits.tsv'

    def write(self, extra=(), self_hits=True):
        rows = ([['a', 'a', 100, 100, 100, 100, 1, 100, 1, 100, 200, 100],
                 ['b', 'b', 100, 200, 200, 200, 1, 200, 1, 200, 400, 100]] if self_hits else [])
        rows.extend(extra)
        with self.table.open('w', newline='') as handle:
            csv.writer(handle, delimiter='\t').writerows(rows)

    def test_distinct_records_pass(self):
        self.write()
        self.assertEqual(CHECK(self.fasta, self.table), (2, []))

    def test_boundary_duplicate_is_detected(self):
        self.write([['a', 'b', 95, 100, 200, 85, 1, 85, 1, 85, 150, 85]])
        self.assertEqual(len(CHECK(self.fasta, self.table)[1]), 1)

    def test_subthreshold_coverage_does_not_count(self):
        self.write([['a', 'b', 99, 100, 200, 84, 1, 84, 1, 84, 150, 84]])
        self.assertEqual(CHECK(self.fasta, self.table)[1], [])

    def test_subthreshold_identity_does_not_count(self):
        self.write([['a', 'b', 94.999, 100, 200, 85, 1, 85, 1, 85, 150, 85]])
        self.assertEqual(CHECK(self.fasta, self.table)[1], [])

    def test_highest_bitscore_hsp_is_used(self):
        self.write([['a', 'b', 90, 100, 200, 90, 1, 90, 1, 90, 150, 90],
                    ['a', 'b', 99, 100, 200, 60, 1, 60, 1, 60, 100, 90]])
        self.assertEqual(CHECK(self.fasta, self.table)[1], [])

    def test_max_directional_identity_uses_shorter_coverage(self):
        self.write([['a', 'b', 94, 100, 200, 85, 1, 85, 1, 85, 150, 85],
                    ['b', 'a', 96, 200, 100, 85, 1, 85, 1, 85, 160, 43]])
        self.assertEqual(len(CHECK(self.fasta, self.table)[1]), 1)

    def test_empty_output_fails(self):
        self.write(self_hits=False)
        with self.assertRaisesRegex(ValueError, 'Missing full self-hits'):
            CHECK(self.fasta, self.table)

    def test_missing_self_hit_fails(self):
        self.write([['a', 'a', 100, 100, 100, 100, 1, 100, 1, 100, 200, 100]], self_hits=False)
        with self.assertRaisesRegex(ValueError, 'Missing full self-hits'):
            CHECK(self.fasta, self.table)

    def test_legacy_ten_column_output_fails(self):
        self.write([['a', 'b', 95, 100, 200, 85, 1, 85, 1, 85]])
        with self.assertRaisesRegex(ValueError, 'expected 12 columns'):
            CHECK(self.fasta, self.table)

    def test_wrong_length_fails(self):
        self.write([['a', 'b', 95, 101, 200, 85, 1, 85, 1, 85, 150, 85]])
        with self.assertRaisesRegex(ValueError, 'length mismatch'):
            CHECK(self.fasta, self.table)


class CoverageCoordinatesTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        self.group = 'Contig_consensus_grp_99_test'
        self.depth = self.base / 'depth.tsv'
        self.depth.write_text(''.join(f'{self.group}\t{i}\t{i}\n' for i in range(1, 6)))
        self.manifest = self.base / 'manifest.tsv'
        self.manifest.write_text('group_id\tinput_length_nt\tretained_start_1based\tretained_end_1based\tstrand\tfinal_length_nt\n'
                                 + f'{self.group}\t5\t2\t4\t-\t3\n')

    def test_slice_precedes_reverse_orientation(self):
        self.assertEqual(DEPTH(self.depth, self.manifest, ['grp_99']), {'grp_99': [4, 3, 2]})

    def test_missing_depth_positions_fail(self):
        self.depth.write_text(f'{self.group}\t1\t1\n{self.group}\t3\t3\n')
        with self.assertRaisesRegex(ValueError, 'out-of-order'):
            DEPTH(self.depth, self.manifest, ['grp_99'])


class StagePlumbingTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='virome test ')
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        self.work = self.base / 'analysis work'
        self.work.mkdir()
        self.bin = self.base / 'bin'
        self.bin.mkdir()
        self.env = {k: v for k, v in os.environ.items() if not k.startswith('VIROME_')}
        self.env.update(VIROME_WORKDIR=str(self.work), VIROME_BIN=str(self.bin), VIROME_PYTHON=sys.executable)

    def executable(self, name, content):
        path = self.bin / name
        path.write_text(content)
        path.chmod(0o755)

    def run_stage(self, name):
        return subprocess.run(['bash', str(ROOT / 'scripts' / name)], env=self.env,
                              cwd=self.base, text=True, capture_output=True)

    def test_singleton_consensus_creates_missing_output_directory(self):
        inputs = self.work / '01_grouping/consensus_inputs'
        inputs.mkdir(parents=True)
        (inputs / 'GRP01.fasta').write_text('>BASE__one\nACGTTT\n')
        (inputs.parent / 'selection_preconsensus.tsv').write_text(
            'virus_id\tconsensus_id\tentity\tsource_contigs_n\nGRP01\tconsensus_test\ttest\t1\n')
        self.executable('mafft', '#!/usr/bin/env bash\nexit 99\n')
        result = self.run_stage('05_consensus.sh')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual((self.work / '03_consensus/initial_consensus.fasta').read_text(),
                         '>consensus_test\nACGTTT\n')

    def test_no_retained_records_produces_empty_keep_file(self):
        fasta = self.base / 'zero.fasta'
        fasta.write_text('>zero\nAAA\n')
        remap = self.base / 'remap'
        remap.mkdir()
        (remap / 'mapq20.depth.tsv').write_text('zero\t1\t0\nzero\t2\t0\nzero\t3\t0\n')
        (remap / 'proper_pairs_by_ref.tsv').write_text('')
        keep = self.base / 'keep.txt'
        result = subprocess.run([sys.executable, '-I', str(ROOT / 'scripts/metrics.py'),
                                 str(fasta), str(remap), '10', str(self.base / 'metrics.tsv'), str(keep)],
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(keep.read_bytes(), b'')
        self.assertIn('0 kept', result.stdout)

    def test_annotation_taxonomy_schema_and_acceptance_check_are_connected(self):
        fasta = self.base / 'input.fasta'
        fasta.write_text('>a\nAAAA\n')
        self.env.update(VIROME_NT_DB='fixture_database', VIROME_ANNOTATION_FASTA=str(fasta))
        self.executable('blastdbcmd', '#!/usr/bin/env bash\nprintf "test database\\n"\n')
        self.executable('makeblastdb', '#!/usr/bin/env bash\nexit 0\n')
        self.executable('blastn', '#!/usr/bin/env python3\nimport sys\n'
                        'fmt=sys.argv[sys.argv.index("-outfmt")+1]\n'
                        'row=(["a",4,"TEST.1","test virus",1,"test reference",99,4,100,"1e-5",20,4]\n'
                        ' if "sscinames" in fmt else ["a","a",100,4,4,4,1,4,1,4,20,100])\n'
                        'print("\\t".join(map(str,row)))\n')
        result = self.run_stage('10_annotate.sh')
        self.assertEqual(result.returncode, 0, result.stderr)
        output = self.work / '05_final'
        self.assertEqual(len((output / 'final_vs_nt_viruses_tax.tsv').read_text().strip().split('\t')), 12)
        self.assertEqual(len((output / 'final_vs_nt_viruses.tsv').read_text().strip().split('\t')), 10)
        self.assertIn('Final dereplication check passed', result.stdout)


if __name__ == '__main__':
    unittest.main()
