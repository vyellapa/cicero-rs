"""Compare indexed/parallel ranking with the actual Perl scoring and selection."""
import csv
import json
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src/python'))
from test_homology_annotations import BOOTSTRAP

try:
    import cicero_rust_scan
except ImportError:
    cicero_rust_scan = None


@unittest.skipUnless(cicero_rust_scan, 'Native breakpoint index required')
class RankingTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='cicero-ranking-')
        self.addCleanup(self.temp.cleanup)
        self.work = Path(self.temp.name)
        genome = self.work / 'configs/genome'
        genome.mkdir(parents=True)
        self.known, self.itds = self.work / 'known.tsv', self.work / 'itds.tsv'
        self.known.write_text('A\tB\nTCF3\tPBX1\n')
        self.itds.write_text('ITD\tchr1\t1000\t2000\n')
        self.config = genome / 'test.config.txt'
        self.config.write_text('KNOWN_FUSIONS\t%s\nKNOWN_ITD_FILE\t%s\n' % (self.known, self.itds))
        self.env = dict(os.environ, SJ_CONFIGS=str(genome.parent), LC_ALL='C', LANG='C', PERL_HASH_SEED='0', PERL_PERTURB_KEYS='0')
        self.libs = ['-I', str(ROOT / 'src/perllib'), '-I', str(ROOT / 'dependencies/lib/perl')]

    def rank(self, fixture, name, python=False, threads=1, extra=()):
        output = self.work / (name + '.tsv')
        if python:
            command = [sys.executable, '-B', str(ROOT / 'src/scripts/rank_SVs.py'), '--input', str(fixture),
                       '--output', str(output), '--genome-config', str(self.config), '--read-length', '126', '--threads', str(threads), *extra]
        else:
            command = ['perl', *self.libs, '-e', BOOTSTRAP, str(ROOT / 'src/scripts/rank_SVs.pl'), '-i', str(fixture),
                       '-o', str(output), '-genome', 'test', '-l', '126', *extra]
        result = subprocess.run(command, env=self.env, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        return output.read_text()

    def test_bundled_frame_output_matches_perl(self):
        fixture = ROOT / 'test/data/output/test/annotated.all.txt.frame.tab'
        self.assertEqual(self.rank(fixture, 'perl'), self.rank(fixture, 'python', python=True))

    def test_scoring_global_duplicate_order_ties_and_annotations_match_perl(self):
        with (ROOT / 'test/data/output/test/annotated.all.txt.frame.tab').open() as handle:
            reader = csv.DictReader(handle, delimiter='\t')
            headers, template = reader.fieldnames, next(reader)
        rows = []
        rng = random.Random(20261127)
        for i in range(90):
            row = dict(template, geneA='G' + str(i), geneB='H' + str(i), chrA='chr1', chrB='chr2',
                       posA=str(100000 + i * 100), posB=str(200000 + i * 100), sv_posB_adjusted='')
            for field in ('readsA', 'readsB'):
                row[field] = str(rng.choice([0, 1, 2, 3, 5, 10, 30]))
            for field in ('matchA', 'matchB'):
                row[field] = str(rng.choice([20, 50, 63, 80, 100]))
            for field in ('ratioA', 'ratioB'):
                row[field] = str(rng.choice([0, .005, .01, .03, .5]))
            for field in ('repeatA', 'repeatB'):
                row[field] = str(rng.choice([0, .2, .7, .71, .95]))
            row['sv_inframe'] = rng.choice(['', '0', '1', '2', '3', '0,1', '0,2'])
            row['type'] = rng.choice(['CTX', 'DEL', 'INS', 'read_through', 'Internal_dup'])
            rows.append(row)
        rows += [dict(template, geneA='A|ALIAS', geneB='B', readsA='0', readsB='0', ratioA='0', ratioB='0',
                      posA='700000', posB='800000', sv_posB_adjusted=''),
                 dict(template, geneA='ITD', geneB='ITD', chrA='chr1', chrB='chr1', posA='1000', posB='2000',
                      type='Internal_dup', sv_posB_adjusted=''),
                 dict(template, geneA='ITD', geneB='ITD', chrA='chr1', chrB='chr1', posA='999', posB='2001',
                      type='Internal_dup', sv_posB_adjusted='1800,1801')]
        for i, support in enumerate([10, 5, 10, 15]):
            rows.append(dict(template, geneA='DUP', geneB='DUP2', chrA='chr3', chrB='chr4', posA=str(1000 + i),
                             posB=str(2000 + i), readsA=str(support), readsB=str(support), sv_posB_adjusted=''))
        fixture = self.work / 'input.tsv'
        with fixture.open('w', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=headers, delimiter='\t', lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
        expected = self.rank(fixture, 'perl')
        self.assertEqual(expected, self.rank(fixture, 'serial', python=True))
        self.assertEqual(expected, self.rank(fixture, 'parallel', python=True, threads=4))
        pairs, counts, mapping = [self.work / name for name in ('pairs.tsv', 'counts.tsv', 'map.tsv')]
        pairs.write_text('ID_A\tB\tparalog\nB\tA\tparent_pseudogene\n')
        counts.write_text('A\tB\t1000000\nDUP\tDUP2\t0\n')
        mapping.write_text('ID_A\tA\n')
        extra = ['--homology-pairs', str(pairs), '--common-mapping-counts', str(counts), '--homology-gene-map', str(mapping)]
        annotated = self.rank(fixture, 'perl-annotations', extra=extra)
        self.assertEqual(annotated, self.rank(fixture, 'python-annotations', python=True, threads=4, extra=extra))
        self.assertEqual(list(csv.reader(expected.splitlines(), delimiter='\t')),
                         [r[:-6] for r in csv.reader(annotated.splitlines(), delimiter='\t')])


if __name__ == '__main__':
    unittest.main()
