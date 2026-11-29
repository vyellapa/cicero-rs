"""Compatibility checks against the actual Perl annotation/mapping functions."""
from copy import deepcopy
import json
import math
import os
from pathlib import Path
import random
import re
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src/python'))
from cicero.alignments import PSL, results, read_psl, read_fasta, junction_support
from cicero.annotation import AnnotationContext, ComplexRegion, OrderedVariants, same_gene
from cicero.annotation_pipeline import candidate_groups
from cicero.mapping import Mapper
from cicero.models import GeneModel

try:
    import cicero_rust_scan
except ImportError:
    cicero_rust_scan = None


def psl(name, length, target, qs, qe, ts, strand='+', sizes=None, qstarts=None, tstarts=None, mismatch=0, repeat=0):
    sizes = sizes or [qe - qs]
    qstarts = qstarts or [qs if strand == '+' else length - qe]
    tstarts = tstarts or [ts]
    matches = sum(sizes) - mismatch - repeat
    return '\t'.join(map(str, [matches, mismatch, repeat, 0, 0, 0, len(sizes) - 1, 0, strand, name, length,
                             qs, qe, target, 10000000, ts, tstarts[-1] + sizes[-1], len(sizes),
                             ','.join(map(str, sizes)) + ',', ','.join(map(str, qstarts)) + ',',
                             ','.join(map(str, tstarts)) + ',']))


@unittest.skipUnless(cicero_rust_scan, 'Rust extension required')
class AnnotationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='cicero-annotation-test-')
        self.addCleanup(self.temp.cleanup)
        self.work = Path(self.temp.name)
        self.env = dict(os.environ, PERL5LIB=':'.join(map(str, [ROOT / 'src/perllib', ROOT / 'dependencies/lib/perl'])) + ':' + os.environ.get('PERL5LIB', ''))

    def perl(self, helper, *args):
        result = subprocess.run(['perl', str(ROOT / 'test/support' / helper), *map(str, args)], env=self.env,
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        def numeric(value):
            if isinstance(value, dict):
                return {k: numeric(v) for k, v in value.items()}
            if isinstance(value, list):
                return [numeric(v) for v in value]
            if isinstance(value, str) and re.fullmatch(r'-?\d+', value):
                return int(value)
            if isinstance(value, str) and re.fullmatch(r'-?\d+\.\d+(?:[eE][+-]?\d+)?', value):
                return float(value)
            return value
        return numeric(json.loads(result.stdout))

    def assert_policy_equal(self, expected, actual, path=''):
        if isinstance(expected, dict):
            self.assertEqual(set(expected), set(actual), path)
            for key in expected:
                self.assert_policy_equal(expected[key], actual[key], path + '/' + key)
        elif isinstance(expected, list):
            self.assertEqual(len(expected), len(actual), (path, expected, actual))
            for index, (left, right) in enumerate(zip(expected, actual)):
                self.assert_policy_equal(left, right, path + '/' + str(index))
        elif isinstance(expected, float):
            self.assertTrue(math.isclose(expected, actual, rel_tol=1e-13, abs_tol=1e-13),
                            '%s: %r != %r' % (path, expected, actual))
        else:
            self.assertEqual(expected, actual, path)

    def test_gene_annotation_matches_perl_for_strands_utr_introns_nearby_and_complex_regions(self):
        model = self.work / 'refFlat.txt'
        model.write_text('A\tNM_A\tchr1\t+\t100\t1000\t150\t900\t2\t100,700,\t400,1000,\n'
                         'B\tNM_B\tchr1\t-\t250\t1500\t300\t1400\t2\t250,1100,\t500,1500,\n'
                         'C\tNM_C\tchr2\t+\t100\t1500\t200\t1300\t2\t100,1000,\t500,1500,\n'
                         'D\tNM_D\tchr2\t-\t1700\t2200\t1800\t2100\t1\t1700,\t2200,\n')
        gm = GeneModel(model)
        regions = [ComplexRegion('IGH', 'chr1', 2000, 2500)]
        context = AnnotationContext(gm, regions, known_pairs=[('IGH', 'C')])
        variants = []
        rng = random.Random(20261127)
        for i in range(160):
            a = dict(tname='chr1', tpos=rng.choice([100, 151, 300, 501, 800, 1000, 1300, 1800, 2200, 45000]),
                     qpos=90, qstrand=rng.choice([-1, 1]), ort=1, clip=1)
            b = dict(tname='chr2', tpos=rng.choice([100, 201, 400, 900, 1200, 1450, 1900, 2400, 45000]),
                     qpos=91, qstrand=rng.choice([-1, 1]), ort=-1, clip=-1)
            variants.append(dict(first_bp=a, second_bp=b, junc_seq='ACGTNRY' * 30))
        request = self.work / 'input.json'
        request.write_text(json.dumps(dict(variants=variants, complex_regions=[dict(name='IGH', chr='chr1', start=2000, end=2500)], enhancers={'C': 'IGH'})))
        expected = self.perl('legacy_annotation.pl', ROOT / 'src/scripts/annotate.pl', model, request)
        actual = [context.annotate(sv) for sv in variants]
        self.assertEqual(expected, actual)

    def test_mapping_policies_and_psl_coordinates_match_perl(self):
        rng = random.Random(19)
        seq = lambda n: ''.join(rng.choice('ACTG') for _ in range(n))
        sequences = {name: seq(n) for name, n in [('ctx', 220), ('local', 240), ('reverse', 240), ('perfect', 200), ('repeat', 220)]}
        lines = [psl('ctx', 220, 'chr1', 0, 105, 895), psl('ctx', 220, 'chr2', 100, 220, 80000),
                 psl('local', 240, 'chr1', 0, 240, 880, sizes=[120, 120], qstarts=[0, 120], tstarts=[880, 5000]),
                 psl('reverse', 240, 'chr1', 130, 240, 890, '-'), psl('reverse', 240, 'chr2', 0, 135, 90000, '-'),
                 psl('perfect', 200, 'chr1', 0, 200, 900),
                 psl('repeat', 220, 'chr1', 0, 105, 895, repeat=5), psl('repeat', 220, 'chr2', 100, 220, 80000),
                 psl('repeat', 220, 'chr3', 100, 220, 80000)]
        self.compare_mapping(sequences, lines)

    def compare_mapping(self, sequences, lines):
        fasta = self.work / 'reads.fa.cap.contigs'
        fasta.write_text(''.join('>%s\n%s\n' % item for item in sequences.items()))
        path = Path(str(fasta) + '.psl')
        path.write_text('\n'.join(lines) + '\n')
        for clip in (-1, 1):
            with self.subTest(clip=clip):
                expected = self.perl('legacy_mapping.pl', fasta, path, 'chr1', 1000, clip, 100)
                rows = results(read_psl(path))
                coords = [[name, [[target, [dict(hit_query_length=h.qsize, qstart=h.qstart, qend=h.qend, tstart=h.tstart, tend=h.tend,
                    strand=h.strand, qblocks=[list(x) for x in h.qblocks], tblocks=[list(x) for x in h.tblocks],
                    matches=h.matches, mismatches=h.mismatches) for h in hsps]] for target, hsps in hits]] for name, hits in rows]
                self.assertEqual(expected['coordinates'], coords)
                mapper = Mapper(None)
                bad, sc, best = mapper.artificial(rows, 'chr1', 1000, 100)
                partial = mapper.partial(rows, sequences, 'chr1', 1000, clip, bad)
                actual = dict(coordinates=coords, bad=sorted(bad), sc=sorted(sc), best=best,
                              from_sc=mapper.from_sc(rows, sequences, 'chr1', 1000, clip, sc), partial=partial,
                              intra={name: mapper.intrachromosomal(rows, 'chr1', 1000, clip, 100, deepcopy(pm)) for name, pm in partial.items()},
                              other={name: mapper.overhang(rows, deepcopy(pm)) for name, pm in partial.items()})
                for key in expected:
                    self.assert_policy_equal(expected[key], actual[key], key)

    def test_real_repeated_anchor_flag_matches_perl(self):
        fixture = ROOT / 'test/data/discovery-anchor'
        fasta, psl_path = fixture / 'contigs.fa', fixture / 'contigs.fa.psl'
        expected = self.perl('legacy_mapping.pl', fasta, psl_path, 'chr7', 73230273, 1, 126)
        rows, sequences = results(read_psl(psl_path)), read_fasta(fasta)
        mapper = Mapper(None)
        bad, sc, best = mapper.artificial(rows, 'chr7', 73230273, 126)
        self.assert_policy_equal(expected['bad'], sorted(bad))
        self.assert_policy_equal(expected['sc'], sorted(sc))
        self.assert_policy_equal(expected['best'], best)
        # This event resolves entirely from the recorded full-contig mappings.
        # Any unexpected fallback would fail because no external tools are set.
        actual = mapper.select(self.work / 'contigs.fa', sequences, rows, 'chr7', 73230273, 1, 126)
        wanted = json.loads((fixture / 'expected.json').read_text())
        self.assertEqual(len(actual), 1)
        a, b = actual[0]['first_bp'], actual[0]['second_bp']
        self.assertEqual((a['tname'], a['tpos'], b['tname'], b['tpos'], actual[0]['junc_seq']),
                         (wanted['chromosome'], wanted['first_position'], wanted['chromosome'],
                          wanted['second_position'], wanted['sequence']))

    def test_seeded_mapping_stress_matches_perl(self):
        rng = random.Random(20261128)
        sequences, lines = {}, []
        for i in range(60):
            name = 'case%03d' % i
            length = rng.randrange(220, 501)
            sequences[name] = ''.join(rng.choice('ACTG') for _ in range(length))
            join = rng.randrange(60, length - 60)
            strand = rng.choice(['+', '-'])
            qs, qe = (0, join) if strand == '+' else (length - join, length)
            ts = 1000 - (qe - qs) + rng.randrange(-10, 11)
            lines.append(psl(name, length, 'chr1', qs, qe, ts, strand, mismatch=rng.randrange(0, 4)))
            for alternate in range(rng.randrange(1, 5)):
                if strand == '+':
                    qs2, qe2 = max(0, qe + rng.randrange(-15, 16)), length
                else:
                    qs2, qe2 = 0, min(length, qs + rng.randrange(-15, 16))
                lines.append(psl(name, length, rng.choice(['chr1', 'chr2', 'chr3']), qs2, qe2,
                                 rng.choice([1200, 10000, 200000]), rng.choice(['+', '-']),
                                 mismatch=rng.randrange(0, 5), repeat=rng.randrange(0, 6)))
            if i % 6 == 0:
                block = length // 2
                lines.append(psl(name, length, 'chr1', 0, length, 1000 - block, '+',
                                 sizes=[block, length - block], qstarts=[0, block],
                                 tstarts=[1000 - block, rng.choice([1200, 2000, 10000])]))
        lines.sort(key=lambda line: (-int(line.split('\t')[10]), line.split('\t')[9],
                                    -int(line.split('\t')[0]), line.split('\t')[13], line))
        self.compare_mapping(sequences, lines)

    def test_global_duplicate_rules_are_distinct_and_reversed_raw_update_is_indexed(self):
        def sv(a, x, b, y, reads=5, matches=50):
            return dict(first_bp=dict(tname=a, tpos=x, reads_num=reads, matches=matches),
                        second_bp=dict(tname=b, tpos=y, reads_num=0, matches=matches))
        raw = OrderedVariants('raw')
        self.assertTrue(raw.add(sv('chr1', 100, 'chr2', 200)))
        self.assertFalse(raw.add(sv('chr2', 208, 'chr1', 100, 20)))
        self.assertEqual(raw.rows[0]['second_bp']['tpos'], 208)
        self.assertFalse(raw.add(sv('chr1', 100, 'chr2', 216)))
        for mode, expected in [('annotation', False), ('ranking', True)]:
            collection = OrderedVariants(mode)
            collection.add(sv('chr1', 100, 'chr2', 200))
            self.assertEqual(collection.add(sv('chr1', 101, 'chr2', 201)), expected)
        self.assertFalse(same_gene('NA,A', 'NA,A'))

    def test_groups_are_bounded_and_cost_order_does_not_change_candidate_ordinals(self):
        variants = [dict(first_bp=dict(tname='chr1', tpos=100 + i, reads_num=i),
                         second_bp=dict(tname='chr2', tpos=10000 + i, reads_num=i)) for i in range(25)]
        groups = candidate_groups(variants, distance=500, maximum_size=4)
        self.assertTrue(all(len(g.candidates) <= 4 for g in groups))
        self.assertEqual(sorted(i for g in groups for i, _ in g.candidates), list(range(25)))
        self.assertEqual([g.cost for g in groups], sorted([g.cost for g in groups], reverse=True))

    def test_junction_support_keeps_unique_read_count_and_legacy_area_cap(self):
        hsps = [PSL.parse(psl(name, 100, 'ctg', 0, 100, 0)) for name in ['a', 'b', 'c', 'a']]
        self.assertEqual(junction_support(hsps, 50, 1), (3, 100))
        self.assertEqual(junction_support(hsps, 5, 1), (0, 0))


if __name__ == '__main__':
    unittest.main()
