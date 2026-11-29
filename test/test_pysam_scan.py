"""Backend equivalence tests. Run in an environment with pysam and CICERO Perl deps."""
import csv
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import pysam

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src/python'))
from cicero_scan.core import alignment_valid, collect_raw, cluster, merge_raw, span_depths


class ScanEquivalence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory(prefix='cicero-pysam-test-')
        cls.base = Path(cls.tmp.name)
        cls.fasta = cls.base / 'reference.fa'
        cls.fasta.write_text('>chr1\n' + 'A' * 10000 + '\n>chr2\n' + 'A' * 1000 + '\n')
        pysam.faidx(str(cls.fasta))
        cls.bam = cls.base / 'sample.bam'
        header = {'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': 'chr1', 'LN': 10000}, {'SN': 'chr2', 'LN': 1000}]}
        records = []
        def add(name, start, cigar, flag=99, mate=500, md='50', quality=35):
            read = pysam.AlignedSegment()
            read.query_name = name
            read.reference_id = 0
            read.reference_start = start
            read.flag = flag
            read.next_reference_id = 0
            read.next_reference_start = mate
            read.mapping_quality = 60
            read.cigartuples = cigar
            length = sum(n for op, n in cigar if op in (0, 1, 4, 7, 8))
            read.query_sequence = 'A' * length
            read.query_qualities = [quality] * length
            if md is not None:
                read.set_tag('MD', md)
            records.append(read)
            return read
        for i in range(2):
            add('left' + str(i), 99, [(4, 25), (0, 50)])
            add('right' + str(i), 200, [(0, 50), (4, 25)], flag=147)
            add('spliceL' + str(i), 300, [(4, 20), (0, 5), (3, 100), (0, 45)])
            add('spliceR' + str(i), 500, [(0, 45), (3, 100), (0, 5), (4, 20)], flag=147)
            add('noMD' + str(i), 750, [(4, 20), (0, 50)], md=None)
            add('boundary' + str(i), 995 + i * 4, [(4, 25), (0, 50)])
            add('spanning' + str(i), 1100, [(0, 5), (3, 1200), (0, 45), (4, 25)])
            add('insert' + str(i), 2500, [(4, 25), (0, 10), (1, 3), (0, 40)])
            add('delete' + str(i), 2700, [(0, 10), (2, 3), (0, 40), (4, 25)], md='10^AAA40')
            add('mismatch' + str(i), 2900, [(4, 25), (0, 50)], md='10C39')
            add('badMismatch' + str(i), 3100, [(4, 25), (0, 50)], md='0C' * 20 + '30')
            add('lowQ' + str(i), 3300, [(4, 25), (0, 50)], quality=0)
            add('secondary' + str(i), 3500, [(4, 25), (0, 50)], flag=99 | 0x100)
            add('qcFail' + str(i), 3700, [(4, 25), (0, 50)], flag=99 | 0x200)
            add('duplicate' + str(i), 3900, [(4, 25), (0, 50)], flag=99 | 0x400)
            add('mate0' + str(i), 4100, [(4, 25), (0, 50)], mate=0)
            add('unmappedMate' + str(i), 4300, [(4, 25), (0, 50)], flag=73, mate=-1)
            add('shortClip' + str(i), 4500, [(4, 10), (0, 50)])
            add('hardClip' + str(i), 4700, [(5, 5), (4, 25), (0, 50)])
            add('shortNNoMD' + str(i), 4900, [(4, 25), (0, 10), (3, 100), (0, 40)], md=None)
            add('eqCigar' + str(i), 5300, [(4, 25), (7, 50)], md='50')
            add('missingSequence' + str(i), 7100, [(4, 25), (0, 50)]).query_sequence = None
            add('bothEnds' + str(i), 5600, [(4, 25), (0, 50), (4, 25)])
            add('missingQuality' + str(i), 5900, [(4, 25), (0, 50)]).query_qualities = None
            add('missingQualityMismatch' + str(i), 6800, [(4, 25), (0, 50)], md='0C' * 20 + '30').query_qualities = None
            add('atFirstBase' + str(i), 0, [(4, 25), (0, 50)])
            add('properCrossChrom' + str(i), 6200, [(4, 25), (0, 50)]).next_reference_id = 1
            add('improperCrossChrom' + str(i), 6500, [(4, 25), (0, 50)], flag=97).next_reference_id = 1
        add('coverageDuplicate', 90, [(0, 100)], flag=99 | 0x400, md='100')
        add('placedUnmapped', 90, [(0, 100)], flag=0x4, md='100')
        add('coverageSkip', 50, [(0, 10), (3, 150), (0, 40)], md='50')
        records.sort(key=lambda read: (read.reference_id, read.reference_start))
        with pysam.AlignmentFile(str(cls.bam), 'wb', header=header) as handle:
            for read in records:
                handle.write(read)
        pysam.index(str(cls.bam))
        cls.model = cls.base / 'refFlat.txt'
        cls.model.write_text('G1\tNM_1\tchr1\t+\t80\t180\t80\t180\t1\t80,\t180,\n'
                             'G1\tNM_2\tchr1\t+\t80\t200\t80\t200\t2\t80,150,\t110,200,\n'
                             'G2\tNM_3\tchr1\t-\t290\t700\t290\t700\t2\t290,600,\t350,700,\n'
                             'EXCLUDED\tNM_4\tchr1\t+\t900\t1100\t900\t1100\t1\t900,\t1100,\n')
        cls.excluded = cls.base / 'excluded.genes.txt'
        cls.excluded.write_text('EXCLUDED\n')
        cls.lengths = cls.base / 'lengths.tsv'
        cls.lengths.write_text('chr1\t10000\nchr2\t1000\n')
        cls.config = cls.base / 'test.config.txt'
        cls.config.write_text(''.join('{}\t{}\n'.format(key, value) for key, value in {
            'FASTA': cls.fasta, 'REFSEQ_REFFLAT': cls.model, 'CHR_LENGTHS': cls.lengths,
            'EXCLUDED_GENES': cls.excluded, 'EXCLD_CHR': 'chr2'}.items()))
        cls.env = dict(os.environ)
        cls.env['LC_ALL'] = 'C'
        cls.env['PERL5LIB'] = ':'.join([str(ROOT / 'src/perllib'), str(ROOT / 'dependencies/lib/perl'), cls.env.get('PERL5LIB', '')])
        # TdtConfig resolves named configs using SJ_CONFIGS and GNU readlink.
        (cls.base / 'configs/genome').mkdir(parents=True)
        (cls.base / 'configs/genome/test.config.txt').write_text(cls.config.read_text())
        cls.env['SJ_CONFIGS'] = str(cls.base / 'configs')

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def command(self, args):
        result = subprocess.run(list(map(str, args)), env=self.env, text=True, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        return result.stdout

    def legacy(self, output):
        output.mkdir()
        self.command(['perl', ROOT / 'src/scripts/extract_range.pl', '-i', self.bam,
                      '--ref_genome', self.fasta, '-o', output, '-r', 'chr1:1-9000',
                      '-l', '75', '-m', '2', '-min_sc_len', '3', '-c', '10'])
        return output / 'sample.chr1.1.9000.cover'

    def python_scan(self, output, window=1000, workers=2, no_genes=False):
        args = [sys.executable, '-B', ROOT / 'src/scripts/scan_bam.py', '--bam', self.bam,
                '--genome-config', self.config, '--output', output, '--read-length', '75',
                '--backend', 'pysam', '--workers', workers, '--window', window, '--region', 'chr1:1-9000']
        if no_genes:
            args.append('--no-genes')
        self.command(args)
        return output / 'sample.chr1.1.9000.cover'

    def test_cover_matches_perl_across_cigar_and_flag_cases(self):
        before = self.legacy(self.base / 'perl')
        after = self.python_scan(self.base / 'python')
        self.assertEqual(sorted(before.read_text().splitlines()), sorted(after.read_text().splitlines()))
        self.assertGreater(len(after.read_text().splitlines()), 10)

    def test_window_and_worker_counts_do_not_change_clusters(self):
        small = self.python_scan(self.base / 'small', window=100, workers=3, no_genes=True)
        whole = self.python_scan(self.base / 'whole', window=10000, workers=1, no_genes=True)
        self.assertEqual(small.read_text(), whole.read_text())

    def test_gene_counts_match_perl(self):
        output = self.base / 'genes_perl'
        output.mkdir()
        self.command(['perl', ROOT / 'src/scripts/get_geneInfo.pl', '-i', self.bam,
                      '-o', output, '-genome', 'test', '-l', '75'])
        self.python_scan(self.base / 'genes_python', workers=2)
        expected = sorted((output / 'sample.gene_info.txt').read_text().splitlines())
        actual = sorted((self.base / 'genes_python/sample.gene_info.txt').read_text().splitlines())
        self.assertEqual(expected, actual)

    def test_depth_counts_spliced_spans_and_duplicates(self):
        with pysam.AlignmentFile(str(self.bam), 'rb') as bam:
            expected = {}
            for position in (100, 150, 200, 1000, 2000):
                records = list(bam.fetch('chr1', position - 1, position))
                expected[position] = (sum(not r.is_reverse for r in records), sum(r.is_reverse for r in records))
            self.assertEqual(span_depths(bam, 'chr1', expected), expected)

    def test_default_file_names_manifest_and_stale_output_guard(self):
        output = self.base / 'default-output'
        manifest = self.base / 'commands.txt'
        args = [sys.executable, ROOT / 'src/scripts/scan_bam.py', '--bam', self.bam,
                '--genome-config', self.config, '--output', output, '--read-length', '75',
                '--backend', 'pysam', '--workers', '2', '--command-manifest', manifest]
        self.command(args)
        self.assertTrue((output / 'sample.chr1.cover').is_file())
        self.assertEqual(len(manifest.read_text().splitlines()), 2)
        again = subprocess.run(list(map(str, args)), env=self.env, capture_output=True, text=True)
        self.assertNotEqual(again.returncode, 0)
        self.assertIn('fresh output directory', again.stderr)

    def test_reject_missing_index(self):
        no_index = self.base / 'unindexed.bam'
        no_index.write_bytes(self.bam.read_bytes())
        result = subprocess.run([sys.executable, str(ROOT / 'src/scripts/scan_bam.py'),
                                 '--bam', str(no_index), '--genome-config', str(self.config),
                                 '--output', str(self.base / 'bad'), '--read-length', '75'],
                                env=self.env, capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)


if __name__ == '__main__':
    unittest.main()
