"""Exercise transcript precomputation and actual BLAT cache behavior."""
import os
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
from pathlib import Path
import random
import shutil
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src/python'))
from cicero.evidence import ByteLRU
from cicero.frame_resources import TranscriptRepository, ProteinAlignments
from cicero.resources import ResourceBudget

try:
    from cicero_rust_scan import FrameTranscript
except ImportError:
    FrameTranscript = None


def concurrent_align(task):
    database, scratch, index = task
    rng = random.Random(index + 100)
    sequence = ''.join(rng.choice('ACDEFGHIKLMNPQRSTVWY') for _ in range(80))
    aligner = ProteinAlignments(database, ResourceBudget(1), scratch, transient=True)
    try:
        result = aligner.align({'query' + str(index): sequence[5:75]}, {'target': sequence})
        return '\tquery' + str(index) + '\t' in result
    finally:
        aligner.close()


@unittest.skipUnless(FrameTranscript, 'Native frame primitives required')
class FrameResourceTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='cicero-frame-resources-')
        self.addCleanup(self.temp.cleanup)
        self.work = Path(self.temp.name)

    def test_transcripts_are_disambiguated_precomputed_and_reused_in_readonly_workers(self):
        import pysam
        sequence = 'ATG' + 'GCT' * 20 + 'TAA'
        fasta = self.work / 'genome.fa'
        fasta.write_text('>chr1\n' + 'N' * 100 + sequence + 'N' * 200 + sequence + '\n')
        pysam.faidx(str(fasta))
        refflat = self.work / 'refFlat.txt'
        refflat.write_text(''.join('G\tNM_000001\tchr1\t+\t%d\t%d\t%d\t%d\t1\t%d,\t%d,\n' %
                                  (start, start + len(sequence), start, start + len(sequence), start, start + len(sequence))
                                  for start in (100, 100 + len(sequence) + 200)))
        proteins = self.work / 'proteins.tsv'
        proteins.write_text('accession\tgene\tprotein\nNM_000001\tG\tM' + 'A' * 20 + '\n')
        database = self.work / 'transcripts.sqlite'
        repo = TranscriptRepository(refflat, fasta, proteins, database)
        self.addCleanup(repo.close)
        accessions = ['NM_000001-locA', 'NM_000001-locB']
        self.assertEqual(repo.overlaps('1', 100), [])
        self.assertEqual(repo.overlaps('1', 101), [accessions[0]])
        self.assertEqual(repo.overlaps('1', 120), [accessions[0]])
        repo.prepare(accessions)
        repo.prepare(accessions)
        self.assertEqual(repo.stats['prepared_sequences'], 2)
        self.assertEqual(repo.stats['prepared_hits'], 2)
        worker = TranscriptRepository(refflat, fasta, proteins, database, cache=ByteLRU(4096), readonly=True)
        self.addCleanup(worker.close)
        a = worker.get(accessions[0], 'chr1')[0][1]
        self.assertEqual(a.status, 1)
        self.assertEqual(a.translated, 'M' + 'A' * 20)
        self.assertIs(worker.get(accessions[0], '1')[0][1], a)
        self.assertIsNone(worker.reader)
        self.assertEqual(worker.get(accessions[0], 'chr2'), [])
        with self.assertRaises(ValueError):
            worker.prepare(accessions)
        timestamp = fasta.stat().st_mtime_ns
        os.utime(fasta, ns=(timestamp, timestamp + 1000000))
        with self.assertRaises(RuntimeError):
            repo.verify_inputs()

    @unittest.skipUnless(shutil.which('blat'), 'BLAT required')
    def test_independent_workers_share_alignment_cache_without_losing_results(self):
        database = self.work / 'concurrent.sqlite'
        initial = ProteinAlignments(database, ResourceBudget(2), self.work)
        initial.close()
        tasks = [(str(database), str(self.work), i) for i in range(16)]
        with ProcessPoolExecutor(max_workers=2, mp_context=multiprocessing.get_context('spawn')) as pool:
            self.assertTrue(all(pool.map(concurrent_align, tasks)))
        import sqlite3
        with sqlite3.connect(str(database)) as connection:
            self.assertEqual(connection.execute('SELECT COUNT(*) FROM alignments').fetchone()[0], 16)

    @unittest.skipUnless(shutil.which('blat'), 'BLAT required')
    def test_blat_cache_keeps_empty_results_and_separates_sequences_and_parameters(self):
        rng = random.Random(23)
        sequence = ''.join(rng.choice('ACDEFGHIKLMNPQRSTVWY') for _ in range(90))
        database = self.work / 'alignments.sqlite'
        aligner = ProteinAlignments(database, ResourceBudget(2), self.work)
        self.addCleanup(aligner.close)
        query, targets = {'query': sequence[10:80]}, {'target': sequence}
        first = aligner.align(query, targets)
        self.assertIn('\tquery\t', first)
        self.assertEqual(aligner.align(query, targets), first)
        self.assertEqual(aligner.stats['blat_calls'], 1)
        self.assertEqual(aligner.stats['memory_hits'], 1)
        renamed = aligner.align({'another_isoform': sequence[10:80]}, {'target': sequence})
        self.assertIn('\tanother_isoform\t', renamed)
        self.assertEqual(aligner.stats['blat_calls'], 1)
        # A second worker with no RAM cache must reuse the on-disk result.
        other = ProteinAlignments(database, ResourceBudget(2), self.work, cache=ByteLRU(0))
        self.addCleanup(other.close)
        self.assertEqual(other.align(query, targets), first)
        self.assertEqual(other.stats['disk_hits'], 1)
        unrelated = {'query': 'W' * 70}
        empty = other.align(unrelated, targets)
        self.assertFalse(any(line.split('\t', 1)[0].isdigit() for line in empty.splitlines()))
        self.assertEqual(other.align(unrelated, targets), empty)
        self.assertEqual(other.stats['blat_calls'], 1)
        self.assertEqual(other.stats['disk_hits'], 2)
        stricter = ProteinAlignments(database, ResourceBudget(2), self.work, minimum_score=200)
        self.addCleanup(stricter.close)
        self.assertNotEqual(stricter.key(query, targets), aligner.key(query, targets))
        rejected = stricter.align(query, targets)
        self.assertFalse(any(line.split('\t', 1)[0].isdigit() for line in rejected.splitlines()))


if __name__ == '__main__':
    unittest.main()
