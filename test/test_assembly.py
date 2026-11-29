"""Exercise hybrid routing with actual assemblers and a known fusion junction."""
import json
import os
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch
from cicero.alignments import NativeTools, read_fasta
from cicero.resources import ResourceBudget

ROOT = Path(__file__).resolve().parent


@unittest.skipUnless(shutil.which('cap3') and shutil.which('fml-asm'), 'CAP3 and fermi-lite required')
class HybridAssembly(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.path = Path(self.temporary.name) / 'reads.fa'
        shutil.copy2(ROOT / 'data/assembly-fusion/reads.fa', self.path)
        self.probe = json.loads((ROOT / 'data/assembly-fusion/truth.json').read_text())['probe40']
        self.env = patch.dict(os.environ, CICERO_ASSEMBLER='hybrid', CICERO_FERMI_MIN_READS='50',
                              CICERO_FERMI_MIN_SUPPORT='10')
        self.env.start()
        self.addCleanup(self.env.stop)

    def check_junction(self, contigs):
        sequences = read_fasta(contigs).values()
        reverse = self.probe.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
        self.assertTrue(any(len(s) > 101 and (self.probe in s or reverse in s) for s in sequences))

    def test_fermi_branch_retains_real_fusion(self):
        tools = NativeTools(ResourceBudget(1), 'localhost', 1)
        contigs, counts, reads, singlets = tools.assemble(self.path, discovery=True, support_reads=19)
        self.check_junction(contigs)
        self.assertEqual(tools.stats['fermi_calls'], 1)
        self.assertEqual(tools.stats['cap3_calls'], 0)
        self.assertIsNone(counts)  # No fabricated ACE membership or support.

    def test_weak_support_retains_cap3_even_above_size_cutoff(self):
        tools = NativeTools(ResourceBudget(1), 'localhost', 1)
        result = tools.assemble(self.path, discovery=True, support_reads=2)
        self.check_junction(result[0])
        self.assertEqual(tools.stats['fermi_calls'], 0)
        self.assertEqual(tools.stats['cap3_calls'], 1)

    def test_small_bundle_retains_cap3(self):
        os.environ['CICERO_FERMI_MIN_READS'] = '300'
        tools = NativeTools(ResourceBudget(1), 'localhost', 1)
        self.check_junction(tools.assemble(self.path, support_reads=19)[0])
        self.assertEqual(tools.stats['fermi_calls'], 0)

    def test_empty_fermi_output_falls_back_to_cap3(self):
        os.environ['CICERO_FERMI_MIN_READS'] = '1'
        self.path.write_text('>only_read\nACGTACGCTAGCTAGCTAGGCTACGATCGATCGTAGCTAGCTA\n')
        tools = NativeTools(ResourceBudget(1), 'localhost', 1)
        result = tools.assemble(self.path, support_reads=10)
        self.assertEqual(tools.stats['fermi_calls'], 1)
        self.assertEqual(tools.stats['fermi_empty_fallbacks'], 1)
        self.assertEqual(tools.stats['cap3_calls'], 1)
        self.assertFalse(result[0].read_text())


if __name__ == '__main__':
    unittest.main()
