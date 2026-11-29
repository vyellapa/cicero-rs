"""Run the scanner compatibility suite through the Rust runtime kernel."""
import importlib.util
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_pysam_scan as fixtures


@unittest.skipUnless(importlib.util.find_spec('cicero_rust_scan'), 'Rust scan extension is not installed')
class RustScanEquivalence(fixtures.ScanEquivalence):
    def python_scan(self, output, window=1000, workers=2, no_genes=False):
        args = [sys.executable, '-B', fixtures.ROOT / 'src/scripts/scan_bam.py', '--bam', self.bam,
                '--genome-config', self.config, '--output', output, '--read-length', '75',
                '--backend', 'rust', '--workers', workers, '--window', window, '--region', 'chr1:1-9000']
        if no_genes:
            args.append('--no-genes')
        self.command(args)
        return output / 'sample.chr1.1.9000.cover'

    def test_native_kernel_preserves_raw_evidence_across_settings(self):
        import pysam
        from cicero_rust_scan import Scanner
        from cicero_scan.core import collect_raw
        scanner = Scanner(str(self.bam), str(self.fasta))
        with pysam.AlignmentFile(str(self.bam), 'rb') as bam, pysam.FastaFile(str(self.fasta)) as fasta:
            for paired in (False, True):
                for min_clip in (3, 10, 25):
                    expected = collect_raw(bam, fasta, 'chr1', 1, 9000, paired=paired, min_clip=min_clip)
                    plus, minus = scanner.scan('chr1', 1, 9000, True, paired, min_clip)
                    self.assertEqual(expected, {'+': plus, '-': minus})
