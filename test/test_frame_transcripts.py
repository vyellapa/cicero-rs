"""Compare compact native codon maps and exact-anchor fragments with Perl."""
import itertools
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
from cicero.models import reverse_complement

try:
    from cicero_rust_scan import FrameTranscript, SequenceReader, translate
except ImportError:
    FrameTranscript = None


@unittest.skipUnless(FrameTranscript, 'Native frame primitives required')
class FrameTranscriptTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='cicero-frame-map-')
        self.addCleanup(self.temp.cleanup)
        self.work = Path(self.temp.name)

    def test_codon_maps_fragments_and_ambiguous_codons_match_perl(self):
        import pysam
        rng = random.Random(20261127)
        genome = list('N' * 18000)
        rows, proteins, records = [], [], []
        for i, (strand, utr) in enumerate(itertools.product('+-', [0, 1, 2, 7, 20, 40])):
            start = 100 + i * 1000
            exons = [(start, start + 47), (start + 100, start + 153), (start + 400, start + 500)]
            sequence = ('acgt' * 12)[:utr] + 'ATG' + ''.join(rng.choice(['GCT', 'TTC', 'CGA', 'AAA', 'TGG', 'GGT']) for _ in range(35)) + 'TAA'
            sequence += ('ACGTNRYM' * 30)[:200 - len(sequence)]
            # Custom variants exercise minor/major, absent and mismatched proteins.
            protein = translate(sequence, utr).split('*')[0]
            if i == 2:
                protein = 'V' + protein[1:]
            elif i == 3:
                protein = 'VVV' + protein[3:]
            elif i == 4:
                protein += 'ZZZ'
            elif i == 5:
                protein = protein[::-1] + 'VV'
            elif i == 6:
                protein = ''
            genomic = sequence if strand == '+' else reverse_complement(sequence)
            cursor = 0
            positions = []
            for a, b in exons:
                genome[a:b] = genomic[cursor:cursor + b - a]
                positions.extend(range(a + 1, b + 1))
                cursor += b - a
            if strand == '-':
                positions.reverse()
            coding_positions = positions[utr:utr + 111]
            cds_start, cds_end = min(coding_positions) - 1, max(coding_positions)
            accession = 'NM_%06d' % (i + 1)
            rows.append('\t'.join(map(str, ['G' + str(i), accession, 'chr1', strand, exons[0][0], exons[-1][1],
                cds_start, cds_end, len(exons), ','.join(str(x[0]) for x in exons) + ',',
                ','.join(str(x[1]) for x in exons) + ','])))
            if protein:
                proteins.append(accession + '\tG' + str(i) + '\t' + protein)
            records.append((accession, strand, exons, cds_start, cds_end, sequence, protein))
        fasta, refflat, r2p = [self.work / name for name in ('genome.fa', 'refFlat.txt', 'proteins.tsv')]
        fasta.write_text('>chr1\n' + ''.join(genome) + '\n')
        pysam.faidx(str(fasta))
        refflat.write_text('\n'.join(rows) + '\n')
        r2p.write_text('accession\tgene\tprotein\n' + '\n'.join(proteins) + '\n')
        request = self.work / 'request.json'
        codons = [''.join(c) for c in itertools.product('TCAGRYMKSWBDHVNX', repeat=3)]
        request.write_text(json.dumps(dict(accessions=[r[0] for r in records], codons=codons)))
        env = dict(os.environ, PERL5LIB=':'.join(map(str, [ROOT / 'src/perllib', ROOT / 'dependencies/lib/perl'])) + ':' + os.environ.get('PERL5LIB', ''))
        result = subprocess.run(['perl', str(ROOT / 'test/support/legacy_frame_transcripts.pl'), str(fasta), str(refflat),
                                 str(r2p), str(request), str(ROOT / 'src/scripts/sv_inframe.pl')],
                                env=env, text=True, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        expected = json.loads(result.stdout)
        mismatches = [(codon, translate(codon), amino) for codon, amino in expected['codons'].items() if translate(codon) != amino]
        self.assertEqual(mismatches, [], mismatches[:30])
        reader = SequenceReader(str(fasta))
        for accession, strand, exons, cs, ce, sequence, protein in records:
            with self.subTest(accession=accession, strand=strand):
                self.assertEqual(reader.transcript('chr1', exons, strand), sequence)
                transcript = FrameTranscript(exons, cs, ce, strand, sequence, protein or None)
                reference = expected['transcripts'][accession][0]
                self.assertEqual(transcript.status, reference['status'])
                self.assertEqual(transcript.length, len(reference['map']))
                for index, entry in enumerate(reference['map']):
                    native = transcript.entry(index)
                    actual = {key: getattr(native, 'aa' if key == 'AA' else key) for key in entry}
                    # Perl leaves some fields as numeric strings or empty strings.
                    for key in ('ref_base_num', 'exon_number', 'in_cds', 'in_utr', 'codon_number', 'codon_base', 'coding_base_number'):
                        entry[key] = int(entry[key]) if entry[key] not in (None, '') else None
                    self.assertEqual(actual, entry, (accession, index))
                for index, direction, fragment in reference['fragments']:
                    self.assertEqual(list(transcript.fragment(index, 10, direction)), fragment,
                                     (accession, index, direction))

    def test_exact_anchors_expand_repeats_and_reject_all_utr3(self):
        sequence = 'ATG' + 'AAA' * 40 + 'TAA' + 'GCT' * 20
        transcript = FrameTranscript([(0, len(sequence))], 0, 126, '+', sequence, 'M' + 'K' * 40)
        self.assertEqual(translate('ATGAAATAA'), 'MK*')
        index, fragment, error, _, utr3 = transcript.exact_anchor('Z' + 'M' + 'K' * 40 + 'Q', 0)
        self.assertEqual((index, fragment, error, utr3), (1, 'M' + 'K' * 9, None, False))
        index, fragment, error, _, utr3 = transcript.exact_anchor('AAAA' * 30, 130)
        self.assertEqual(index, -1)
        self.assertTrue(utr3)
        seek = transcript.seek(200, -1, 100)
        self.assertEqual(seek[1].ref_base_num, len(sequence))


if __name__ == '__main__':
    unittest.main()
