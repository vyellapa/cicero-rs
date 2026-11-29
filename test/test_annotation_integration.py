"""Exercise BAM extraction, actual CAP3/gfClient/BLAT and ordered annotation."""
import csv
from pathlib import Path
import os
import random
import shutil
import socket
import struct
import subprocess
import sys
import tempfile
import time
import unittest

ROOT = Path(__file__).resolve().parents[1]


def two_bit(path, sequences):
    # Minimal unmasked UCSC 2bit writer for the deterministic test reference.
    index_size = 16 + sum(1 + len(name) + 4 for name in sequences)
    records, offsets, offset = [], [], index_size
    for name, sequence in sequences.items():
        packed = bytearray()
        for i in range(0, len(sequence), 4):
            value = 0
            for j, base in enumerate(sequence[i:i + 4]):
                value |= {'T': 0, 'C': 1, 'A': 2, 'G': 3}[base] << (6 - 2 * j)
            packed.append(value)
        record = struct.pack('<IIII', len(sequence), 0, 0, 0) + packed
        offsets.append((name, offset))
        records.append(record)
        offset += len(record)
    with path.open('wb') as handle:
        handle.write(struct.pack('<IIII', 0x1A412743, 0, len(sequences), 0))
        for name, offset in offsets:
            handle.write(bytes([len(name)]) + name.encode() + struct.pack('<I', offset))
        for record in records:
            handle.write(record)


@unittest.skipUnless(all(shutil.which(p) for p in ('cap3', 'gfServer', 'gfClient', 'blat')), 'Native assembly/mapping tools required')
class AnnotationIntegration(unittest.TestCase):
    def test_real_tools_match_perl_with_isolated_parallel_workers(self):
        import pysam
        try:
            import cicero_rust_scan
        except ImportError:
            self.skipTest('Rust evidence extension required')
        temporary = tempfile.TemporaryDirectory(prefix='cicero-annotation-integration-')
        self.addCleanup(temporary.cleanup)
        work = Path(temporary.name)
        rng = random.Random(15)
        sequences = {name: ''.join(rng.choice('ACTG') for _ in range(10000)) for name in ('chr1', 'chr2')}
        fasta, twobit = work / 'genome.fa', work / 'genome.2bit'
        fasta.write_text(''.join('>%s\n%s\n' % item for item in sequences.items()))
        pysam.faidx(str(fasta))
        two_bit(twobit, sequences)
        events = [(1000, 2000), (4000, 5000), (7000, 8000)]
        fusions = [sequences['chr1'][a:a + 110] + sequences['chr2'][b:b + 110] for a, b in events]
        bam = work / 'sample.bam'
        records = []
        for event, ((a, b), fusion) in enumerate(zip(events, fusions)):
            for offset in range(11, 110):
                left, right = 110 - offset, offset + 100 - 110
                for tid, name, position, cigar, md in ((0, 'a', a + offset, [(0, left), (4, right)], left),
                                                        (1, 'b', b, [(4, left), (0, right)], right)):
                    record = pysam.AlignedSegment()
                    record.query_name = name + str(event) + '_' + str(offset)
                    record.query_sequence = fusion[offset:offset + 100]
                    record.query_qualities = pysam.qualitystring_to_array('I' * 100)
                    record.flag, record.reference_id, record.reference_start = 0, tid, position
                    record.mapping_quality, record.cigartuples = 60, cigar
                    record.set_tag('MD', str(md))
                    records.append(record)
        with pysam.AlignmentFile(str(bam), 'wb', header={'HD': {'VN': '1.6', 'SO': 'coordinate'},
                                 'SQ': [{'SN': name, 'LN': len(seq)} for name, seq in sequences.items()]}) as handle:
            for record in sorted(records, key=lambda r: (r.reference_id, r.reference_start)):
                handle.write(record)
        pysam.index(str(bam))
        refflat = work / 'refFlat.txt'
        refflat.write_text('A\tNM_A\tchr1\t+\t500\t8500\t500\t8500\t1\t500,\t8500,\n'
                           'B\tNM_B\tchr2\t+\t1800\t8500\t1800\t8500\t1\t1800,\t8500,\n'
                           'X\tNM_X\tchr1\t-\t9000\t9500\t9000\t9500\t1\t9000,\t9500,\n'
                           'Y\tNM_Y\tchr2\t-\t9000\t9500\t9000\t9500\t1\t9000,\t9500,\n')
        resources = {}
        for name, text in {'excluded_genes': '', 'excluded_fusions': 'chrA\tposA\tchrB\tposB\n', 'known_itds': '',
                           'known_fusions': 'A\tB\n', 'complex_regions': 'name\tchr\tStart\tEnd\n', 'gold': ''}.items():
            path = work / (name + '.txt')
            path.write_text(text)
            resources[name] = str(path)
        with socket.socket() as sock:
            sock.bind(('127.0.0.1', 0))
            port = sock.getsockname()[1]
        config = work / 'configs/genome/test.config.txt'
        config.parent.mkdir(parents=True)
        settings = dict(FASTA=str(fasta), TWOBIT=str(twobit), REFSEQ_REFFLAT=str(refflat),
            EXCLUDED_GENES=resources['excluded_genes'], EXCLUDED_FUSIONS=resources['excluded_fusions'],
            KNOWN_ITD_FILE=resources['known_itds'], KNOWN_FUSIONS=resources['known_fusions'],
            COMPLEX_REGIONS=resources['complex_regions'], CLINCLS_GOLD_GENE_LIST_FILE=resources['gold'],
            EXCLD_CHR='', BLAT_HOST='localhost', BLAT_PORT=str(port))
        config.write_text(''.join('%s\t%s\n' % item for item in settings.items()))
        app = work / 'configs/app/cicero.config.txt'
        app.parent.mkdir()
        app.write_text('MIN_HIT_LEN\t25\nMAX_NUM_HITS\t3\nMIN_FUSION_DIST\t100000\n')
        server_log = (work / 'server.log').open('w')
        self.addCleanup(server_log.close)
        server = subprocess.Popen(['gfServer', 'start', 'localhost', str(port), str(twobit), '-stepSize=5'],
                                   stdout=server_log, stderr=subprocess.STDOUT)
        def stop():
            server.terminate()
            try: server.wait(timeout=10)
            except subprocess.TimeoutExpired:
                server.kill()
                server.wait()
        self.addCleanup(stop)
        deadline = time.monotonic() + 30
        while True:
            result = subprocess.run(['gfServer', 'status', 'localhost', str(port)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            if result.returncode == 0: break
            if server.poll() is not None or time.monotonic() > deadline:
                self.fail('Small-reference gfServer failed to start: ' + (work / 'server.log').read_text())
            time.sleep(.1)
        raw = ''.join('\t'.join(map(str, ['sample', 'A', 'B', 99, 2, a + 110, b + 1, 1, 'chr1', a + 1, a + 110, 1, 110,
                                  1, 110, 1, 0, fusion, -1, 'chr2', b + 1, b + 110, 111, 220, 1, 110, 1, 0, 0, 0])) + '\n'
                      for (a, b), fusion in zip(events, fusions))
        env = dict(os.environ, SJ_CONFIGS=str(config.parent.parent), PERL_HASH_SEED='0', PERL_PERTURB_KEYS='0')
        # Discovery exercises the same real tools and reference, but selects
        # reads from scan seeds rather than preassembled annotation candidates.
        seeds = []
        for i, (a, b) in enumerate(events, 1):
            path = work / ('sample.%d.SC' % i)
            path.write_text('chr1\t%d\t+\t99\t2.0000\t99\t0.5\n' % (a + 110))
            seeds.append(path)
        discovery_outputs = []
        for backend, threads in [('perl', 1), ('python', 1), ('python', 4)]:
            output = work / ('discovery-' + backend + str(threads))
            output.mkdir()
            if backend == 'perl':
                for seed in seeds:
                    part = output / seed.stem
                    result = subprocess.run(['perl', str(ROOT / 'src/scripts/Cicero.pl'), '-i', str(bam),
                        '-o', str(part), '-genome', 'test', '-l', '100', '-s', 'sample', '-f', str(seed),
                        '-nopaired', '-c', '10'], env=env, capture_output=True, text=True)
                    self.assertEqual(result.returncode, 0, result.stderr)
                parts = sorted(output.glob('sample.*/unfiltered.fusion.txt'))
                text = ''.join(path.read_text() for path in parts)
                expected = subprocess.run(['sort', '-V', '-k9,9', '-k10,10n', '-k11,11n'], input=text,
                                          capture_output=True, text=True, check=True).stdout
                discovery_outputs.append(expected)
            else:
                result = subprocess.run([sys.executable, '-B', str(ROOT / 'src/scripts/discover.py'),
                    '--bam', str(bam), '--output', str(output), '--sample', 'sample', '--genome-config', str(config),
                    '--app-config', str(app), '--read-length', '100', '--threads', str(threads), '--unpaired',
                    '--temp-dir', str(work), '--cache-bytes', '10485760', '--seed-files', *map(str, seeds)],
                    env=env, capture_output=True, text=True)
                self.assertEqual(result.returncode, 0, result.stderr)
                discovery_outputs.append((output / 'unfiltered.fusion.txt').read_text())
        self.assertTrue(discovery_outputs[0], 'Discovery integration must produce fusion candidates')
        self.assertEqual(discovery_outputs[0], discovery_outputs[1])
        self.assertEqual(discovery_outputs[0], discovery_outputs[2])
        outputs = []
        for backend, threads in [('perl', 1), ('python', 1), ('python', 4)]:
            output = work / (backend + str(threads))
            output.mkdir()
            (output / 'unfiltered.fusion.txt').write_text(raw)
            (output / 'sample.cover').write_text(''.join('chr1\t%d\t+\t99\t99\t99\t0\t99\t0\nchr2\t%d\t-\t99\t99\t99\t0\t99\t0\n' % (a + 110, b + 1) for a, b in events))
            info = output / 'sample.gene_info.txt'
            info.write_text('A\tchr1:500-1500\t+\t1001\t99\t2\nB\tchr2:1800-2800\t+\t1001\t99\t2\n')
            if backend == 'perl':
                command = ['perl', str(ROOT / 'src/scripts/annotate.pl'), '-i', str(bam), '-o', str(output),
                           '-genome', 'test', '-l', '100', '-s', 'sample', '-f', str(info), '-nopaired']
            else:
                command = [sys.executable, '-B', str(ROOT / 'src/scripts/annotate.py'), '--bam', str(bam), '--output', str(output),
                    '--genome-config', str(config), '--app-config', str(app), '--read-length', '100', '--sample', 'sample',
                    '--gene-info', str(info), '--threads', str(threads), '--unpaired', '--temp-dir', str(work), '--cache-bytes', '10485760']
            result = subprocess.run(command, env=env, capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            outputs.append((output / 'annotated.fusion.txt').read_text())
            if backend == 'python':
                import json
                metrics = json.loads((output / 'annotated.fusion.metrics.json').read_text())
                self.assertEqual(metrics['groups'], 3)
                self.assertGreater(sum(g['tools'].get('gfclient_cache_hits', 0) for g in metrics['group_metrics']), 0)
        rows = list(csv.DictReader(outputs[0].splitlines(), delimiter='\t'))
        self.assertEqual(len(rows), 3)
        self.assertTrue(any(r['geneA'] == 'A' and r['geneB'] == 'B' and int(r['readsA']) > 0 and int(r['readsB']) > 0 for r in rows))
        self.assertEqual(outputs[0], outputs[1])
        self.assertEqual(outputs[0], outputs[2])


if __name__ == '__main__':
    unittest.main()
