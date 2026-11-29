"""PSL/FASTA/ACE readers and native-tool execution for annotation.

PSL HSP coordinates intentionally match BioPerl 1.6: 1-based closed endpoints,
identical bases include repeatMatches, reverse query blocks start at qSize-qStart.
Consecutive target runs remain separate hits, as in Bio::SearchIO::psl.
"""
from dataclasses import dataclass
from collections import Counter
import hashlib
from itertools import groupby
import json
import os
from pathlib import Path
import subprocess
import time


def assembly_configuration():
    backend = os.environ.get('CICERO_ASSEMBLER', 'cap3')
    minimum = int(os.environ.get('CICERO_FERMI_MIN_READS', '300'))
    support = int(os.environ.get('CICERO_FERMI_MIN_SUPPORT', '10'))
    if backend not in ('cap3', 'hybrid') or minimum < 1 or support < 1:
        raise ValueError('Assembler must be cap3/hybrid and fermi minimum reads must be positive')
    return dict(backend=backend, fermi_min_reads=minimum,
                fermi_min_support=support,
                fermi_options=['-t', '1', '-l', '25', '-c', '2,2', '-O', '-e', '-1'],
                empty_fermi_fallback='cap3')


@dataclass(frozen=True)
class PSL:
    fields: tuple

    @classmethod
    def parse(cls, line):
        f = tuple(line.rstrip('\r\n').split('\t'))
        if len(f) not in (21, 23):
            raise ValueError('Expected 21 PSL or 23 PSLX columns')
        f = f[:21]
        for i in (*range(8), 10, 11, 12, 14, 15, 16, 17):
            int(f[i])
        sizes = tuple(int(x) for x in f[18].rstrip(',').split(',') if x)
        qs = tuple(int(x) for x in f[19].rstrip(',').split(',') if x)
        ts = tuple(int(x) for x in f[20].rstrip(',').split(',') if x)
        if len(sizes) != int(f[17]) or len(qs) != len(sizes) or len(ts) != len(sizes):
            raise ValueError('Inconsistent PSL block counts')
        if f[8] not in ('+', '-'):
            raise ValueError('Annotation expects nucleotide PSL with a single query strand')
        return cls(f)

    @property
    def qname(self): return self.fields[9]
    @property
    def qsize(self): return int(self.fields[10])
    @property
    def tname(self): return self.fields[13]
    @property
    def matches(self): return int(self.fields[0]) + int(self.fields[2])
    @property
    def mismatches(self): return int(self.fields[1])
    @property
    def qstart(self): return int(self.fields[11]) + 1
    @property
    def qend(self): return int(self.fields[12])
    @property
    def tstart(self): return int(self.fields[15]) + 1
    @property
    def tend(self): return int(self.fields[16])
    @property
    def strand(self): return 1 if self.fields[8] == '+' else -1
    @property
    def percent(self): return self.matches / (self.qend - self.qstart + 1)
    @property
    def tblocks(self):
        return tuple((int(x) + 1, int(n)) for x, n in zip(self.fields[20].rstrip(',').split(','), self.fields[18].rstrip(',').split(',')))
    @property
    def qblocks(self):
        return tuple((int(x) + 1 if self.strand > 0 else self.qsize - int(x), int(n))
                     for x, n in zip(self.fields[19].rstrip(',').split(','), self.fields[18].rstrip(',').split(',')))

    @property
    def gaps(self): return int(self.fields[5]) + int(self.fields[7])
    @property
    def legacy_score(self):
        return float('%.2f' % (100 * (self.matches + self.mismatches) / self.qsize))

    def breakpoint(self):
        return dict(tname=self.tname, tstart=self.tstart, tend=self.tend,
                    qstart=self.qstart, qend=self.qend, qstrand=self.strand,
                    matches=self.matches, percent=self.percent)


def read_psl(path):
    with open(path) as handle:
        for line in handle:
            if line.strip() and line.split('\t', 1)[0].isdigit():
                yield PSL.parse(line)


def results(rows):
    """Retain consecutive query/hit grouping and HSP encounter order."""
    return [(qname, [(tname, list(hsps)) for tname, hsps in groupby(group, key=lambda h: h.tname)])
            for qname, group in groupby(rows, key=lambda h: h.qname)]


def read_fasta(path):
    sequences = {}
    name = None
    with open(path) as handle:
        for line in handle:
            if line.startswith('>'):
                name = line[1:].split()[0]
                sequences[name] = []
            elif line.strip():
                if name is None:
                    raise ValueError('Sequence before FASTA header')
                sequences[name].append(''.join(line.split()))
    return {name: ''.join(pieces) for name, pieces in sequences.items()}


def read_ace(path):
    counts, reads = {}, {}
    name = None
    with open(path) as handle:
        for line in handle:
            f = line.split()
            if f and f[0] == 'CO':
                name = f[1]
                counts[name] = int(f[3])
                reads[name] = []
            elif f and f[0] == 'RD':
                if name is None:
                    raise ValueError('ACE read before contig')
                reads[name].append(f[1])
    return counts, reads


class NativeTools:
    """Each worker executes one single-threaded external command at a time.

    Output lives beside its FASTA in the caller's isolated scratch directory.
    Hybrid assembly returns None for ACE membership: neither Python stage uses
    ACE counts; annotation measures support by aligning reads back to contigs.
    """
    def __init__(self, budget, host, port, sequence_dir='/', cap3='cap3', blat='blat', gfclient='gfClient', cache=None, reference_identity=None):
        self.environment = budget.child_environment()
        self.host, self.port, self.sequence_dir = str(host), str(port), str(sequence_dir)
        self.cap3, self.blat, self.gfclient = cap3, blat, gfclient
        self.cache, self.reference_identity = cache, reference_identity
        self.stats = Counter()
        self.assembly_policy = assembly_configuration()
        self.client_version = None
        if cache is not None and reference_identity is not None:
            from .frame_resources import executable_identity
            self.client_version = executable_identity(gfclient)

    def run(self, command, logfile):
        with open(logfile, 'ab') as log:
            subprocess.run([str(x) for x in command], env=self.environment, stdout=log,
                           stderr=subprocess.STDOUT, check=True, stdin=subprocess.DEVNULL)

    def assemble(self, fasta, discovery=False, support_reads=None):
        fasta = Path(fasta)
        if not fasta.stat().st_size:
            return None
        if self.assembly_policy['backend'] == 'hybrid':
            with fasta.open() as handle:
                count = sum(line.startswith('>') for line in handle)
            decision = dict(self.assembly_policy, input_reads=count, support_reads=support_reads, discovery=discovery)
            if (count >= self.assembly_policy['fermi_min_reads'] and support_reads is not None
                    and support_reads >= self.assembly_policy['fermi_min_support']):
                started = time.monotonic()
                result = self._fermi_assemble(fasta)
                decision.update(selected='fermi-lite', wall_seconds=time.monotonic()-started)
                if result[0].stat().st_size:
                    Path(str(fasta)+'.assembly.json').write_text(json.dumps(decision)+'\n')
                    return result
                self.stats['fermi_empty_fallbacks'] += 1
                decision['fallback_reason'] = 'empty-fermi-assembly'
            decision['selected'] = 'cap3'
            Path(str(fasta)+'.assembly.json').write_text(json.dumps(decision)+'\n')
        return self._cap3_assemble(fasta, discovery)

    def _cap3_assemble(self, fasta, discovery):
        options = ['-o', '25', '-z', '2', '-h', '60']
        if discovery:
            options += ['-y', '10']
        self.stats['cap3_calls'] += 1
        self.run([self.cap3, fasta, *options], str(fasta) + '.cap3.log')
        counts, reads = read_ace(str(fasta) + '.cap.ace')
        return Path(str(fasta) + '.cap.contigs'), counts, reads, Path(str(fasta) + '.cap.singlets')

    def _fermi_assemble(self, fasta):
        self.stats['fermi_calls'] += 1
        raw = Path(str(fasta)+'.fermi.fastq')
        command = ['fml-asm', *self.assembly_policy['fermi_options'], str(fasta)]
        with raw.open('w') as output, open(str(fasta)+'.fermi.log', 'w') as log:
            subprocess.run(command, env=self.environment, stdout=output, stderr=log,
                           check=True, stdin=subprocess.DEVNULL)
        contigs = Path(str(fasta)+'.cap.contigs')
        with raw.open() as source, contigs.open('w') as output:
            count = 0
            while True:
                header = source.readline()
                if not header:
                    break
                sequence, plus, coverage = (source.readline().strip() for _ in range(3))
                if not header.startswith('@') or not plus.startswith('+') or not sequence or len(sequence) != len(coverage):
                    raise ValueError('Malformed fermi-lite unitig output: '+str(raw))
                count += 1
                output.write('>Contig%d\n%s\n' % (count, sequence.upper()))
        return contigs, None, None, None

    def map(self, fasta, minimum_hit=25, overhang=False):
        fasta = Path(fasta)
        unsorted = Path(str(fasta) + '.unsorted.psl')
        output = Path(str(fasta) + '.psl')
        options = [] if overhang else ['-minScore=' + str(minimum_hit)]
        key = None
        if self.client_version is not None:
            key = ('genome-alignment', self.client_version, self.reference_identity, self.host, self.port,
                   self.sequence_dir, tuple(options), bool(overhang), hashlib.sha256(fasta.read_bytes()).hexdigest())
            cached = self.cache.get(key)
            if cached is not None:
                output.write_text(cached[0])
                self.stats['gfclient_cache_hits'] += 1
                return cached[1]
        self.run([self.gfclient, self.host, self.port, self.sequence_dir, fasta, unsorted,
                  *options, '-out=psl', '-nohead'], str(fasta) + '.gfclient.log')
        # Keep GNU sort's dictionary-order and whole-line final tie breaker.
        # Doing this in Python with a different locale changes mapping order.
        order = [] if overhang else ['-k', '11,11nr']
        self.run(['sort', *order, '-k', '10,10d', '-k', '1,1nr', '-k', '14,14d',
                  unsorted, '-o', output], str(fasta) + '.sort.log')
        parsed = results(read_psl(output))
        self.stats['gfclient_calls'] += 1
        if key is not None:
            from .evidence import _key_size
            cached = (output.read_text(), parsed)
            self.cache.put(key, cached, _key_size(cached))
        return parsed

    def align_reads(self, contig, reads, output):
        self.run([self.blat, '-noHead', '-maxIntron=5', contig, reads, output], str(output) + '.log')


def junction_support(rows, breakpoint, orientation, minimum_hit=25, flank=5):
    names, by_length = set(), {}
    coverage = 0
    for hsp in rows:
        # This routine originally reads raw PSL, not BioPerl HSPs: no repeat
        # matches and the target start stays zero-based here.
        matches = int(hsp.fields[0])
        if matches <= minimum_hit or hsp.percent == 0:
            continue
        if matches / (int(hsp.fields[12]) - int(hsp.fields[11])) <= .95:
            continue
        start, end = int(hsp.fields[15]), int(hsp.fields[16])
        if end <= breakpoint + flank or start >= breakpoint - flank:
            continue
        names.add(hsp.qname)
        length = end - breakpoint if orientation > 0 else breakpoint - start
        if by_length.get(length, 0) < 2:
            by_length[length] = by_length.get(length, 0) + 1
            coverage += length
    return len(names), coverage
