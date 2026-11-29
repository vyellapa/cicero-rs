"""Transcript coordinates and legacy-compatible gene grouping, without Perl."""
from dataclasses import dataclass
from collections import defaultdict
from functools import cached_property
from bisect import bisect_left, bisect_right
from .intervals import IntervalIndex, LegacyIntervalTree

_COMPLEMENT = str.maketrans('ACGTRYMKBDHVNacgtrymkbdhvn', 'TGCAYRKMVHDBNtgcayrkmvhdbn')


def reverse_complement(sequence):
    return sequence.translate(_COMPLEMENT)[::-1]


@dataclass
class Transcript:
    name: str
    accession: str
    chrom: str
    strand: str
    tx_start: int
    tx_end: int
    cds_start: int
    cds_end: int
    exons: tuple

    @property
    def start(self):
        return self.exons[0][0]

    @property
    def end(self):
        return self.exons[-1][1]

    @property
    def legacy_length(self):
        return sum(end - start + 1 for start, end in self.exons)

    @property
    def coding(self):
        return self.cds_start != self.cds_end

    def overlaps(self, other):
        intervals = other.exons if isinstance(other, Transcript) else [other]
        return any(a <= d and b >= c for a, b in self.exons for c, d in intervals)

    @cached_property
    def native_map(self):
        try:
            from cicero_rust_scan import TranscriptMap
        except ImportError:
            return None
        try:
            return TranscriptMap(self.exons, self.cds_start, self.cds_end, self.strand)
        except ValueError:
            # Retain legacy feature behavior for malformed historical records;
            # frame validation decides whether a transcript is usable.
            return None

    def legacy_feature(self, position):
        if self.native_map is not None:
            return self.native_map.feature_legacy(position)
        if position < self.start or position > self.end:
            return 'intergenic'
        if any(start < position < end for start, end in self.exons):
            if position <= self.cds_start:
                return '5utr' if self.strand == '+' else '3utr'
            if position > self.cds_end:
                return '3utr' if self.strand == '+' else '5utr'
            return 'coding'
        return 'intron'

    def sequence(self, fasta, cds=False):
        pieces = []
        for start, end in self.exons:
            if cds:
                start, end = max(start, self.cds_start), min(end, self.cds_end)
            if start < end:
                pieces.append(fasta.fetch(self.chrom, start, end))
        sequence = ''.join(pieces).upper()
        return reverse_complement(sequence) if self.strand == '-' else sequence

    def coding_index(self, position):
        """Zero-based CDS index of a one-based genomic base; None outside CDS."""
        if self.native_map is not None:
            return self.native_map.cds_index(position)
        base = position - 1
        offset = 0
        for start, end in (self.exons if self.strand == '+' else reversed(self.exons)):
            start, end = max(start, self.cds_start), min(end, self.cds_end)
            if start >= end:
                continue
            if start <= base < end:
                return offset + (base - start if self.strand == '+' else end - 1 - base)
            offset += end - start
        return None

    def exon_number(self, position):
        if self.native_map is not None:
            return self.native_map.exon_number(position)
        for index, (start, end) in enumerate(self.exons, 1):
            if start <= position - 1 < end:
                return index if self.strand == '+' else len(self.exons) + 1 - index
        return None


class Gene:
    def __init__(self, transcripts=()):
        self.transcripts = []
        self.names = {}
        self.start = self.end = None
        self._exons = None
        for transcript in transcripts:
            self.add(transcript)

    def add(self, transcript):
        self.transcripts.append(transcript)
        self.names[transcript.name] = None
        self.chrom, self.strand = transcript.chrom, transcript.strand
        self.start = transcript.start if self.start is None else min(self.start, transcript.start)
        self.end = transcript.end if self.end is None else max(self.end, transcript.end)
        self._exons = None

    @property
    def name(self):
        return ','.join(self.names)

    @property
    def mrna_length(self):
        return max(t.legacy_length for t in self.transcripts)

    def overlaps(self, transcript):
        if self._exons is None:
            merged = []
            for start, end in sorted(exon for t in self.transcripts for exon in t.exons):
                if merged and start <= merged[-1][1]:
                    merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
                else:
                    merged.append((start, end))
            self._exons = merged
        return any(start <= hi and end >= lo for start, end in self._exons for lo, hi in transcript.exons)

    def feature(self, position):
        scores = {'intergenic': 0.1, 'intron': 0.5, '5utr': 0.9, '3utr': 0.9, 'coding': 1}
        return max((t.legacy_feature(position) for t in self.transcripts), key=lambda value: scores[value])


class GeneModel:
    def __init__(self, filename):
        self.transcripts = []
        groups = defaultdict(list)
        with open(filename) as handle:
            for line in handle:
                if not line.strip() or line.startswith('#'):
                    continue
                f = line.split()
                if len(f) < 11:
                    raise ValueError('Invalid refFlat row: ' + line[:100])
                starts = [int(x) for x in f[9].rstrip(',').split(',')]
                ends = [int(x) for x in f[10].rstrip(',').split(',')]
                if len(starts) != len(ends):
                    continue
                transcript = Transcript(f[0], f[1], f[2], f[3], int(f[4]), int(f[5]), int(f[6]), int(f[7]), tuple(zip(starts, ends)))
                if not transcript.start or not transcript.end:
                    continue
                self.transcripts.append(transcript)
                groups[(transcript.chrom, transcript.strand)].append(transcript)
        self.groups = {}
        self.index = {}
        for key, transcripts in groups.items():
            tree = LegacyIntervalTree()
            for transcript in sorted(transcripts, key=lambda t: (t.start, t.end)):
                overlapping = [node.value for node in tree.intersect(transcript.start, transcript.end)
                               if node.value.overlaps(transcript)]
                if not overlapping:
                    gene = Gene([transcript])
                    tree.insert((gene.start, gene.end), gene)
                elif len(overlapping) == 1:
                    gene = overlapping[0]
                    extends = transcript.start < gene.start or transcript.end > gene.end
                    if extends:
                        tree.delete((gene.start, gene.end))
                    gene.add(transcript)
                    if extends:
                        tree.insert((gene.start, gene.end), gene)
                else:
                    gene = Gene([transcript])
                    for existing in overlapping:
                        tree.delete((existing.start, existing.end))
                        for old_transcript in existing.transcripts:
                            gene.add(old_transcript)
                    tree.insert((gene.start, gene.end), gene)
            genes = [node.value for node in tree.intersect(-1, 10**15)]
            self.groups[key] = genes
            self.index[key] = IntervalIndex(genes)
        self.by_accession = defaultdict(list)
        self.by_name = defaultdict(list)
        for transcript in self.transcripts:
            self.by_accession[transcript.accession].append(transcript)
            self.by_name[transcript.name].append(transcript)

    def genes(self, chrom, strand=None, start=-1, end=10**15):
        result = []
        for direction in ([strand] if strand else ['+', '-']):
            index = self.index.get((chrom, direction))
            if index:
                result.extend(index.find(start, end))
        return result

    def scan_rows(self, references, lengths, excluded_chromosomes=()):
        import re
        bad = [re.compile(pattern, re.I) for pattern in excluded_chromosomes if pattern]
        for chrom, length in zip(references, lengths):
            if any(pattern.search(chrom) for pattern in bad):
                continue
            full = chrom if 'chr' in chrom else 'chr' + chrom
            for strand in ('+', '-'):
                for gene in self.genes(full, strand, 1, length):
                    yield (gene.name, chrom, gene.start, gene.end, strand, gene.mrna_length)
