"""Annotation policy, with native interval/breakpoint indexes.

Coordinates, endpoint strictness, transcript priority, orientation changes and
encounter-order duplicate rules follow annotate.pl. No new exclusion resources
or support thresholds are introduced by this port.
"""
from collections import Counter
from copy import deepcopy
from dataclasses import dataclass
import csv
import re


def aliases(name):
    return re.split('[,|]', name or '')


def same_gene(a, b):
    # The NA/NA check precedes later aliases in the historical nested loop.
    for x in aliases(a):
        for y in aliases(b):
            if x == y == 'NA':
                return False
            if x == y:
                return True
    return False


def legacy_reverse_complement(sequence):
    return sequence[::-1].translate(str.maketrans('ACTGactg', 'TGACtgac'))


def full_chromosome(chrom):
    return chrom if 'chr' in chrom else 'chr' + chrom


def variant_type(a, b, shared_gene):
    if a['tname'] != b['tname']:
        return 'CTX'
    clip = a['qstrand'] * a['ort']
    if shared_gene:
        if b['qstrand'] * a['qstrand'] < 0:
            return 'Internal_inv'
        return 'Internal_splicing' if clip * (a['tpos'] - b['tpos'] - 10) < 0 else 'Internal_dup'
    if b['qstrand'] * a['qstrand'] < 0:
        return 'ITX'
    if clip * (a['tpos'] - b['tpos'] - 10) < 0:
        return 'read_through' if abs(a['tpos'] - b['tpos']) < 100000 else 'DEL'
    return 'INS'


class OrderedVariants:
    """Indexes accelerate searches; original ordinals decide the winner.

    Reversed raw duplicates replace the existing second breakpoint. Updating
    that row in the native index retains its original encounter ordinal.
    """
    def __init__(self, mode='annotation'):
        from cicero_rust_scan import BreakpointIndex
        if mode not in ('raw', 'annotation', 'ranking'):
            raise ValueError('Unknown duplicate policy')
        self.mode, self.rows, self.index = mode, [], BreakpointIndex(10)

    def _index(self, i):
        a, b = self.rows[i]['first_bp'], self.rows[i]['second_bp']
        self.index.insert(i, a['tname'], a['tpos'], b['tname'], b['tpos'])

    def add(self, sv):
        a, b = sv['first_bp'], sv['second_bp']
        near = self.index.query(a['tname'], a['tpos'], b['tname'], b['tpos'], 10, self.mode == 'raw')
        for i in near:
            old = self.rows[i]
            x, y = old['first_bp'], old['second_bp']
            direct = (x['tname'] == a['tname'] and y['tname'] == b['tname']
                      and abs(x['tpos'] - a['tpos']) < 10 and abs(y['tpos'] - b['tpos']) < 10)
            if self.mode == 'raw':
                if not direct:
                    old['second_bp'] = a
                    self._index(i)
                return False
            reads = x['reads_num'] + y['reads_num']
            new_reads = a['reads_num'] + b['reads_num']
            if self.mode == 'ranking':
                if reads > new_reads:
                    return False
            elif reads >= new_reads or x['matches'] + y['matches'] >= a['matches'] + b['matches']:
                return False
        self.rows.append(sv)
        self._index(len(self.rows) - 1)
        return True


@dataclass(frozen=True)
class ComplexRegion:
    name: str
    chrom: str
    start: int
    end: int


class AnnotationContext:
    def __init__(self, model, complex_regions=(), known_itds=None, known_pairs=(), excluded_genes=(),
                 excluded_fusions=(), excluded_chromosomes=(), gold_genes=()):
        from cicero_rust_scan import IntervalIndex, BreakpointIndex
        self.model = model
        self.complex_regions = list(complex_regions)
        self.region_indexes = {}
        for chrom in dict.fromkeys(r.chrom for r in self.complex_regions):
            intervals = [(r.start + 1, r.end - 1, i) for i, r in enumerate(self.complex_regions)
                         if r.chrom == chrom and r.end - r.start > 1]
            self.region_indexes[chrom] = IntervalIndex(intervals, True)
        self.known_itds = known_itds or {}
        self.enhancers, self.partners = {}, set()
        for a, b in known_pairs:
            # Legacy skips the entire row before adding partner evidence.
            if a in self.enhancers or b in self.enhancers:
                continue
            if re.fullmatch('IG.|TR.', a):
                self.enhancers[b] = a
            if re.fullmatch('IG.|TR.', b):
                self.enhancers[a] = b
            self.partners.update(((a, b), (b, a)))
        self.excluded_genes, self.gold_genes = set(excluded_genes), set(gold_genes)
        self.excluded_chromosomes = [re.compile(p, re.I) for p in excluded_chromosomes if p]
        self.bad_fusions = BreakpointIndex(200)
        for i, (a, x, b, y) in enumerate(excluded_fusions):
            self.bad_fusions.insert(i, a, int(x), b, int(y))

    def complex_region(self, chrom, position):
        index = self.region_indexes.get(full_chromosome(chrom))
        hits = index.query(position, position) if index is not None else []
        return self.complex_regions[hits[0]].name if hits else None

    def bad_chromosome(self, chrom):
        return any(pattern.search(chrom) for pattern in self.excluded_chromosomes)

    def bad_fusion(self, a, x, b, y):
        return bool(self.bad_fusions.query(full_chromosome(a), x, full_chromosome(b), y, 200, True))

    def good_itd(self, a, b):
        return any(g in self.known_itds and self.known_itds[g][0] < a['tpos'] < self.known_itds[g][1]
                   and self.known_itds[g][0] < b['tpos'] < self.known_itds[g][1] for g in aliases(a['gene']))

    def known_partners(self, a, b):
        return any((x, y) in self.partners for x in aliases(a) for y in aliases(b))

    def breakpoint(self, original, enhancer=False):
        bp = deepcopy(original)
        chrom, pos = full_chromosome(bp['tname']), bp['tpos']
        strand = '+' if bp['qstrand'] > 0 else '-'
        reverse = '-' if strand == '+' else '+'
        query_strand = '+' if bp['ort'] > 0 else '-'
        checkpoint = pos - 10 if query_strand == strand else pos + 10
        if not enhancer:
            bp.update(annotate_score=0, feature='intergenic', ts_strand=0, gene='NA')
        distance = 40000
        if (chrom, strand) not in self.model.groups:
            return None
        for extend in ((1000000,) if enhancer else (10, 5000, 10000, 40000)):
            for direction, sign in ((strand, 1), (reverse, -1)):
                for gene in self.model.genes(chrom, direction, pos - extend, pos + extend):
                    if enhancer and gene.name not in self.enhancers:
                        continue
                    feature = gene.feature(checkpoint)
                    score = sign * {'coding': 1, '5utr': .8, '3utr': .8, 'intron': .5, 'intergenic': .1}[feature]
                    dist = min(abs(gene.start - pos), abs(gene.end - pos))
                    if not enhancer and bp['annotate_score'] == sign:
                        return bp
                    update = enhancer
                    if not enhancer:
                        if feature == 'intergenic':
                            update = dist < distance and abs(bp['annotate_score']) < .11
                        else:
                            update = abs(score) > abs(bp['annotate_score'])
                    if update:
                        bp.update(annotate_score=score, feature=feature, ts_strand=sign * bp['qstrand'], gene=gene.name)
                        if feature == 'intergenic' and not enhancer:
                            distance = dist
                    if enhancer and abs(bp.get('annotate_score', 0)) == 1:
                        return bp
        return bp

    def annotate(self, original):
        sv = deepcopy(original)
        a, b, sequence = sv['first_bp'], sv['second_bp'], sv['junc_seq']
        ca, cb = self.complex_region(a['tname'], a['tpos']), self.complex_region(b['tname'], b['tpos'])
        if ca:
            a.update(gene=ca, feature='5utr', annotate_score=.5)
            if not cb:
                b = self.breakpoint(b, enhancer=True)
        if cb:
            b.update(gene=cb, feature='5utr', annotate_score=.5)
            if not ca:
                a = self.breakpoint(a, enhancer=True)
        if a is None or b is None:
            raise ValueError('No gene-model strand for annotation breakpoint')
        a = a if a.get('feature') else self.breakpoint(a)
        b = b if b.get('feature') else self.breakpoint(b)
        if a is None or b is None:
            raise ValueError('No gene-model strand for annotation breakpoint')
        score = a['annotate_score'] + b['annotate_score']
        if score < 0:
            sequence = legacy_reverse_complement(sequence)
            for bp in (a, b):
                bp['qstrand'] *= -1
                bp['ort'] *= -1
                bp['qpos'] = len(sequence) - bp['qpos'] + 1
        kind = variant_type(a, b, same_gene(a['gene'], b['gene']))
        if kind == 'Internal_splicing':
            return None
        first, second = (b, a) if a['ort'] < 0 else (a, b)
        return dict(first_bp=first, second_bp=second, junc_seq=sequence, ort='?' if score == 0 else '>', type=kind)


def read_pairs(path):
    with open(path) as handle:
        for line in handle:
            if line.strip():
                f = line.rstrip('\r\n').split('\t')
                yield f[0], f[1]


def read_annotation_resources(model, config):
    regions = []
    with open(config['COMPLEX_REGIONS']) as handle:
        for line in handle:
            if not line.strip() or 'Start' in line:
                continue
            name, chrom, start, end = line.rstrip('\r\n').split('\t')[:4]
            regions.append(ComplexRegion(name, chrom, int(start), int(end)))
    itds = {}
    with open(config['KNOWN_ITD_FILE']) as handle:
        for line in handle:
            f = line.rstrip('\r\n').split('\t')
            if len(f) >= 4:
                itds[f[0]] = (int(f[2]), int(f[3]))
    with open(config['EXCLUDED_FUSIONS']) as handle:
        bad = [(r['chrA'], int(r['posA']), r['chrB'], int(r['posB'])) for r in csv.DictReader(handle, delimiter='\t')]
    def names(key):
        path = config.get(key)
        if not path:
            return ()
        with open(path) as handle:
            return [line.rstrip('\r\n') for line in handle]
    return AnnotationContext(model, regions, itds, read_pairs(config['KNOWN_FUSIONS']), names('EXCLUDED_GENES'),
                             bad, config.get('EXCLD_CHR', '').split(','), names('CLINCLS_GOLD_GENE_LIST_FILE'))
