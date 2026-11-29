"""Score-neutral homology and common-mapping annotations, indexed by gene pair."""
from collections import defaultdict
from pathlib import Path
import re
from .annotation import aliases

COLUMNS = ('homology_labels', 'homology_pairs', 'common_mapping_reads', 'common_mapping_pairs',
           'homology_source', 'common_mapping_source')


def evidence_rows(path, header):
    if any(c in str(path) for c in '\t\r\n'):
        raise ValueError('Invalid evidence path')
    with open(path) as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip() or line.lstrip().startswith('#'):
                continue
            fields = line.rstrip('\r\n').split('\t')
            if any(not v or v != v.strip() for v in fields) or len(fields) != len(header):
                raise ValueError('%s:%d: invalid evidence fields' % (path, number))
            if fields != header:
                yield fields


class Homology:
    def __init__(self, pairs=None, counts=None, gene_map=None):
        self.pairs, self.counts_source = str(pairs) if pairs else None, str(counts) if counts else None
        self.mapping, self.labels, self.counts = {}, defaultdict(set), {}
        if gene_map:
            for gene, symbol in evidence_rows(gene_map, ['gene_id', 'gene_symbol']):
                if gene in self.mapping and self.mapping[gene] != symbol:
                    raise ValueError('Conflicting gene ID mapping: ' + gene)
                self.mapping[gene] = symbol
        if pairs:
            for a, b, label in evidence_rows(pairs, ['geneA', 'geneB', 'relationship']):
                if label not in ('paralog', 'parent_pseudogene'):
                    raise ValueError('Invalid homology relationship: ' + label)
                key = self.key(a, b)
                if key:
                    self.labels[key].add(label)
        if counts:
            for a, b, value in evidence_rows(counts, ['geneA', 'geneB', 'count']):
                if not re.fullmatch('[0-9]+', value):
                    raise ValueError('Common-mapping count must be a nonnegative integer')
                key = self.key(a, b)
                if key:
                    count = int(value)
                    if key in self.counts and self.counts[key] != count:
                        raise ValueError('Conflicting common-mapping counts for ' + key)
                    self.counts[key] = count

    @property
    def enabled(self):
        return bool(self.pairs or self.counts_source)

    def key(self, a, b):
        a, b = self.mapping.get(a, a), self.mapping.get(b, b)
        if a == b or not a or not b or 'NA' in (a, b):
            return None
        return ':'.join(sorted((a, b)))

    def annotate(self, a, b):
        labels, matched, counts = set(), set(), {}
        keys = {self.key(x, y) for x in aliases(a) for y in aliases(b)} - {None}
        for key in keys:
            if key in self.labels:
                labels.update(self.labels[key])
                matched.add(key)
            if key in self.counts:
                counts[key] = self.counts[key]
        return [','.join(sorted(labels)) if labels else 'none' if self.pairs else 'NA',
                ','.join(sorted(matched)) or 'NA', max(counts.values()) if counts else 'NA',
                ','.join('%s=%s' % (key, counts[key]) for key in sorted(counts)) or 'NA',
                self.pairs or 'NA', self.counts_source or 'NA']
