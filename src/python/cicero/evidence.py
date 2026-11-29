"""Per-worker, byte-limited BAM evidence reuse with explicit filter identities.

BAM fetch bounds are 0-based half-open. Coverage positions and count intervals
are CICERO's legacy 1-based coordinates. Native windows retain BAM encounter
order, including records with equal starts, while indexes answer subset queries.
"""
from collections import OrderedDict
from dataclasses import dataclass
import os
from pathlib import Path
import sys


@dataclass(frozen=True)
class ReadProfile:
    exclude_flags: int = 0
    require_flags: int = 0
    min_mapq: int = 0

    def __post_init__(self):
        if not 0 <= self.exclude_flags <= 65535 or not 0 <= self.require_flags <= 65535:
            raise ValueError('SAM flag masks must fit 16 bits')
        if not 0 <= self.min_mapq <= 255:
            raise ValueError('MAPQ must be between 0 and 255')


RAW_READS = ReadProfile()
LEGACY_DEPTH = ReadProfile(exclude_flags=4)
LEGACY_GENE_COUNTS = ReadProfile(exclude_flags=4 | 1024)


@dataclass(frozen=True)
class SelectionSettings:
    # Every setting used by prepare_reads_file belongs in the derivative key.
    clip: int
    paired: bool = True
    remove_pcr_duplicates: bool = False
    include_mates: bool = True
    minimum_clip_reads: int = 2
    minimum_clip_length: int = 5
    clip_shift: int = 3
    gap_size: int = 0
    fix_short_splice: bool = False
    unmapped_cutoff: int = 1000
    quality_cutoff: int = 20
    minimum_identity: int = 80
    validator_version: str = 'cicero-legacy-v1'


@dataclass(frozen=True)
class WindowKey:
    fingerprint: tuple
    chrom: str
    start: int
    end: int
    profile: ReadProfile


def _fingerprint(path):
    path = Path(path).resolve(strict=True)
    stat = path.stat()
    return (str(path), stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns)


def _key_size(value, seen=None):
    seen = set() if seen is None else seen
    if id(value) in seen:
        return 0
    seen.add(id(value))
    result = sys.getsizeof(value)
    if hasattr(value, '__dataclass_fields__'):
        result += _key_size(value.__dict__, seen)
    elif isinstance(value, dict):
        result += sum(_key_size(k, seen) + _key_size(v, seen) for k, v in value.items())
    elif isinstance(value, (tuple, list)):
        result += sum(_key_size(v, seen) for v in value)
    return result


class ByteLRU:
    """Charge native allocations, Python keys/wrappers and entry overhead.

    Shared native read allocations are charged in full to every cache entry,
    conservatively counting sharing twice. Returned views are active work;
    eviction releases the cache's ownership without invalidating those views.
    """
    def __init__(self, limit):
        if limit < 0:
            raise ValueError('Cache byte limit must be nonnegative')
        self.limit = int(limit)
        self.entries = OrderedDict()
        self.bytes = self.evictions = self.oversized = 0

    def get(self, key):
        entry = self.entries.get(key)
        if entry is None:
            return None
        self.entries.move_to_end(key)
        return entry[0]

    def put(self, key, value, native_bytes):
        charge = int(native_bytes) + sys.getsizeof(value) + _key_size(key) + 256
        old = self.entries.pop(key, None)
        if old is not None:
            self.bytes -= old[1]
        if charge > self.limit:
            self.oversized += 1
            return value
        while self.bytes + charge > self.limit:
            _, (_, size) = self.entries.popitem(last=False)
            self.bytes -= size
            self.evictions += 1
        self.entries[key] = (value, charge)
        self.bytes += charge
        return value

    def clear(self):
        self.entries.clear()
        self.bytes = 0


class EvidenceStore:
    """Create inside each worker, never before forking or shared across workers."""
    def __init__(self, bam, cache_bytes=64 * 1024 * 1024):
        from cicero_rust_scan import EvidenceReader, IntervalIndex
        self.path = Path(bam).absolute()
        indexes = (Path(str(self.path) + '.bai'), self.path.with_suffix('.bai'),
                   Path(str(self.path) + '.csi'))
        self.index = next((p for p in indexes if p.is_file()), None)
        if self.index is None:
            raise ValueError('An indexed BAM is required')
        self.fingerprint = (_fingerprint(self.path), _fingerprint(self.index))
        self.owner = os.getpid()
        self.reader = EvidenceReader(str(self.path))
        self._interval_index = IntervalIndex
        self.cache = ByteLRU(cache_bytes)
        self.stats = {'exact_hits': 0, 'covering_hits': 0, 'filtered_views': 0, 'bam_fetches': 0, 'oversized_prefetches': 0, 'streamed_mate_fetches': 0}

    def verify_inputs(self):
        self._check_owner()
        if self.fingerprint != (_fingerprint(self.path), _fingerprint(self.index)):
            raise RuntimeError('BAM or index changed while cached evidence was in use')

    def _check_owner(self):
        if os.getpid() != self.owner:
            raise RuntimeError('Create one EvidenceStore inside each worker process')

    def _lookup(self, key):
        value = self.cache.get(('reads', key))
        if value is not None:
            self.stats['exact_hits'] += 1
            return key, value
        # The outer index concerns only the small cache directory. The retained
        # native read windows have their own indexes over all alignment spans.
        keys = [cache_key[1] for cache_key in self.cache.entries
                if cache_key[0] == 'reads' and cache_key[1].chrom == key.chrom
                and cache_key[1].profile == key.profile]
        if keys:
            index = self._interval_index([(k.start, k.end, i) for i, k in enumerate(keys)], False)
            hits = index.covering(key.start, key.end)
            if hits:
                found = keys[hits[-1]]  # most recently used covering window
                self.stats['covering_hits'] += 1
                return found, self.cache.get(('reads', found))
        return None

    def _window(self, chrom, start, end, profile):
        self._check_owner()
        start, end = max(0, int(start)), int(end)
        if end <= start:
            raise ValueError('Expected a nonempty half-open BAM interval')
        key = WindowKey(self.fingerprint, chrom, start, end, profile)
        found = self._lookup(key)
        if found is not None:
            return found
        if profile != RAW_READS:
            raw_key, raw = self._window(chrom, start, end, RAW_READS)
            value = raw.filtered(start, end, profile.exclude_flags, profile.require_flags, profile.min_mapq)
            self.stats['filtered_views'] += 1
        else:
            value = self.reader.window(chrom, start, end)
            self.stats['bam_fetches'] += 1
        self.cache.put(('reads', key), value, value.nbytes)
        return key, value

    def prefetch(self, regions):
        """Fetch merged group regions without applying a downstream filter."""
        self._check_owner()
        if self.cache.limit == 0:
            return
        merged = []
        for chrom, start, end in sorted(regions):
            start = max(0, start)
            if merged and merged[-1][0] == chrom and start <= merged[-1][2]:
                previous = merged[-1]
                merged[-1] = (chrom, previous[1], max(previous[2], end))
            else:
                merged.append((chrom, start, end))
        for chrom, start, end in merged:
            if start < end:
                key = WindowKey(self.fingerprint, chrom, start, end, RAW_READS)
                if self._lookup(key) is not None:
                    continue
                block = self.reader.cached_window(chrom, start, end, self.cache.limit)
                self.stats['bam_fetches'] += 1
                if block is not None:
                    self.cache.put(('reads', key), block, block.nbytes)
                else:
                    self.stats['oversized_prefetches'] += 1

    def cached_window(self, chrom, start, end, profile=RAW_READS):
        self._check_owner()
        key = WindowKey(self.fingerprint, chrom, max(0, start), end, profile)
        found = self._lookup(key)
        return None if found is None else found[1]

    def reads(self, chrom, start, end, profile=RAW_READS):
        if start == end:
            return []
        _, block = self._window(chrom, start, end, profile)
        return block.records(max(0, start), end)

    def _spans(self, chrom, start, end, profile, legacy, drop_empty):
        window_key, block = self._window(chrom, start, end, profile)
        key = ('spans', window_key, bool(legacy), bool(drop_empty))
        value = self.cache.get(key)
        if value is None:
            # Read flags/MAPQ have already been applied to this immutable block.
            value = block.span_index(0, 0, 0, legacy, drop_empty)
            self.cache.put(key, value, value.nbytes)
        return value

    def depths(self, chrom, positions, profile=LEGACY_DEPTH, legacy=True):
        positions = list(positions)
        if not positions:
            return {}
        if min(positions) < 1:
            raise ValueError('Depth positions must be 1-based and positive')
        spans = self._spans(chrom, min(positions)-1, max(positions), profile, legacy, True)
        return dict(zip(positions, spans.depths(positions)))

    def gene_counts(self, chrom, intervals, profile=LEGACY_GENE_COUNTS, legacy=True):
        intervals = list(intervals)
        if not intervals:
            return []
        start, end = min(x[0] for x in intervals), max(x[1] for x in intervals)
        if start < 1:
            raise ValueError('Gene count intervals must be 1-based and positive')
        spans = self._spans(chrom, start-1, end, profile, legacy, False)
        return spans.counts(intervals)

    def metrics(self):
        return dict(self.stats, cache_bytes=self.cache.bytes, cache_limit=self.cache.limit,
                    evictions=self.cache.evictions, oversized_entries=self.cache.oversized)
