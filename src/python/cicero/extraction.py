"""Orchestrate native assembly-read extraction with complete derivative keys."""
from dataclasses import dataclass
from pathlib import Path
from .evidence import RAW_READS, SelectionSettings, _fingerprint, _key_size


@dataclass(frozen=True)
class ReadSelection:
    fasta: str
    names: tuple
    soft_clip_count: int
    junction_count: int
    unmapped_count: int
    mate_count: int

    @property
    def nbytes(self):
        return _key_size(self)


class ReadExtractor:
    def __init__(self, evidence, fasta):
        from cicero_rust_scan import ReadSelector, ReadSet
        self.evidence = evidence
        self.fasta = Path(fasta).absolute()
        self.reference_fingerprint = (_fingerprint(self.fasta), _fingerprint(str(self.fasta) + '.fai'))
        self.selector = ReadSelector(str(self.fasta))
        self.empty = ReadSet

    def verify_inputs(self):
        self.evidence.verify_inputs()
        if self.reference_fingerprint != (_fingerprint(self.fasta), _fingerprint(str(self.fasta) + '.fai')):
            raise RuntimeError('Reference changed while selected-read evidence was cached')

    def _window(self, chrom, left1, right1):
        _, block = self.evidence._window(chrom, max(0, left1-1), right1, RAW_READS)
        return block

    def prepare(self, chrom, site, settings):
        if not isinstance(settings, SelectionSettings):
            raise TypeError('Assembly-read selection requires explicit SelectionSettings')
        if settings.clip not in (-1, 1):
            raise ValueError('Clip direction must be -1 or 1')
        if (settings.quality_cutoff, settings.minimum_identity, settings.validator_version) != (20,80,'cicero-legacy-v1'):
            raise ValueError('This compatibility selector currently implements CICERO quality 20 / identity 80')
        key = ('selection', self.evidence.fingerprint, self.reference_fingerprint, chrom, int(site), settings)
        value = self.evidence.cache.get(key)
        if value is not None:
            return value
        shift = settings.clip_shift or 3
        block = self._window(chrom, site-shift, site+shift)
        clips = self.selector.soft_clips(block, site, settings.clip, shift, settings.minimum_clip_length,
                                         settings.paired, settings.remove_pcr_duplicates, settings.fix_short_splice)
        reads = clips.reads if clips is not None else self.empty()
        soft_count = reads.count
        junction_count = 0
        if settings.gap_size > 10000:
            junctions = self.selector.junctions(self._window(chrom,site-15,site+15),site,settings.clip,settings.gap_size)
            junction_count = junctions.count
            reads = reads.concat(junctions)
        initial_count = reads.count
        if initial_count < settings.minimum_clip_reads:
            return None
        unmapped_count = mate_count = 0
        if initial_count < 2000 and clips is not None:
            left, right = min(clips.minimum_mate, site+10), max(clips.maximum_mate, site-10)
            if initial_count <= settings.unmapped_cutoff:
                lo, hi = left, right
                if hi-lo <= 100:
                    lo -= 100
                    hi += 100
                ranges = [(lo,hi)] if hi-lo <= 800 else [(lo,lo+400),(hi-400,hi)]
                unmapped = self.empty()
                for first,last in ranges:
                    first = max(1, first)
                    if last < first:
                        continue
                    part = self.selector.unmapped(self._window(chrom,first,last),first-1,last,lo,hi,clips.mate_strand)
                    unmapped = unmapped.concat(part)
                if unmapped.count < initial_count*50 and unmapped.count < 500:
                    unmapped_count = unmapped.count
                    reads = reads.concat(unmapped)
            if settings.include_mates and settings.paired and reads.count < 2000:
                lo, hi = left, right
                if hi-lo <= 100:
                    lo -= 100
                    hi += 100
                lo = max(1,lo)
                if hi >= lo:
                    block = self.evidence.cached_window(chrom, lo-1, hi)
                    if block is not None:
                        mates = self.selector.mates(block,lo-1,hi,reads)
                    else:
                        # A missing/placed mate can make this range span most
                        # of a chromosome. Stream it and retain only named mates.
                        mates = self.selector.stream_mates(self.evidence.reader,chrom,lo-1,hi,reads)
                        self.evidence.stats['bam_fetches'] += 1
                        self.evidence.stats['streamed_mate_fetches'] += 1
                    mate_count = mates.count
                    reads = reads.concat(mates)
        fasta, names = reads.render()
        result = ReadSelection(fasta,tuple(tuple(x) for x in names),soft_count,junction_count,unmapped_count,mate_count)
        return self.evidence.cache.put(key, result, result.nbytes)
