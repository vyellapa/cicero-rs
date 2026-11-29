"""Shared transcript preparation and sequence/version-keyed alignment caches.

Prepare transcript sequences once before starting frame workers. Workers open
that database read-only and materialize compact native codon maps on demand.
All retained native maps and alignment strings share one byte-limited LRU.
"""
from collections import Counter, defaultdict
from dataclasses import dataclass, replace
import csv
import hashlib
import json
from pathlib import Path
import re
import shutil
import sqlite3
import subprocess
import tempfile

from .evidence import ByteLRU, _fingerprint, _key_size

FRAME_SCHEMA = 'cicero-compact-frame-v1'
ALIGNMENT_SCHEMA = 'cicero-blat-cache-v2'


def chromosome_key(chrom):
    chrom = chrom.lower()
    return chrom[3:] if chrom.startswith('chr') else chrom


@dataclass(frozen=True)
class FrameRecord:
    accession: str
    gene: str
    chrom: str
    strand: str
    tx_start: int
    tx_end: int
    cds_start: int
    cds_end: int
    exons: tuple

    @property
    def symbol(self):
        return re.sub(r'_loc\w+$', '', self.gene)

    @property
    def canonical(self):
        match = re.match(r'^chr(\w+)', self.chrom)
        return bool(match and (match[1].isdigit() or match[1] in ('X', 'Y', 'M', 'MT')))


def frame_records(path, unique=True):
    records = []
    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith('#'):
                continue
            f = line.rstrip('\r\n').split('\t')
            if len(f) == 11:
                gene, accession, chrom, strand = f[:4]
            elif len(f) == 16:
                gene, accession, chrom, strand = f[12], f[1], f[2], f[3]
            else:
                raise ValueError('Frame checking expects 11-column refFlat or 16-column refGene')
            starts = [int(x) for x in f[9].rstrip(',').split(',')]
            ends = [int(x) for x in f[10].rstrip(',').split(',')]
            if len(starts) != len(ends) or len(starts) != int(f[8]):
                raise ValueError('Transcript exon count mismatch: ' + accession)
            records.append(FrameRecord(accession, gene, chrom, strand, int(f[4]), int(f[5]),
                                       int(f[6]), int(f[7]), tuple(zip(starts, ends))))
    if unique:
        counts, seen = Counter(r.accession for r in records), Counter()
        unique_records = []
        for record in records:
            if counts[record.accession] > 1:
                i = seen[record.accession]
                seen[record.accession] += 1
                if i >= 26:
                    raise ValueError('Legacy accession disambiguation supports at most 26 loci: ' + record.accession)
                record = replace(record, accession=record.accession + '-loc' + chr(ord('A') + i))
            unique_records.append(record)
        records = unique_records
    return records


class TranscriptRepository:
    def __init__(self, refflat, fasta, proteins, database, cache=None, readonly=False, unique=True):
        from cicero_rust_scan import FrameTranscript, IntervalIndex, SequenceReader
        self.native_type, self.reader_type = FrameTranscript, SequenceReader
        self.fasta = str(Path(fasta).absolute())
        self.records = frame_records(refflat, unique)
        self.by_accession, self.by_gene, intervals = defaultdict(list), defaultdict(list), defaultdict(list)
        self.proteins, self.protein_genes = {}, {}
        with open(proteins) as handle:
            for row in csv.DictReader(handle, delimiter='\t'):
                accession = row['accession']
                if accession in self.proteins and self.proteins[accession]:
                    raise ValueError('Duplicate canonical protein accession: ' + accession)
                self.proteins[accession], self.protein_genes[accession] = row['protein'], row['gene']
        for i, record in enumerate(self.records):
            if not record.accession.startswith('NR_') and record.canonical:
                self.by_accession[record.accession].append(i)
                self.by_gene[record.gene].append(i)
            # GeneAnnotation defaults to NM_ coding records and indexes the
            # transcript starts converted from interbase to 1-based coordinates.
            if record.accession.startswith('NM_'):
                intervals[chromosome_key(record.chrom)].append((record.tx_start + 1, record.tx_end, i))
        self.indexes = {chrom: IntervalIndex(rows, True) for chrom, rows in intervals.items()}
        self.cache = cache if cache is not None else ByteLRU(256 * 1024 * 1024)
        self.reference_files = tuple(_fingerprint(path) for path in (refflat, fasta, str(fasta) + '.fai', proteins))
        self.signature = hashlib.sha256(json.dumps((FRAME_SCHEMA, self.reference_files, unique), sort_keys=True).encode()).hexdigest()
        database = Path(database).resolve()
        self.readonly = readonly
        self.connection = sqlite3.connect(database.as_uri() + '?mode=ro', uri=True) if readonly else sqlite3.connect(str(database))
        self.connection.execute('PRAGMA cache_size=-1024')
        if not readonly:
            self.connection.execute('CREATE TABLE IF NOT EXISTS transcripts (signature TEXT, ordinal INTEGER, sequence TEXT NOT NULL, PRIMARY KEY(signature,ordinal))')
            self.connection.commit()
        self.reader = None
        self.stats = Counter()

    def protein(self, accession):
        return self.proteins.get(accession) or self.proteins.get(accession.split('-', 1)[0])

    def overlaps(self, chrom, position):
        index = self.indexes.get(chromosome_key(chrom))
        return sorted({self.records[i].accession for i in index.query(position, position)}) if index is not None else []

    def prepare(self, accessions):
        if self.readonly:
            raise ValueError('Prepare transcripts before opening worker readers')
        self.verify_inputs()
        if self.reader is None:
            self.reader = self.reader_type(self.fasta)
        with self.connection:
            for accession in dict.fromkeys(accessions):
                for ordinal in self.by_accession.get(accession, ()):
                    existing = self.connection.execute('SELECT 1 FROM transcripts WHERE signature=? AND ordinal=?',
                                                       (self.signature, ordinal)).fetchone()
                    if existing:
                        self.stats['prepared_hits'] += 1
                        continue
                    record = self.records[ordinal]
                    sequence = self.reader.transcript(record.chrom, record.exons, record.strand)
                    self.connection.execute('INSERT INTO transcripts VALUES(?,?,?)', (self.signature, ordinal, sequence))
                    self.stats['prepared_sequences'] += 1

    def get(self, accession, chromosome=None):
        if accession not in self.by_accession:
            raise ValueError('No canonical transcript mapping for ' + accession)
        output = []
        for ordinal in self.by_accession[accession]:
            record = self.records[ordinal]
            if chromosome is not None and chromosome_key(chromosome) != chromosome_key(record.chrom):
                continue
            key = ('frame-transcript', self.signature, ordinal)
            native = self.cache.get(key)
            if native is None:
                row = self.connection.execute('SELECT sequence FROM transcripts WHERE signature=? AND ordinal=?',
                                              (self.signature, ordinal)).fetchone()
                if row is None:
                    raise RuntimeError('Transcript sequence was not precomputed: ' + accession)
                native = self.native_type(record.exons, record.cds_start, record.cds_end, record.strand,
                                          row[0], self.protein(accession), len(self.by_accession[accession]))
                self.cache.put(key, native, native.nbytes)
                self.stats['native_maps_built'] += 1
            else:
                self.stats['native_map_hits'] += 1
            output.append((record, native))
        return output

    def verify_inputs(self):
        if self.reference_files != tuple(_fingerprint(p[0]) for p in self.reference_files):
            raise RuntimeError('Reference resources changed while transcript sequences were cached')

    def close(self):
        self.connection.close()


def executable_identity(program):
    resolved = shutil.which(program)
    if resolved is None:
        raise ValueError('Executable not found: ' + program)
    path = Path(resolved).resolve()
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return str(path), digest.hexdigest()


class ProteinAlignments:
    """Invoke BLAT lazily; cache successes and empty results by exact inputs.

    The executable's content digest identifies its version, including local
    patches. Ordered sequences and all command parameters belong to the key.
    SQLite operations never hold a write transaction while BLAT is running.
    """
    def __init__(self, database, budget, scratch=None, cache=None, blat='blat', minimum_score=20, transient=False):
        self.program, self.version = executable_identity(blat)
        self.parameters = ('-minScore=' + str(minimum_score), '-out=pslx', '-t=prot', '-q=prot')
        self.environment = budget.child_environment()
        self.scratch = scratch
        self.cache = cache if cache is not None else ByteLRU(64 * 1024 * 1024)
        self.connection = sqlite3.connect(str(database), timeout=30)
        # Docker Desktop bind mounts do not reliably support SQLite WAL shared
        # memory coherence. Rollback journaling uses ordinary file locks and
        # keeps transactions short; no lock is held during BLAT execution.
        self.connection.execute('PRAGMA journal_mode=' + ('MEMORY' if transient else 'DELETE'))
        if transient:
            # This database is disposable. A worker failure aborts the stage;
            # only a successfully completed stage publishes to the durable cache.
            self.connection.execute('PRAGMA synchronous=OFF')
        self.connection.execute('PRAGMA cache_size=-1024')
        self.connection.execute('CREATE TABLE IF NOT EXISTS alignments (key TEXT PRIMARY KEY, psl TEXT NOT NULL)')
        self.connection.commit()
        self.stats = Counter()

    def key(self, query, targets):
        value = (ALIGNMENT_SCHEMA, self.version, self.parameters,
                 [value for _, value in sorted(query.items())], [value for _, value in sorted(targets.items())])
        return hashlib.sha256(json.dumps(value, separators=(',', ':'), ensure_ascii=True).encode()).hexdigest()

    def align(self, query, targets):
        key = self.key(query, targets)
        # Sequence IDs carry no alignment evidence. Canonical ordered IDs let
        # protein-identical isoforms reuse one alignment, then restore caller IDs.
        query_names = {'q%06d' % i: name for i, name in enumerate(sorted(query))}
        target_names = {'t%06d' % i: name for i, name in enumerate(sorted(targets))}
        def restore(text):
            lines = []
            for line in text.splitlines(keepends=True):
                fields = line.rstrip('\r\n').split('\t')
                if len(fields) >= 21 and fields[0].isdigit():
                    fields[9], fields[13] = query_names[fields[9]], target_names[fields[13]]
                    line = '\t'.join(fields) + '\n'
                lines.append(line)
            return ''.join(lines)
        identity = ('protein-alignment', key)
        result = self.cache.get(identity)
        if result is not None:
            self.stats['memory_hits'] += 1
            return restore(result)
        row = self.connection.execute('SELECT psl FROM alignments WHERE key=?', (key,)).fetchone()
        if row is not None:
            result = row[0]
            self.stats['disk_hits'] += 1
        else:
            with tempfile.TemporaryDirectory(prefix='cicero-frame-blat-', dir=self.scratch) as directory:
                work = Path(directory)
                for filename, sequences in (('query.fa', {key: query[name] for key, name in query_names.items()}),
                                            ('targets.fa', {key: targets[name] for key, name in target_names.items()})):
                    (work / filename).write_text(''.join('>%s\n%s\n' % item for item in sorted(sequences.items())))
                with (work / 'blat.log').open('wb') as log:
                    subprocess.run([self.program, *self.parameters, str(work / 'targets.fa'), str(work / 'query.fa'), str(work / 'output.pslx')],
                                   env=self.environment, stdout=log, stderr=subprocess.STDOUT, check=True, stdin=subprocess.DEVNULL)
                result = (work / 'output.pslx').read_text()
            with self.connection:
                self.connection.execute('INSERT OR IGNORE INTO alignments VALUES(?,?)', (key, result))
            self.stats['blat_calls'] += 1
        self.cache.put(identity, result, _key_size(result))
        return restore(result)

    def close(self):
        self.connection.close()
