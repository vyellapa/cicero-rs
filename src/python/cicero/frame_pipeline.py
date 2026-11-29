"""Parallel frame checking with one transcript-preparation pass per reference."""
from concurrent.futures import ProcessPoolExecutor
import csv
import json
import multiprocessing
from pathlib import Path
import resource
import sqlite3
import tempfile
import shutil
import sys
import time

from .annotation_pipeline import load_config, write_table
from .evidence import ByteLRU
from .frame_engine import FrameEngine, FRAME_COLUMNS
from .frame_resources import TranscriptRepository, ProteinAlignments
from .resources import ResourceBudget, bounded_completed

_STATE = None


def initialize_worker(config, database, alignment_database, budget, scratch, minimum_score):
    global _STATE
    cache = ByteLRU(budget.cache_per_worker())
    repository = TranscriptRepository(config['REFSEQ_REFFLAT'], config['FASTA'], config['REFGENE2PROTEIN'],
                                      database, cache=cache, readonly=True)
    alignments = ProteinAlignments(alignment_database, budget, scratch, cache, minimum_score=minimum_score, transient=True)
    _STATE = FrameEngine(repository, alignments)


def evaluate(task):
    ordinal, row, _ = task
    engine = _STATE
    before = dict(engine.alignments.stats)
    result = engine.evaluate(row)
    return ordinal, result, {key: value - before.get(key, 0) for key, value in engine.alignments.stats.items()}


def run(args):
    scratch_root = Path(args.temp_dir).resolve() if args.temp_dir else None
    if scratch_root:
        scratch_root.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='cicero-frame-', dir=scratch_root) as scratch:
        return _run(args, Path(scratch))


def _run(args, scratch):
    started = time.monotonic()
    initial_self = resource.getrusage(resource.RUSAGE_SELF)
    initial_children = resource.getrusage(resource.RUSAGE_CHILDREN)
    budget = ResourceBudget(args.threads, args.cache_bytes)
    config = load_config(args.genome_config)
    output = Path(args.output or str(args.input) + '.frame.tab').resolve()
    if output.exists() and not args.force:
        raise ValueError('Frame output exists; use a fresh path or --force')
    output.parent.mkdir(parents=True, exist_ok=True)
    cache_directory = Path(args.cache_dir).resolve() if args.cache_dir else output.parent / '.cicero-cache'
    cache_directory.mkdir(parents=True, exist_ok=True)
    with open(args.input) as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        columns = reader.fieldnames
        # DelimitedFile skips repeated headers when fusion/internal tables
        # have been concatenated. Preserve that behavior before scheduling.
        rows = [row for row in reader if any(row.get(key) != key for key in columns)]
    if not columns or not {'chrA', 'posA', 'chrB', 'posB', 'contig', 'sv_ort'}.issubset(columns):
        raise ValueError('Frame input is missing CICERO annotation columns')
    database = cache_directory / 'transcripts.sqlite'
    persistent_alignments = cache_directory / 'protein-alignments.sqlite'
    alignments_database = scratch / 'protein-alignments.sqlite'
    if persistent_alignments.exists():
        with sqlite3.connect(str(persistent_alignments), timeout=30) as seed, sqlite3.connect(str(alignments_database)) as local:
            seed.backup(local)
    repository = TranscriptRepository(config['REFSEQ_REFFLAT'], config['FASTA'], config['REFGENE2PROTEIN'],
                                      database, cache=ByteLRU(0))
    try:
        needed, tasks = {}, []
        for ordinal, row in enumerate(rows):
            cost = 0
            if row['sv_ort'] == '>':
                for end in ('A', 'B'):
                    accessions = repository.overlaps(row['chr' + end], int(row['pos' + end]))
                    if not accessions and row['feature' + end] == 'intergenic':
                        for i in repository.by_gene.get(row['gene' + end], ()):
                            accessions.append(repository.records[i].accession)
                    for accession in accessions:
                        needed[accession] = None
                        cost += len(repository.protein(accession) or '')
                cost += len(row['contig'])
            tasks.append((ordinal, row, cost))
        prepared_at = time.monotonic()
        repository.prepare(needed)
        preparation_seconds = time.monotonic() - prepared_at
        preparation_stats = dict(repository.stats)
    finally:
        repository.close()
    local_transcripts = scratch / 'transcripts.sqlite'
    shutil.copyfile(database, local_transcripts)
    # Initialize the shared alignment database before workers open it concurrently.
    alignments = ProteinAlignments(alignments_database, budget, scratch, ByteLRU(0), minimum_score=args.blat_min_score, transient=True)
    alignments.close()
    completed = {}
    counters = {}
    if tasks:
        with ProcessPoolExecutor(max_workers=budget.threads, mp_context=multiprocessing.get_context('spawn'),
                                 initializer=initialize_worker,
                                 initargs=(config, str(local_transcripts), str(alignments_database), budget, str(scratch), args.blat_min_score)) as pool:
            for future, task in bounded_completed(pool, evaluate, sorted(tasks, key=lambda item: (-item[2], item[0])), budget.pending_limit()):
                ordinal, row, metrics = future.result()
                completed[ordinal] = row
                if len(completed) % 100 == 0 or len(completed) == len(rows):
                    print('Frame %d/%d completed' % (len(completed), len(rows)), file=sys.stderr, flush=True)
                for key, value in metrics.items():
                    counters[key] = counters.get(key, 0) + value
    # Persist the shared Linux-scratch cache in one short transaction, after all
    # worker connections close. High-frequency writes stay off host bind mounts.
    with sqlite3.connect(str(persistent_alignments), timeout=30) as durable, sqlite3.connect(str(alignments_database)) as local:
        durable.execute('CREATE TABLE IF NOT EXISTS alignments (key TEXT PRIMARY KEY, psl TEXT NOT NULL)')
        durable.executemany('INSERT OR IGNORE INTO alignments VALUES(?,?)', local.execute('SELECT key,psl FROM alignments'))
    # Frame evaluation may run by cost. Output is always in original input order.
    headers = columns + [key for key in FRAME_COLUMNS if key not in columns]
    write_table(output, headers, ([completed[i].get(key, '') for key in headers] for i in range(len(rows))))
    final_self, final_children = resource.getrusage(resource.RUSAGE_SELF), resource.getrusage(resource.RUSAGE_CHILDREN)
    metrics = dict(stage='frame', backend='python-rust', wall_seconds=time.monotonic() - started,
                   user_seconds=final_self.ru_utime - initial_self.ru_utime + final_children.ru_utime - initial_children.ru_utime,
                   system_seconds=final_self.ru_stime - initial_self.ru_stime + final_children.ru_stime - initial_children.ru_stime,
                   threads=budget.threads, cache_bytes=budget.cache_bytes, candidates=len(rows),
                   sequence_preparation_seconds=preparation_seconds, transcript_cache=preparation_stats,
                   protein_alignments=counters)
    Path(str(output) + '.metrics.json').write_text(json.dumps(metrics, indent=2) + '\n')
    return metrics
