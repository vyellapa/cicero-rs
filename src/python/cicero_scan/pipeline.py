"""Parallel BAM work behind the legacy CICERO scan-file interface."""
from concurrent.futures import ProcessPoolExecutor
import csv
import json
import multiprocessing
from pathlib import Path
import re
import subprocess
import time

import pysam
from .core import cluster, collect_raw, gene_counts, merge_raw, span_depths
from cicero.resources import ResourceBudget, bounded_completed

_BAM = _FASTA = _NATIVE = None


def initialize_worker(bam, fasta, backend='pysam'):
    global _BAM, _FASTA, _NATIVE
    _BAM = _FASTA = _NATIVE = None
    if backend == 'rust':
        from .native import Scanner
        _NATIVE = Scanner(bam, fasta)
    else:
        _BAM = pysam.AlignmentFile(bam, 'rb', threads=1)
        _FASTA = pysam.FastaFile(fasta)


def worker(task):
    started = time.time()
    kind, identifier, chrom, payload, settings = task
    if _NATIVE is not None:
        from .native import collect
        data = collect(_NATIVE, kind, chrom, payload, settings)
    elif kind == 'scan':
        data = collect_raw(_BAM, _FASTA, chrom, *payload, **settings)
    elif kind == 'depth':
        data = span_depths(_BAM, chrom, payload)
    elif kind == 'genes':
        data = gene_counts(_BAM, chrom, payload)
    else:
        raise ValueError(kind)
    return kind, identifier, data, started, time.time() - started


def load_config(path):
    config = {}
    with open(path) as handle:
        for line in handle:
            if line.strip() and not line.startswith('#'):
                key, _, value = line.rstrip('\r\n').partition('\t')
                config[key] = value.strip()
    for key in ('FASTA', 'CHR_LENGTHS', 'REFSEQ_REFFLAT'):
        if not config.get(key) or not Path(config[key]).is_file():
            raise ValueError('Missing configured file: ' + key)
    return config


def normalize_chrom(template, query):
    if template.startswith('chr') and not query.startswith('chr'):
        return 'chr' + query
    if not template.startswith('chr') and query.startswith('chr'):
        return query[3:]
    return query


def regions_for_scan(config, references, disable_excludes=False):
    """Keep legacy logical intervals; worker windows are merged before clustering."""
    masks = {}
    if config.get('EXCLUDED_REGIONS'):
        with open(config['EXCLUDED_REGIONS']) as handle:
            for line in handle:
                fields = line.split()
                if fields:
                    chrom = normalize_chrom(references[0], fields[0])
                    masks.setdefault(chrom, {})[int(fields[1])] = int(fields[2])
    bad = [re.compile(value, re.I) for value in config.get('EXCLD_CHR', '').split(',') if value]
    result = []
    with open(config['CHR_LENGTHS']) as handle:
        for line in handle:
            chrom, length = line.split()[:2]
            chrom, length = normalize_chrom(references[0], chrom), int(length)
            if any(pattern.search(chrom) for pattern in bad):
                continue
            if chrom not in references:
                raise ValueError('Reference chromosome missing from BAM: ' + chrom)
            if masks and not disable_excludes:
                start = 0
                for lo, hi in sorted(masks.get(chrom, {}).items()):
                    if lo == hi:
                        start = hi
                        continue
                    if start == lo:
                        start = hi + 1
                    else:
                        if start < lo - 1:
                            result.append((chrom, start, lo - 1))
                        start = hi + 1
                if start < length:
                    result.append((chrom, start, length))
            else:
                result.append((chrom, 0, length))
    return result


def cover_name(prefix, region, whole_chromosome=False):
    chrom, start, end = region
    if whole_chromosome:
        return prefix + '.' + chrom + '.cover'
    return prefix + '.' + chrom + ('.' + str(start) if start else '') + '.' + str(end) + '.cover'


def export_genes(config, references, lengths, output, bridge=None):
    from cicero.models import GeneModel
    excluded = set()
    if config.get('EXCLUDED_GENES'):
        with open(config['EXCLUDED_GENES']) as handle:
            excluded = {line.rstrip('\r\n') for line in handle}
    model = GeneModel(config['REFSEQ_REFFLAT'])
    return [(name, chrom, start, end, strand, length,
             any(alias in excluded for alias in re.split('[,|]', name)))
            for name, chrom, start, end, strand, length in model.scan_rows(
                references, lengths, config.get('EXCLD_CHR', '').split(','))]


def atomic_text(path, text):
    temporary = path.with_name(path.name + '.tmp')
    temporary.write_text(text)
    temporary.replace(path)


def run(args):
    backend = getattr(args, 'backend', 'pysam')
    if backend == 'rust':
        from .native import RUST_HTSLIB_VERSION
    config = load_config(args.genome_config)
    output = Path(args.output).resolve()
    output.mkdir(parents=True, exist_ok=True)
    if args.workers < 1 or args.window < 1 or args.cluster < 0:
        raise ValueError('Workers/window must be positive and cluster nonnegative')
    budget = ResourceBudget(args.workers)
    prefix = args.prefix or re.sub(r'\.bam$', '', Path(args.bam).name)
    if any(output.glob(prefix + '*.cover')) or (output / (prefix + '.gene_info.txt')).exists():
        raise ValueError('Output contains scan results; choose a fresh output directory')
    whole_chromosome = not args.region and (args.disable_excludes or not config.get('EXCLUDED_REGIONS'))
    with pysam.AlignmentFile(args.bam, 'rb') as bam:
        if not bam.has_index():
            raise ValueError('An indexed BAM is required')
        if bam.header.to_dict().get('HD', {}).get('SO') != 'coordinate':
            raise ValueError('BAM header must declare coordinate sorting')
        references, lengths = bam.references, bam.lengths
    regions = regions_for_scan(config, references, args.disable_excludes)
    if args.region:
        chrom, coordinates = args.region.split(':')
        start, end = map(int, coordinates.split('-'))
        regions = [(chrom, start, end)]
    genes = [] if args.no_genes else export_genes(config, references, lengths, output, args.gene_bridge)
    tasks, raw, counts = [], {}, [0] * len(genes)
    for identifier, (chrom, start, end) in enumerate(regions):
        raw[identifier] = {'+': {}, '-': {}}
        first = max(1, start)
        for lo in range(first, end + 1, args.window):
            tasks.append(('scan', identifier, chrom, (lo, min(end, lo + args.window - 1), lo == first),
                          {'paired': not args.unpaired, 'min_clip': args.min_clip}))
    by_chrom = {}
    for index, (_, chrom, start, end, _, length, excluded) in enumerate(genes):
        if length <= 0:
            raise ValueError('Nonpositive mRNA length')
        if not excluded:
            by_chrom.setdefault(chrom, []).append((index, start, end))
    for chrom, entries in by_chrom.items():
        entries.sort(key=lambda x: (x[1], x[2]))
        batch = []
        for gene in entries:
            if batch and (len(batch) >= 128 or gene[2] - batch[0][1] > args.window):
                tasks.append(('genes', len(tasks), chrom, batch, {}))
                batch = []
            batch.append(gene)
        if batch:
            tasks.append(('genes', len(tasks), chrom, batch, {}))
    # Long chunks first; gene counting participates in the same bounded pool.
    tasks.sort(key=lambda t: (t[3][1] - t[3][0]) if t[0] == 'scan' else max(g[2] for g in t[3]) - min(g[1] for g in t[3]), reverse=True)
    logpath = Path(args.joblog) if args.joblog else output / 'scan.jobs.tsv'
    started = time.monotonic()
    metrics = {'backend': backend, 'pysam_version': pysam.__version__, 'workers': args.workers,
               'logical_regions': len(regions), 'scan_and_gene_tasks': len(tasks)}
    if backend == 'rust':
        metrics['rust_htslib_version'] = RUST_HTSLIB_VERSION
    with logpath.open('w') as logfile:
        writer = csv.writer(logfile, delimiter='\t', lineterminator='\n')
        writer.writerow(['Seq', 'Host', 'Starttime', 'JobRuntime', 'Send', 'Receive', 'Exitval', 'Signal', 'Command'])
        sequence = 0
        with ProcessPoolExecutor(max_workers=args.workers, mp_context=multiprocessing.get_context('spawn'),
                                 initializer=initialize_worker, initargs=(args.bam, config['FASTA'], backend)) as pool:
            for future, task in bounded_completed(pool, worker, tasks, budget.pending_limit()):
                try:
                    kind, identifier, data, stamp, duration = future.result()
                except BaseException:
                    writer.writerow([sequence + 1, ':', time.time(), 0, 0, 0, 1, 0, str(task[:3])])
                    logfile.flush()
                    raise
                if kind == 'scan':
                    merge_raw(raw[identifier], data)
                else:
                    for index, value in data:
                        counts[index] = value
                sequence += 1
                writer.writerow([sequence, ':', stamp, duration, 0, 0, 0, 0, '{} {} {} {}'.format(backend, kind, task[2], identifier)])
                logfile.flush()
            clusters = {identifier: cluster(data, args.cluster, 2) for identifier, data in raw.items()}
            del raw
            depth_tasks = []
            for identifier, evidence in clusters.items():
                positions = sorted(set(evidence['+']) | set(evidence['-']))
                for lo in range(0, len(positions), 2500):
                    depth_tasks.append(('depth', identifier, regions[identifier][0], positions[lo:lo + 2500], {}))
            depths = {identifier: {} for identifier in clusters}
            for future, task in bounded_completed(pool, worker, depth_tasks, budget.pending_limit()):
                kind, identifier, data, stamp, duration = future.result()
                depths[identifier].update(data)
                sequence += 1
                writer.writerow([sequence, ':', stamp, duration, 0, 0, 0, 0, '{} depth {} {}'.format(backend, regions[identifier][0], identifier)])
                logfile.flush()
    for identifier, evidence in clusters.items():
        lines = []
        for direction in ('+', '-'):
            for position, values in sorted(evidence[direction].items()):
                lines.append('\t'.join(map(str, [regions[identifier][0], position, direction, *values, *depths[identifier][position]])) + '\n')
        atomic_text(output / cover_name(prefix, regions[identifier], whole_chromosome), ''.join(lines))
    if not args.no_genes:
        lines = []
        for gene, count in zip(genes, counts):
            name, chrom, start, end, strand, length, excluded = gene
            cutoff = (args.read_length - 20) * count / (100 * length)
            lines.append('{}\t{}:{}-{}\t{}\t{}\t{}\t{:.15g}\n'.format(name, chrom, start, end, strand, length, count, cutoff))
        atomic_text(output / (prefix + '.gene_info.txt'), ''.join(lines))
    if args.command_manifest:
        lines = ['# {} scan {}:{}-{}\n'.format(backend, *region) for region in regions]
        if not args.no_genes:
            lines.append('# {} gene counting\n'.format(backend))
        atomic_text(Path(args.command_manifest), ''.join(lines))
    metrics['cluster_count'] = sum(len(e['+']) + len(e['-']) for e in clusters.values())
    metrics['gene_count'] = len(genes)
    metrics['wall_seconds'] = time.monotonic() - started
    atomic_text(output / 'scan.metrics.json', json.dumps(metrics, indent=2) + '\n')
    print(json.dumps(metrics), flush=True)
