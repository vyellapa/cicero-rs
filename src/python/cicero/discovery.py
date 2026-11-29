"""Candidate preparation and parallel discovery, preserving CICERO policies."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
import hashlib
import json
import multiprocessing
from pathlib import Path
import re
import resource
import shutil
import subprocess
import tempfile
import time

from .alignments import NativeTools
from .annotation_pipeline import load_config, normalize_chromosome
from .evidence import EvidenceStore, SelectionSettings, _fingerprint
from .extraction import ReadExtractor
from .intervals import IntervalIndex
from .mapping import Mapper
from .models import GeneModel
from .resources import ResourceBudget, bounded_completed, cgroup_cpu_stats


def number(value):
    return format(value, '.15g') if isinstance(value, float) else str(value)


@dataclass(frozen=True)
class ExpressionGene:
    name: str
    start: int
    end: int
    length: int
    count: float
    cutoff: str


def expression_indexes(path):
    genes = defaultdict(list)
    with open(path) as handle:
        for line in handle:
            f = line.rstrip('\r\n').split('\t')
            if not line.strip():
                continue
            if len(f) < 6:
                raise ValueError('Invalid gene-count row')
            match = re.fullmatch(r'(.+):(-?\d+)-(-?\d+)', f[1])
            if match is None:
                raise ValueError('Invalid gene range: ' + f[1])
            chrom, start, end = match.groups()
            genes[chrom].append(ExpressionGene(f[0], int(start), int(end), int(f[3]), float(f[4]), f[5]))
    return {chrom: IntervalIndex(rows) for chrom, rows in genes.items()}


def selected_seeds(cover_paths, gene_info, config, read_length, minimum_support=2, minimum_ratio=.01):
    if read_length <= 20 or minimum_support < 1:
        raise ValueError('Read length must exceed 20 and support must be positive')
    indexes = expression_indexes(gene_info)
    excluded = set(Path(config['EXCLUDED_GENES']).read_text().splitlines())
    known = set()
    with open(config['KNOWN_BREAKPOINTS']) as handle:
        for line in handle:
            f = line.split()
            if len(f) >= 2:
                known.add((f[0], f[1]))
    for path in cover_paths:
        with open(path) as handle:
            for line in handle:
                if not line.strip():
                    continue
                f = line.rstrip('\r\n').split('\t')
                if len(f) < 9:
                    raise ValueError('Discovery requires nine-column coverage rows')
                chrom, position, strand = f[0], int(f[1]), f[2]
                count, coverage = int(f[3]), float(f[4])
                psc, nsc, pn, nn = (int(x) for x in f[5:9])
                if count < minimum_support and (chrom, f[1]) not in known and ('chr' + chrom, f[1]) not in known:
                    continue
                if chrom not in indexes:
                    continue
                maf = max(psc / (pn + .01), nsc / (nn + .01))
                intra = False
                selected = None
                for gene in indexes[chrom].find(position, position):
                    if gene.count == 0:
                        continue
                    intra = True
                    if float(gene.cutoff) < .01:
                        break
                    if any(name in excluded for name in re.split(r'[,|]', gene.name)):
                        break
                    ratio = (coverage / (read_length - 20)) / (gene.count * read_length / (2 * gene.length))
                    if ratio > minimum_ratio or maf > .05:
                        selected = (chrom, position, strand, count, gene.cutoff, f[4], ratio)
                        break
                if selected is not None:
                    yield selected
                elif count >= 5 and not intra:
                    yield chrom, position, strand, count, '-1', f[4], 0


def atomic_text(path, text):
    path = Path(path)
    with tempfile.NamedTemporaryFile(mode='w', dir=path.parent, delete=False) as handle:
        temporary = Path(handle.name)
        handle.write(text)
    temporary.replace(path)


def prepare(args):
    started = time.monotonic()
    initial_cpu = resource.getrusage(resource.RUSAGE_SELF)
    container_before = cgroup_cpu_stats()
    directory = Path(args.output).resolve()
    directory.mkdir(parents=True, exist_ok=True)
    if args.split_every < 1:
        raise ValueError('Split threshold must be positive')
    if list(directory.glob(args.sample + '.*.SC')) and not args.force:
        raise ValueError('Discovery chunks already exist; use a fresh directory or --force')
    if args.force:
        for path in directory.glob(args.sample + '.*.SC'):
            path.unlink()
    covers = sorted(directory.glob(args.sample + '*.cover'))
    if not covers:
        raise ValueError('No coverage files for sample ' + args.sample)
    config = load_config(args.genome_config)
    combined = directory / (args.sample + '.SC.txt')
    with tempfile.NamedTemporaryFile(mode='wb', dir=directory, delete=False) as handle:
        temporary = Path(handle.name)
        for cover in covers:
            with cover.open('rb') as source:
                shutil.copyfileobj(source, handle)
    temporary.replace(combined)
    chunks, lines, cumulative, rows, reads = [], [], 0, 0, 0
    def finish():
        path = directory / ('%s.%d.SC' % (args.sample, len(chunks) + 1))
        atomic_text(path, ''.join(lines))
        chunks.append(path)
    for row in selected_seeds([combined], args.gene_info, config, args.read_length, args.minimum_support, args.min_ratio):
        # The original does not charge the first row of each chunk toward the
        # cumulative support threshold, and starts a new file only after >N.
        if not lines or cumulative > args.split_every:
            if lines:
                finish()
            lines, cumulative = [], 0
        else:
            cumulative += row[3]
        lines.append('\t'.join(number(value) for value in row) + '\n')
        rows += 1
        reads += row[3]
    if lines:
        finish()
    final_cpu = resource.getrusage(resource.RUSAGE_SELF)
    container_after = cgroup_cpu_stats()
    metrics = dict(stage='prepare-discovery', backend='python-rust', candidates=rows, support_reads=reads,
                   chunks=len(chunks), wall_seconds=time.monotonic() - started,
                   minimum_support=args.minimum_support, split_every=args.split_every,
                   user_seconds=final_cpu.ru_utime-initial_cpu.ru_utime,
                   system_seconds=final_cpu.ru_stime-initial_cpu.ru_stime,
                   cgroup_cpu_delta={k:container_after[k]-v for k,v in container_before.items() if k in container_after})
    atomic_text(directory / 'discovery.prepare.metrics.json', json.dumps(metrics, indent=2) + '\n')
    return chunks, metrics


def discovery_genes(model, first, second, minimum_distance):
    ca, cb = first['tname'], second['tname']
    ca = ca if 'chr' in ca else 'chr' + ca
    cb = cb if 'chr' in cb else 'chr' + cb
    if 'M' in ca or 'M' in cb:
        return None
    a, b = first['tstart'], first['tend']
    c, d = second['tstart'], second['tend']
    pa, pb = first['tpos'], second['tpos']
    left, right = model.genes(ca, start=a, end=b), model.genes(cb, start=c, end=d)
    distance = min(abs(pa-c), abs(pa-d), abs(pb-a), abs(pb-b))
    same = ca == cb and ((not left or not right) and distance < 1000 or
        (not left and not right and (distance < 5000 or
         (abs(pa-pb) < minimum_distance/10 and first['qstrand'] == second['qstrand']))))
    for padding in (5000, 10000):
        if not left:
            left = model.genes(ca, start=a-padding, end=b+padding)
        if not right and not same:
            right = model.genes(cb, start=c-padding, end=d+padding)
    gene_a = ','.join(gene.name for gene in left) if left else 'NA'
    if not same:
        for x in left:
            for y in right:
                if x is y or (ca == cb and ((x.start-1000 < y.start and x.end+1000 > y.end) or
                                            (y.start-1000 < x.start and y.end+1000 > x.end))):
                    same = True
    gene_b = ','.join(gene.name for gene in right) if right else (gene_a if same else 'NA')
    return ca, cb, gene_a, gene_b, int(same)


_STATE = None


def initialize_worker(config, options, budget):
    global _STATE
    evidence = EvidenceStore(options['bam'], budget.cache_bytes // options['workers'])
    extractor = ReadExtractor(evidence, config['FASTA'])
    tools = NativeTools(budget, config['BLAT_HOST'], config['BLAT_PORT'], cache=evidence.cache,
                        reference_identity=_fingerprint(config['TWOBIT']) if config.get('TWOBIT') else None)
    mapper = Mapper(tools, options['minimum_hit'], options['maximum_hits'], options['minimum_distance'])
    _STATE = evidence, extractor, tools, mapper, GeneModel(config['REFSEQ_REFFLAT']), options


def discover_chunk(task):
    ordinal, seed_file, output = task
    evidence, extractor, tools, mapper, model, options = _STATE
    extractor.verify_inputs()
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    targets = [output / ('unfiltered.' + kind + '.txt') for kind in ('fusion', 'internal')]
    if any(path.exists() for path in targets) and not options['force']:
        raise ValueError('Discovery output exists: ' + str(output))
    temporary = Path(tempfile.mkdtemp(prefix='cicero-discovery-%06d-' % ordinal, dir=options['temp_dir']))
    started = time.monotonic()
    initial_self, initial_children = resource.getrusage(resource.RUSAGE_SELF), resource.getrusage(resource.RUSAGE_CHILDREN)
    traces, results = [], [[], []]
    cache_before, tools_before = dict(evidence.stats), dict(tools.stats)
    sites, skipped = 0, 0
    try:
        with open(seed_file) as handle:
            for line_number, line in enumerate(handle, 1):
                if not line.strip():
                    continue
                fields = line.split()
                if len(fields) < 7:
                    raise ValueError('Invalid discovery seed row')
                chrom, position, direction = fields[0], int(fields[1]), fields[2]
                support, cutoff = int(fields[3]), float(fields[4])
                displayed_cutoff = fields[4]
                if support < options['minimum_support']:
                    skipped += 1
                    continue
                if cutoff <= 0:
                    depth = evidence.reader.coverage_count(chrom, position, 2 * options['read_length'])
                    cutoff = -depth / 20
                    displayed_cutoff = cutoff
                    if not depth or not ((depth < 2000 and support > abs(cutoff)/10) or support > abs(cutoff)):
                        skipped += 1
                        continue
                clip = -1 if direction == '-' else 1
                settings = SelectionSettings(clip=clip, paired=options['paired'], remove_pcr_duplicates=options['remove_duplicates'],
                    minimum_clip_reads=options['minimum_support'], minimum_clip_length=options['minimum_clip'],
                    clip_shift=options['cluster'], unmapped_cutoff=6*cutoff,
                    fix_short_splice=support < 10 and abs(cutoff) < 10)
                selection = extractor.prepare(chrom, position, settings)
                sequence = selection.fasta if selection is not None else ''
                traces.append(dict(line=line_number, chrom=chrom, position=position, settings=settings.__dict__,
                                   sha256=hashlib.sha256(sequence.encode()).hexdigest(),
                                   selected=len(selection.names) if selection else 0))
                sites += 1
                if not sequence:
                    continue
                directory = temporary / ('site-%06d' % line_number)
                directory.mkdir()
                fasta = directory / 'reads.fa'
                fasta.write_text(sequence)
                contigs, _, _, _ = tools.assemble(fasta, discovery=True, support_reads=selection.soft_clip_count)
                if not contigs.stat().st_size:
                    continue
                mappings = mapper.run(contigs, normalize_chromosome(options['template'], chrom), position, clip, options['read_length'])
                for sv in mappings:
                    first, second = sv['first_bp'], sv['second_bp']
                    for bp in (first, second):
                        if 'chr' in chrom and 'chr' not in bp['tname']:
                            bp['tname'] = 'chr' + bp['tname']
                        bp['tpos'] = bp['tend'] if bp['qstrand'] * bp['ort'] > 0 else bp['tstart']
                    genes = discovery_genes(model, first, second, options['minimum_distance'])
                    if genes is None:
                        continue
                    ca, cb, ga, gb, same = genes
                    gap = second['qstart']-first['qend'] if first['ort'] > 0 else first['qstart']-second['qend']
                    def end(bp):
                        return [bp[k] for k in ('tstart','tend','qstart','qend','qstrand','matches','percent','repeat')]
                    row = [options['sample'], ga, gb, support, displayed_cutoff, first['tpos'], second['tpos'], first['ort'], ca,
                           *end(first), sv['junc_seq'], second['ort'], cb, *end(second), gap, same]
                    results[same].append('\t'.join(number(value) for value in row) + '\n')
                if not options['keep_temp']:
                    shutil.rmtree(directory)
        extractor.verify_inputs()
        for path, rows in zip(targets, results):
            atomic_text(path, ''.join(rows))
        atomic_text(output / 'discovery.evidence.json', json.dumps(traces, indent=2) + '\n')
        final_self, final_children = resource.getrusage(resource.RUSAGE_SELF), resource.getrusage(resource.RUSAGE_CHILDREN)
        metrics = dict(ordinal=ordinal, stage='discovery', backend='python-rust', sites=sites, skipped=skipped,
            seed_file=str(seed_file), output=str(output), fusion_rows=len(results[0]), internal_rows=len(results[1]),
            wall_seconds=time.monotonic()-started,
            user_seconds=final_self.ru_utime-initial_self.ru_utime+final_children.ru_utime-initial_children.ru_utime,
            system_seconds=final_self.ru_stime-initial_self.ru_stime+final_children.ru_stime-initial_children.ru_stime,
            cache={k:v-cache_before[k] for k,v in evidence.stats.items()},
            tools={k:v-tools_before.get(k,0) for k,v in tools.stats.items()})
        atomic_text(output / 'discovery.metrics.json', json.dumps(metrics, indent=2) + '\n')
        return metrics
    except BaseException:
        failed = output / ('failed-%06d' % ordinal)
        shutil.copytree(temporary, failed, dirs_exist_ok=True)
        raise
    finally:
        if not options['keep_temp']:
            shutil.rmtree(temporary)


def run(args):
    import pysam
    started = time.monotonic()
    initial_self, initial_children = resource.getrusage(resource.RUSAGE_SELF), resource.getrusage(resource.RUSAGE_CHILDREN)
    cpu_before = cgroup_cpu_stats()
    budget = ResourceBudget(args.threads, args.cache_bytes)
    directory = Path(args.output).resolve()
    if not args.force and any((directory / ('unfiltered.'+kind+'.txt')).exists() for kind in ('fusion','internal')):
        raise ValueError('Discovery output exists; use a fresh directory or --force')
    if getattr(args, 'seed_files', None):
        chunks = [Path(path).resolve() for path in args.seed_files]
        preparation = dict(stage='prepare-discovery', reused_seeds=True, chunks=len(chunks), wall_seconds=0)
    else:
        chunks, preparation = prepare(args)
    assembly_started = time.monotonic()
    assembly_self, assembly_children = resource.getrusage(resource.RUSAGE_SELF), resource.getrusage(resource.RUSAGE_CHILDREN)
    assembly_cpu = cgroup_cpu_stats()
    Path(args.output).resolve().mkdir(parents=True, exist_ok=True)
    config = load_config(args.genome_config)
    app = load_config(args.app_config) if args.app_config else {}
    with pysam.AlignmentFile(args.bam, 'rb') as bam:
        template = bam.references[0]
    scratch = Path(args.temp_dir).resolve() if args.temp_dir else Path(args.output).resolve() / 'tmp_discovery'
    scratch.mkdir(parents=True, exist_ok=True)
    workers = max(1, budget.threads-1)
    options = dict(bam=str(Path(args.bam).resolve()), workers=workers, temp_dir=str(scratch), sample=args.sample,
        template=template, read_length=args.read_length, minimum_support=args.assembly_minimum_support,
        minimum_clip=args.minimum_clip, minimum_hit=getattr(args, 'minimum_hit', 25), maximum_hits=getattr(args, 'maximum_hits', 3),
        minimum_distance=getattr(args, 'minimum_fusion_distance', None) or int(app.get('MIN_FUSION_DIST') or 100000), paired=not args.unpaired,
        remove_duplicates=not args.keep_duplicates, cluster=args.cluster, keep_temp=args.keep_temp, force=args.force)
    tasks = []
    for i, path in enumerate(chunks):
        with path.open() as handle:
            cost = sum(int(line.split()[3]) for line in handle if line.strip())
        tasks.append((i, str(path), str(Path(args.output).resolve() / path.stem), cost))
    completed = []
    if tasks:
        with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context('spawn'),
            initializer=initialize_worker, initargs=(config, options, budget)) as pool:
            work = [task[:3] for task in sorted(tasks, key=lambda task:(-task[3],task[0]))]
            for future, _ in bounded_completed(pool, discover_chunk, work, workers*budget.queue_multiplier):
                completed.append(future.result())
                if len(completed)%25 == 0 or len(completed)==len(tasks):
                    print('Discovery %d/%d chunks completed' % (len(completed),len(tasks)), flush=True)
    merge_started = time.monotonic()
    merge_self, merge_children = resource.getrusage(resource.RUSAGE_SELF), resource.getrusage(resource.RUSAGE_CHILDREN)
    merge_cpu = cgroup_cpu_stats()
    # The same GNU version-sort keys, including its final whole-line tie-break,
    # preserve the original combined discovery order used by later deduplication.
    directory = Path(args.output).resolve()
    for kind in ('fusion','internal'):
        target = directory / ('unfiltered.'+kind+'.txt')
        with tempfile.NamedTemporaryFile(mode='wb', dir=directory, delete=False) as handle:
            temporary = Path(handle.name)
            inputs = [str(Path(task[2])/target.name) for task in tasks]
            if inputs:
                subprocess.run(['sort','-V','-k9,9','-k10,10n','-k11,11n',*inputs],stdout=handle,
                               check=True,env=budget.child_environment())
        temporary.replace(target)
    final_self, final_children = resource.getrusage(resource.RUSAGE_SELF), resource.getrusage(resource.RUSAGE_CHILDREN)
    cpu_after = cgroup_cpu_stats()
    assembly = dict(wall_seconds=merge_started-assembly_started,
        user_seconds=merge_self.ru_utime-assembly_self.ru_utime+merge_children.ru_utime-assembly_children.ru_utime,
        system_seconds=merge_self.ru_stime-assembly_self.ru_stime+merge_children.ru_stime-assembly_children.ru_stime,
        cgroup_cpu_delta={k:merge_cpu[k]-v for k,v in assembly_cpu.items() if k in merge_cpu})
    merge = dict(wall_seconds=time.monotonic()-merge_started,
        user_seconds=final_self.ru_utime-merge_self.ru_utime+final_children.ru_utime-merge_children.ru_utime,
        system_seconds=final_self.ru_stime-merge_self.ru_stime+final_children.ru_stime-merge_children.ru_stime,
        cgroup_cpu_delta={k:cpu_after[k]-v for k,v in merge_cpu.items() if k in cpu_after})
    from .alignments import assembly_configuration
    metrics = dict(stage='discovery-assembly', backend='python-rust', assembly_policy=assembly_configuration(), threads=args.threads, workers=workers,
        cache_bytes=args.cache_bytes, preparation=preparation, assembly=assembly, merge=merge, chunks=sorted(completed,key=lambda value:value['ordinal']),
        wall_seconds=time.monotonic()-started,
        user_seconds=final_self.ru_utime-initial_self.ru_utime+final_children.ru_utime-initial_children.ru_utime,
        system_seconds=final_self.ru_stime-initial_self.ru_stime+final_children.ru_stime-initial_children.ru_stime,
        cgroup_cpu_delta={k:cpu_after[k]-v for k,v in cpu_before.items() if k in cpu_after})
    atomic_text(directory / 'discovery.metrics.json',json.dumps(metrics,indent=2)+'\n')
    return metrics
