"""Parallel annotation with worker-local BAM handles, caches and scratch paths."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from dataclasses import dataclass
import csv
import hashlib
import json
import multiprocessing
import os
from pathlib import Path
import resource
import shutil
import tempfile
import time

from .alignments import NativeTools, read_psl, junction_support
from .annotation import (aliases, legacy_reverse_complement, OrderedVariants,
                         read_annotation_resources, same_gene, variant_type)
from .evidence import EvidenceStore, SelectionSettings, RAW_READS, _fingerprint
from .extraction import ReadExtractor
from .mapping import Mapper
from .models import GeneModel
from .resources import ResourceBudget, bounded_completed

ANNOTATION_COLUMNS = ('sample geneA chrA posA ortA featureA geneB chrB posB ortB featureB sv_ort '
                      'readsA readsB matchA matchB repeatA repeatB coverageA coverageB ratioA ratioB '
                      'qposA qposB total_readsA total_readsB contig type').split()


def normalize_chromosome(template, chrom):
    return ('chr' + chrom if not chrom.startswith('chr') else chrom) if template.startswith('chr') else (
        chrom[3:] if chrom.startswith('chr') else chrom)


def load_config(path):
    config = {}
    with open(path) as handle:
        for line in handle:
            if '\t' in line and not line.startswith('#'):
                key, value = line.rstrip('\r\n').split('\t', 1)
                config[key] = value.strip()
    return config


def load_gene_info(path):
    result = {}
    with open(path) as handle:
        for line in handle:
            f = line.rstrip('\r\n').split('\t')
            if len(f) >= 6:
                result[f[0]] = float(f[5])
    return result


def raw_candidates(path, context, template, internal=False, all_output=False, dna=False):
    selected = OrderedVariants('raw')
    recurrence, pairs, seen_contigs = Counter(), set(), set()
    with open(path) as handle:
        for line_number, line in enumerate(handle, 1):
            f = line.rstrip('\r\n').split('\t')
            if not line.strip():
                continue
            if len(f) < 30:
                raise ValueError('Invalid raw SV at %s:%d' % (path, line_number))
            gene_a = f[1] if f[1] != 'NA' else context.complex_region(f[8], int(f[5])) or f[8] + ':' + f[5]
            gene_b = f[2] if f[2] != 'NA' else context.complex_region(f[19], int(f[6])) or f[19] + ':' + f[6]
            bad = False
            for a in aliases(gene_a):
                bad |= a in context.excluded_genes
                for b in aliases(gene_b):
                    bad |= b in context.excluded_genes
                    pair = tuple(sorted((a, b)))
                    if a != b and pair not in pairs:
                        pairs.add(pair)
                        recurrence.update(pair)
            if bad or bool(int(f[29])) != internal:
                continue
            first = dict(reads_num=int(f[3]), gene=gene_a, tpos=int(f[5]), ort=int(f[7]), tname=f[8],
                         qstart=int(f[11]), qend=int(f[12]), qstrand=int(f[13]), matches=int(f[14]),
                         percent=float(f[15]), repeat=float(f[16]))
            second = dict(reads_num=0, gene=gene_b, tpos=int(f[6]), ort=int(f[18]), tname=f[19],
                          qstart=int(f[22]), qend=int(f[23]), qstrand=int(f[24]), matches=int(f[25]),
                          percent=float(f[26]), repeat=float(f[27]))
            for bp in (first, second):
                bp['clip'] = bp['qstrand'] * bp['ort']
            if context.bad_chromosome(first['tname']) or context.bad_chromosome(second['tname']):
                continue
            ca, cb = context.complex_region(first['tname'], first['tpos']), context.complex_region(second['tname'], second['tpos'])
            if ca and cb:
                continue
            for bp, region in ((first, ca), (second, cb)):
                if region:
                    bp['gene'] = region
                bp['tname'] = normalize_chromosome(template, bp['tname'])
            if not internal and context.bad_fusion(first['tname'], first['tpos'], second['tname'], second['tpos']):
                continue
            kind = variant_type(first, second, bool(int(f[29])))
            if not all_output and 'Internal' in kind:
                eligible = any(g in context.gold_genes for g in aliases(first['gene'])) if context.gold_genes else context.good_itd(first, second)
                if kind != 'Internal_dup' or not eligible:
                    continue
                if not context.good_itd(first, second) and not dna and (first['reads_num'] < 5 * float(f[4]) or first['reads_num'] < 10):
                    continue
                if kind == 'Internal_dup' and context.bad_fusion(first['tname'], first['tpos'], second['tname'], second['tpos']):
                    continue
            sequence = f[17] if f[17] in seen_contigs else legacy_reverse_complement(f[17])
            if selected.add(dict(first_bp=first, second_bp=second, type=kind, junc_seq=sequence)):
                seen_contigs.add(sequence)
    return selected, recurrence


def count_coverage(evidence, chrom, position):
    # count_coverage in annotate.pl counts fetched alignments with both start/end,
    # including duplicates and placed unmapped records. It is not the scanner's
    # strand-depth filter profile.
    return sum(bool(r.start0 + 1) and bool(r.legacy_end1)
               for r in evidence.reads(chrom, position - 1, position, RAW_READS))


def add_junctions(path, selected, context, gene_info, template, evidence):
    if not path:
        return
    with open(path) as handle:
        for line in handle:
            special = 'chrX:1212' in line or 'chrX:1331' in line
            if 'novel' not in line and not special:
                continue
            f = line.rstrip('\r\n').split('\t')
            if len(f) < 10:
                raise ValueError('Invalid RNApeg junction record')
            flank, perfect, clean = map(float, (f[5], f[8], f[9]))
            if not special and (perfect < 2 or flank < 5 or perfect + clean < 5):
                continue
            import re
            a, x, sa, b, y, sb = re.split('[:,]', f[0])
            x, y = int(x), int(y)
            if abs(x - y) < 10000 or context.bad_chromosome(a) or context.bad_fusion(a, x, b, y):
                continue
            ca, cb = context.complex_region(a, x), context.complex_region(b, y)
            if ca and cb:
                continue
            cutoff, ga, gb = -1, 'NA', 'NA'
            for strand in ('+', '-'):
                if (a, strand) not in context.model.groups:
                    break
                cut_a = cut_b = -1
                if ca:
                    ga = ca
                else:
                    for gene in context.model.genes(a, strand, x - 5000, x + 5000):
                        cut_a = max(cut_a, gene_info.get(gene.name, 0))
                        ga = gene.name if ga == 'NA' else ga + ',' + gene.name
                if cb:
                    gb = cb
                else:
                    # Legacy uses chromosome A's tree for the second endpoint.
                    for gene in context.model.genes(a, strand, y - 5000, y + 5000):
                        cut_b = max(cut_b, gene_info.get(gene.name, 0))
                        gb = gene.name if gb == 'NA' else gb + ',' + gene.name
                cutoff = max(cutoff, (cut_a + cut_b) / 2)
            if perfect < cutoff:
                continue
            a, b = normalize_chromosome(template, a), normalize_chromosome(template, b)
            if cutoff == -1:
                da, db = count_coverage(evidence, a, x), count_coverage(evidence, a, y)
                if da * db == 0 or (flank / da < .01 and flank / db < .01):
                    continue
            first = dict(clip=1, reads_num=int(perfect), gene=ga, tname=a, tpos=x, qstrand=1 if sa == '+' else -1)
            second = dict(clip=-1, reads_num=int(perfect), gene=gb, tname=b, tpos=y, qstrand=1 if sb == '+' else -1)
            for bp in (first, second):
                bp['ort'] = bp['clip'] * bp['qstrand']
            if variant_type(first, second, same_gene(ga, gb)) != 'Internal_splicing':
                selected.add(dict(first_bp=first, second_bp=second, type='Junction'))


def extraction_settings(sv, paired, shift):
    a, b = sv['first_bp'], sv['second_bp']
    clip_a, clip_b = a['ort'] * a['qstrand'], b['ort'] * b['qstrand']
    if a['ort'] not in (-1, 1) or b['ort'] not in (-1, 1):
        raise ValueError('Invalid annotation breakpoint orientation')
    gap = 0
    if a['tname'] == b['tname'] and ((a['tpos'] < b['tpos'] and clip_a == 1 and clip_b == -1) or
                                     (a['tpos'] > b['tpos'] and clip_b == 1 and clip_a == -1)):
        gap = abs(a['tpos'] - b['tpos'])
    return tuple(SelectionSettings(clip=clip, paired=paired, remove_pcr_duplicates=True,
                    include_mates=sv['type'] != 'Internal_dup', minimum_clip_reads=1,
                    minimum_clip_length=3, clip_shift=shift, gap_size=gap,
                    fix_short_splice=bp['reads_num'] < 10, unmapped_cutoff=1000)
                 for bp, clip in ((a, clip_a), (b, clip_b)))


def quantify(sv, extractor, mapper, tools, directory, read_length, paired=True, shift=10):
    a, b = sv['first_bp'], sv['second_bp']
    profiles = extraction_settings(sv, paired, shift)
    files, selections = [], []
    for i, (bp, profile) in enumerate(zip((a, b), profiles)):
        selection = extractor.prepare(bp['tname'], bp['tpos'], profile)
        selections.append(selection)
        path = directory / ('bp%d.fa' % i)
        path.write_text(selection.fasta if selection is not None else '')
        files.append(path)
    trace = [dict(chrom=bp['tname'], position=bp['tpos'], settings=profile.__dict__,
                  sha256=hashlib.sha256((selection.fasta if selection is not None else '').encode()).hexdigest(),
                  selected=len(selection.names) if selection is not None else 0)
             for bp, profile, selection in zip((a, b), profiles, selections)]
    if not any(p.stat().st_size for p in files):
        return [], trace
    combined = directory / 'reads.fa'
    # Complete settings are part of the cache identity, including for the rare
    # same-site/different-profile case that the old file-name cache conflated.
    same_input = a['tname'] == b['tname'] and a['tpos'] == b['tpos'] and profiles[0] == profiles[1]
    combined.write_bytes(files[0].read_bytes() + (b'' if same_input else files[1].read_bytes()))
    known_support = [bp['reads_num'] for bp in (a, b) if bp['reads_num'] > 0]
    contigs, _, _, _ = tools.assemble(combined, support_reads=min(known_support) if known_support else None)
    mappings = []
    if contigs.stat().st_size:
        for bp, profile in zip((a, b), profiles):
            mappings.extend(mapper.run(contigs, bp['tname'], bp['tpos'], profile.clip, read_length))
        if sv['type'] == 'Internal_dup' or not mappings:
            mappings.extend(mapper.run(contigs, b['tname'], b['tpos'], profiles[1].clip, read_length))
    output = []
    for mapping in mappings:
        first, second, sequence = mapping['first_bp'], mapping['second_bp'], mapping['junc_seq']
        ca, cb = first['tname'], second['tname']
        if 'chr' in a['tname']:
            ca, cb = normalize_chromosome('chr1', ca), normalize_chromosome('chr1', cb)
        qa, qb = (first['qend'], second['qstart']) if first['ort'] > 0 else (first['qstart'], second['qend'])
        clips = first['ort'] * first['qstrand'], second['ort'] * second['qstrand']
        pa = first['tend'] if clips[0] > 0 else first['tstart']
        pb = second['tend'] if clips[1] > 0 else second['tstart']
        direct = ca == a['tname'] and cb == b['tname'] and abs(a['tpos'] - pa) < 50 and abs(b['tpos'] - pb) < 50
        reverse = ca == b['tname'] and cb == a['tname'] and abs(b['tpos'] - pa) < 50 and abs(a['tpos'] - pb) < 50
        if not direct and not reverse:
            continue
        target = directory / 'contig.fa'
        target.write_text('>ctg\n' + sequence + '\n')
        psls = [directory / ('bp%d.psl' % i) for i in range(2)]
        for reads, psl in zip(files, psls):
            if psl.exists():
                psl.unlink()
            if reads.stat().st_size:
                tools.align_reads(target, reads, psl)
        supports = []
        for i, (qpos, bp) in enumerate(zip((qa, qb), (first, second))):
            psl = psls[i if direct else 1 - i]
            supports.append(junction_support(read_psl(psl), qpos, bp['ort'], mapper.minimum_hit) if psl.exists() else (0, 1))
        pa, pb = (a['tpos'], b['tpos']) if direct else (b['tpos'], a['tpos'])
        ends = []
        for bp, chrom, pos, qpos, clip, support in zip((first, second), (ca, cb), (pa, pb), (qa, qb), clips, supports):
            end = {k: bp[k] for k in ('ort', 'tstart', 'tend', 'qstart', 'qend', 'qstrand', 'matches', 'percent', 'repeat')}
            end.update(tname=chrom, tpos=pos, qpos=qpos, clip=clip, reads_num=support[0], area=support[1])
            ends.append(end)
        if pa and pb:
            output.append(dict(first_bp=ends[0], second_bp=ends[1], junc_seq=sequence))
    return output, trace


@dataclass(frozen=True)
class CandidateGroup:
    ordinal: int
    candidates: tuple
    cost: int


def candidate_groups(candidates, distance=500, maximum_size=32):
    """Bound group size and merge candidates sharing either nearby endpoint."""
    if distance < 1 or maximum_size < 1:
        raise ValueError('Grouping distance and size must be positive')
    groups, bins = [], defaultdict(list)
    for ordinal, sv in enumerate(candidates):
        endpoints = [sv['first_bp'], sv['second_bp']]
        choices = set()
        for bp in endpoints:
            block = bp['tpos'] // distance
            for adjacent in (block - 1, block, block + 1):
                for group, pos in bins[(bp['tname'], adjacent)]:
                    if abs(pos - bp['tpos']) <= distance and len(groups[group]) < maximum_size:
                        choices.add(group)
        group = min(choices) if choices else len(groups)
        if group == len(groups):
            groups.append([])
        groups[group].append((ordinal, sv))
        for bp in endpoints:
            bins[(bp['tname'], bp['tpos'] // distance)].append((group, bp['tpos']))
    tasks = [CandidateGroup(i, tuple(group), sum(100 + min(2000, sv['first_bp']['reads_num'] + sv['second_bp']['reads_num'])
                  for _, sv in group)) for i, group in enumerate(groups)]
    return sorted(tasks, key=lambda group: (-group.cost, group.ordinal))


_WORKER = None


def initialize_worker(config, options, budget):
    global _WORKER
    evidence = EvidenceStore(options['bam'], budget.cache_bytes // options['workers'])
    extractor = ReadExtractor(evidence, config['FASTA'])
    tools = NativeTools(budget, config['BLAT_HOST'], config['BLAT_PORT'], cache=evidence.cache,
                        reference_identity=_fingerprint(config['TWOBIT']) if config.get('TWOBIT') else None)
    mapper = Mapper(tools, options['minimum_hit'], options['maximum_hits'], options['minimum_distance'])
    context = read_annotation_resources(GeneModel(config['REFSEQ_REFFLAT']), config)
    _WORKER = evidence, extractor, tools, mapper, context, options


def process_group(group):
    evidence, extractor, tools, mapper, context, options = _WORKER
    extractor.verify_inputs()
    root = Path(tempfile.mkdtemp(prefix='cicero-annotation-%06d-' % group.ordinal, dir=options['temp_dir']))
    started = time.monotonic()
    cache_before = dict(evidence.stats)
    tools_before = dict(tools.stats)
    try:
        regions = [(bp['tname'], max(0, bp['tpos'] - options['shift'] - 16), bp['tpos'] + options['shift'] + 16)
                   for _, sv in group.candidates for bp in (sv['first_bp'], sv['second_bp'])]
        merged_regions = []
        for chrom, start, end in sorted(regions):
            if (merged_regions and merged_regions[-1][0] == chrom and
                    start <= merged_regions[-1][2] + options['group_distance'] and
                    end - merged_regions[-1][1] <= 65536):
                old = merged_regions[-1]
                merged_regions[-1] = (chrom, old[1], max(old[2], end))
            else:
                merged_regions.append((chrom, start, end))
        evidence.prefetch(merged_regions)
        output, traces = [], []
        for ordinal, sv in group.candidates:
            work = root / ('candidate-%06d' % ordinal)
            work.mkdir()
            quantified, trace = quantify(sv, extractor, mapper, tools, work, options['read_length'], options['paired'], options['shift'])
            annotated = []
            for item in quantified:
                item = context.annotate(item)
                if item is None:
                    continue
                a, b, kind = item['first_bp'], item['second_bp'], item['type']
                if not options['all_output'] and 'Internal' in kind:
                    if kind == 'Internal_dup':
                        if not context.good_itd(a, b) and not any(g in context.gold_genes for g in aliases(a['gene'])):
                            continue
                    elif not options['dna'] and (kind == 'Internal_splicing' or not (a['feature'] == 'coding' or b['feature'] == 'coding')):
                        continue
                for bp in (a, b):
                    # Reuse the extraction worker's immutable raw BAM window.
                    # Coverage has its own explicit profile/version identity;
                    # it must not inherit soft-clip, duplicate or MAPQ filters.
                    key = ('annotation-coverage-v1', evidence.fingerprint, bp['tname'], bp['tpos'], RAW_READS)
                    depth = evidence.cache.get(key)
                    if depth is None:
                        depth = count_coverage(evidence, bp['tname'], bp['tpos'])
                        evidence.cache.put(key, depth, 0)
                    bp['_raw_coverage'] = depth
                annotated.append(item)
            output.append((ordinal, annotated))
            traces.append(dict(candidate=ordinal, inputs=trace, quantified=len(quantified), annotated=len(annotated)))
        return dict(ordinal=group.ordinal, results=output, evidence=traces, wall_seconds=time.monotonic() - started,
                    cache={key: value - cache_before[key] for key, value in evidence.stats.items()},
                    tools={key: value - tools_before.get(key, 0) for key, value in tools.stats.items()})
    except BaseException:
        # Preserve failed commands and their input files on durable storage;
        # successful ephemeral groups are always removed, including on tmpfs.
        failure = tempfile.mkdtemp(prefix='annotation-failed-%06d-' % group.ordinal, dir=options['output'])
        shutil.copytree(root, failure, dirs_exist_ok=True)
        raise
    finally:
        if not options.get('keep_temp'):
            shutil.rmtree(root)


def coverage_sites(directory, template):
    sites = {}
    for path in sorted(Path(directory).glob('*.cover')):
        with path.open() as handle:
            for line in handle:
                f = line.rstrip('\r\n').split('\t')
                if len(f) < 9:
                    raise ValueError('Annotation requires nine-column coverage files: ' + str(path))
                chrom, pos = normalize_chromosome(template, f[0]), int(f[1])
                clip = 1 if f[2] == '+' else -1
                key = chrom, pos, clip
                if key not in sites or float(f[3]) > 0:
                    sites[key] = tuple(int(x) for x in f[5:9])
    return sites


def output_row(sv, sample, gene_info, sites, evidence, template):
    a, b = sv['first_bp'], sv['second_bp']
    stats, totals, ratios = [], [], []
    for i, bp in enumerate((a, b)):
        chrom, position, clip = bp['tname'], bp['tpos'], bp['clip']
        info = sites.get((chrom, position, clip))
        if info is None:
            # Historical second-end fallback uses the first chromosome.
            fallback = chrom if i == 0 else a['tname']
            info = next((sites[(fallback, position + shift, clip)] for shift in range(-5, 6)
                         if (fallback, position + shift, clip) in sites), (0, 0, 0, 0))
        psc, nsc, pn, nn = info
        depth = None
        cutoff = gene_info.get(bp['gene'], 0)
        if cutoff > 0 and bp['feature'] != 'intergenic':
            ratio = ((bp['reads_num'] + .01) / 80) / cutoff
        else:
            depth = bp.get('_raw_coverage')
            if depth is None:
                depth = count_coverage(evidence, chrom, position)
            ratio = (bp['reads_num'] + .01) / (depth + 1)
        ratio = min(1, ratio)
        if pn or nn:
            ratio = min(1, max(psc / pn if pn else 0, nsc / nn if nn else 0))
        if pn and nn:
            total = pn + nn
        else:
            if depth is None:
                depth = bp.get('_raw_coverage')
                if depth is None:
                    depth = count_coverage(evidence, chrom, position)
            total = depth
        totals.append(max(total, bp['reads_num']))
        ratios.append('%.2f' % ratio)
    ca, cb = (a['tname'], b['tname']) if 'chr' in template else ('chr' + a['tname'], 'chr' + b['tname'])
    return [sample, a['gene'], ca, a['tpos'], '+' if a['qstrand'] > 0 else '-', a['feature'],
            b['gene'], cb, b['tpos'], '+' if b['qstrand'] > 0 else '-', b['feature'], sv['ort'],
            a['reads_num'], b['reads_num'], a['matches'], b['matches'], '%.2f' % a['repeat'], '%.2f' % b['repeat'],
            a['area'], b['area'], *ratios, a['qpos'], b['qpos'], *totals, sv['junc_seq'], sv['type']]


def write_table(path, columns, rows):
    path = Path(path)
    fd, temporary = tempfile.mkstemp(prefix=path.name + '.', suffix='.tmp', dir=path.parent)
    try:
        with os.fdopen(fd, 'w', newline='') as handle:
            writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
            writer.writerow(columns)
            writer.writerows(rows)
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


def run(args):
    import pysam
    started, cpu = time.monotonic(), resource.getrusage(resource.RUSAGE_CHILDREN)
    parent_cpu = resource.getrusage(resource.RUSAGE_SELF)
    budget = ResourceBudget(args.threads, args.cache_bytes)
    config = load_config(args.genome_config)
    app = load_config(args.app_config) if args.app_config else {}
    output = Path(args.output).resolve()
    output.mkdir(parents=True, exist_ok=True)
    target = output / ('annotated.internal.txt' if args.internal else 'annotated.fusion.txt')
    if target.exists() and not args.force:
        raise ValueError('Annotation output exists; use a fresh directory or --force')
    scratch = Path(args.temp_dir).resolve() if args.temp_dir else output / 'tmp_anno'
    scratch.mkdir(parents=True, exist_ok=True)
    with pysam.AlignmentFile(args.bam, 'rb') as bam:
        template = bam.references[0]
    model = GeneModel(config['REFSEQ_REFFLAT'])
    context = read_annotation_resources(model, config)
    evidence = EvidenceStore(args.bam, budget.cache_bytes // max(1, args.threads))
    gene_info = load_gene_info(args.gene_info)
    raw = Path(args.input) if args.input else output / ('unfiltered.internal.txt' if args.internal else 'unfiltered.fusion.txt')
    selected, recurrence = raw_candidates(raw, context, template, args.internal, args.all, args.dna)
    if args.junctions:
        add_junctions(args.junctions, selected, context, gene_info, template, evidence)
    candidates = [sv for sv in selected.rows if sv['type'] != 'Internal_splicing' and
                  not any(g in context.excluded_genes for bp in (sv['first_bp'], sv['second_bp']) for g in aliases(bp['gene']))]
    # Reserve one slot for the shared gfServer. Each worker invokes only one
    # single-threaded native tool or Rust operation at a time.
    workers = max(1, args.threads - 1)
    options = dict(bam=str(Path(args.bam).resolve()), output=str(output), temp_dir=str(scratch), workers=workers,
                   minimum_hit=int(app.get('MIN_HIT_LEN') or 25), maximum_hits=int(app.get('MAX_NUM_HITS') or 3),
                   minimum_distance=int(app.get('MIN_FUSION_DIST') or 100000), read_length=args.read_length,
                   paired=not args.unpaired, shift=args.cluster, group_distance=args.group_distance, all_output=args.all, dna=args.dna, keep_temp=args.keep_temp)
    groups = candidate_groups(candidates, args.group_distance, args.group_size)
    completed = []
    if groups:
        with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context('spawn'),
                                 initializer=initialize_worker, initargs=(config, options, budget)) as pool:
            for future, group in bounded_completed(pool, process_group, groups, workers * budget.queue_multiplier):
                completed.append(future.result())
    # Completion order is never used for sample-wide selection.
    merged = sorted((result for group in completed for result in group['results']), key=lambda pair: pair[0])
    unique = OrderedVariants('annotation')
    for _, variants in merged:
        for sv in variants:
            a, b = sv['first_bp'], sv['second_bp']
            if any(g in context.excluded_genes for g in aliases(a['gene']) + aliases(b['gene'])) and not context.known_partners(a['gene'], b['gene']):
                continue
            unique.add(sv)
    evidence.verify_inputs()
    sites = coverage_sites(output, template)
    rows = [output_row(sv, args.sample, gene_info, sites, evidence, template) for sv in unique.rows]
    write_table(target, ANNOTATION_COLUMNS, rows)
    excluded = output / ('excluded.new.internal.txt' if args.internal else 'excluded.new.txt')
    # This legacy report is informational: the original line adding these genes
    # to the exclusion set is commented out, and stays disabled here.
    max_hits = options['maximum_hits']
    excluded.write_text(''.join('%s\t%d\n' % (gene, count) for gene, count in sorted(recurrence.items(), key=lambda item: -item[1])
                               if count >= max_hits * 10 and gene not in {'NA', 'IGH', 'TCRA', 'TCRB', 'TARP'}
                               and gene not in {r.name for r in context.complex_regions}))
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    parent_after = resource.getrusage(resource.RUSAGE_SELF)
    metrics = dict(user_seconds=after.ru_utime - cpu.ru_utime + parent_after.ru_utime - parent_cpu.ru_utime,
                   system_seconds=after.ru_stime - cpu.ru_stime + parent_after.ru_stime - parent_cpu.ru_stime,
                   stage='annotation', backend='python-rust', wall_seconds=time.monotonic() - started,
                   child_user_seconds=after.ru_utime - cpu.ru_utime, child_system_seconds=after.ru_stime - cpu.ru_stime,
                   threads=args.threads, workers=workers, cache_bytes=budget.cache_bytes, candidates=len(candidates),
                   groups=len(groups), quantified=sum(len(v) for _, v in merged), retained=len(rows),
                   group_metrics=[{key: value for key, value in g.items() if key != 'results'}
                                  for g in sorted(completed, key=lambda g: g['ordinal'])])
    target.with_suffix('.metrics.json').write_text(json.dumps(metrics, indent=2) + '\n')
    return metrics
