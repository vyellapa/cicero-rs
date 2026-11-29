"""Indexed CICERO scoring and encounter-ordered sample-wide ranking."""
from concurrent.futures import ProcessPoolExecutor
import csv
import json
import math
import multiprocessing
from pathlib import Path
import re
import resource
import time
from .annotation import aliases, OrderedVariants
from .annotation_pipeline import ANNOTATION_COLUMNS, load_config, write_table
from .homology import Homology, COLUMNS as HOMOLOGY_COLUMNS
from .resources import ResourceBudget, bounded_completed

REFSEQ_SUFFIXES = ('', '_codon', '_exon', '_anchor_type', '_coding_base_number', '_last_coding_base_number', '_AA_index', '_contig_index')
RANK_COLUMNS = (ANNOTATION_COLUMNS + ['score', 'rating', 'medal', 'functional effect', 'frame'] +
                ['sv_refseq' + end + suffix for end in ('A', 'B') for suffix in REFSEQ_SUFFIXES] +
                'sv_AA sv_desc sv_processing_exception sv_general_info sv_interstitial_AA sv_frame_index'.split())


def number(value):
    return float(value) if value not in (None, '') else 0.0


def exponential(value):
    try:
        return math.exp(value)
    except OverflowError:
        return math.inf


def frame_pass(value):
    return bool(re.search('[12]', value or ''))


def formatted(value, precision):
    return ('NaN' if math.isnan(value) else 'Inf' if value > 0 else '-Inf') if not math.isfinite(value) else format(value, '.' + str(precision) + 'f')


class RankContext:
    def __init__(self, known_fusions, known_itds, read_length, minimum_ratio=.01):
        self.read_length, self.minimum_ratio = read_length, minimum_ratio
        self.pairs, self.partners, self.itds = set(), set(), {}
        with open(known_fusions) as handle:
            for line in handle:
                f = line.rstrip('\r\n').split('\t')
                if len(f) >= 2:
                    self.pairs.add(tuple(sorted(f[:2])))
                    self.partners.update(f[:2])
        with open(known_itds) as handle:
            for line in handle:
                f = line.rstrip('\r\n').split('\t')
                if len(f) >= 4:
                    self.itds[f[0]] = int(f[2]), int(f[3])

    def score(self, original):
        row = dict(original)
        adjusted = row.get('sv_posB_adjusted') or ''
        if ',' in adjusted:
            first = adjusted.split(',')[0]
            if re.fullmatch('[0-9]+', first):
                row['posB'] = first
        ends = []
        for end in ('A', 'B'):
            ends.append(dict(tname=row['chr' + end], tpos=int(row['pos' + end]), reads_num=number(row.get('reads' + end)),
                             matches=number(row.get('match' + end))))
        a, b = aliases(row['geneA']), aliases(row['geneB'])
        ak, bk = any(x in self.partners for x in a), any(x in self.partners for x in b)
        medal = 1 if ak else 0
        if bk and row['sv_ort'] == '?': medal = 1
        if bk and row['sv_ort'] == '>': medal = 2
        if ak and bk and 'Internal' not in row['type']: medal = 3
        if any(tuple(sorted((x, y))) in self.pairs for x in a for y in b): medal = 4
        itd = next((self.itds[g] for g in a if g in self.itds), None)
        rating = 'LQ'
        if itd and row['type'] == 'Internal_dup' and all(itd[0] <= bp['tpos'] <= itd[1] for bp in ends):
            rating, medal = 'HQ', 4
        match_a, match_b = number(row.get('matchA')), number(row.get('matchB'))
        ratio_a, ratio_b = number(row.get('ratioA')), number(row.get('ratioB'))
        def ratio(value): return exponential(self.minimum_ratio / value) if 0 < value < self.minimum_ratio else 1 if value > 0 else value
        def match(value): return exponential(.5 * (value - self.read_length * .5)) if value < self.read_length * .5 else 1
        frame = 2 if frame_pass(row.get('sv_inframe')) else 1
        score_a = number(row.get('coverageA')) * ratio(ratio_a) * match(match_b) * (1 - number(row.get('repeatB')))
        score_b = number(row.get('coverageB')) * ratio(ratio_b) * match(match_a) * (1 - number(row.get('repeatA')))
        score = .5 * (score_a + score_b) * (2 if row['sv_ort'] == '>' else 1) * frame
        if (frame < 2 and row['type'] == 'DEL') or row['type'] == 'read_through': score *= .1
        if frame < 2 and row['type'] == 'Internal_dup': score *= .1
        if not itd and row['type'] == 'Internal_dup': score *= .1
        if row['chrA'] == row['chrB'] and row['ortA'] != row['ortB']:
            distance = abs(ends[0]['tpos'] - ends[1]['tpos'])
            if distance < 40000: score *= .1
            if distance < 10000: score *= .1
        if row['type'] == 'read_through': rating = 'RT'
        if ends[0]['reads_num'] + ends[1]['reads_num'] <= 2: rating = 'bad'
        if number(row.get('repeatA')) > .7 and number(row.get('repeatB')) > .7: rating = 'bad'
        if ratio_a < self.minimum_ratio and ratio_b < self.minimum_ratio: rating = 'bad'
        if score < 1: rating = 'bad'
        if medal == 4: rating = 'HQ'
        return dict(first_bp=ends[0], second_bp=ends[1], row=row, score=score, rating=rating, medal=medal)


def select(scored):
    unique = OrderedVariants('ranking')
    for sv in scored:
        unique.add(sv)
    ordered = sorted(unique.rows, key=lambda sv: (sv['rating'], -sv['score']))
    chosen, k = [], 0
    for sv in ordered:
        a, b, row = sv['first_bp'], sv['second_bp'], sv['row']
        if sv['rating'] == 'HQ':
            chosen.append(sv)
            k += 1
            continue
        if row['type'] == 'read_through':
            if sv['rating'] == 'RT': chosen.append(sv)
            continue
        if sv['rating'] == 'bad': break
        if k <= 10 and a['reads_num'] > 2 and b['reads_num'] > 2:
            sv['rating'] = 'HQ'
        elif k < 10 or a['reads_num'] <= 2 or b['reads_num'] <= 2:
            if frame_pass(row.get('sv_inframe')): sv['rating'] = 'HQ'
        else:
            sv['rating'] = 'LQ'
        if sv['medal'] > 1 and frame_pass(row.get('sv_inframe')):
            if sv['rating'] == 'LQ': sv['rating'] = 'HQ'
            if sv['rating'] == 'bad' and row['type'] != 'read_through': sv['rating'] = 'LQ'
        chosen.append(sv)
        k += 1
    return sorted(chosen, key=lambda sv: (sv['rating'], -sv['score']))


def render(sv, homology):
    row = dict(sv['row'])
    kind = 'other'
    if 'Internal_dup' in row['type']: kind = 'ITD'
    elif '1' in (row.get('sv_inframe') or ''): kind = 'Fusion'
    elif '2' in (row.get('sv_inframe') or ''): kind = 'upTSS'
    else:
        if row['featureA'] != 'coding' and row['featureB'] == 'coding': kind = 'NLoss'
        if row['featureA'] == 'coding' and row['featureB'] != 'coding': kind = 'CLoss'
        if row['featureA'] == row['featureB'] == 'coding': kind = 'Fusion'
    for key in ('repeatA', 'repeatB', 'ratioA', 'ratioB'):
        row[key] = formatted(number(row.get(key)), 3)
    row.update(score=formatted(sv['score'], 2), rating=sv['rating'], medal=sv['medal'], frame=row.get('sv_inframe', ''))
    row['functional effect'] = kind
    values = [row.get(key) if row.get(key) is not None else '' for key in RANK_COLUMNS]
    if homology.enabled:
        values += homology.annotate(row['geneA'], row['geneB'])
    return values


_CONTEXT = None


def initialize_worker(known, itds, read_length, minimum_ratio):
    global _CONTEXT
    _CONTEXT = RankContext(known, itds, read_length, minimum_ratio)


def score_batch(task):
    start, rows = task
    return start, [_CONTEXT.score(row) for row in rows]


def run(args):
    started = time.monotonic()
    before_self, before_children = resource.getrusage(resource.RUSAGE_SELF), resource.getrusage(resource.RUSAGE_CHILDREN)
    budget = ResourceBudget(args.threads)
    config = load_config(args.genome_config)
    homology = Homology(args.homology_pairs or config.get('HOMOLOGY_PAIRS'), args.common_mapping_counts,
                        args.homology_gene_map or config.get('HOMOLOGY_GENE_MAP'))
    context = RankContext(config['KNOWN_FUSIONS'], config['KNOWN_ITD_FILE'], args.read_length, args.min_ratio)
    with open(args.input) as handle:
        rows = [row for row in csv.DictReader(handle, delimiter='\t') if row.get('readsA') != 'readsA']
    if args.threads == 1 or not rows:
        scored = [context.score(row) for row in rows]
    else:
        batches = [(i, rows[i:i + 128]) for i in range(0, len(rows), 128)]
        completed = {}
        with ProcessPoolExecutor(max_workers=budget.threads, mp_context=multiprocessing.get_context('spawn'),
                                 initializer=initialize_worker,
                                 initargs=(config['KNOWN_FUSIONS'], config['KNOWN_ITD_FILE'], args.read_length, args.min_ratio)) as pool:
            for future, _ in bounded_completed(pool, score_batch, batches, budget.pending_limit()):
                index, batch = future.result()
                completed[index] = batch
        scored = [sv for i in sorted(completed) for sv in completed[i]]
    chosen = select(scored)
    output = Path(args.output).resolve() if args.output else Path(args.input).resolve().parent / 'final_fusions.txt'
    headers = RANK_COLUMNS + list(HOMOLOGY_COLUMNS) if homology.enabled else RANK_COLUMNS
    write_table(output, headers, (render(sv, homology) for sv in chosen))
    after_self, after_children = resource.getrusage(resource.RUSAGE_SELF), resource.getrusage(resource.RUSAGE_CHILDREN)
    metrics = dict(stage='ranking', backend='python-rust', wall_seconds=time.monotonic() - started,
        user_seconds=after_self.ru_utime - before_self.ru_utime + after_children.ru_utime - before_children.ru_utime,
        system_seconds=after_self.ru_stime - before_self.ru_stime + after_children.ru_stime - before_children.ru_stime,
        threads=args.threads, input_rows=len(rows), retained=len(chosen))
    Path(str(output) + '.metrics.json').write_text(json.dumps(metrics, indent=2) + '\n')
    return metrics
