"""Python implementation of CICERO's contig mapping policies.

CAP3/gfClient/BLAT remain external executables. PSL parsing and heuristic selection
run here; BAM evidence and coordinate indexes are provided by the Rust extension.
No broad approximate-anchor shortcuts are used in this compatibility path.
"""
from pathlib import Path
import re
from .alignments import read_fasta


def bare(chrom):
    return chrom[3:] if chrom.startswith('chr') else chrom


def low_complexity(sequence):
    if any(sequence.count(base) > .8 * len(sequence) for base in 'ACTGN'):
        return True
    masked = re.sub(r'((.+)\2{3,})', lambda m: 'N' * len(m[1]), sequence)
    # Legacy interpolates a noninteger bound into a Perl quantifier. Such a
    # pattern is literal rather than a rounded repeat count.
    run = .6 * len(sequence)
    return run.is_integer() and bool(re.search('N{' + str(int(run)) + ',}', masked))


def make_sv(name, sequence, a, b, **extra):
    return dict(contig_name=name, junc_seq=sequence, first_bp=a, second_bp=b, **extra)


class Mapper:
    def __init__(self, tools, minimum_hit=25, maximum_hits=3, minimum_fusion_distance=100000):
        self.tools = tools
        self.minimum_hit = int(minimum_hit)
        self.maximum_hits = int(maximum_hits)
        self.minimum_distance = int(minimum_fusion_distance)

    def artificial(self, results, chromosome, site, read_length):
        bad, sc, best = set(), set(), {}
        minimum = self.minimum_hit
        for name, hits in results:
            length = hits[0][1][0].qsize
            best[name] = 0
            if name in bad or name in sc:
                continue
            if length <= read_length:
                bad.add(name)
                continue
            for target, hsps in hits:
                left, right = [], []
                for h in hsps:
                    n, ts, te, qs, qe = h.matches, h.tstart, h.tend, h.qstart, h.qend
                    best[name] = max(best[name], n)
                    if qs > minimum and length - qe > minimum:
                        continue
                    p = h.percent
                    if p == 1 and len(h.tblocks) == 1 and qs < minimum and length - qe < minimum:
                        bad.add(name)
                        break
                    if qs < minimum and length - qe < minimum and p > .9 and n > qe - qs - 20 and (
                            bare(target) != bare(chromosome) or (ts - site) * (te - site) > 0):
                        bad.add(name)
                        sc.discard(name)
                        break
                    if bare(target) == bare(chromosome) and (ts + minimum / 2 - site) * (te - minimum / 2 - site) < 0:
                        if p == 1 and len(h.tblocks) == 1:
                            continue
                        if (qs < minimum and length - qe < minimum) or qe - qs > .9 * length:
                            sc.add(name)
                    else:
                        (left if qs + qe < length else right).append(h.breakpoint())
                left_sc = right_sc = False
                for lm in left:
                    left_sc = bare(chromosome) == bare(target) and (
                        (lm['qstrand'] > 0 and lm['tstart'] < site and abs(lm['tend'] - site) < 50) or
                        (lm['qstrand'] < 0 and abs(lm['tstart'] - site) < 50 and lm['tend'] > site + minimum))
                    if left_sc:
                        break
                    for rm in right:
                        # Perl keeps this flag set across later left mappings
                        # within the same target hit; it is not reset per pair.
                        right_sc = right_sc or bare(chromosome) == bare(target) and (
                            (rm['qstrand'] > 0 and abs(rm['tstart'] - site) < 50 and rm['tend'] > site) or
                            (rm['qstrand'] < 0 and rm['tstart'] < site - minimum and abs(rm['tend'] - site) < 50))
                        if right_sc:
                            break
                        dist = min(abs(lm[x] - rm[y]) for x in ('tstart', 'tend') for y in ('tstart', 'tend'))
                        if lm['qend'] + minimum > rm['qstart'] and dist < 40000:
                            bad.add(name)
                if name in bad:
                    break
        return bad, sc, best

    def from_sc(self, results, sequences, chromosome, site, clip, sc):
        output = []
        for name, hits in results:
            if name not in sc:
                continue
            itd = False
            for target, hsps in hits:
                if target != chromosome:
                    continue
                for h in hsps:
                    ts, te, qs, qe, strand = h.tstart, h.tend, h.qstart, h.qend, h.strand
                    if ts > site + 1000 or te < site - 1000:
                        continue
                    orientation = clip * strand
                    one = len(h.tblocks) == 1
                    solved = one
                    if one:
                        bp1 = bp2 = site
                        qb1 = qs + site - ts if strand > 0 else qs + te - site
                        qb2 = qb1
                    for i in range(len(h.tblocks) - 1):
                        bl, br = h.tblocks[i:i + 2]
                        ql, qr = h.qblocks[i:i + 2]
                        dup = strand * (qr[0] - ql[0]) - ql[1] if qs < self.minimum_hit and h.qsize - qe < self.minimum_hit else 0
                        if dup <= 10 and (br[0] + 5 < site or bl[0] - 5 > site):
                            continue
                        if dup > 10:
                            itd = True
                            bp1, bp2 = site, site - clip * dup
                            qb1 = qb2 = qr[0]
                        else:
                            bp1, bp2 = (bl[0] + ql[1], br[0]) if clip > 0 else (br[0], bl[0] + ql[1])
                            qb1, qb2 = ql[0] + strand * ql[1], qr[0]
                        solved = True
                        break
                    if not solved:
                        break
                    qa, qz = (qs, qb1) if orientation > 0 else (qb1, qe)
                    ra, rz = (qb2, qe) if orientation > 0 else (qs, qb2)
                    ta, tz = (ts, bp1) if clip > 0 else (bp1, te)
                    ua, uz = (ts, bp2) if -orientation * strand > 0 else (bp2, te)
                    a = dict(ort=orientation, tname=target, tstart=ta, tend=tz, tpos=bp1, qstart=qa,
                             qend=qz, qpos=qb1, qstrand=strand, matches=qz - qa + 1, percent=1, repeat=0)
                    b = dict(ort=-orientation, tname=target, tstart=ua, tend=uz, tpos=bp2, qstart=ra,
                             qend=rz, qpos=qb2, qstrand=strand, matches=rz - ra + 1, percent=1, repeat=0)
                    if min(a['matches'], b['matches']) < self.minimum_hit:
                        continue
                    output.append(make_sv(name, sequences[name], a, b, one_segment=int(one), itd=int(itd)))
                    break
        return output

    def partial(self, results, sequences, chromosome, site, clip, bad):
        partial = {}
        for name, hits in results:
            if name in bad:
                continue
            total = 0
            for target, hsps in hits:
                for h in hsps:
                    n, ts, te, qs, qe = h.matches, h.tstart, h.tend, h.qstart, h.qend
                    if qe - qs < self.minimum_hit:
                        continue
                    identity = (n - h.mismatches) / (qe - qs + 1)
                    if qs < self.minimum_hit and h.qsize - qe < self.minimum_hit and identity > .9:
                        continue
                    total += n
                    if bare(chromosome) != bare(target):
                        break
                    if clip > 0 and te > site:
                        for bl, qb in reversed(list(zip(h.tblocks, h.qblocks))):
                            if bl[0] > site:
                                n -= bl[1]
                                continue
                            overhang = bl[0] + bl[1] - site
                            if h.strand > 0:
                                qe = qb[0] + qb[1] - overhang
                            else:
                                qs = qb[0] - qb[1] + overhang
                            n -= overhang
                            break
                        te = site
                    if clip < 0 and ts < site:
                        for bl in h.tblocks:
                            if bl[0] + bl[1] < site:
                                n -= bl[1]
                                continue
                            n -= site - bl[0]
                            break
                        ts = site
                    if qe - qs < self.minimum_hit or n < self.minimum_hit:
                        continue
                    if clip > 0 and (site - te > 50 or ts > site - self.minimum_hit):
                        continue
                    if clip < 0 and (ts - site > 50 or te < site + self.minimum_hit):
                        continue
                    if clip * h.strand > 0:
                        qe = h.qstart + n
                    else:
                        qs = h.qend - n
                    p = n / (qe - qs + 1)
                    if p < .8:
                        continue
                    orientation = -1 if qs + qe > h.qsize else 1
                    sequence = sequences[name]
                    overhang = sequence[:qs + 1] if orientation < 0 else sequence[qe - 1:]
                    if len(overhang) > 25:
                        junction = sequence[qs - 24:qs + 1] if orientation < 0 else sequence[qe - 1:qe + 24]
                    else:
                        junction = overhang
                    partial[name] = dict(ort=orientation, tpos=te if clip > 0 else ts,
                        qpos=qe if orientation > 0 else qs, tname=target, tstart=ts, tend=te,
                        qstart=qs, qend=qe, qstrand=h.strand, matches=n, percent=p, qname=name,
                        qseq=sequence, overhang_seq=overhang, low_complexity=int(low_complexity(junction)))
                    break
            if name in partial:
                partial[name]['repeat'] = 1 - partial[name]['matches'] / total
        return partial

    def repeat_score(self, sv, results):
        a, b = sv['first_bp'], sv['second_bp']
        left, right = (a, b) if a['ort'] > 0 else (b, a)
        lc = left['matches'] - 10 if left['matches'] > 100 else left['matches'] * .9
        rc = right['matches'] - 10 if right['matches'] > 100 else right['matches'] * .9
        for name, hits in results:
            if name != sv['contig_name']:
                continue
            lm = rm = 0
            for _, hsps in hits:
                for h in hsps:
                    if h.matches <= self.minimum_hit or h.percent < .75:
                        continue
                    is_left = h.qstart + h.qend < h.qsize
                    if is_left and h.matches >= lc:
                        lm += h.matches
                    if not is_left and h.matches >= rc:
                        rm += h.matches
            left['repeat'] = 1 - left['matches'] / (lm or left['matches'])
            right['repeat'] = 1 - right['matches'] / (rm or right['matches'])
            break
        # Legacy returns a new top-level hash, sharing breakpoint hashes.
        return make_sv(sv['contig_name'], sv['junc_seq'], a, b)

    def intrachromosomal(self, results, chromosome, site, clip, read_length, pm):
        output = []
        for name, hits in results:
            if name != pm['qname']:
                continue
            length = len(pm['qseq'])
            for target, hsps in hits:
                if bare(target) != bare(chromosome):
                    continue
                overhangs, distance = [], self.minimum_distance
                for h in hsps:
                    n, ts, te, qs, qe, strand = h.matches, h.tstart, h.tend, h.qstart, h.qend, h.strand
                    overlap = ((pm['ort'] > 0 and qs < pm['qpos'] and qe > pm['qpos'] + 10) or
                               (pm['ort'] < 0 and qe > pm['qpos'] and qs < pm['qpos'] - 10))
                    # Historical field is 'end', not 'qend'. Missing is zero.
                    if abs(qs - pm['qstart']) < 25 and abs(qe - pm.get('end', 0)) < 25:
                        continue
                    clip2 = -pm['ort'] * strand
                    if clip2 > 0 and overlap:
                        for tb, qb in reversed(list(zip(h.tblocks, h.qblocks))):
                            if (strand > 0 and qb[0] > pm['qpos']) or (strand < 0 and qb[0] < pm['qpos']):
                                n -= qb[1]
                                continue
                            excess = qb[0] + qb[1] - pm['qpos'] if strand > 0 else pm['qpos'] - qb[0]
                            if excess < 0:
                                break
                            te = tb[0] + tb[1] - excess + 1
                            n -= excess
                            if strand < 0: qs = pm['qpos']
                            else: qe = pm['qpos']
                            break
                    if clip2 < 0 and overlap:
                        for tb, qb in zip(h.tblocks, h.qblocks):
                            if (strand > 0 and qb[0] + qb[1] < pm['qpos']) or (strand < 0 and qb[0] - qb[1] > pm['qpos']):
                                n -= qb[1]
                                continue
                            excess = pm['qpos'] - qb[0] if strand > 0 else qb[0] - pm['qpos']
                            if excess < 0:
                                break
                            ts = tb[0] + excess + 1
                            n -= excess
                            if strand < 0: qe = pm['qpos']
                            else: qs = pm['qpos']
                            break
                    m = dict(tname=target, tstart=ts, tend=te, qstart=qs, qend=qe, qstrand=strand,
                             matches=n, percent=(n - h.mismatches) / (qe - qs + 1))
                    m['ort'] = 1 if qs + qe < 2 * pm['qpos'] else -1
                    if m['ort'] == pm['ort'] or (pm['qstart'] > qs - 10 and pm['qend'] < qe + 10):
                        continue
                    m['tpos'] = ts if strand * m['ort'] < 0 else te
                    # Perl's list-in-scalar expression keeps the last element.
                    m['qpos'] = qs if m['ort'] > 0 else qe
                    qpos = qs if m['ort'] < 0 else qe
                    if abs(qpos - pm['qpos']) > read_length - 25:
                        continue
                    if (m['percent'] >= .99 and n > 25) or (n > self.minimum_hit and m['percent'] > .75):
                        overhangs.append(m)
                        dist = abs(m['tpos'] - pm['tpos'])
                        if dist < distance and length - (pm['matches'] + n) < self.minimum_hit:
                            distance = dist
                if not overhangs:
                    return []
                for m in overhangs:
                    if distance < self.minimum_distance and abs(m['tpos'] - pm['tpos']) > distance:
                        continue
                    output.append(self.repeat_score(make_sv(name, pm['qseq'], pm, m), results))
                # calc_repeat_score exhausts the shared BioPerl result iterator,
                # so the legacy caller does not visit later target-hit groups.
                return output
        return output

    def overhang(self, results, pm, anchor=('0', 0)):
        maximum, percent = 0, 0
        for name, hits in results:
            if name != pm['qname']:
                continue
            for _, hsps in hits:
                for h in hsps:
                    if h.matches < self.minimum_hit:
                        continue
                    orientation = -1 if h.qstart + h.qend > 2 * pm['qpos'] else 1
                    if orientation == pm['ort']:
                        continue
                    near = ((pm['ort'] > 0 and pm['qend'] - 15 < h.qstart < pm['qend'] + 50) or
                            (pm['ort'] < 0 and pm['qstart'] - 50 < h.qend < pm['qstart'] + 15))
                    if near and h.matches >= maximum:
                        maximum, percent = min(h.matches, len(pm['overhang_seq'])), min(h.percent, .95)
        if maximum == 0 or percent < .9:
            return []
        output = []
        for name, hits in results:
            if name != pm['qname']:
                continue
            for target, hsps in hits:
                if bare(target) == bare(pm['tname']):
                    continue
                for h in hsps:
                    if h.matches < self.minimum_hit or h.matches < maximum - 10 or h.percent < .9:
                        continue
                    m = h.breakpoint()
                    m['ort'] = -1 if h.qstart + h.qend > h.qsize else 1
                    if pm['ort'] == m['ort']:
                        continue
                    m['clip'] = m['ort'] * m['qstrand']
                    m['qpos'] = m['qend'] if m['ort'] > 0 else m['qstart']
                    m['tpos'] = m['tend'] if m['clip'] > 0 else m['tstart']
                    overlap = pm['qend'] - h.qstart if pm['ort'] > 0 else h.qend - pm['qstart']
                    gap = m['qstart'] - pm['qend'] if pm['ort'] > 0 else pm['qstart'] - m['qend']
                    if overlap > 15 or gap > 50:
                        continue
                    if anchor[1] > 0 and (target != anchor[0] or abs(anchor[1] - m['tpos']) > 15):
                        continue
                    if min(pm['matches'], m['matches']) >= self.minimum_hit:
                        output.append(self.repeat_score(make_sv(name, pm['qseq'], pm, m), results))
                        # The nested repeat scorer exhausts both shared hit/HSP
                        # iterators in Perl: only the first accepted mapping is
                        # visited in this pass. Preserve that selection rule.
                        return output
        return output

    def remap(self, contig, pm, anchor=('0', 0)):
        path = Path(str(contig) + '.overhang')
        path.write_text('>overhang\n' + pm['overhang_seq'] + '\n')
        rows = self.tools.map(path, self.minimum_hit, overhang=True)
        maximum = percent = total = 0
        distance, output = self.minimum_distance, []
        def second(h):
            m = h.breakpoint()
            m['ort'] = -pm['ort']
            if pm['ort'] > 0:
                m['qstart'] += pm['qend']
                m['qend'] += pm['qend']
            m['clip'] = m['ort'] * m['qstrand']
            m['qpos'] = m['qend'] if m['ort'] > 0 else m['qstart']
            m['tpos'] = m['tend'] if m['clip'] > 0 else m['tstart']
            return m
        for _, hits in rows:
            for target, hsps in hits:
                for h in hsps:
                    if h.matches < self.minimum_hit or h.percent < .9:
                        continue
                    m = second(h)
                    total += h.matches
                    if pm['tname'] == target:
                        dist = min(abs(h.tstart - pm['tpos']), abs(h.tend - pm['tpos']))
                        if dist < self.minimum_distance:
                            if dist > distance:
                                continue
                            distance = dist
                            if ((pm['ort'] > 0 and abs(m['qstart'] - pm['qend']) < 50) or
                                    (pm['ort'] < 0 and abs(m['qend'] - pm['qstart']) < 50)):
                                pm['repeat'] = m['repeat'] = 0
                                output = [make_sv(pm['qname'], pm['qseq'], pm, m)] if h.matches >= self.minimum_hit and m['percent'] >= percent else []
                    if h.matches >= maximum:
                        maximum, percent = h.matches, min(m['percent'], .8)
        if maximum == 0:
            return []
        repeat = 1 - maximum / (total or percent)
        if not output:
            for _, hits in rows:
                for target, hsps in hits:
                    for h in hsps:
                        if h.matches < self.minimum_hit or h.percent < .8 or (h.matches < .8 * h.qsize and h.percent < .98):
                            continue
                        if h.matches != maximum or h.percent < percent:
                            continue
                        m = second(h)
                        # Preserve the original anchor formula, which differs
                        # from the tpos formula for reversed query alignments.
                        ap = (h.tstart if h.strand < 0 else h.tend) if m['ort'] > 0 else (h.tstart if h.strand > 0 else h.tend)
                        if anchor[1] > 0 and (target != anchor[0] or abs(anchor[1] - ap) > 3):
                            continue
                        m['repeat'] = repeat
                        output.append(make_sv(pm['qname'], pm['qseq'], pm, m))
        return output

    def run(self, contig, chromosome, site, clip, read_length, anchor=('0', 0)):
        results = self.tools.map(contig, self.minimum_hit)
        return self.select(contig, read_fasta(contig), results, chromosome, site, clip, read_length, anchor)

    def select(self, contig, sequences, results, chromosome, site, clip, read_length, anchor=('0', 0)):
        bad, sc, best = self.artificial(results, chromosome, site, read_length)
        if len(sequences) == len(bad):
            return []
        sc_svs = self.from_sc(results, sequences, chromosome, site, clip, sc) if sc else []
        output = list(sc_svs)
        sc_mapped = any(not sv.get('itd') and sv['first_bp']['matches'] + sv['second_bp']['matches'] > len(sv['junc_seq']) - self.minimum_hit
                        and abs(sv['first_bp']['tpos'] - sv['second_bp']['tpos']) < self.minimum_distance for sv in sc_svs)
        if sc_mapped and len(sequences) == len(bad) + len(sc):
            return sc_svs
        partial = self.partial(results, sequences, chromosome, site, clip, bad)
        # The legacy Mapper copies this hash before iterating it. Its encounter
        # order matters because duplicate replacement precedes second-site QC.
        from cicero_rust_scan import legacy_hash_order
        for name in legacy_hash_order(list(partial), 1):
            pm = partial[name]
            length, local_matches, local = len(pm['qseq']), 0, False
            for sv in sc_svs:
                if sv['contig_name'] != name:
                    continue
                a, b = sv['first_bp'], sv['second_bp']
                local_matches = max(local_matches, a['matches'] + b['matches'])
                # Preserve the historical operator precedence.
                if not sv.get('itd') and a['matches'] + b['matches'] / length > .99:
                    local = True
            intra = [] if local else self.intrachromosomal(results, chromosome, site, clip, read_length, pm)
            for sv in intra:
                a, b = sv['first_bp'], sv['second_bp']
                if local_matches >= a['matches'] + b['matches']:
                    continue
                if abs(a['tpos'] - b['tpos']) > self.minimum_distance:
                    sv['local'] = 0
                    continue
                sv['local'] = 1
                local_matches = a['matches'] + b['matches']
                if (a['matches'] > 2 * self.minimum_hit and b['matches'] > 2 * self.minimum_hit) or local_matches > length - self.minimum_hit:
                    local = True
            other = []
            if not local:
                other = self.overhang(results, pm, anchor)
                if not other and not intra:
                    other = self.remap(contig, pm, anchor)
            choices = []
            for sv in intra + other:
                if sv['contig_name'] != name:
                    continue
                a, b = sv['first_bp'], sv['second_bp']
                sv['local'] = int(a['tname'] == b['tname'] and abs(a['tpos'] - b['tpos']) < self.minimum_distance)
                if sv['local']:
                    if name not in sc and a['matches'] + b['matches'] < local_matches:
                        continue
                elif a['matches'] + b['matches'] < local_matches + 5:
                    continue
                choices.append(sv)
            if len(choices) >= self.maximum_hits and length < read_length + 5:
                continue
            cutoff = sorted((s['first_bp']['matches'] + s['second_bp']['matches'] for s in choices), reverse=True)[self.maximum_hits - 1] if len(choices) > self.maximum_hits else 0
            selected = []
            for sv in choices:
                a, b = sv['first_bp'], sv['second_bp']
                for bp in (a, b):
                    bp['tpos'] = bp['tstart'] if bp['qstrand'] * bp['ort'] < 0 else bp['tend']
                    bp['qpos'] = bp['qend'] if bp['ort'] > 0 else bp['qstart']
                if a['matches'] + b['matches'] < cutoff or a['matches'] + b['matches'] < best.get(name, 0):
                    continue
                if len(selected) == self.maximum_hits:
                    break
                if a['tname'] == b['tname'] and abs(a['tpos'] - b['tpos']) < self.minimum_distance:
                    selected.append(sv)
                    break
                added = False
                for i, previous in enumerate(output):
                    c, d = previous['first_bp'], previous['second_bp']
                    def near(x, y): return x['tname'] == y['tname'] and abs(x['tpos'] - y['tpos']) < 50
                    if (near(a, c) and near(b, d)) or (near(a, d) and near(b, c)):
                        if a['matches'] * b['matches'] > c['matches'] * d['matches']:
                            output[i] = sv
                        added = True
                        break
                if added:
                    continue
                second = dict(a if a['tpos'] - site > 50 else b)
                second.update(low_complexity=0, qname=name, qseq=sv['junc_seq'])
                internal = self.intrachromosomal(results, second['tname'], second['tpos'], second['ort'] * second['qstrand'], read_length, second)
                reject = False
                for candidate in internal:
                    c, d = candidate['first_bp'], candidate['second_bp']
                    if candidate['contig_name'] != name or abs(c['tpos'] - d['tpos']) > self.minimum_distance:
                        continue
                    if (c['matches'] + d['matches'] >= a['matches'] + b['matches'] or
                        (c['matches'] > 2 * self.minimum_hit and d['matches'] > 2 * self.minimum_hit) or
                            c['matches'] + d['matches'] > len(candidate['junc_seq']) - 2 * self.minimum_hit):
                        reject = True
                if reject:
                    selected = []
                    break
                selected.append(sv)
            output.extend(selected)
        return output
